"""Check retained exp46 inputs and run modal Direct spots or the fixed MGAWE sweep in a fresh directory."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

from compare_runs import check_pair, load_run
from compare_s_matrix import read_touchstone
from run_native_matrix import MODELS, THREADS, expect, sha, verify_threads


GRIDS = {
    'Stop': range(9_350_000_000, 9_650_000_001, 5_000_000),
    'Ridge': range(9_000_000_000, 11_000_000_001, 100_000_000),
}


def verify_archive(root, expected):
    """When present, the original inventory binds the input witness and HFSS response."""
    inventory = root / 'SHA256SUMS.sha256'
    if not inventory.exists():
        return False  # Historical subsets may contain only one case and no inventory.
    remaining = set(expected)
    for line in inventory.read_text(encoding='utf-8-sig').splitlines():
        parts = line.split(maxsplit=1)
        if len(parts) == 2 and parts[1] in expected:
            digest, name = parts
            if name not in remaining or digest.lower() != expected[name]:
                raise ValueError(f'{inventory}: duplicate or changed archive entry {name}')
            remaining.remove(name)
    if remaining:
        raise ValueError(f'{inventory}: missing archive entries {sorted(remaining)}')
    return True


def read_inputs(root):
    """Validate all reference samples, including those between the five Direct spots."""
    src = root / 'Full_inputs'
    grid = list(GRIDS[root.name])
    witness, = (root/'rep1'/'mgawe').glob('result_*/run.json')
    raw = witness.read_bytes()
    ref = json.loads(raw)
    expect(ref, status='ok', sweep_strategy='mgawe')
    expect(ref['input_pairing'], status='matched_manifest', manifest_sha256=sha(src/'pairing.txt'),
           start_hz=grid[0], end_hz=grid[-1], setup='Adaptive', sweep='Full')
    if [row['freq_hz'] for row in ref['sweep']] != grid:
        raise ValueError(f'{witness}: unexpected original frequency grid')
    aedt, = src.glob('*.aedt')
    for path, key in [(aedt, 'aedt_sha256'), (src/'current.ngmesh', 'mesh_sha256')]:
        if sha(path) != ref['inputs'][key]:
            raise ValueError(f'Unpaired input {path}')

    path = root/'Full.s2p'
    freqs, matrices, metadata = read_touchstone(path)
    expect(metadata, channels=2, port_labels={1: '1', 2: '2'}, data_type='modal',
           hfss_declares_no_renormalization=True, header_reference_impedance_ohm=None)
    if freqs != grid or '# Hz S RI' not in path.read_text(encoding='utf-8-sig').splitlines():
        raise ValueError(f'{path}: expected the original full HFSS grid in Hz RI')
    digest = hashlib.sha256(raw).hexdigest()
    bound = verify_archive(root.parent, {witness.relative_to(root.parent).as_posix(): digest,
                                         path.relative_to(root.parent).as_posix(): metadata['sha256']})
    identity = dict(hfss=metadata['sha256'], reference_run_sha256=digest, archive_bound=bound)
    return aedt, ref, dict(zip(grid, matrices)), identity


def verified_run(out, method, ref, executable, grid):
    folder, = out.glob('result_*')
    result = load_run(folder)
    report, opt, diag = result.report, result.options, result.diagnostics
    full = method == 'mgawe'
    expect(report, schema=3, sweep_strategy=method, linear_solver_backend='PARDISO',
           numeric_factorization_count=3 if full else 5, factorized_rhs_solve_count=36 if full else 5)
    expect(report['provenance'], executable_sha256=executable)
    expect(report['inputs'], **ref['inputs'])
    expect(report['input_pairing'], **ref['input_pairing'])
    verify_threads(report['threads'])
    expect(opt, basisOrder='0', portMethod='tfe', tfeFormulation='modal', tfeModesPerPort='1',
           wavePortExtraModes='0', sweepStrategy=method, sweepPoints=str(len(grid)),
           linearSolver='direct', pardisoMode='incore', writeAllFields='false')
    if list(result.samples) != grid:
        raise ValueError(f'{out}: unexpected {method} frequency grid')
    if full:
        expect(opt, mgaweModel='paper', mgaweOrder='12', mgawePointCount='3', mgaweAdaptive='false',
               mgaweMatrixDegree='8', mgaweRhsDegree='8', reportedTrueResidualTolerance='0.001')
        expect(diag, model=MODELS['TFE-MGAWE'], requested_order=12,
               local_orders=[12, 12, 12], expansion_frequencies_hz=[grid[0], grid[len(grid)//2], grid[-1]],
               true_residual_tolerance=1e-3)
        rows = diag['residual_samples']
        if ([row['frequency_hz'] for row in rows] != grid or
                any(row['zero_rhs'] is not False or not finite_nonnegative(row['true_relative_residual'])
                    for row in rows)):
            raise ValueError(f'{out}: incomplete MGAWE true residuals')
        missed = any(row['true_relative_residual'] > diag['true_residual_tolerance'] for row in rows)
        expect(diag, true_residual_acceptance='unmet' if missed else 'met')
    else:
        expect(diag, model='tfe_modal_6_139')
        tolerance = float(opt['tolerance'])
        if not math.isfinite(tolerance) or tolerance <= 0:
            raise ValueError(f'{out}: invalid Direct tolerance')
        for row in report['sweep']:
            if (row.get('linear_solve_status') != 'converged' or not finite_nonnegative(row['residual'])
                    or row['residual'] > tolerance):
                raise ValueError(f'{out}: failed Direct solve at {row["freq_hz"]} Hz')
    return result


def finite_nonnegative(value):
    return type(value) in (int, float) and math.isfinite(value) and value >= 0


def load_direct(out, ref, meta, grid):
    prior = json.loads((out/'launch.json').read_bytes())
    for key in ('threads', 'executable', 'hfss'):
        expect(prior, **{key: meta[key]})
    direct = verified_run(out, 'direct', ref, meta['executable'], grid)
    check = json.loads((out/'check.json').read_bytes())
    expect(check, case=out.parent.name, method='direct', points=5)
    # Earlier scripts did not seal the Direct report. Still check its inputs,
    # model, solver, full output digests and exact frequencies above.
    if 'reference_run_sha256' in prior or 'run_sha256' in check:
        expect(prior, reference_run_sha256=meta['reference_run_sha256'])
        expect(check, run_sha256=direct.report_hash)
    return direct


def run(args, case):
    root = args.inputs.resolve() / case
    src = root / 'Full_inputs'
    out = args.out.resolve() / case / args.method
    aedt, ref, hfss, identity = read_inputs(root)
    full = args.method == 'mgawe'
    grid = list(hfss)
    spots = grid[::(len(grid)-1)//4]
    count = len(grid) if full else len(spots)
    exe = args.solver.resolve()
    cmd = [str(exe), '--aedt', str(aedt), '--mesh', str(src/'current.ngmesh'),
           '--input-pairing', str(src/'pairing.txt'), '--out', str(out), '--port-method', 'tfe',
           '--tfe-formulation', 'modal', '--basis-order', '0', '--s-output', 'legacy',
           '--sweep', args.method, '--sweep-points', str(count), '--no-write-all-fields',
           '--linear-solver', 'direct', '--pardiso-mode', 'incore']
    if full:
        cmd += ['--mgawe-model', 'paper', '--mgawe-points', '3', '--mgawe-order', '12',
                '--report-true-residual', '1e-3']
    meta = dict(command=cmd, threads=THREADS, executable=sha(exe), **identity)
    if full:
        direct = load_direct(out.parent/'direct', ref, meta, spots)
        meta['direct_run_sha256'] = direct.report_hash
    out.mkdir(parents=True)
    (out/'launch.json').write_text(json.dumps(meta, indent=2), encoding='utf8')
    with (out/'console.log').open('xb') as log:
        subprocess.run(cmd, env=dict(os.environ, **THREADS), stdout=log, stderr=subprocess.STDOUT, check=True)
    run_data = verified_run(out, args.method, ref, meta['executable'], grid if full else spots)
    report, points = run_data.report, run_data.samples
    result = dict(case=case, method=args.method, points=count, seconds=report['total_elapsed_s'],
                  memory_mb=report['peak_memory_mb'], factorizations=report['numeric_factorization_count'],
                  rhs=report['factorized_rhs_solve_count'], run_sha256=run_data.report_hash,
                  sidecars_bound='sidecars_sha256' in report,
                  power=max(abs(sum(abs(z)**2 for z in v)-1) for v in points.values()))
    for i, name in enumerate(('S11', 'S21')):
        err = {f: abs(abs(v[i])-abs(hfss[f][i])) for f, v in points.items()}
        result[name] = dict(max_abs_magnitude=max(err.values()), hz=max(err, key=err.get),
                            rms=math.sqrt(sum(e*e for e in err.values()) / len(err)))
    if full:
        diag = run_data.diagnostics
        shared, *_ = check_pair(direct, run_data, shared_only=True, allow_discretization=False, first_column=False)
        result.update(rom=diag['rom_dimension'], direct_run_sha256=direct.report_hash,
                      true_residual_acceptance=diag['true_residual_acceptance'],
                      true_max=max(r['true_relative_residual'] for r in diag['residual_samples']),
                      direct_max_complex=max(abs(points[f][i]-direct.samples[f][i]) for f in shared for i in range(2)))
    (out/'check.json').write_text(json.dumps(result, indent=2, allow_nan=False), encoding='utf8')
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--solver', type=Path, required=True)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--method', choices=['direct', 'mgawe'], required=True)
    parser.add_argument('--cases', nargs='+', choices=['Stop', 'Ridge'], default=['Stop', 'Ridge'])
    options = parser.parse_args()
    for label in options.cases:
        run(options, label)
