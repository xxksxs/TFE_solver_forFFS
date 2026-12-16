"""Check retained exp46 inputs and run modal Direct spots or the fixed MGAWE sweep in a fresh directory."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def read_results(path):
    with path.open(encoding='utf-8-sig') as stream:
        rows = list(csv.DictReader(stream))
    points = {round(float(r['freq_Hz'])): [complex(float(r[c+'_real']), float(r[c+'_imag']))
              for c in ('S11', 'S21')] for r in rows}
    if len(points) != len(rows) or not all(math.isfinite(abs(z)) for v in points.values() for z in v):
        raise ValueError('Invalid frequency or S parameter')
    return points


def run(args, case):
    root = args.inputs.resolve() / case
    src = root / 'Full_inputs'
    out = args.out.resolve() / case / args.method
    ref = json.loads(next((root/'rep1'/'mgawe').glob('result_*/run.json')).read_text(encoding='utf-8-sig'))
    aedt, = src.glob('*.aedt')
    for path, key in [(aedt, 'aedt_sha256'), (src/'current.ngmesh', 'mesh_sha256')]:
        if sha(path) != ref['inputs'][key]:
            raise ValueError(f'Unpaired input {path}')
    reference = (root/'Full.s2p').read_text().splitlines()
    if '# Hz S RI' not in reference:
        raise ValueError('Expected the original HFSS S2P in Hz RI')
    hfss = {}
    for line in reference:
        if line.strip() and not line.startswith(('!', '#')):
            f, *v = map(float, line.split())
            hfss[round(f)] = [complex(*v[:2]), complex(*v[2:4])]
    full = args.method == 'mgawe'
    count = (61 if case == 'Stop' else 21) if full else 5
    exe = args.solver.resolve()
    cmd = [str(exe), '--aedt', str(aedt), '--mesh', str(src/'current.ngmesh'),
           '--input-pairing', str(src/'pairing.txt'), '--out', str(out), '--port-method', 'tfe',
           '--tfe-formulation', 'modal', '--basis-order', '0', '--s-output', 'legacy',
           '--sweep', args.method, '--sweep-points', str(count), '--no-write-all-fields',
           '--linear-solver', 'direct', '--pardiso-mode', 'incore']
    if full:
        cmd += ['--mgawe-model', 'paper', '--mgawe-points', '3', '--mgawe-order', '12',
                '--report-true-residual', '1e-3']
    env = dict(MKL_NUM_THREADS='4', OMP_NUM_THREADS='4', MKL_DYNAMIC='FALSE', OMP_DYNAMIC='FALSE')
    out.mkdir(parents=True)
    meta = dict(command=cmd, threads=env, executable=sha(exe), hfss=sha(root/'Full.s2p'))
    if full:
        prior = json.loads((out.parent/'direct'/'launch.json').read_text(encoding='utf8'))
        if any(meta[key] != prior[key] for key in ('threads', 'executable', 'hfss')):
            raise ValueError('Use the same solver, thread settings and HFSS reference as Direct')
    (out/'launch.json').write_text(json.dumps(meta, indent=2), encoding='utf8')
    with (out/'console.log').open('xb') as log:
        subprocess.run(cmd, env=dict(os.environ, **env), stdout=log, stderr=subprocess.STDOUT, check=True)
    folder, = out.glob('result_*')
    report = json.loads((folder/'run.json').read_text(encoding='utf-8-sig'))
    data = folder/'s_parameters.csv'
    if (report['status'] != 'ok' or report['options']['tfeFormulation'] != 'modal'
            or sha(data) != report['outputs']['s_parameters_sha256']
            or report['provenance']['executable_sha256'] != meta['executable']):
        raise ValueError('Unverified run or result')
    for key in ('aedt_sha256', 'mesh_sha256'):
        if report['inputs'][key] != ref['inputs'][key]:
            raise ValueError(f'Run input mismatch: {key}')
    points = read_results(data)
    if len(points) != count or not points.keys() <= hfss.keys():
        raise ValueError('Unpaired output frequencies')
    result = dict(case=case, method=args.method, points=count, seconds=report['total_elapsed_s'],
                  memory_mb=report['peak_memory_mb'], factorizations=report['numeric_factorization_count'],
                  rhs=report['factorized_rhs_solve_count'],
                  power=max(abs(sum(abs(z)**2 for z in v)-1) for v in points.values()))
    for i, name in enumerate(('S11', 'S21')):
        err = {f: abs(abs(v[i])-abs(hfss[f][i])) for f, v in points.items()}
        result[name] = dict(max_abs_magnitude=max(err.values()), hz=max(err, key=err.get),
                            rms=math.sqrt(sum(e*e for e in err.values()) / len(err)))
    if full:
        diag = json.loads((folder/'diagnostics.json').read_text(encoding='utf-8-sig'))
        if (diag['local_orders'] != [12, 12, 12] or result['factorizations'] != 3
                or result['rhs'] != 36 or len(diag['residual_samples']) != count):
            raise ValueError('Incomplete MGAWE run')
        result.update(rom=diag['rom_dimension'], true_max=max(
            r['true_relative_residual'] for r in diag['residual_samples']))
        direct_path = out.parent/'direct'/'result_DIRECT'/'s_parameters.csv'
        direct_report = json.loads((direct_path.parent/'run.json').read_text(encoding='utf-8-sig'))
        if direct_report['outputs']['s_parameters_sha256'] != sha(direct_path):
            raise ValueError('Changed Direct output')
        direct = read_results(direct_path)
        if len(direct) != 5 or not direct.keys() <= points.keys():
            raise ValueError('Missing paired Direct frequencies')
        result['direct_max_complex'] = max(abs(points[f][i]-v[i]) for f, v in direct.items() for i in range(2))
    (out/'check.json').write_text(json.dumps(result, indent=2), encoding='utf8')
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
