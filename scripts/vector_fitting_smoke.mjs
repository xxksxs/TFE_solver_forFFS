import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import { createHash } from "node:crypto";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { parseArgs } from "node:util";

const { values: args } = parseArgs({ options: {
  solver: { type: "string" },
  out: { type: "string" },
  "native-solver": { type: "string" },
} });
assert(args.solver && args.out, "Required: --solver <oneMKL executable> --out <new directory>");
const solver = path.resolve(args.solver);
const out = path.resolve(args.out);
const fixture = fileURLToPath(new URL("../tests/fixtures/rectangular-waveguide/", import.meta.url));
const mesh = path.join(fixture, "waveguide.ngmesh");
const aedt = path.join(out, "single-mode.aedt");
const env = { ...process.env, MKL_NUM_THREADS: "1", OMP_NUM_THREADS: "1" };
const minHz = 9e9;
const maxHz = 10e9;
const outputCount = 31;
const trainingCount = 9;
const validationCount = 3;
const atol = 1e-4;
const rtol = 1e-2;
const outputHz = Array.from({ length: outputCount }, (_, i) => minHz + (maxHz - minHz) * i / (outputCount - 1));
const fitDefaults = {
  "--vf-poles": 6,
  "--vf-samples": trainingCount,
  "--vf-check-points": validationCount,
  "--vf-max-iters": 10,
  "--vf-sampling": "fixed",
  "--vf-atol": atol,
  "--vf-rtol": rtol,
};
const sha256 = file => createHash("sha256").update(fs.readFileSync(file)).digest("hex");
const readJson = file => JSON.parse(fs.readFileSync(file, "utf8"));

assert(fs.statSync(solver).isFile(), `Missing executable ${solver}`);
fs.mkdirSync(path.dirname(out), { recursive: true });
fs.mkdirSync(out);
const source = fs.readFileSync(path.join(fixture, "waveguide.aedt"), "utf8");
assert.equal(source.match(/NumModes=2/g)?.length, 2);
fs.writeFileSync(aedt, source.replaceAll("NumModes=2", "NumModes=1"));

function run(label, strategy, options = [], executable = solver) {
  const root = path.join(out, label);
  const grid = options.includes("--vf-diagnostic") ? [] : ["--sweep-points", String(outputCount)];
  const result = spawnSync(executable, [
    "--aedt", aedt, "--mesh", mesh, "--out", root, "--sweep", strategy,
    ...grid, "--linear-solver", "direct", "--basis-order", "0",
    "--port-method", "numerical", ...options,
  ], { env, encoding: "utf8", windowsHide: true, timeout: 180_000, maxBuffer: 16 * 1024 * 1024 });
  const log = (result.stdout ?? "") + (result.stderr ?? "");
  fs.writeFileSync(path.join(out, `${label}.log`), log);
  if (result.error) throw result.error;
  return { status: result.status, log, root, directory: path.join(root, `result_${strategy.toUpperCase()}_MATRIX`) };
}

function runVf(label, overrides = {}, extra = [], executable = solver) {
  const options = Object.entries({ ...fitDefaults, ...overrides })
    .filter(([, value]) => value !== undefined).flatMap(([key, value]) => [key, String(value)]);
  return run(label, "vf", [...options, ...extra], executable);
}

function runProbe(label, overrides = {}, executable = solver) {
  return runVf(label, {
    "--vf-samples": undefined, "--vf-sampling": "adaptive-probe", "--vf-seed-count": 8,
    "--vf-seed-layout": "uniform", "--vf-max-gap-hz": 180e6, "--vf-solve-budget": 16, ...overrides,
  }, [], executable);
}

function readMatrix(file, expectedFrequencies, ordered = true) {
  const [header, ...lines] = fs.readFileSync(file, "utf8").trim().split(/\r?\n/);
  assert.equal(header, "freq_Hz,receive_channel,incident_channel,S_real,S_imag");
  assert.equal(lines.length, expectedFrequencies.length * 4);
  const matrix = lines.map((line, i) => {
    const fields = line.split(",");
    assert.equal(fields.length, 5, `Unexpected row width in ${file} at row ${i + 2}`);
    assert(fields.every(field => field.trim() && Number.isFinite(Number(field))), `Invalid row in ${file} at row ${i + 2}`);
    const [frequency, receive, incident, real, imag] = fields.map(Number);
    assert.equal(receive, i % 2 + 1);
    assert.equal(incident, Math.floor(i % 4 / 2) + 1);
    return { frequency, receive, incident, real, imag };
  });
  const actual = [];
  for (let i = 0; i < matrix.length; i += 4) {
    const rows = matrix.slice(i, i + 4);
    assert(rows.every(row => row.frequency === rows[0].frequency), `Mixed frequencies in a matrix block in ${file}`);
    actual.push(rows[0].frequency);
  }
  const expected = [...expectedFrequencies];
  if (!ordered) {
    actual.sort((a, b) => a - b);
    expected.sort((a, b) => a - b);
  }
  assert(actual.every((frequency, i) => Math.abs(frequency - expected[i]) < 1e-4), `Output frequency grid in ${file}`);
  return matrix;
}

function verifyMatrix(runResult) {
  const { status, log, directory } = runResult;
  assert.equal(status, 0, log.split(/\r?\n/).find(line => line.includes("[fatal]")) ?? log);
  const report = readJson(path.join(directory, "run.json"));
  assert.equal(report.status, "ok");
  assert.equal(report.schema, 4);
  assert.equal(report.s_output, "matrix");
  assert.equal(report.s_matrix_port_count, 2);
  assert.equal(report.inputs.aedt_sha256, sha256(aedt));
  assert.equal(report.inputs.mesh_sha256, sha256(mesh));
  assert.equal(report.provenance.executable_sha256, sha256(solver));
  assert.equal(report.sweep.length, outputCount);
  for (const [i, point] of report.sweep.entries()) {
    assert(Math.abs(point.freq_hz - outputHz[i]) < 1e-4, `run.json output frequency ${i}`);
  }
  const matrixPath = path.join(directory, "s_matrix.csv");
  const portsPath = path.join(directory, "s_matrix_ports.json");
  assert.equal(report.outputs.s_matrix_sha256, sha256(matrixPath));
  assert.equal(report.outputs.s_matrix_ports_sha256, sha256(portsPath));
  const ports = readJson(portsPath);
  assert.equal(ports.normalization, "modal_power_wave");
  assert.equal(ports.reference_plane, "ngmesh_port_face");
  assert.equal(ports.incident_power_w, 1);
  assert.equal(ports.incident_phase_deg, 0);
  assert.deepEqual(ports.channels.map(channel => [
    channel.channel, channel.aedt_port_id, channel.face_id, channel.mode_index,
  ]), [[1, 1, 1, 1], [2, 2, 2, 1]]);
  return { report, matrix: readMatrix(matrixPath, outputHz) };
}

function verifySampleMatrix(directory, report, kind, frequencies) {
  const file = path.join(directory, `fit_${kind}_matrix.csv`);
  const key = `fit_${kind}_matrix_sha256`;
  if (frequencies.length === 0) {
    assert(!Object.hasOwn(report.outputs, key));
    assert(!fs.existsSync(file));
    return;
  }
  assert.equal(report.outputs[key], sha256(file));
  readMatrix(file, frequencies, false);
}

function verifySampling(directory, report, {
  accuracy, expectedChecks = validationCount, poles = 6, absoluteTolerance = atol, relativeTolerance = rtol,
  mode = "fixed", budget = trainingCount, expectedTraining = budget, stopReason, modelFits,
}) {
  const diagnosticsPath = path.join(directory, "diagnostics.json");
  assert.equal(report.outputs.vf_diagnostics_sha256, sha256(diagnosticsPath));
  const diagnostics = readJson(diagnosticsPath);
  const training = diagnostics.fit_training_frequencies_hz;
  const checks = diagnostics.fit_validation_frequencies_hz;
  assert.equal(diagnostics.fit_accuracy, accuracy);
  assert.equal(diagnostics.fit_requested_pole_count, poles);
  assert.equal(diagnostics.fit_pole_count, poles);
  assert.equal(diagnostics.fit_absolute_tolerance, absoluteTolerance);
  assert.equal(diagnostics.fit_relative_tolerance, relativeTolerance);
  assert.equal(diagnostics.max_passivity_error, null);
  assert(Number.isInteger(diagnostics.fit_iterations) && diagnostics.fit_iterations >= 1 && diagnostics.fit_iterations <= 10);
  assert.equal(checks.length, expectedChecks);
  assert.equal(training.length, expectedTraining);
  if (mode === "fixed") {
    const sortedTraining = [...training].sort((a, b) => a - b);
    for (const [i, frequency] of sortedTraining.entries()) {
      const expected = minHz + (maxHz - minHz) * i / (budget - 1);
      assert(Math.abs(frequency - expected) < 1e-4, "Fixed VF training must span the band on a uniform grid");
    }
  } else {
    assert.equal(diagnostics.fit_sampling_mode, mode);
    assert.equal(diagnostics.fit_training_budget, budget);
    assert.equal(diagnostics.fit_sampling_stop_reason, stopReason);
    assert.equal(diagnostics.fit_model_fits, modelFits);
    assert(training.includes(minHz) && training.includes(maxHz), "Adaptive VF must sample both band edges");
  }
  const sampled = [...training, ...checks];
  assert(sampled.every(frequency => Number.isFinite(frequency) && frequency >= minHz && frequency <= maxHz));
  assert.equal(new Set(sampled).size, sampled.length, "Held-out frequencies must be unique and disjoint from training");
  assert.equal(report.numeric_factorization_count, sampled.length);
  assert.equal(report.factorized_rhs_solve_count, 2 * sampled.length);
  assert(sampled.length < report.sweep.length, "Output grid must not trigger full-order solves");
  if (expectedChecks > 0) {
    for (const key of ["fit_max_absolute_error", "fit_relative_frobenius"]) {
      assert(Number.isFinite(diagnostics[key]) && diagnostics[key] >= 0, key);
    }
  } else {
    assert.equal(diagnostics.fit_max_absolute_error, null);
    assert.equal(diagnostics.fit_relative_frobenius, null);
  }
  verifySampleMatrix(directory, report, "training", training);
  verifySampleMatrix(directory, report, "validation", checks);
  verifySampleMatrix(directory, report, "probe", []);
  console.log(`PASS ${path.basename(path.dirname(directory))} sampling: ${training.length} training, ${checks.length} held out, accuracy ${accuracy}`);
  return { training, checks };
}

function verifyProbeSampling(directory, report, {
  budget, gapLimit, controls, coverage, assessment, layout = "uniform",
}) {
  const diagnosticsPath = path.join(directory, "diagnostics.json");
  assert.equal(report.outputs.vf_diagnostics_sha256, sha256(diagnosticsPath));
  const d = readJson(diagnosticsPath);
  const training = d.fit_training_frequencies_hz;
  const probe = d.fit_probe_frequencies_hz;
  const blind = d.fit_validation_frequencies_hz;
  assert.equal(d.fit_sampling_mode, "adaptive-probe");
  assert.equal(d.fit_sampling_stop_reason, assessment === "met" ? "tolerance_met" : "solve_budget_exhausted");
  assert.equal(d.fit_solve_budget, budget);
  assert.equal(d.fit_max_gap_limit_hz, gapLimit);
  assert.equal(d.fit_coverage_satisfied, coverage);
  assert.equal(d.fit_controls_satisfied, assessment === "met");
  assert.equal(d.fit_rank_satisfied, true);
  assert.equal(d.fit_accuracy, "met", "This waveguide meets the blind accuracy tolerance even at the sample cap");
  assert.equal(d.fit_assessment, assessment);
  assert.equal(training.length, 8, "Passing controls must retain their probe role");
  assert.equal(probe.length, controls);
  assert.equal(blind.length, validationCount);
  for (const frequencies of [training, probe, blind]) {
    assert.equal(new Set(frequencies).size, frequencies.length);
    assert(frequencies.every(frequency => Number.isFinite(frequency) && frequency >= minHz && frequency <= maxHz));
  }
  const covered = [...new Set([...training, ...probe])].sort((a, b) => a - b);
  const blindSorted = [...blind].sort((a, b) => a - b);
  for (let i = 0; i < training.length; ++i) {
    const u = i / (training.length - 1);
    const position = layout === "uniform" ? u : (1 - Math.cos(Math.PI * u)) / 2;
    assert(Math.abs(training[i] - (minHz + (maxHz - minHz) * position)) < 1e-4, `Unexpected ${layout} seed ${i}`);
  }
  for (const [i, frequency] of blindSorted.entries()) {
    assert(!covered.some(sample => Math.abs(sample - frequency) <= 1e-4),
      "Blind frequencies must remain disjoint from all learning and working-stage probe frequencies");
    const expected = minHz + (maxHz - minHz) * (i + 1 / 3) / validationCount;
    assert(Math.abs(frequency - expected) < 1e-4, `Unexpected reserved blind frequency ${i}`);
  }
  const maxGap = Math.max(...covered.slice(1).map((frequency, i) => frequency - covered[i]));
  assert(Math.abs(d.fit_max_gap_hz - maxGap) < 1e-4);
  assert.equal(maxGap <= gapLimit, coverage);
  const expectedSolves = 8 + controls + validationCount;
  assert.equal(d.fit_full_solve_count, expectedSolves);
  assert.equal(report.numeric_factorization_count, expectedSolves);
  assert.equal(report.factorized_rhs_solve_count, 2 * expectedSolves);
  assert(expectedSolves <= budget && expectedSolves < report.sweep.length);

  const events = d.fit_probe_events;
  const freezeIndex = events.findIndex(event => event.kind === "freeze");
  assert(freezeIndex >= 0);
  assert.equal(events[freezeIndex].frequency_hz, null);
  assert.equal(events.filter(event => event.kind === "freeze").length, 1);
  const beforeFreeze = events.slice(0, freezeIndex);
  assert(beforeFreeze.every(event => event.kind !== "blind"));
  const controlEvents = beforeFreeze.filter(event => ["coverage", "disagreement"].includes(event.kind));
  assert.deepEqual(controlEvents.map(event => event.frequency_hz).sort((a, b) => a - b), [...probe].sort((a, b) => a - b));
  assert.equal(d.fit_probe_promotion_count, 0);
  assert(controlEvents.every(event => Number.isFinite(event.max_error_ratio) && event.max_error_ratio <= 1
    && event.zero_tolerance_exceeded === false));
  if (assessment === "met") {
    assert.deepEqual(controlEvents.map(event => event.kind), ["coverage", "disagreement"]);
  }
  const afterFreeze = events.slice(freezeIndex + 1);
  assert(afterFreeze.every(event => event.kind === "blind"));
  assert.deepEqual(afterFreeze.map(event => event.frequency_hz).sort((a, b) => a - b), blindSorted);

  verifySampleMatrix(directory, report, "training", training);
  verifySampleMatrix(directory, report, "probe", probe);
  verifySampleMatrix(directory, report, "validation", blind);
  console.log(`PASS ${path.basename(path.dirname(directory))}: ${expectedSolves} full solves, coverage ${coverage}, blind ${d.fit_accuracy}, assessment ${assessment}`);
  return blind;
}

function compareToDirect(candidate, direct) {
  let maxComplexError = 0;
  for (const [i, actual] of candidate.entries()) {
    const reference = direct[i];
    const error = Math.hypot(actual.real - reference.real, actual.imag - reference.imag);
    const tolerance = atol + rtol * Math.hypot(reference.real, reference.imag);
    assert(error <= tolerance, `S${actual.receive}${actual.incident} at ${actual.frequency} Hz: ${error} > ${tolerance}`);
    maxComplexError = Math.max(maxComplexError, error);
  }
  return maxComplexError;
}

function verifyRejected(result, diagnostic) {
  assert.equal(result.status, 1, result.log);
  const fatal = result.log.split(/\r?\n/).filter(line => line.includes("[fatal]")).join("\n");
  assert.match(fatal, diagnostic, result.log);
  assert(!fs.existsSync(result.directory), "Rejected run published a matrix result");
  assert(!fs.existsSync(path.join(result.root, "result_VF")), "Rejected run published a legacy result");
}

const fixedRun = runVf("vf-fixed");
const fixed = verifyMatrix(fixedRun);
const direct = verifyMatrix(run("direct", "direct", ["--s-output", "matrix", "--no-write-all-fields"]));
assert.equal(fixed.report.sweep_strategy, "vf");
assert.equal(direct.report.numeric_factorization_count, outputCount);
assert.equal(direct.report.factorized_rhs_solve_count, 2 * outputCount);
assert(Math.hypot(direct.matrix[1].real, direct.matrix[1].imag) > 0.95, "Waveguide must transmit");
verifySampling(fixedRun.directory, fixed.report, { accuracy: "met" });
const maxComplexError = compareToDirect(fixed.matrix, direct.matrix);
console.log(`PASS ${outputCount} complete VF matrices against Direct, max complex difference ${maxComplexError.toExponential(4)}`);

const unmetRun = runVf("vf-unmet", { "--vf-poles": 2, "--vf-atol": 1e-13, "--vf-rtol": 1e-13 });
verifySampling(unmetRun.directory, verifyMatrix(unmetRun).report, {
  accuracy: "unmet", poles: 2, absoluteTolerance: 1e-13, relativeTolerance: 1e-13,
});

const uncheckedRun = runVf("vf-unchecked", { "--vf-check-points": 0 });
verifySampling(uncheckedRun.directory, verifyMatrix(uncheckedRun).report, { accuracy: "not_evaluated", expectedChecks: 0 });

const adaptiveEarly = runVf("vf-adaptive-early", { "--vf-sampling": "adaptive", "--vf-samples": 11 });
const adaptiveEarlyMatrix = verifyMatrix(adaptiveEarly);
verifySampling(adaptiveEarly.directory, adaptiveEarlyMatrix.report, {
  mode: "adaptive", budget: 11, expectedTraining: 8, accuracy: "met", stopReason: "tolerance_met", modelFits: 1,
});
console.log(`PASS ${outputCount} complete adaptive VF matrices against Direct, max complex difference ${compareToDirect(adaptiveEarlyMatrix.matrix, direct.matrix).toExponential(4)}`);

const lowPoles = { "--vf-sampling": "adaptive", "--vf-poles": 2 };
const loose = runVf("vf-adaptive-low-pole-early", { ...lowPoles, "--vf-atol": 1, "--vf-rtol": 0 });
const looseSampling = verifySampling(loose.directory, verifyMatrix(loose).report, {
  mode: "adaptive", expectedTraining: 4, poles: 2, accuracy: "met", stopReason: "tolerance_met",
  modelFits: 1, absoluteTolerance: 1, relativeTolerance: 0,
});
const tight = runVf("vf-adaptive-exhausted", { ...lowPoles, "--vf-atol": 1e-13, "--vf-rtol": 1e-13 });
const tightSampling = verifySampling(tight.directory, verifyMatrix(tight).report, {
  mode: "adaptive", poles: 2, accuracy: "unmet", stopReason: "training_budget_exhausted",
  modelFits: 6, absoluteTolerance: 1e-13, relativeTolerance: 1e-13,
});
assert.deepEqual(tightSampling.checks, looseSampling.checks, "Changing tolerance must not move the frozen validation grid");
assert(looseSampling.training.every(frequency => tightSampling.training.includes(frequency)),
  "Adaptive refinement must retain the initial training samples");

const probeRun = runProbe("vf-adaptive-probe");
const probe = verifyMatrix(probeRun);
const reservedBlind = verifyProbeSampling(probeRun.directory, probe.report, {
  budget: 16, gapLimit: 180e6, controls: 2, coverage: true, assessment: "met",
});
console.log(`PASS ${outputCount} complete adaptive-probe VF matrices against Direct, max complex difference ${compareToDirect(probe.matrix, direct.matrix).toExponential(4)}`);

const slopesRun = runProbe("vf-probe-with-slopes", { "--vf-slope": "all" });
const slopes = verifyMatrix(slopesRun);
const slopeDiagnostics = readJson(path.join(slopesRun.directory, "diagnostics.json"));
assert.equal(slopeDiagnostics.fit_slope_mode, "all");
assert.equal(slopeDiagnostics.fit_slope_count, slopes.report.numeric_factorization_count - validationCount);
assert.equal(slopes.report.factorized_rhs_solve_count, slopes.report.numeric_factorization_count * 2);
const slopeRows = fs.readFileSync(path.join(slopesRun.directory, "fit_slope_matrix.csv"), "utf8").trim().split(/\r?\n/).slice(1);
assert.equal(slopeRows.length, 4 * slopeDiagnostics.fit_slope_count);
assert(slopeRows.every(row => !reservedBlind.includes(Number(row.split(",")[0]))));
for (const [name, key] of [["vf_model.json", "vf_model_sha256"], ["fit_slope_matrix.csv", "fit_slope_matrix_sha256"],
  ["vf_slope_stats.csv", "vf_slope_stats_sha256"]]) {
  assert.equal(sha256(path.join(slopesRun.directory, name)), slopes.report.outputs[key]);
}
assert(compareToDirect(slopes.matrix, direct.matrix) <= 1e-4);
console.log("PASS derivative VF publishes complete matrices and keeps blind frequencies out of slope data");

const costRun = runProbe("vf-probe-cost", { "--vf-slope": "cost", "--vf-poles": 2,
  "--vf-atol": 1e-12, "--vf-rtol": 1e-12 });
const cost = verifyMatrix(costRun);
const costDiagnostics = readJson(path.join(costRun.directory, "diagnostics.json"));
assert.equal(costDiagnostics.fit_slope_mode, "cost");
assert(cost.report.numeric_factorization_count <= 16);
assert.equal(cost.report.factorized_rhs_solve_count, cost.report.numeric_factorization_count * 2);
const costStats = fs.readFileSync(path.join(costRun.directory, "vf_slope_stats.csv"), "utf8").trim().split(/\r?\n/).slice(1);
assert(costStats.every(row => !reservedBlind.includes(Number(row.split(",")[0]))));
assert(costStats.some(row => /(?:slope|new_value)_by_score/.test(row)), "A failing control did not trigger a cost comparison");
console.log("PASS VF cost mode evaluates candidate gains without taking derivatives at frozen blind frequencies");

const diagnostic = run("vf-frequency-derivative", "vf", ["--vf-diagnostic", "derivative", "--vf-diagnostic-hz", "9500000000"]);
assert.equal(diagnostic.status, 0, diagnostic.log);
const diagnosticReport = readJson(path.join(diagnostic.directory, "run.json"));
assert.equal(diagnosticReport.numeric_factorization_count, 7);
assert.equal(diagnosticReport.factorized_rhs_solve_count, 14);
assert.equal(sha256(path.join(diagnostic.directory, "vf_derivative_check.csv")), diagnosticReport.outputs.vf_derivative_check_sha256);
const reference = run("vf-frequency-reference", "vf", ["--vf-diagnostic", "reference", "--vf-diagnostic-hz", "9500000000"]);
assert.equal(reference.status, 0, reference.log);
// The derivative solve starts symbolic analysis at the lowest stencil frequency.
// Independent PARDISO sessions may round the same central solve differently.
assert(compareToDirect(readMatrix(path.join(reference.directory, "s_matrix.csv"), [9.5e9]),
  readMatrix(path.join(diagnostic.directory, "s_matrix.csv"), [9.5e9])) <= 1e-12);
console.log("PASS slope diagnostic agrees with the reference run at its central frequency");

verifyRejected(runProbe("vf-slope-reject-extra-modes", { "--vf-slope": "all", "--wave-port-extra-modes": 1 }), /extra wave-port modes/i);
verifyRejected(run("vf-diagnostic-reject-duplicate", "vf", ["--vf-diagnostic", "reference", "--vf-diagnostic-hz", "9500000000,9500000000"]), /distinct/i);

for (const { label, layout, limit, budget, controls, coverage } of [
  { label: "no-probes", layout: "uniform", limit: 100e6, budget: 11, controls: 0, coverage: false },
  { label: "one-probe", layout: "uniform", limit: 100e6, budget: 12, controls: 1, coverage: false },
  { label: "chebyshev", layout: "chebyshev", limit: 250e6, budget: 11, controls: 0, coverage: true },
]) {
  const result = runProbe(`vf-adaptive-probe-${label}`, {
    "--vf-seed-layout": layout, "--vf-max-gap-hz": limit, "--vf-solve-budget": budget,
  });
  const blind = verifyProbeSampling(result.directory, verifyMatrix(result).report, {
    budget, gapLimit: limit, controls, coverage, assessment: "unmet", layout,
  });
  assert.deepEqual(blind, reservedBlind);
}

for (const [label, overrides, diagnostic] of [
  ["sample-conflict", { "--vf-samples": 8 }, /vf-samples/i],
  ["budget-below-reservation", { "--vf-solve-budget": 10 }, /budget/i],
  ["budget-below-fit-minimum", { "--vf-poles": 22, "--vf-solve-budget": 11 }, /budget/i],
  ["no-blind-points", { "--vf-check-points": 0 }, /vf-check-points|blind|validation/i],
  ["missing-seed-count", { "--vf-seed-count": undefined }, /seed.count/i],
  ["invalid-gap", { "--vf-max-gap-hz": 0 }, /gap/i],
]) {
  verifyRejected(runProbe(`vf-probe-reject-${label}`, overrides), diagnostic);
  console.log(`PASS adaptive-probe VF rejects ${label}`);
}

for (const [label, overrides, extra, diagnostic] of [
  ["legacy", {}, ["--s-output", "legacy"], /legacy|s-output/i],
  ["field-output", {}, ["--write-all-fields"], /field/i],
  ["too-few-samples", { "--vf-samples": 1 }, [], /sample|point|pole/i],
  ["negative-tolerance", { "--vf-atol": -0.01 }, [], /tolerance|vf-atol/i],
  ["bad-sampling", { "--vf-sampling": "invalid" }, [], /sampling/i],
  ["adaptive-without-validation", { "--vf-sampling": "adaptive", "--vf-check-points": 0 }, [], /vf-check-points|held.out|validation/i],
  ["probe-setting-in-fixed-mode", { "--vf-seed-count": 8 }, [], /probe options|seed.count/i],
]) {
  verifyRejected(runVf(`vf-reject-${label}`, overrides, extra), diagnostic);
  console.log(`PASS VF rejects ${label}`);
}
if (args["native-solver"]) {
  const nativeSolver = path.resolve(args["native-solver"]);
  verifyRejected(runVf("vf-reject-native", {}, [], nativeSolver), /oneMKL/i);
  verifyRejected(runProbe("vf-probe-reject-native", {}, nativeSolver), /oneMKL/i);
  console.log("PASS native solver discloses missing oneMKL requirement");
}
