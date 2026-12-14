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
  threads: { type: "string", default: "1" },
} });
assert(args.solver && args.out, "Required: --solver <oneMKL-enabled executable> --out <new-directory>");
assert(/^[1-9]\d*$/.test(args.threads), "--threads must be a positive integer");

const solver = path.resolve(args.solver);
const out = path.resolve(args.out);
const fixture = fileURLToPath(new URL("../tests/fixtures/rectangular-waveguide/", import.meta.url));
const aedt = path.join(fixture, "waveguide.aedt");
const mesh = path.join(fixture, "waveguide.ngmesh");
const env = { ...process.env, MKL_NUM_THREADS: args.threads, OMP_NUM_THREADS: args.threads };
const frequenciesHz = [9e9, 9.25e9, 9.5e9, 9.75e9, 10e9];
const nearCutoffHz = 7484566339;
const broadFrequenciesHz = [7485000000, 10e9];
const order = 6;
const broadOrder = 8;
const centerHz = 9.5e9;
const farExpansionHz = 7.55e9;
const tolerance = 1e-4;
const complexErrorTolerance = 1e-4;
const flag = ["--report-true-residual", String(tolerance)];
const legacyFlag = ["--require-true-residual", String(tolerance)];
const channels = ["S11", "S21"];

assert(fs.statSync(solver).isFile(), `Solver executable missing at ${solver}`);
fs.mkdirSync(path.dirname(out), { recursive: true });
fs.mkdirSync(out);

const readJson = file => JSON.parse(fs.readFileSync(file, "utf8"));
const sha256 = file => createHash("sha256").update(fs.readFileSync(file)).digest("hex");
const summary = {
  schema: 1,
  status: "running",
  solver,
  executableSha256: sha256(solver),
  mesh,
  meshSha256: sha256(mesh),
  threads: Number(args.threads),
  frequenciesHz,
  nearCutoffHz,
  broadFrequenciesHz,
  order,
  broadOrder,
  centerHz,
  farExpansionHz,
  tolerance,
  complexErrorTolerance,
  cases: [],
};

function copySweep(name, from, to) {
  const copy = path.join(out, `${name}.aedt`);
  const text = fs.readFileSync(aedt, "utf8");
  assert.equal(text.split(from).length, 2, `Expected one ${from} in the waveguide fixture`);
  fs.writeFileSync(copy, text.replace(from, to));
  return copy;
}

function romOptions(strategy, expansionHz) {
  return strategy === "wcawe"
    ? ["--wcawe-order", String(order)]
    : ["--mgawe-2001", "--mgawe-expansion", String(expansionHz), String(order)];
}

function check(name, strategy, expectedSuccess, inspect, options = [], project = aedt, pointCount = frequenciesHz.length) {
  const directory = path.join(out, name);
  const resultDir = path.join(directory, `result_${strategy.toUpperCase()}`);
  const cli = ["--aedt", project, "--mesh", mesh, "--basis-order", "0", "--port-method", "numerical",
    "--sweep", strategy, "--s-output", "legacy", "--linear-solver", "direct", "--max-sweep-points", String(pointCount),
    "--no-write-all-fields", "--out", directory, ...options];
  const record = { name, strategy, aedtSha256: sha256(project), command: [solver, ...cli] };
  summary.cases.push(record);
  try {
    const run = spawnSync(solver, cli, { env, encoding: "utf8", windowsHide: true,
      timeout: 180_000, maxBuffer: 16 * 1024 * 1024 });
    const log = (run.stdout ?? "") + "\n" + (run.stderr ?? "");
    fs.writeFileSync(path.join(out, `${name}.log`), log);
    if (run.error) throw run.error;
    record.exitCode = run.status;
    assert.equal(run.signal, null, `${name}: solver crashed`);
    const fatal = log.split(/\r?\n/).find(line => /\[fatal\]/i.test(line));
    if (fatal) record.fatal = fatal;
    if (expectedSuccess) {
      assert.equal(run.status, 0, `${name}: ${fatal ?? "expected successful exit"}`);
      const report = readJson(path.join(resultDir, "run.json"));
      assert.equal(report.status, "ok");
      assert.equal(report.linear_solver_backend, "PARDISO");
      inspect(resultDir, record, report);
    } else {
      assert.equal(run.status, 1, `${name}: expected a controlled failure`);
      assert(!fatal?.includes("Unknown option"), `${name}: ${fatal}`);
      const children = fs.existsSync(directory) ? fs.readdirSync(directory) : [];
      assert(children.every(child => child.startsWith(".bpfem-pending-")), `${name}: published a result after rejection`);
      for (const child of children) {
        assert(!fs.existsSync(path.join(directory, child, "s_parameters.csv")), `${name}: wrote a success CSV`);
      }
      inspect(children.map(child => path.join(directory, child)), record, fatal);
    }
    record.status = "pass";
    console.log(`PASS ${name}`);
  } catch (error) {
    record.status = "fail";
    record.error = error.message;
    console.error(`FAIL ${name}: ${error.message}`);
  }
}

function sParameters(directory, grid) {
  const [header, ...lines] = fs.readFileSync(path.join(directory, "s_parameters.csv"), "utf8").trim().split(/\r?\n/);
  const columns = header.split(",");
  const rows = lines.map(line => {
    const values = line.split(",");
    assert.equal(values.length, columns.length);
    return Object.fromEntries(columns.map((key, i) => {
      assert(values[i].trim() && Number.isFinite(Number(values[i])), `Invalid ${key} in ${directory}`);
      return [key, Number(values[i])];
    }));
  });
  assert.deepEqual(rows.map(row => row.freq_Hz), grid, `Frequency grid differs in ${directory}`);
  return rows;
}

function maxComplexDifference(rows, reference) {
  return Object.fromEntries(channels.map(channel => [channel, Math.max(...rows.map((row, i) =>
    Math.hypot(row[`${channel}_real`] - reference[i][`${channel}_real`],
      row[`${channel}_imag`] - reference[i][`${channel}_imag`])))]));
}

function checkResidualReport(directory, record, state, grid = frequenciesHz, expectedNearCutoffHz = null) {
  const diagnostics = readJson(path.join(directory, "diagnostics.json"));
  assert.equal(diagnostics.true_residual_acceptance, state);
  assert.equal(diagnostics.true_residual_tolerance, tolerance);
  const samples = diagnostics.residual_samples;
  assert.deepEqual(samples.map(sample => sample.frequency_hz), grid);
  for (const sample of samples) {
    const near = sample.frequency_hz === expectedNearCutoffHz;
    assert.equal(sample.zero_rhs, false);
    assert.equal(sample.near_cutoff, near);
    assert(Number.isFinite(sample.true_relative_residual) && sample.true_relative_residual >= 0);
    if (near) assert.equal(sample.taylor_relative_residual, null);
    else assert(Number.isFinite(sample.taylor_relative_residual) && sample.taylor_relative_residual >= 0);
  }
  const unmet = samples.filter(sample => sample.true_relative_residual > tolerance).map(sample => sample.frequency_hz);
  assert.deepEqual(diagnostics.unmet_frequencies_hz, unmet);
  record.maxTrueRelativeResidual = Math.max(...samples.map(sample => sample.true_relative_residual));
  const taylor = samples.map(sample => sample.taylor_relative_residual).filter(value => value !== null);
  record.maxTaylorRelativeResidual = taylor.length ? Math.max(...taylor) : null;
  record.unmetFrequenciesHz = unmet;
  if (state === "met") assert.equal(unmet.length, 0);
  else assert(record.maxTrueRelativeResidual > 1000 * tolerance, "Fixture must exceed the residual tolerance by a wide margin");
}

function assertOrder(directory, strategy, expectedOrder) {
  const diagnostics = readJson(path.join(directory, "diagnostics.json"));
  if (strategy === "wcawe") {
    assert.equal(diagnostics.requested_order, expectedOrder);
    assert.equal(diagnostics.rom_dimension, expectedOrder);
  } else {
    assert.deepEqual(diagnostics.local_orders, [expectedOrder]);
  }
}

try {
  const near = copySweep("near-cutoff", "Frequency='9.5GHz'", `Frequency='${nearCutoffHz}Hz'`);
  const nearBand = copySweep("near-cutoff-band", "RangeStart='9GHz'", `RangeStart='${nearCutoffHz}Hz'`);
  const broad = copySweep("broad-band", "RangeStart='9GHz'", `RangeStart='${broadFrequenciesHz[0]}Hz'`);
  const crossing = copySweep("crossing-cutoff", "RangeStart='9GHz'", "RangeStart='7.4GHz'");
  const shiftedSetup = copySweep("shifted-setup", "Frequency='9.5GHz'", "Frequency='9.25GHz'");
  let direct;
  check("direct", "direct", true, (directory, record, report) => {
    assert.deepEqual(report.sweep.map(sample => sample.freq_hz), frequenciesHz);
    report.sweep.forEach(sample => {
      assert.equal(sample.linear_solve_status, "converged");
      assert(Number.isFinite(sample.residual) && sample.residual <= 1e-7);
    });
    record.maxLinearResidual = Math.max(...report.sweep.map(sample => sample.residual));
    direct = sParameters(directory, frequenciesHz);
  });
  assert(direct, "Direct reference did not pass");
  let directBroad;
  check("direct-broad", "direct", true, (directory) => {
    directBroad = sParameters(directory, broadFrequenciesHz);
  }, [], broad, broadFrequenciesHz.length);
  assert(directBroad, "Wide-band Direct reference did not pass");

  for (const strategy of ["wcawe", "mgawe"]) {
    const isWcawe = strategy === "wcawe";
    const normal = romOptions(strategy, centerHz);
    const stress = isWcawe ? ["--wcawe-order", String(broadOrder)] : romOptions(strategy, farExpansionHz);
    const stressLabel = isWcawe ? "broad" : "far";
    const stressProject = isWcawe ? broad : aedt;
    const stressGrid = isWcawe ? broadFrequenciesHz : frequenciesHz;
    const stressReference = isWcawe ? directBroad : direct;
    const observe = isWcawe ? ["--wcawe-residual-diagnostics"] : [];
    let unreportedRows;
    let stressHash;
    check(`${strategy}-center-control`, strategy, true, (directory, record) => {
      const rows = sParameters(directory, frequenciesHz);
      record.maxComplexDifferenceFromDirect = maxComplexDifference(rows, direct);
      assert(Object.values(record.maxComplexDifferenceFromDirect).every(value => value <= complexErrorTolerance));
      unreportedRows = rows;
    }, normal);
    check(`${strategy}-${stressLabel}-control`, strategy, true, (directory, record) => {
      record.maxComplexDifferenceFromDirect = maxComplexDifference(sParameters(directory, stressGrid), stressReference);
      assert(record.maxComplexDifferenceFromDirect.S11 > (isWcawe ? 0.5 : 1.0));
      assert(record.maxComplexDifferenceFromDirect.S21 > 0.5);
      stressHash = sha256(path.join(directory, "s_parameters.csv"));
      if (isWcawe) {
        const { residual_samples: samples } = readJson(path.join(directory, "diagnostics.json"));
        assert.deepEqual(samples.map(sample => sample.frequency_hz), stressGrid);
        record.maxTrueRelativeResidual = Math.max(...samples.map(sample => sample.true_relative_residual));
        record.maxTaylorRelativeResidual = Math.max(...samples.map(sample => sample.taylor_relative_residual));
        assert(record.maxTrueRelativeResidual > 1.0 && record.maxTaylorRelativeResidual < tolerance);
      }
    }, [...stress, ...observe], stressProject, stressGrid.length);
    check(`${strategy}-center-met`, strategy, true, (directory, record) => {
      checkResidualReport(directory, record, "met");
      assertOrder(directory, strategy, order);
      const rows = sParameters(directory, frequenciesHz);
      record.maxComplexDifferenceFromDirect = maxComplexDifference(rows, direct);
      assert(Object.values(record.maxComplexDifferenceFromDirect).every(value => value <= complexErrorTolerance));
      assert.deepEqual(rows, unreportedRows, "Residual reporting changed the numerical sweep");
    }, [...normal, ...flag]);
    check(`${strategy}-${stressLabel}-unmet-published`, strategy, true, (directory, record, report) => {
      checkResidualReport(directory, record, "unmet", stressGrid);
      assertOrder(directory, strategy, isWcawe ? broadOrder : order);
      record.sParametersSha256 = sha256(path.join(directory, "s_parameters.csv"));
      assert.equal(record.sParametersSha256, stressHash, "Residual reporting changed the numerical sweep");
      assert.equal(report.outputs.s_parameters_sha256, record.sParametersSha256);
      if (isWcawe) {
        const log = fs.readFileSync(path.join(directory, "run.log"), "utf8");
        assert.match(log, /--require-true-residual.*--report-true-residual/i);
      }
    }, [...stress, ...(isWcawe ? legacyFlag : flag)], stressProject, stressGrid.length);
    const nearGrid = isWcawe ? [nearCutoffHz, 10e9] : [nearCutoffHz];
    check(`${strategy}-near-unmet-published`, strategy, true, (directory, record) => {
      checkResidualReport(directory, record, "unmet", nearGrid, nearCutoffHz);
      assertOrder(directory, strategy, order);
      sParameters(directory, nearGrid);
      assert(record.unmetFrequenciesHz.includes(nearCutoffHz));
    }, [...normal, ...flag], isWcawe ? nearBand : near, nearGrid.length);
  }
  check("mgawe-adaptive-finishes-local-order", "mgawe", true, (directory, record) => {
    assertOrder(directory, "mgawe", 16);
    const diagnostics = readJson(path.join(directory, "diagnostics.json"));
    assert.equal(diagnostics.stopping_reason, "residual_tolerance");
    assert.deepEqual(diagnostics.expansion_frequencies_hz, [centerHz]);
    assert(diagnostics.rom_dimension > 0 && diagnostics.rom_dimension <= 16);
    record.localOrders = diagnostics.local_orders;
    record.romDimension = diagnostics.rom_dimension;
    sParameters(directory, frequenciesHz);
  }, ["--mgawe-adaptive", "--mgawe-points", "3", "--mgawe-order", "16"]);
  check("wcawe-crossing-cutoff-control", "wcawe", false, (_staging, _record, fatal) => {
    assert.match(fatal ?? "", /cutoff branch/i);
  }, romOptions("wcawe", centerHz), crossing);
  check("wcawe-crossing-cutoff", "wcawe", false, (_staging, _record, fatal) => {
    assert.match(fatal ?? "", /cutoff branch/i);
  }, [...romOptions("wcawe", centerHz), ...flag], crossing);
  check("wcawe-midpoint-between-samples", "wcawe", true, (directory) => {
    assert.deepEqual(readJson(path.join(directory, "diagnostics.json")).expansion_frequencies_hz, [centerHz]);
    sParameters(directory, [9e9, 10e9]);
  }, romOptions("wcawe", centerHz), shiftedSetup, 2);
  check("wcawe-single-point-midpoint", "wcawe", true, (directory) => {
    assert.deepEqual(readJson(path.join(directory, "diagnostics.json")).expansion_frequencies_hz, [9.25e9]);
    sParameters(directory, [9.25e9]);
  }, romOptions("wcawe", centerHz), shiftedSetup, 1);
  check("wcawe-legacy-expansion-ignored", "wcawe", true, (directory, record) => {
    const diagnostics = readJson(path.join(directory, "diagnostics.json"));
    assert.deepEqual(diagnostics.expansion_frequencies_hz, [centerHz],
      "WCAWE must keep the midpoint when a legacy expansion is supplied");
    const expected = path.join(out, "wcawe-midpoint-between-samples", "result_WCAWE", "s_parameters.csv");
    record.sParametersSha256 = sha256(path.join(directory, "s_parameters.csv"));
    assert.equal(record.sParametersSha256, sha256(expected));
    assert.match(fs.readFileSync(path.join(directory, "run.log"), "utf8"), /--wcawe-expansion.*ignored/i);
  }, [...romOptions("wcawe", centerHz), "--wcawe-expansion", String(farExpansionHz)], shiftedSetup, 2);
  check("unsupported-direct", "direct", false, (_staging, _record, fatal) => {
    assert.match(fatal ?? "", /--report-true-residual/i);
  }, flag);
  check("incompatible-adaptive-mgawe", "mgawe", false, (_staging, _record, fatal) => {
    assert.match(fatal ?? "", /--report-true-residual/i);
  }, ["--mgawe-adaptive-true-residual", ...flag]);
  for (const [label, value] of [["zero", "0"], ["nonfinite", "NaN"], ["trailing", "1e-4abc"]]) {
    check(`invalid-tolerance-${label}`, "wcawe", false, (_staging, _record, fatal) => {
      assert.match(fatal ?? "", /--report-true-residual/i);
    }, [...romOptions("wcawe", centerHz), "--report-true-residual", value]);
  }
  for (const [option, value] of [["--max-sweep-points", "2junk"], ["--basis-order", "0.5"],
    ["--tolerance", "1e-10Hz"]]) {
    check(`invalid-numeric-${option.slice(2)}`, "direct", false, (_staging, _record, fatal) => {
      assert((fatal ?? "").includes(option), `Expected an invalid ${option} diagnostic`);
    }, [option, value]);
  }
  summary.status = summary.cases.every(record => record.status === "pass") ? "pass" : "fail";
} catch (error) {
  summary.status = "fail";
  summary.error = error.message;
  console.error(error.message);
} finally {
  const report = path.join(out, "true-residual-acceptance-smoke.json");
  fs.writeFileSync(report, JSON.stringify(summary, null, 2) + "\n");
  console.log(`${summary.status}: ${report}`);
  process.exitCode = summary.status === "pass" ? 0 : 1;
}
