import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import { createHash } from "node:crypto";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { parseArgs } from "node:util";
import { compareModelSettings } from "./compare_direct_fastsweeps.mjs";

const { values } = parseArgs({ options: { solver: { type: "string" }, out: { type: "string" } } });
assert(values.solver && values.out, "Required: --solver <oneMKL executable> --out <new directory>");
const solver = path.resolve(values.solver);
const out = path.resolve(values.out);
const fixture = fileURLToPath(new URL("../tests/fixtures/rectangular-waveguide/", import.meta.url));
const aedt = path.join(fixture, "waveguide.aedt");
const mesh = path.join(fixture, "waveguide.ngmesh");
fs.mkdirSync(path.dirname(out), { recursive: true });
fs.mkdirSync(out);
const env = { ...process.env, MKL_NUM_THREADS: "1", OMP_NUM_THREADS: "1" };
const readJson = file => JSON.parse(fs.readFileSync(file, "utf8"));
const sha256 = file => createHash("sha256").update(fs.readFileSync(file)).digest("hex");

function run(label, algorithm, args = [], project = aedt) {
  const outputRoot = path.join(out, label);
  const result = spawnSync(solver, ["--aedt", project, "--mesh", mesh, "--out", outputRoot,
    "--sweep", algorithm, "--linear-solver", "direct", "--max-sweep-points", "1", ...args],
  { env, encoding: "utf8", windowsHide: true, timeout: 180_000, maxBuffer: 16 * 1024 * 1024 });
  const log = (result.stdout ?? "") + (result.stderr ?? "");
  fs.writeFileSync(path.join(out, `${label}.log`), log);
  if (result.error) throw result.error;
  return { status: result.status, log, outputRoot };
}

function rows(file, expectedHeader) {
  const [header, ...lines] = fs.readFileSync(file, "utf8").trim().split(/\r?\n/);
  assert.equal(header, expectedHeader);
  return lines.map(line => {
    const fields = line.split(",");
    assert(fields.every(field => field !== "" && Number.isFinite(Number(field))));
    return fields.map(Number);
  });
}

function matrix(label, algorithm, channels, project = singleModeAedt, explicit = true,
    fieldArgs = [], expectedIncident = undefined) {
  const args = explicit ? ["--s-output", "matrix"] : [];
  if (algorithm === "wcawe") args.push("--wcawe-order", "6");
  if (algorithm === "mgawe") args.push("--mgawe-order", "6");
  const { status, log, outputRoot } = run(label, algorithm, [...args, ...fieldArgs], project);
  assert.equal(status, 0, log.split(/\r?\n/).find(line => line.includes("[fatal]")) ?? label);
  const directory = path.join(outputRoot, `result_${algorithm.toUpperCase()}_MATRIX`);
  assert(fs.existsSync(directory), label + ": missing complete matrix output");
  const report = readJson(path.join(directory, "run.json"));
  assert.equal(report.schema, 4);
  assert.equal(report.status, "ok");
  assert.equal(report.s_output, "matrix");
  assert.equal(report.s_matrix_port_count, channels);
  if (algorithm === "direct") {
    assert.equal(report.numeric_factorization_count, 1);
    assert.equal(report.factorized_rhs_solve_count, channels);
  }
  assert.deepEqual(report.sweep.map(sample => sample.freq_hz), [9.5e9]);
  for (const [name, key] of [["s_matrix.csv", "s_matrix_sha256"],
    ["s_matrix_ports.json", "s_matrix_ports_sha256"]]) {
    assert.equal(report.outputs[key], sha256(path.join(directory, name)));
  }
  const metadata = readJson(path.join(directory, "s_matrix_ports.json"));
  assert.equal(metadata.normalization, "modal_power_wave");
  assert.equal(metadata.reference_plane, "ngmesh_port_face");
  assert.deepEqual(metadata.channels.map(channel => [channel.channel, channel.aedt_port_id,
    channel.face_id, channel.mode_index]), Array.from({ length: channels }, (_, index) => {
    const id = index + 1;
    return [id, id, id, 1];
  }));
  const fieldFiles = fs.readdirSync(directory, { recursive: true }).filter(file => file.endsWith(".vtu"));
  if (expectedIncident === undefined) {
    assert.deepEqual(fieldFiles, []);
  } else {
    assert.equal(fieldFiles.length, 1);
    assert.equal(report.matrix_fields.length, 1);
    const [field] = report.matrix_fields;
    assert.equal(field.incident_channel, expectedIncident);
    assert.equal(field.freq_hz, 9.5e9);
    assert.equal(path.normalize(field.path), path.normalize(fieldFiles[0]));
    assert.match(fs.readFileSync(path.join(directory, field.path), "utf8"), /<VTKFile/);
  }
  const values = rows(path.join(directory, "s_matrix.csv"),
    "freq_Hz,receive_channel,incident_channel,S_real,S_imag");
  assert.deepEqual(values.map(row => row.slice(0, 3)), Array.from({ length: channels ** 2 }, (_, i) =>
    [9.5e9, i % channels + 1, Math.floor(i / channels) + 1]));
  const compatibility = path.join(directory, "s_parameters.csv");
  if (channels >= 2) {
    assert.equal(report.outputs.s_parameters_sha256, sha256(compatibility));
    const [legacy] = rows(compatibility, "freq_Hz,S11_real,S11_imag,S11_dB,S21_real,S21_imag,S21_dB");
    assert.deepEqual([legacy.slice(1, 3), legacy.slice(4, 6)], values.slice(0, 2).map(row => row.slice(3)));
  } else {
    assert(!fs.existsSync(compatibility));
    assert(!Object.hasOwn(report.outputs, "s_parameters_sha256"));
  }
  console.log(`PASS ${label}`);
  return values;
}

const singleMode = fs.readFileSync(aedt, "utf8").replaceAll("NumModes=2", "NumModes=1");
const singleModeAedt = path.join(out, "single-mode.aedt");
fs.writeFileSync(singleModeAedt, singleMode);
const onePort = path.join(out, "one-port.aedt");
fs.writeFileSync(onePort, singleMode.replace(/\$begin '2'[\s\S]*?\$end '2'\r?\n/, ""));
const one = matrix("one-port", "direct", 1, onePort);
assert(Math.abs(Math.hypot(one[0][3], one[0][4]) - 1) < 1e-8);
assert.deepEqual(matrix("one-port-default", "direct", 1, onePort, false), one);
const oneLegacy = run("one-port-legacy", "direct", ["--s-output", "legacy"], onePort);
assert.equal(oneLegacy.status, 1);
assert.match(oneLegacy.log, /legacy.*two ports/i);
const reference = matrix("direct", "direct", 2);
assert(Math.hypot(reference[1][3], reference[1][4]) > 0.95);
assert(Math.hypot(reference[1][3] - reference[2][3], reference[1][4] - reference[2][4]) < 1e-9);
assert.deepEqual(matrix("direct-fields", "direct", 2, singleModeAedt, true,
  ["--write-all-fields", "--field-incident", "2"], 2), reference);
assert.deepEqual(matrix("direct-default", "direct", 2, singleModeAedt, false), reference);
assert.deepEqual(matrix("direct-default-incident", "direct", 2, singleModeAedt, false,
  ["--write-all-fields", "--field-incident", "2"], 2), reference);
assert.deepEqual(matrix("direct-default-fields", "direct", 2, singleModeAedt, false,
  ["--field-output-order", "1", "--no-write-all-fields"], 1), reference);

// Two disjoint copies form a four-port case with independently checkable transmission blocks.
const fourPort = path.join(out, "four-port.aedt");
const fourMesh = path.join(out, "four-port.ngmesh");
fs.writeFileSync(fourPort, singleMode + [3, 4].map(id =>
  `\n$begin '${id}'\nID=${id}\nBoundType='Wave Port'\nFaces(${id})\nNumModes=1\n$end '${id}'\n`).join(""));
const originalMesh = fs.readFileSync(mesh, "utf8").trim();
const copy = originalMesh.split(/\r?\n/).flatMap(line => {
  const fields = line.split(/\s+/);
  if (fields[0] === "pid") fields[3] = Number(fields[3]) + 0.04;
  else if (fields[0] === "facet_id") fields[3] = Number(fields[3]) + 2;
  else if (fields[0] === "seid" || fields[0] === "veid") {
    if (fields[0] === "seid") fields[3] = Number(fields[3]) + 1000;
    for (let i = 5; i < fields.length; ++i) fields[i] = Number(fields[i]) + 1000;
  } else return [];
  fields[1] = Number(fields[1]) + 1000;
  return [fields.join(" ")];
});
fs.writeFileSync(fourMesh, originalMesh.replace("nvelems_on_body 216", "nvelems_on_body 432")
  .replace("facet_id 3 face_ids 3", "facet_id 3 face_ids 6") + "\n" + copy.join("\n") + "\n");
const four = matrix("four-port", "direct", 4, fourPort, true, ["--mesh", fourMesh]);
const modalArgs = ["--port-method", "tfe", "--tfe-formulation", "modal"];
const modalOne = matrix("modal-one", "direct", 1, onePort, false, modalArgs);
assert(Math.abs(Math.hypot(...modalOne[0].slice(3)) - 1) < 1e-8);
const modalFour = matrix("modal-four", "direct", 4, fourPort, true,
  [...modalArgs, "--mesh", fourMesh, "--field-incident", "3"], 3);
for (const [, rx, tx, re, im] of modalFour) {
  if ((rx - 1) === ((tx - 1) ^ 1)) assert(Math.hypot(re, im) > 0.95);
  else if (rx !== tx) assert(Math.hypot(re, im) < 1e-10);
  const reverse = modalFour[4 * (rx - 1) + tx - 1];
  assert(Math.hypot(re - reverse[3], im - reverse[4]) < 1e-9);
}
const paper = run("modal-four-paper", "mgawe",
  [...modalArgs, "--mesh", fourMesh, "--sweep-points", "5", "--mgawe-model", "paper",
    "--mgawe-order", "12", "--mgawe-points", "3", "--field-incident", "4",
    "--write-all-fields", "--report-true-residual", "1e-30"], fourPort);
assert.equal(paper.status, 0, paper.log);
const modalFolder = path.join(paper.outputRoot, "result_MGAWE_MATRIX");
const modalRun = readJson(path.join(modalFolder, "run.json"));
assert.equal(modalRun.options.tfeFormulation, "modal");
const oldTfe = structuredClone(modalRun);
delete oldTfe.options.tfeFormulation;
assert.throws(() => compareModelSettings({report: modalRun}, {report: oldTfe}), /tfeFormulation/);
assert.equal(modalRun.numeric_factorization_count, 3);
assert.equal(modalRun.factorized_rhs_solve_count, 144);
assert.equal(modalRun.matrix_fields.length, 5);
assert(modalRun.matrix_fields.every(field => field.incident_channel === 4));
const modalDiagnostics = readJson(path.join(modalFolder, "diagnostics.json"));
assert.equal(modalDiagnostics.true_residual_acceptance, "unmet");
const modalRows = rows(path.join(modalFolder, "s_matrix.csv"),
  "freq_Hz,receive_channel,incident_channel,S_real,S_imag");
assert.equal(modalRows.length, 80);
assert(modalRows.filter(row => row[0] === 9.5e9).every((row, i) =>
  Math.hypot(row[3] - modalFour[i][3], row[4] - modalFour[i][4]) < 1e-8));
console.log("PASS modal-four-paper");
for (const order of ["0", "1"]) {
  const guide = matrix("modal-guide-" + order, "direct", 2, singleModeAedt, true,
    [...modalArgs, "--basis-order", order]);
  const beta = Math.sqrt((2 * Math.PI * 9.5e9 / 299792458) ** 2 - (Math.PI / 0.020) ** 2);
  // The fixture has no integration lines, so either relative port sign is valid.
  const [re, im] = guide[1].slice(3);
  const error = Math.min(...[-1, 1].map(s =>
    Math.hypot(re - s * Math.cos(beta * 0.020), im + s * Math.sin(beta * 0.020))));
  assert(Math.abs(Math.hypot(re, im) ** 2 + Math.hypot(...guide[0].slice(3)) ** 2 - 1) < 1e-8);
  assert(error < (order === "0" ? 0.2 : 0.02), "TE10 dispersion error: " + error);
}
assert.deepEqual(matrix("four-port-default", "direct", 4, fourPort, false, ["--mesh", fourMesh]), four);
for (const [, receive, incident, re, im] of four) {
  const paired = (receive - 1) === ((incident - 1) ^ 1);
  if (paired) assert(Math.hypot(re, im) > 0.95);
  else if (receive !== incident) assert(Math.hypot(re, im) < 1e-10);
}
for (const algorithm of ["wcawe", "mgawe"]) {
  const candidate = matrix(algorithm, algorithm, 2);
  assert(candidate.every((row, i) => Math.hypot(row[3] - reference[i][3], row[4] - reference[i][4]) < 1e-8));
  assert.deepEqual(matrix(`${algorithm}-default`, algorithm, 2, singleModeAedt, false), candidate);
  assert.deepEqual(matrix(`${algorithm}-fields`, algorithm, 2, singleModeAedt, false,
    ["--write-all-fields", "--field-incident", "2"], 2), candidate);
  assert.deepEqual(matrix(`${algorithm}-field-order`, algorithm, 2, singleModeAedt, false,
    ["--field-output-order", "1", "--no-write-all-fields"], 1), candidate);
  const original = run(`${algorithm}-legacy`, algorithm, ["--s-output", "legacy", "--no-write-all-fields"]);
  assert.equal(original.status, 0);
  assert.equal(readJson(path.join(original.outputRoot, `result_${algorithm.toUpperCase()}`, "run.json")).schema, 3);
}

const legacy = run("legacy", "direct", ["--s-output", "legacy", "--no-write-all-fields"]);
assert.equal(legacy.status, 0);
const oldResult = path.join(legacy.outputRoot, "result_DIRECT");
assert.equal(readJson(path.join(oldResult, "run.json")).schema, 3);
assert(!fs.existsSync(path.join(oldResult, "s_matrix.csv")));
for (const [label, args, project] of [
  ["single-explicit-legacy", ["--s-output", "legacy"], singleModeAedt],
  ["multimode-auto-legacy", [], aedt],
  ["multimode-auto-legacy-fields", ["--write-all-fields"], aedt],
]) {
  const outcome = run(label, "direct", args, project);
  assert.equal(outcome.status, 0, outcome.log);
  assert.equal(readJson(path.join(outcome.outputRoot, "result_DIRECT", "run.json")).schema, 3);
}
const multimodeIncident = run("multimode-invalid-incident", "direct", ["--field-incident", "2"]);
assert.equal(multimodeIncident.status, 1);
assert.match(multimodeIncident.log, /requires exactly one retained mode/);
assert(!fs.existsSync(path.join(multimodeIncident.outputRoot, "result_DIRECT")));

const requestedPoints = run("independent-sweep-point-count", "direct",
  ["--s-output", "matrix", "--sweep-points", "7"], singleModeAedt);
assert.equal(requestedPoints.status, 0, requestedPoints.log);
const actualFrequencies = readJson(path.join(requestedPoints.outputRoot, "result_DIRECT_MATRIX", "run.json"))
  .sweep.map(sample => sample.freq_hz);
assert.equal(actualFrequencies.length, 7);
for (const [index, frequency] of actualFrequencies.entries()) {
  assert(Math.abs(frequency - (9e9 + (1e9 * index) / 6)) < 1e-5);
}

const pairing = path.join(out, "input-pairing.txt");
const pairingText = [
  "format=bp-fem-input-pairing-1",
  "design=fixture",
  "variation=Nominal",
  "setup=Setup1",
  "sweep=Sweep",
  "start_hz=9000000000",
  "end_hz=10000000000",
  "aedt_sha256=" + sha256(singleModeAedt),
  "mesh_sha256=" + sha256(mesh),
].join("\n");
fs.writeFileSync(pairing, pairingText);
const paired = run("verified-pairing", "direct", ["--s-output", "matrix", "--input-pairing", pairing], singleModeAedt);
assert.equal(paired.status, 0, paired.log);
const pairingReport = readJson(path.join(paired.outputRoot, "result_DIRECT_MATRIX", "run.json")).input_pairing;
assert.equal(pairingReport.status, "matched_manifest");
assert.equal(pairingReport.manifest_sha256, sha256(pairing));
assert.equal(pairingReport.setup, "Setup1");
const wrongPairing = path.join(out, "wrong-pairing.txt");
fs.writeFileSync(wrongPairing, pairingText.replace(sha256(mesh), "0".repeat(64)));
const mismatched = run("mismatched-pairing", "direct",
  ["--s-output", "matrix", "--input-pairing", wrongPairing], singleModeAedt);
assert.equal(mismatched.status, 1);
assert.match(mismatched.log, /pairing.*hash/i);
assert(!fs.existsSync(path.join(mismatched.outputRoot, "result_DIRECT_MATRIX")));

// An unselected setup must supply neither the output count nor the band.
const scopedProject = path.join(out, "two-setups.aedt");
const scopedPair = path.join(out, "two-setups.txt");
function writeSetups(firstFrequency) {
  fs.writeFileSync(scopedProject, [
    "$begin 'HFSSModel'", "Name='fixture'", "SolutionType='DrivenModal'",
    "$begin 'AnalysisSetup'", "$begin 'SolveSetups'",
    "$begin 'OldSetup'", `Frequency='${firstFrequency}'`, "$begin 'Sweeps'", "$begin 'OldBand'",
    "RangeStart='8GHz'", "RangeEnd='8.5GHz'", "RangeCount=2",
    "$end 'OldBand'", "$end 'Sweeps'", "$end 'OldSetup'",
    "$begin 'Setup1'", "Frequency='9.25GHz'", "$begin 'Sweeps'", "$begin 'Sweep'",
    "RangeStart='9GHz'", "RangeEnd='10GHz'", "RangeCount=5",
    "$end 'Sweep'", "$end 'Sweeps'", "$end 'Setup1'",
    "$end 'SolveSetups'", "$end 'AnalysisSetup'",
    "$begin 'BoundarySetup'", "$begin 'Boundaries'", singleMode.slice(singleMode.indexOf("$begin")),
    "$end 'Boundaries'", "$end 'BoundarySetup'", "$end 'HFSSModel'", "",
  ].join("\n"));
  fs.writeFileSync(scopedPair, pairingText.replace(sha256(singleModeAedt), sha256(scopedProject)));
}
writeSetups("8.25GHz");
for (const [label, flags, expected] of [
  ["paired-limited", ["--max-sweep-points", "4"], [9e9, 9e9 + 1e9 / 3, 9e9 + 2e9 / 3, 10e9]],
  ["paired-setup", [], [9.25e9]],
  ["paired-midpoint", ["--sweep-points", "1"], [9.5e9]],
  ["paired-explicit", ["--sweep-points", "3"], [9e9, 9.5e9, 10e9]],
]) {
  const result = run(label, "direct", ["--s-output", "matrix", "--input-pairing", scopedPair, ...flags], scopedProject);
  assert.equal(result.status, 0, result.log);
  const grid = readJson(path.join(result.outputRoot, "result_DIRECT_MATRIX", "run.json")).sweep;
  assert.equal(grid.length, expected.length, label);
  assert(grid.every(({ freq_hz }, i) => Math.abs(freq_hz - expected[i]) < 1e-5));
}
writeSetups("notSelected");
assert.equal(run("paired-skip-old", "direct", ["--s-output", "matrix", "--input-pairing", scopedPair],
  scopedProject).status, 0);

function rejectInput(label, input, expected) {
  const project = path.join(out, label + ".aedt");
  fs.writeFileSync(project, input);
  const result = run(label, "direct", ["--s-output", "matrix"], project);
  assert.equal(result.status, 1, label);
  assert.match(result.log, expected);
  assert(!fs.existsSync(path.join(result.outputRoot, "result_DIRECT_MATRIX")));
}
rejectInput("bad-band-expression", singleMode.replace("9GHz", "lowerBound"), /RangeStart/);
rejectInput("bad-band-unit", singleMode.replace("10GHz", "10mm"), /RangeEnd/);
rejectInput("bad-setup-unit", singleMode.replace("9.5GHz", "9.5bogus"), /Frequency/);
rejectInput("bad-source-unit", singleMode.replace("1W", "1mm"), /unit|Magnitude/i);
rejectInput("bad-phase-unit", singleMode.replace("0deg", "0GHz"), /unit|Phase/i);

function withPortLine(input, id, reverse = false, boundarySettings = "", x = 10) {
  const [y0, y1] = reverse ? [12, 0] : [0, 12];
  const z = id === 1 ? 0 : 20;
  const position = y => [
    "$begin 'GeometryPosition'",
    "IsAttachedToEntity=false",
    "XPosition='" + x + "mm'",
    `YPosition='${y}mm'`,
    `ZPosition='${z}mm'`,
    "$end 'GeometryPosition'",
  ].join("\n");
  const end = "$end '" + id + "'";
  const block = [boundarySettings, "$begin 'Modes'", "$begin 'Mode1'", "UseIntLine=true", "CharImp='Zpv'",
    "$begin 'IntLine'", position(y0), position(y1), "$end 'IntLine'", "$end 'Mode1'", "$end 'Modes'", end];
  return input.replace(end, block.join("\n"));
}

const oriented = path.join(out, "oriented.aedt");
fs.writeFileSync(oriented, withPortLine(withPortLine(singleMode, 1), 2));
const lineReference = matrix("oriented-wave", "direct", 2, oriented);
const reversed = path.join(out, "line-reversed.aedt");
fs.writeFileSync(reversed, withPortLine(withPortLine(singleMode, 1), 2, true));
const reversedS = matrix("reversed-line", "direct", 2, reversed);
const threeModes = [...modalArgs, "--tfe-modes-per-port", "3"];
const tfeLine = matrix("modal-oriented", "direct", 2, oriented, false, threeModes);
const aboveSecond = path.join(out, "above-second.aedt");
fs.writeFileSync(aboveSecond, singleMode.replace("9.5GHz", "18GHz")
  .replace("9GHz", "17GHz").replace("10GHz", "19GHz"));
const blockedSecond = run("modal-second-propagates", "direct", threeModes, aboveSecond);
assert.equal(blockedSecond.status, 1);
assert.match(blockedSecond.log, /below cutoff/);
const unavailable = run("modal-unavailable", "direct",
  [...modalArgs, "--tfe-modes-per-port", "200"], singleModeAedt);
assert.equal(unavailable.status, 1);
assert.match(unavailable.log, /Insufficient numerical TE modes/);
const tfeFlip = matrix("modal-reversed", "direct", 2, reversed, false, threeModes);
for (let i = 0; i < 4; i++) {
  const sign = i === 1 || i === 2 ? -1 : 1;
  assert(Math.hypot(tfeLine[i][3] - sign*tfeFlip[i][3], tfeLine[i][4] - sign*tfeFlip[i][4]) < 1e-9);
}
const multiPaper = run("modal-evanescent-paper", "mgawe",
  [...threeModes, "--sweep-points", "5", "--mgawe-model", "paper"], oriented);
assert.equal(multiPaper.status, 0, multiPaper.log);
const multiRows = rows(path.join(multiPaper.outputRoot, "result_MGAWE_MATRIX", "s_matrix.csv"),
  "freq_Hz,receive_channel,incident_channel,S_real,S_imag");
assert.equal(multiRows.length, 20);
for (const [i, row] of multiRows.slice(8, 12).entries()) {
  assert(Math.hypot(row[3] - tfeLine[i][3], row[4] - tfeLine[i][4]) < 1e-8);
}
for (const [i, row] of lineReference.entries()) {
  const sign = i === 0 || i === 3 ? 1 : -1;
  assert(Math.hypot(reversedS[i][3] - sign * row[3], reversedS[i][4] - sign * row[4]) < 1e-10);
}

const calibrated = path.join(out, "calibrated.aedt");
fs.writeFileSync(calibrated, withPortLine(withPortLine(singleMode, 1, false,
  "DoDeembed=true\nDeembedDist='2mm'\nDoRenorm=true\nRenormValue='50ohm'"), 2));
assert.deepEqual(matrix("calibrated-wave", "direct", 2, calibrated), lineReference);
const calibrationDirectory = path.join(out, "calibrated-wave", "result_DIRECT_MATRIX");
const calibrationReport = readJson(path.join(calibrationDirectory, "run.json"));
const calibratedMatrix = path.join(calibrationDirectory, "s_matrix_calibrated.csv");
assert.equal(calibrationReport.outputs.s_matrix_calibrated_sha256, sha256(calibratedMatrix));
assert.equal(calibrationReport.s_matrix_calibration[0].shift_toward_device_m, 0.002);
assert.equal(calibrationReport.s_matrix_calibration[0].target_reference_ohm, 50);
assert(readJson(path.join(calibrationDirectory, "s_matrix_ports.json")).channels
  .every(port => port.polarity === "integration_line"));

const calibratedInput = fs.readFileSync(calibrated, "utf8");
for (const [unit, scale] of [["cm", 10], ["mil", 0.0254], ["in", 25.4], ["", 1]]) {
  const label = "line-unit-" + (unit || "mesh");
  const project = path.join(out, label + ".aedt");
  const input = calibratedInput.replace(/(Position=')([\d.]+)mm'/g, (_, key, n) => key + Number(n) / scale + unit + "'");
  fs.writeFileSync(project, unit ? input.replace("DeembedDist='2mm'", `DeembedDist='${2 / scale}${unit}'`) : input);
  matrix(label, "direct", 2, project);
  const calibratedResult = path.join(out, label, "result_DIRECT_MATRIX", "s_matrix_calibrated.csv");
  const header = "freq_Hz,receive_channel,incident_channel,S_real,S_imag";
  const expected = rows(calibratedMatrix, header);
  assert(rows(calibratedResult, header).every((row, i) =>
    Math.hypot(row[3] - expected[i][3], row[4] - expected[i][4]) < 1e-10));
}
rejectInput("bad-coordinate-unit", calibratedInput.replace("0mm'", "0bogus'"), /unit/i);
rejectInput("wrong-coordinate-dimension", calibratedInput.replace("0mm'", "0GHz'"), /unit|length/i);
rejectInput("bad-deembed-unit", calibratedInput.replace("2mm'\nDoRenorm", "2bogus'\nDoRenorm"), /unit/i);
rejectInput("missing-deembed-unit", calibratedInput.replace("2mm'\nDoRenorm", "2'\nDoRenorm"), /unit/i);
rejectInput("wrong-resistance-dimension", calibratedInput.replace("50ohm", "50mm"), /unit/i);

for (const pure of [true, false]) {
  const project = path.join(out, pure ? "lumped.aedt" : "mixed.aedt");
  const label = pure ? "lumped" : "mixed";
  const source = "BoundType='Wave Port'";
  const target = "BoundType='Lumped Port'\nImpedance='50ohm'";
  fs.writeFileSync(project, withPortLine(withPortLine(pure ? singleMode.replaceAll(source, target)
    : singleMode.replace(source, target), 1), 2));
  const data = matrix(label + "-direct", "direct", 2, project);
  const ports = readJson(path.join(out, label + "-direct", "result_DIRECT_MATRIX", "s_matrix_ports.json")).channels;
  assert.deepEqual(ports.map(port => port.native_reference_ohm), [50, pure ? 50 : undefined]);
  for (const strategy of ["wcawe", "mgawe"]) {
    const candidate = matrix(label + "-" + strategy, strategy, 2, project);
    assert(candidate.every((row, i) => Math.hypot(row[3] - data[i][3], row[4] - data[i][4]) < 1e-8));
  }
  assert(Math.hypot(data[1][3] - data[2][3], data[1][4] - data[2][4]) < 1e-8);
}

const blockedLumped = path.join(out, "blocked-lumped.aedt");
const mixedSource = singleMode.replace("BoundType='Wave Port'", "BoundType='Lumped Port'\nImpedance='50ohm'");
fs.writeFileSync(blockedLumped, withPortLine(withPortLine(mixedSource, 1, false, "", 0), 2));
const detachedLumped = path.join(out, "detached-lumped.aedt");
const detachedMesh = path.join(out, "detached-lumped.ngmesh");
fs.writeFileSync(detachedLumped, fs.readFileSync(path.join(out, "mixed.aedt"), "utf8").replace("Faces(1)", "Faces(100)"));
fs.writeFileSync(detachedMesh, fs.readFileSync(mesh, "utf8") + "\n" + [
  "pid 1001 coords 0 0 0",
  "pid 1002 coords 0.02 0 0",
  "pid 1003 coords 0 0.012 0",
  "pid 1004 coords 0.02 0.012 0",
  "facet_id 1000 face_ids 100",
  "seid 1001 facet_id 1000 vert_ids 1001 1002 1003",
  "seid 1002 facet_id 1000 vert_ids 1002 1003 1004",
].join("\n") + "\n");
for (const algorithm of ["direct", "wcawe", "mgawe"]) {
  for (const [label, project, args, diagnostic] of [
    ["blocked-lumped", blockedLumped, [], /Lumped port.*constrained by PEC/],
    // RetainVolumeSurfaces rejects the assigned orphan before port construction.
    ["detached-lumped", detachedLumped, ["--mesh", detachedMesh],
      /Surface triangle 1001, facet 1000, face 100 has no adjacent volume cell/],
  ]) {
    const failed = run(label + "-" + algorithm, algorithm, ["--s-output", "matrix", ...args], project);
    assert.equal(failed.status, 1, label);
    assert.match(failed.log, diagnostic);
    assert(!fs.existsSync(path.join(failed.outputRoot, `result_${algorithm.toUpperCase()}_MATRIX`)));
  }
}

const dielectricAedt = path.join(out, "dielectric.aedt");
const dielectricMesh = path.join(out, "dielectric.ngmesh");
fs.writeFileSync(dielectricAedt, singleMode + "\n$begin 'Materials'\n$begin 'fill'\n"
  + "permittivity='1.21'\npermeability='1.1'\n$end 'fill'\n$end 'Materials'\n");
fs.writeFileSync(dielectricMesh, fs.readFileSync(mesh, "utf8").replace("body_name vacuum", "body_name fill"));
const dielectricDirect = matrix("dielectric-direct", "direct", 2, dielectricAedt, true, ["--mesh", dielectricMesh]);
const dielectricTfe = matrix("modal-dielectric", "direct", 2, dielectricAedt, true,
  [...modalArgs, "--mesh", dielectricMesh]);
const filled = run("modal-dielectric-paper", "mgawe",
  [...modalArgs, "--mesh", dielectricMesh, "--sweep-points", "3", "--mgawe-model", "paper"], dielectricAedt);
assert.equal(filled.status, 0, filled.log);
const filledS = rows(path.join(filled.outputRoot, "result_MGAWE_MATRIX", "s_matrix.csv"),
  "freq_Hz,receive_channel,incident_channel,S_real,S_imag");
assert.equal(filledS.length, 12);
for (const [i, row] of filledS.slice(4, 8).entries()) {
  assert(Math.hypot(row[3] - dielectricTfe[i][3], row[4] - dielectricTfe[i][4]) < 1e-8);
}
const dielectricWcawe = matrix("dielectric-wcawe", "wcawe", 2, dielectricAedt, true, ["--mesh", dielectricMesh]);
assert(dielectricWcawe.every((row, i) =>
  Math.hypot(row[3] - dielectricDirect[i][3], row[4] - dielectricDirect[i][4]) < 1e-8));
const vacuumCutoff = readJson(path.join(out, "direct", "result_DIRECT_MATRIX", "s_matrix_ports.json")).channels[0].cutoff_hz;
const filledCutoff = readJson(path.join(out, "dielectric-direct", "result_DIRECT_MATRIX", "s_matrix_ports.json")).channels[0].cutoff_hz;
assert(Math.abs(filledCutoff / vacuumCutoff - 1 / Math.sqrt(1.21 * 1.1)) < 1e-12);
for (const [label, strategy, args, diagnostic] of [
  ["unsupported-strategy", "awe", [], /--s-output matrix/],
  ["unsupported-multimode", "direct", ["--port-method", "tfe", "--tfe-modes-per-port", "2"], /one mode/],
  ["field-incident-out-of-range", "direct", ["--field-incident", "3"], /--field-incident exceeds/],
]) {
  const failed = run(label, strategy, ["--s-output", "matrix", ...args], singleModeAedt);
  assert.equal(failed.status, 1);
  assert.match(failed.log, diagnostic);
  assert(!fs.existsSync(path.join(failed.outputRoot, `result_${strategy.toUpperCase()}_MATRIX`)));
}
