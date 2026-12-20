// Check both comparison CLIs without running a solver or requiring external results.
import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import { createHash } from "node:crypto";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { fileURLToPath } from "node:url";

const script = fileURLToPath(new URL("../scripts/compare_ios_fastsweeps.mjs", import.meta.url));
const tmp = fs.mkdtempSync(path.join(os.tmpdir(), "bpfem-sidecars-"));
const grid = Array.from({length: 101}, (_, i) => 90e9 + i * 1e8);
const csv = "freq_Hz,S11_real,S11_imag,S21_real,S21_imag\r\n" +
  grid.map(hz => [hz, 0.1, 0, 0, 0.9].join(",") + "\r\n").join("");
const basis = "order,u_diagonal_ratio,orthogonality_error\r\n6,20,1e-15\r\n";
const sha = data => createHash("sha256").update(data).digest("hex");

function fixture(root, algorithm, matrix = false, historical = false) {
  const dir = path.join(root, "result_" + algorithm.toUpperCase());
  const diagnostics = JSON.stringify({algorithm, reduced_solve_succeeded: true, true_residual_acceptance: "unmet"});
  const files = {
    "diagnostics.json": diagnostics,
    "timing.json": JSON.stringify({algorithm, status: "ok", total_elapsed_s: 2, peak_memory_mb: 10,
      phases: [{name: "Frequency-domain solve", elapsed_s: 1}]}),
  };
  for (const prefix of matrix ? ["incident_1/", "incident_2/"] : [""]) {
    files[prefix + "diagnostics.json"] = diagnostics;
    if (algorithm === "wcawe") files[prefix + "basis_condition.csv"] = basis;
  }
  const hashes = {};
  for (const [name, bytes] of Object.entries(files)) {
    const target = path.join(dir, name);
    fs.mkdirSync(path.dirname(target), {recursive: true});
    fs.writeFileSync(target, bytes);
    hashes[name] = sha(bytes);
  }
  const report = {
    schema: matrix ? 4 : 3, status: "ok", sweep_strategy: algorithm,
    ...(matrix ? {s_output: "matrix", s_matrix_port_count: 2} : {}),
    cwd: root, options: {aedt: "test.aedt", mesh: "test.ngmesh", basisOrder: "0", portMethod: "numerical"},
    inputs: {aedt_sha256: sha("project"), mesh_sha256: sha("mesh")},
    outputs: {s_parameters_sha256: sha(csv)}, sweep: grid.map(freq_hz => ({freq_hz})),
    ...(historical ? {} : {argv: ["solver"], sidecars_sha256: hashes}),
  };
  fs.writeFileSync(path.join(dir, "s_parameters.csv"), csv);
  fs.writeFileSync(path.join(dir, "run.json"), JSON.stringify(report));
}

function compare(root, direct, reject = false) {
  const result = spawnSync(process.execPath, [script, "--results-root", root, ...(direct ? ["--direct"] : [])],
    {encoding: "utf8", windowsHide: true});
  assert.ifError(result.error);
  if (reject) {
    assert.notEqual(result.status, 0, "Comparison accepted stale or incomplete sidecars in " + root);
    assert.match(result.stderr, /SHA-256|sidecar/);
    assert.equal(fs.readdirSync(root).some(p => p.startsWith("result_COMPARE")), false);
    return;
  }
  assert.equal(result.status, 0, result.stderr);
  const report = direct ? "result_COMPARE_DIRECT/direct_complex_error_report.json"
    : "result_COMPARE_IOStructure/ios_awe_gawe_wcawe_mgawe_report.json";
  return JSON.parse(fs.readFileSync(path.join(root, report)));
}

try {
  const methods = ["direct", "awe", "gawe", "wcawe", "mgawe"];
  for (const [name, direct, matrix, file] of [
    ["stale-residual", true, false, "result_MGAWE/diagnostics.json"],
    ["stale-timing", false, false, "result_AWE/timing.json"],
    ["stale-conditions", false, false, "result_WCAWE/basis_condition.csv"],
    ["stale-column", true, true, "result_WCAWE/incident_2/diagnostics.json"],
    ["stale-column-basis", true, true, "result_WCAWE/incident_1/basis_condition.csv"],
    ["missing-hash", true, false, "hash"],
    ["missing-table", false, false, "table"],
  ]) {
    const root = path.join(tmp, name);
    for (const method of methods) fixture(root, method, matrix && method === "wcawe");
    if (file === "hash" || file === "table") {
      const run = path.join(root, "result_MGAWE/run.json");
      const report = JSON.parse(fs.readFileSync(run));
      if (file === "hash") delete report.sidecars_sha256["diagnostics.json"];
      else delete report.sidecars_sha256;
      fs.writeFileSync(run, JSON.stringify(report));
    } else {
      const stale = path.join(root, file);
      const old = fs.readFileSync(stale, "utf8");
      fs.writeFileSync(stale, old.replace("unmet", "met").replace('"total_elapsed_s":2', '"total_elapsed_s":1')
        .replace("1e-15", "1e-3"));
    }
    compare(root, direct, true);
  }
  for (const kind of ["legacy", "modern", "matrix"]) {
    const historical = kind === "legacy";
    const root = path.join(tmp, kind);
    for (const method of methods) fixture(root, method, kind === "matrix" && method === "wcawe", historical);
    const direct = compare(root, true);
    assert.equal(direct.models.MGAWE.trueResidualAcceptance, "unmet");
    const ios = compare(root, false);
    assert.equal(ios.wcaweConditioning.basisIncidentChannel, 1);
    assert.equal(ios.wcaweConditioning.order, 6);
    assert.equal(ios.algorithms.find(a => a.algorithm === "AWE").total_seconds, 2);
    for (const report of [direct, ios]) {
      for (const key of ["MGAWE", "WCAWE"]) {
        assert.equal(report.sidecarVerification[key], historical ? "legacy-unverified" : "sha256");
      }
    }
  }
  console.log("Comparison sidecar checks passed");
} finally {
  fs.rmSync(tmp, {recursive: true});
}
