import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import fs from "node:fs";
import path from "node:path";
import { parseArgs } from "node:util";
import { fileURLToPath } from "node:url";

const { values: args } = parseArgs({ options: { solver: { type: "string" }, out: { type: "string" } } });
assert(args.solver && args.out, "Usage: --solver <exe> --out <new-directory>");
const solver = path.resolve(args.solver);
const out = path.resolve(args.out);
const fixture = fileURLToPath(new URL("../tests/fixtures/rectangular-waveguide/", import.meta.url));
const aedt = path.join(fixture, "waveguide.aedt");
const mixedMesh = path.join(fixture, "waveguide.ngmesh");
const consistentMesh = path.join(out, "consistent.ngmesh");

assert(fs.statSync(solver).isFile(), solver);
assert(!fs.existsSync(out), "Choose a new --out directory to preserve previous run evidence");
fs.mkdirSync(out, { recursive: true });

// In each port of this structured fixture, the even-numbered triangles
// have the opposite winding to the odd-numbered triangles.
let reversed = 0;
const consistent = fs.readFileSync(mixedMesh, "utf8").replace(
  /^(seid (\d+) facet_id [12] vert_ids \d+ )(\d+) (\d+)$/gm,
  (line, prefix, index, second, third) => {
    if (Number(index) % 2 !== 0) return line;
    reversed++;
    return prefix + third + " " + second;
  });
assert.equal(reversed, 18, "Expected nine reverse-wound triangles on each port");
fs.writeFileSync(consistentMesh, consistent);

function solve(name, mesh) {
  const runRoot = path.join(out, name);
  const command = ["--aedt", aedt, "--mesh", mesh, "--sweep", "direct", "--s-output", "legacy", "--basis-order", "0",
    "--port-method", "analytic", "--linear-solver", "direct", "--max-sweep-points", "5",
    "--no-write-all-fields", "--out", runRoot];
  const result = spawnSync(solver, command, {
    env: { ...process.env, MKL_NUM_THREADS: "1", OMP_NUM_THREADS: "1" },
    encoding: "utf8", timeout: 60_000, windowsHide: true,
  });
  const log = path.join(out, name + ".log");
  fs.writeFileSync(log, (result.stdout ?? "") + "\n" + (result.stderr ?? ""));
  if (result.error) throw result.error;
  assert.equal(result.status, 0, name + " analytic solve failed. See " + log);

  const resultDir = path.join(runRoot, "result_DIRECT");
  const report = JSON.parse(fs.readFileSync(path.join(resultDir, "run.json"), "utf8"));
  assert.equal(report.status, "ok");
  const expectedFrequencies = [9e9, 9.25e9, 9.5e9, 9.75e9, 10e9];
  assert.deepEqual(report.sweep.map(sample => sample.freq_hz), expectedFrequencies);
  for (const sample of report.sweep) {
    assert.equal(sample.linear_solve_status, "converged");
    assert(Number.isFinite(sample.residual) && sample.residual <= 1e-7, name + ": linear residual");
  }

  const [header, ...lines] = fs.readFileSync(path.join(resultDir, "s_parameters.csv"), "utf8").trim().split(/\r?\n/);
  const columns = header.split(",");
  const components = ["S11_real", "S11_imag", "S21_real", "S21_imag"];
  const values = lines.map(line => line.split(","));
  assert.deepEqual(values.map(row => Number(row[columns.indexOf("freq_Hz")])), expectedFrequencies);
  return values.map(row => components.map(component => {
    const value = row[columns.indexOf(component)];
    assert(value?.trim() && Number.isFinite(Number(value)), name + ": invalid " + component);
    return Number(value);
  }));
}

const reference = solve("consistent", consistentMesh);
const mixed = solve("mixed", mixedMesh);
let maxDifference = 0;
for (let i = 0; i < mixed.length; i++) {
  const [r11, i11, r21, i21] = mixed[i];
  const s11 = Math.hypot(r11, i11);
  const s21 = Math.hypot(r21, i21);
  assert(s11 < 0.05, "Unexpected reflection in the uniform guide");
  assert(Math.abs(s11 ** 2 + s21 ** 2 - 1) < 1e-6, "Unexpected power imbalance in the lossless guide");
  for (let j = 0; j < mixed[i].length; j++) {
    maxDifference = Math.max(maxDifference, Math.abs(mixed[i][j] - reference[i][j]));
  }
}
assert(maxDifference < 1e-10, "Complex S-parameters depend on mixed winding: " + maxDifference);
console.log("PASS: five frequencies, max S-parameter component difference " + maxDifference);
