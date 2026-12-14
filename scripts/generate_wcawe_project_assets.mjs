import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const resultDir = path.join(root, "result", "result_WCAWE");
const outputDir = path.join(root, "tmp", "wcawe_project_intro");
fs.mkdirSync(outputDir, { recursive: true });

function parseCsv(text) {
  const rows = [];
  let row = [];
  let field = "";
  let quoted = false;
  for (let index = 0; index < text.length; ++index) {
    const ch = text[index];
    if (quoted) {
      if (ch === '"') {
        if (text[index + 1] === '"') {
          field += '"';
          ++index;
        } else {
          quoted = false;
        }
      } else {
        field += ch;
      }
    } else if (ch === '"') {
      quoted = true;
    } else if (ch === ",") {
      row.push(field);
      field = "";
    } else if (ch === "\n") {
      row.push(field);
      rows.push(row);
      row = [];
      field = "";
    } else if (ch !== "\r") {
      field += ch;
    }
  }
  if (field.length || row.length) {
    row.push(field);
    rows.push(row);
  }
  const headers = rows.shift().map((value) => value.trim());
  return rows
    .filter((values) => values.some((value) => value.trim() !== ""))
    .map((values) => Object.fromEntries(headers.map((header, index) => [header, (values[index] ?? "").trim()])));
}

function readCsv(fileName) {
  return parseCsv(fs.readFileSync(path.join(resultDir, fileName), "utf8"));
}

function escapeXml(value) {
  return String(value)
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;");
}

function magToDb(value) {
  return 20 * Math.log10(Math.max(Number(value), 1e-15));
}

function mean(values) {
  return values.reduce((sum, value) => sum + value, 0) / values.length;
}

function rmse(values) {
  return Math.sqrt(mean(values.map((value) => value * value)));
}

function paddedRange(values, fraction = 0.08, includeZero = false) {
  let min = Math.min(...values);
  let max = Math.max(...values);
  if (includeZero) min = Math.min(min, 0);
  if (Math.abs(max - min) < 1e-14) {
    min -= 1;
    max += 1;
  }
  const padding = (max - min) * fraction;
  return [min - padding, max + padding];
}

function linePath(xs, ys, plot, xRange, yRange) {
  return xs.map((x, index) => {
    const px = plot.x + ((x - xRange[0]) / (xRange[1] - xRange[0])) * plot.w;
    const py = plot.y + plot.h - ((ys[index] - yRange[0]) / (yRange[1] - yRange[0])) * plot.h;
    return `${index === 0 ? "M" : "L"}${px.toFixed(2)},${py.toFixed(2)}`;
  }).join(" ");
}

function ticks(min, max, count) {
  return Array.from({ length: count }, (_, index) => min + ((max - min) * index) / (count - 1));
}

function chartFrame({ width, height, title, subtitle, xLabel, yLabel, xRange, yRange, yFormat = (value) => value.toFixed(2) }) {
  const plot = { x: 92, y: 88, w: width - 132, h: height - 168 };
  let svg = `<?xml version="1.0" encoding="UTF-8"?>\n`;
  svg += `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}">\n`;
  svg += `<rect width="100%" height="100%" fill="#ffffff"/>\n`;
  svg += `<text x="${width / 2}" y="34" text-anchor="middle" font-family="Microsoft YaHei, SimHei, Arial" font-size="22" font-weight="700" fill="#17365D">${escapeXml(title)}</text>\n`;
  svg += `<text x="${width / 2}" y="58" text-anchor="middle" font-family="Microsoft YaHei, SimHei, Arial" font-size="12" fill="#5C6773">${escapeXml(subtitle)}</text>\n`;
  svg += `<rect x="${plot.x}" y="${plot.y}" width="${plot.w}" height="${plot.h}" fill="#ffffff" stroke="#BFC7D1"/>\n`;
  for (const tick of ticks(xRange[0], xRange[1], 6)) {
    const x = plot.x + ((tick - xRange[0]) / (xRange[1] - xRange[0])) * plot.w;
    svg += `<line x1="${x}" y1="${plot.y}" x2="${x}" y2="${plot.y + plot.h}" stroke="#E8ECF1"/>\n`;
    svg += `<text x="${x}" y="${plot.y + plot.h + 23}" text-anchor="middle" font-family="Microsoft YaHei, Arial" font-size="12" fill="#3F4852">${tick.toFixed(1)}</text>\n`;
  }
  for (const tick of ticks(yRange[0], yRange[1], 6)) {
    const y = plot.y + plot.h - ((tick - yRange[0]) / (yRange[1] - yRange[0])) * plot.h;
    svg += `<line x1="${plot.x}" y1="${y}" x2="${plot.x + plot.w}" y2="${y}" stroke="#E8ECF1"/>\n`;
    svg += `<text x="${plot.x - 10}" y="${y + 4}" text-anchor="end" font-family="Microsoft YaHei, Arial" font-size="12" fill="#3F4852">${escapeXml(yFormat(tick))}</text>\n`;
  }
  svg += `<text x="${plot.x + plot.w / 2}" y="${height - 24}" text-anchor="middle" font-family="Microsoft YaHei, Arial" font-size="13" fill="#263238">${escapeXml(xLabel)}</text>\n`;
  svg += `<text transform="translate(24,${plot.y + plot.h / 2}) rotate(-90)" text-anchor="middle" font-family="Microsoft YaHei, Arial" font-size="13" fill="#263238">${escapeXml(yLabel)}</text>\n`;
  return { svg, plot };
}

function writeSvg(fileName, content) {
  fs.writeFileSync(path.join(outputDir, fileName), content, "utf8");
}

const comparison = readCsv("s_parameters_mag_vs_hfss.csv");
const condition = readCsv("basis_condition.csv");
const timing = JSON.parse(fs.readFileSync(path.join(resultDir, "timing.json"), "utf8"));
const diagnostics = JSON.parse(fs.readFileSync(path.join(resultDir, "diagnostics.json"), "utf8"));

const frequency = comparison.map((row) => Number(row.freq_GHz));
const wcaweS11Db = comparison.map((row) => magToDb(row.WCAWE_S11_mag));
const hfssS11Db = comparison.map((row) => magToDb(row.HFSS_S11_mag));
const wcaweS21Db = comparison.map((row) => magToDb(row.WCAWE_S21_mag));
const hfssS21Db = comparison.map((row) => magToDb(row.HFSS_S21_mag));
const s11Error = comparison.map((row) => Math.abs(Number(row.S11_mag_error)));
const s21Error = comparison.map((row) => Math.abs(Number(row.S21_mag_error)));

{
  const width = 1180;
  const height = 620;
  const yRange = paddedRange([...wcaweS11Db, ...hfssS11Db, ...wcaweS21Db, ...hfssS21Db], 0.05);
  const frame = chartFrame({
    width,
    height,
    title: "WCAWE 与 HFSS 的 S 参数对比",
    subtitle: "IOStructure，90–100 GHz，101 个扫频点",
    xLabel: "频率 (GHz)",
    yLabel: "幅值 (dB)",
    xRange: [frequency[0], frequency.at(-1)],
    yRange,
    yFormat: (value) => value.toFixed(0),
  });
  const series = [
    [hfssS11Db, "#202020", "HFSS |S11|", ""],
    [wcaweS11Db, "#D1495B", "WCAWE |S11|", "8 5"],
    [hfssS21Db, "#2867B2", "HFSS |S21|", ""],
    [wcaweS21Db, "#2A9D8F", "WCAWE |S21|", "8 5"],
  ];
  let svg = frame.svg;
  for (const [values, color, , dash] of series) {
    svg += `<path d="${linePath(frequency, values, frame.plot, [frequency[0], frequency.at(-1)], yRange)}" fill="none" stroke="${color}" stroke-width="2.2"${dash ? ` stroke-dasharray="${dash}"` : ""}/>\n`;
  }
  let legendX = 116;
  const legendY = 84;
  for (const [, color, label, dash] of series) {
    svg += `<line x1="${legendX}" y1="${legendY}" x2="${legendX + 34}" y2="${legendY}" stroke="${color}" stroke-width="2.4"${dash ? ` stroke-dasharray="${dash}"` : ""}/>`;
    svg += `<text x="${legendX + 42}" y="${legendY + 4}" font-family="Microsoft YaHei, Arial" font-size="12" fill="#263238">${escapeXml(label)}</text>\n`;
    legendX += 226;
  }
  svg += `</svg>\n`;
  writeSvg("wcawe_hfss_sparameters.svg", svg);
}

{
  const width = 1180;
  const height = 560;
  const yRange = paddedRange([...s11Error, ...s21Error], 0.08, true);
  const frame = chartFrame({
    width,
    height,
    title: "WCAWE 相对 HFSS 的逐频点幅值误差",
    subtitle: "误差采用线性幅值绝对差，避免传输零点附近 dB 误差被放大",
    xLabel: "频率 (GHz)",
    yLabel: "线性幅值绝对误差",
    xRange: [frequency[0], frequency.at(-1)],
    yRange,
    yFormat: (value) => Math.max(value, 0).toFixed(3),
  });
  let svg = frame.svg;
  svg += `<path d="${linePath(frequency, s11Error, frame.plot, [frequency[0], frequency.at(-1)], yRange)}" fill="none" stroke="#D1495B" stroke-width="2.2"/>\n`;
  svg += `<path d="${linePath(frequency, s21Error, frame.plot, [frequency[0], frequency.at(-1)], yRange)}" fill="none" stroke="#2867B2" stroke-width="2.2"/>\n`;
  svg += `<line x1="130" y1="82" x2="164" y2="82" stroke="#D1495B" stroke-width="2.4"/><text x="172" y="86" font-family="Microsoft YaHei, Arial" font-size="12">|S11| 绝对误差</text>\n`;
  svg += `<line x1="320" y1="82" x2="354" y2="82" stroke="#2867B2" stroke-width="2.4"/><text x="362" y="86" font-family="Microsoft YaHei, Arial" font-size="12">|S21| 绝对误差</text>\n`;
  svg += `</svg>\n`;
  writeSvg("wcawe_hfss_error.svg", svg);
}

{
  const orders = condition.map((row) => Number(row.order));
  const diagonalRatios = condition.map((row) => Number(row.u_diagonal_ratio));
  if (diagonalRatios.length === 0 || diagonalRatios.some((ratio) => !(ratio > 0 && Number.isFinite(ratio)))) {
    throw new Error("basis_condition.csv must contain finite positive u_diagonal_ratio values");
  }
  const logRatios = diagonalRatios.map((ratio) => Math.log10(ratio));
  const xRange = [orders[0], Math.max(orders[0] + 1, orders.at(-1))];
  const width = 1080;
  const height = 560;
  const yRange = paddedRange(logRatios, 0.12, true);
  const frame = chartFrame({
    width,
    height,
    title: "WCAWE 上三角矩阵 U 的对角元比",
    subtitle: `第 ${orders.at(-1)} 阶的最大/最小对角元模之比为 ${diagonalRatios.at(-1).toPrecision(4)}`,
    xLabel: "展开阶数",
    yLabel: "log10(最大/最小对角元模)",
    xRange,
    yRange,
    yFormat: (value) => value.toFixed(1),
  });
  let svg = frame.svg;
  svg += `<path d="${linePath(orders, logRatios, frame.plot, xRange, yRange)}" fill="none" stroke="#2A9D8F" stroke-width="2.5"/>\n`;
  for (let index = 0; index < orders.length; ++index) {
    const x = frame.plot.x + ((orders[index] - xRange[0]) / (xRange[1] - xRange[0])) * frame.plot.w;
    const y = frame.plot.y + frame.plot.h - ((logRatios[index] - yRange[0]) / (yRange[1] - yRange[0])) * frame.plot.h;
    svg += `<circle cx="${x}" cy="${y}" r="3.5" fill="#2A9D8F"/>\n`;
  }
  svg += `</svg>\n`;
  writeSvg("wcawe_basis_condition.svg", svg);
}

{
  const projectImport = Number(timing.phases[0].elapsed_s);
  const offline = Number(timing.offline_build_s);
  const online = Number(timing.online_sweep_s);
  const resultExport = Number(timing.phases[2].elapsed_s);
  const labels = ["工程导入", "离线建模", "在线 101 点扫频", "结果导出"];
  const values = [projectImport, offline, online, resultExport];
  const colors = ["#6C757D", "#2867B2", "#2A9D8F", "#E9A03B"];
  const width = 1080;
  const height = 560;
  const plot = { x: 92, y: 90, w: width - 142, h: height - 170 };
  const maxValue = Math.max(...values) * 1.18;
  let svg = `<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}">\n`;
  svg += `<rect width="100%" height="100%" fill="#ffffff"/><text x="${width / 2}" y="36" text-anchor="middle" font-family="Microsoft YaHei, SimHei, Arial" font-size="22" font-weight="700" fill="#17365D">WCAWE 求解阶段耗时分解</text>\n`;
  svg += `<text x="${width / 2}" y="61" text-anchor="middle" font-family="Microsoft YaHei, Arial" font-size="12" fill="#5C6773">总耗时 44.82 s，在线 101 点扫频仅 0.048 s</text>\n`;
  for (const tick of ticks(0, maxValue, 6)) {
    const y = plot.y + plot.h - (tick / maxValue) * plot.h;
    svg += `<line x1="${plot.x}" y1="${y}" x2="${plot.x + plot.w}" y2="${y}" stroke="#E8ECF1"/><text x="${plot.x - 10}" y="${y + 4}" text-anchor="end" font-family="Microsoft YaHei, Arial" font-size="12">${tick.toFixed(0)}</text>\n`;
  }
  const slot = plot.w / labels.length;
  const barWidth = slot * 0.54;
  for (let index = 0; index < labels.length; ++index) {
    const barHeight = Math.max((values[index] / maxValue) * plot.h, values[index] > 0 ? 2 : 0);
    const x = plot.x + index * slot + (slot - barWidth) / 2;
    const y = plot.y + plot.h - barHeight;
    svg += `<rect x="${x}" y="${y}" width="${barWidth}" height="${barHeight}" fill="${colors[index]}" rx="3"/>\n`;
    svg += `<text x="${x + barWidth / 2}" y="${Math.max(y - 9, 82)}" text-anchor="middle" font-family="Microsoft YaHei, Arial" font-size="13" font-weight="700" fill="#263238">${values[index] < 1 ? values[index].toFixed(3) : values[index].toFixed(2)} s</text>\n`;
    svg += `<text x="${x + barWidth / 2}" y="${plot.y + plot.h + 28}" text-anchor="middle" font-family="Microsoft YaHei, Arial" font-size="13" fill="#263238">${labels[index]}</text>\n`;
  }
  svg += `<text transform="translate(25,${plot.y + plot.h / 2}) rotate(-90)" text-anchor="middle" font-family="Microsoft YaHei, Arial" font-size="13">时间 (s)</text></svg>\n`;
  writeSvg("wcawe_timing_breakdown.svg", svg);
}

const summary = {
  frequency_start_ghz: frequency[0],
  frequency_stop_ghz: frequency.at(-1),
  frequency_points: frequency.length,
  max_abs_s11_magnitude_error: Math.max(...s11Error),
  mean_abs_s11_magnitude_error: mean(s11Error),
  rmse_s11_magnitude_error: rmse(s11Error),
  max_abs_s21_magnitude_error: Math.max(...s21Error),
  mean_abs_s21_magnitude_error: mean(s21Error),
  rmse_s21_magnitude_error: rmse(s21Error),
  requested_order: diagnostics.requested_order,
  rom_dimension: diagnostics.rom_dimension,
  wcawe_u_diagonal_ratio_at_final_order: Number(condition.at(-1).u_diagonal_ratio),
  basis_orthogonality_error: diagnostics.basis_orthogonality_error,
  basis_relation_residual: diagnostics.wcawe_basis_relation_residual_max
    ?? diagnostics.wcawe_moment_reconstruction_error,
  recurrence_residual_max: diagnostics.wcawe_recurrence_residual_max,
  offline_build_s: timing.offline_build_s,
  online_sweep_s: timing.online_sweep_s,
  total_elapsed_s: timing.total_elapsed_s,
  peak_memory_mb: timing.peak_memory_mb,
  symbolic_analysis_count: timing.symbolic_analysis_count,
  numeric_factorization_count: timing.numeric_factorization_count,
  factorized_rhs_solve_count: timing.factorized_rhs_solve_count,
};
fs.writeFileSync(path.join(outputDir, "summary.json"), `${JSON.stringify(summary, null, 2)}\n`, "utf8");
console.log(`Wrote WCAWE project assets to ${outputDir}`);
