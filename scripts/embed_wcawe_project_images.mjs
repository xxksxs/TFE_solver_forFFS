import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const workDir = path.join(root, "tmp", "wcawe_project_intro");
const templatePath = path.join(workDir, "WCAWE项目说明.template.md");
const outputPath = path.join(workDir, "WCAWE项目说明.md");

const imagePattern = /!\[([^\]]*)\]\(([^)]+\.png)\)/g;
const template = fs.readFileSync(templatePath, "utf8");
const embedded = template.replace(imagePattern, (_, alt, fileName) => {
  const pngPath = path.join(workDir, fileName);
  const payload = fs.readFileSync(pngPath).toString("base64");
  return `![${alt}](data:image/png;base64,${payload})`;
});

fs.writeFileSync(outputPath, embedded, "utf8");
console.log(`Wrote ${outputPath}`);
