"""Offline check of inline Markdown links used in README and docs (no network)."""
from pathlib import Path
import argparse
import re
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]
LINK = re.compile(r"\[[^\]\n]*\]\((?:<([^>\n]+)>|([^\s()]+))(?:\s+['\"][^'\"]*['\"])?\)")
FENCE = re.compile(r"^\s*(\x60{3,}|~{3,}|\$\$)\s*(.*)")
INLINE = re.compile(r"(\x60+).*?\1|(?<!\\)\$[^$]*\$")
HEADING = re.compile(r"^#{1,6}\s+(.+?)\s*#*\s*$")


def scan(path):
    anchors, links = set(), []
    fence = None
    for index, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
        if fence:
            if line.strip().rstrip(fence[0]) == "" and line.strip().startswith(fence):
                fence = None
            continue
        marker = FENCE.match(line)
        if marker:
            if marker[1] != "$$" or not marker[2].rstrip().endswith("$$"):
                fence = marker[1]
            continue
        heading = HEADING.match(line)
        if heading:
            slug = re.sub(r"[^\w -]", "", heading[1].lower()).replace(" ", "-")
            unique, i = slug, 1
            while unique in anchors:
                unique, i = f"{slug}-{i}", i+1
            anchors.add(unique)
        for match in LINK.finditer(INLINE.sub("", line)):
            href = match[1] or match[2]
            if not re.match(r"(?:https?://|mailto:)", href, re.I):
                links.append((index, href))
    return anchors, links


def audit(root, archives=False, skipped=None):
    root = root.resolve()
    pages = [root / "README.md", *(root / "docs").rglob("*.md")]
    if (root / "AGENTS.md").is_file():
        pages.append(root / "AGENTS.md")
    contents = {p: scan(p) for p in sorted(pages)}
    names, lengths = {}, {}
    errors, count = [], 0
    for page, (_, links) in contents.items():
        for number, href in links:
            count += 1
            file, _, anchor = href.partition("#")
            file = unquote(file.split("?")[0])
            anchor = unquote(anchor)
            prefix = f"{page.relative_to(root).as_posix()}:{number}: {href}"
            if file.startswith(("/", "\\")) or re.match(r"^[a-zA-Z]:", file):
                errors.append(prefix + " (absolute path)")
                continue
            target = page.parent / file if file else page
            # Historical lab records link to the sibling benchmark library
            # or to byte-preserved logs in tmp. A clean checkout lacks both.
            resolved = target.resolve()
            if (resolved.is_relative_to(root / "tmp") or
                    resolved.is_relative_to(root.parent.parent / "benchmark")):
                if not archives:
                    if skipped is not None:
                        skipped.append(prefix)
                    count -= 1
                elif not resolved.exists():
                    errors.append(prefix + " (missing local archive)")
                elif resolved.is_file() and (m := re.fullmatch(r"L(\d+)", anchor)):
                    if not 1 <= int(m[1]) <= len(resolved.read_bytes().splitlines()):
                        errors.append(prefix + " (invalid archive line)")
                continue
            # Check component spelling even on a case-insensitive checkout.
            base = root
            for element in target.relative_to(root).parts:
                if element == "..":
                    base = base.parent
                else:
                    if not base.is_relative_to(root) or not base.is_dir():
                        break
                    if base not in names:
                        names[base] = {p.name for p in base.iterdir()}
                    if element not in names[base]:
                        break
                    base /= element
            else:
                if base.exists() and base.resolve().is_relative_to(root):
                    if anchor and base in contents and anchor not in contents[base][0]:
                        errors.append(prefix + " (missing heading)")
                    elif base.is_file() and (match := re.fullmatch(r"L(\d+)(?:-L(\d+))?", anchor)):
                        if base not in lengths:
                            lengths[base] = len(base.read_bytes().splitlines())
                        if not 1 <= int(match[1]) <= int(match[2] or match[1]) <= lengths[base]:
                            errors.append(prefix + " (invalid line range)")
                    continue
            errors.append(prefix + " (missing, outside repository or wrong case)")
    return count, errors


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--with-archives", action="store_true", help="also require local lab evidence")
    skipped = []
    total, issues = audit(ROOT, parser.parse_args().with_archives, skipped)
    if skipped:
        print(f"Skipped {len(skipped)} local archive links (use --with-archives to verify)")
    for issue in issues:
        print(issue)
    print(f"Checked {total} local inline links, {len(issues)} errors")
    raise SystemExit(int(bool(issues)))
