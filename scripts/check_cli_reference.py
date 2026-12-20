"""Check BP-FEM option names against CLI help and the reference tables."""
import argparse
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
OPTION = r"--?[A-Za-z][A-Za-z0-9_-]*"


def audit(parser_source, help_text, reference):
    # Track the parser's literal comparisons, not names in examples or errors.
    # Revisit this convention if the parser switches to a registration table.
    code = re.sub(r"//[^\n]*|/\*.*?\*/", "", parser_source, flags=re.S)
    parsed = set(re.findall(rf'\barg\s*==\s*"({OPTION})"', code))
    if not parsed:
        return 0, ["No options found in parser. Check the source paths and comparison syntax."]
    advertised = set(re.findall(rf"(?<![\w-]){OPTION}", help_text))
    # Only the first cell of a reference row declares an option.
    tables = re.sub(r"^ *(\x60{3,}|~{3,}).*?^ *\1 *$", "", reference, flags=re.M | re.S)
    documented = set(re.findall(rf"^ *\| *`({OPTION})` *\|", tables, flags=re.M))
    errors = []
    for name, found in [("help", advertised), ("reference", documented)]:
        errors.extend(f"{name} missing: {opt}" for opt in sorted(parsed - found))
        errors.extend(f"{name} unrecognized: {opt}" for opt in sorted(found - parsed))
    return len(parsed), errors


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, help="check live --help instead of CommandLineHelp.cpp")
    exe = parser.parse_args().exe
    app = ROOT / "src" / "app"
    code = "\n".join(p.read_text(encoding="utf-8-sig") for p in sorted(app.glob("CommandLine*.cpp")))
    reference = (ROOT / "docs" / "cli-reference.md").read_text(encoding="utf-8-sig")
    if exe:
        help_text = subprocess.check_output([str(exe.resolve(strict=True)), "--help"],
                                            encoding="utf-8", timeout=30)
    else:
        help_text = (app / "CommandLineHelp.cpp").read_text(encoding="utf-8-sig")
    count, issues = audit(code, help_text, reference)
    for issue in issues:
        print(issue)
    print(f"Checked {count} CLI option names, {len(issues)} errors")
    raise SystemExit(int(bool(issues)))
