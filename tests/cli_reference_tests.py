"""Regression cases for the CLI inventory checker, independent of the solver."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from check_cli_reference import audit


PARSER = '''
if (arg == "--help" || arg == "-h") showHelp();
if (arg.rfind("--vf-", 0) == 0) {
    if (arg=="--vf-poles") readPoles();
    else throw Error("--vf-poles needs --sweep vf");
}
// if (arg == "--obsolete") old();
'''
HELP = "Usage: app [-h|--help] [--vf-poles 6] (1-based)"
REFERENCE = """
| 参数 | 说明 |
|---|---|
| `--help` | 查看帮助 |
| `-h` | 兼容写法 |
| `--vf-poles` | 拟合极点数 |
"""


class CliInventoryTests(unittest.TestCase):
    def test_flags_and_aliases_exclude_prefixes_errors_and_comments(self):
        self.assertEqual(audit(PARSER, HELP, REFERENCE), (3, []))

    def test_example_or_incidental_mention_does_not_document_an_option(self):
        incomplete = REFERENCE.replace("| `-h` | 兼容写法 |", "可以用 `-h`。")
        incomplete += "\n```text\n| `-h` | example |\n```\n"
        count, errors = audit(PARSER, HELP, incomplete)
        self.assertEqual(count, 3)
        self.assertEqual(len(errors), 1)
        self.assertIn("-h", errors[0])

    def test_new_and_stale_options_identify_the_affected_surfaces(self):
        _, errors = audit(PARSER, HELP.replace("--vf-poles", "--vf-typo"),
                          REFERENCE + "| `--old` | obsolete |\n")
        self.assertEqual(len(errors), 3)
        for field, option in [("help", "--vf-poles"), ("help", "--vf-typo"), ("reference", "--old")]:
            self.assertTrue(any(field in msg and option in msg for msg in errors), errors)

    def test_unrecognized_parser_cannot_give_a_false_green(self):
        self.assertTrue(audit("", "", "")[1])


if __name__ == "__main__":
    unittest.main()
