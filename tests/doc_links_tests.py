"""Exercise the link conventions used in BP-FEM's repository handbook."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from check_doc_links import audit


class HandbookTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.docs = self.root / "docs"
        self.docs.mkdir()
        (self.docs / "用法.md").write_text(
            "# 开始\n\n## 运行 **Direct**\n\n## 运行 **Direct**\n", encoding="utf8")
        (self.root / "code.cpp").write_text("a\nb\n", encoding="utf8")
        self.index = self.root / "README.md"

    def problems(self, value):
        self.index.write_text(value, encoding="utf8")
        return audit(self.root)[1]

    def test_existing_and_ignored(self):
        self.assertFalse(self.problems(
            "# 标题\n[页](docs/用法.md#运行-direct) [重复](docs/用法.md#运行-direct-1)\n"
            "[自己](#标题) [源](code.cpp#L1-L2) [编码](docs/%E7%94%A8%E6%B3%95.md)\n"
            "[链接](https://example.com/) \x60[例](x)\x60\n~~~text\n[x](bad)\n~~~\n"
            "$[A](x)$\n$$\n[y](z)\n$$\n"))

    def test_stale_file_anchor_and_line(self):
        errors = self.problems("# 导引\n[错](lost.md) [旧](docs/用法.md#missing)\n"
                               "[超长](code.cpp#L3) [倒序](code.cpp#L2-L1)\n")
        self.assertEqual(len(errors), 4)
        self.assertIn("README.md:2", str(errors))

    def test_case_and_absolute_paths(self):
        self.assertEqual(len(self.problems(
            "[大小写](Docs/用法.md) [盘符](C:/private/x) [越界](../outside.md)\n")), 3)

    def test_untracked_evidence_is_optional_and_visible(self):
        self.index.write_text("[archive](tmp/evidence.json)", encoding="utf8")
        skipped = []
        self.assertEqual(audit(self.root, skipped=skipped), (0, []))
        self.assertEqual(len(skipped), 1)
        self.assertEqual(len(audit(self.root, archives=True)[1]), 1)

    def test_relative_image_and_angle(self):
        (self.docs / "test file.png").write_bytes(b"")
        self.assertFalse(self.problems("![示意](<docs/test file.png>)\n"))
        self.assertEqual(len(self.problems("![缺图](<docs/test   file.png>)\n")), 1)


if __name__ == "__main__":
    unittest.main()
