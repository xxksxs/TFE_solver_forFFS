"""Exercise the transfer CLI only against throwaway projects and local Git repos."""

import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
import warnings
import zipfile


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "workspace_transfer.py"
CODE = "TFE-Direct/bp_filter"
MANAGER = "TFE-Direct/项目管理"
DATA = "benchmark/有 空格/原样.aedt"
PAYLOAD = bytes(range(256)) + b"\r\n\x00\xff"


def write(path, data=PAYLOAD):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def git(path, *args):
    result = subprocess.run(
        ["git", "-C", path, "-c", "user.name=Test", "-c", "user.email=test@example.invalid",
         "-c", "commit.gpgsign=false", "-c", "core.autocrlf=false", *args],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True,
    )
    return result.stdout.strip().decode("utf-8")


class WorkspaceTransferTests(unittest.TestCase):
    script = SCRIPT

    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="transfer-test-")
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        self.root = self.base / "旧 工作区"
        self.new = self.base / "迁移 目标"
        self.archive = self.base / "私有 包.zip"
        self.repo = self.root / CODE
        self.repo.mkdir(parents=True)
        git(self.repo, "init", "-q", "-b", "main")
        write(self.repo / ".gitignore", b"/tmp/\n/result/\n/build*/\n/.venv/\n")
        write(self.repo / "src/main.cpp", b"int main() {}\n")
        git(self.repo, "add", ".")
        git(self.repo, "commit", "-qm", "fixture")
        self.head = git(self.repo, "rev-parse", "HEAD")
        write(self.root / DATA)
        write(self.repo / "result/output.csv")
        write(self.repo / "tmp/history/src.cpp")
        write(self.repo / "tmp/history/.git/config", b"private")
        write(self.repo / "build_extra/generated.exe")
        write(self.repo / "build/generated.exe")
        write(self.repo / ".venv/pyvenv.cfg")
        write(self.root / "example/legacy.cpp", b"historical copy")
        write(self.root / "example/.git/config", b"private")
        write(self.root / "TFE-Direct/项目管理/维护/tools.py", b"raise SystemExit(1)")
        self.prepare_manager()
        write(self.root / "TFE-Direct/.agents/skills/helper/SKILL.md")
        write(self.root / "TFE-Direct/论文/~$draft.docx")
        write(self.root / "TFE-Direct/.env", b"private")
        write(self.root / "TFE-Direct/.ssh/id_rsa", b"private")
        (self.root / "benchmark/空目录").mkdir()

    def prepare_manager(self):
        home = self.root / MANAGER
        for name in ("登记/cases.csv", "登记/experiments.csv"):
            write(home / name, b"header\n")
        for name in ("索引", "实验"):
            (home / name).mkdir()
        write(home / "维护/history.json",
              b'{"format":"bp-fem-history-1","required":["example/legacy.cpp"]}')

    def cli(self, command, *args, ok=True, bundle=None):
        self.assertTrue(self.script.is_file(), "missing workspace transfer CLI")
        proc = subprocess.run(
            [sys.executable, "-B", "-X", "utf8", self.script, command,
             "--bundle", bundle or self.archive, *args],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, encoding="utf-8",
        )
        self.assertEqual(proc.returncode, 0 if ok else 1, (proc.stdout, proc.stderr))
        report = json.loads(proc.stdout)
        self.assertIs(report["ok"], ok)
        return report

    def backup(self, *args, **kwargs):
        return self.cli("backup", "--root", self.root, *args, **kwargs)

    def restore(self, *args, **kwargs):
        return self.cli("restore", "--root", self.new, *args, **kwargs)

    def test_private_data_round_trip_with_exact_clone_and_external(self):
        source = self.base / "外地材料"
        write(source / "records/one.txt")
        report = self.backup("--external-name", "资料", "--external", source)
        digest = hashlib.sha256(self.archive.read_bytes()).hexdigest()
        self.assertEqual(report["sha256"], digest)
        self.assertEqual(report["head"], self.head)
        self.assertEqual(report["files"], 10)
        self.assertTrue(report["skipped"])
        self.assertEqual(self.cli("verify", "--sha256", digest.upper())["files"], 10)
        with zipfile.ZipFile(self.archive) as zip_file:
            self.assertFalse(any(".git" in n.split("/") for n in zip_file.namelist()))
            self.assertNotIn("data/" + CODE + "/src/main.cpp", zip_file.namelist())
            manifest = json.loads(zip_file.read("manifest.json"))
            entry = next(f for f in manifest["files"] if f["path"] == DATA)
            self.assertEqual(entry["sha256"], hashlib.sha256(PAYLOAD).hexdigest())
            self.assertEqual(entry["size"], len(PAYLOAD))
            self.assertNotIn(str(self.base), str(manifest))
        # A later commit must not silently replace the revision required by this backup.
        write(self.repo / "src/main.cpp", b"different version\n")
        git(self.repo, "commit", "-qam", "later")
        later = git(self.repo, "rev-parse", "main")
        restored = self.restore("--repo", self.repo, "--sha256", digest)
        self.assertTrue(restored["detached"])
        self.assertEqual(restored["origin"], "local_repository")
        self.assertEqual(Path(git(self.new / CODE, "remote", "get-url", "origin")), self.repo)
        self.assertEqual(git(self.repo, "rev-parse", "main"), later)
        self.assertEqual(git(self.new / CODE, "rev-parse", "--abbrev-ref", "HEAD"), "HEAD")
        self.assertEqual(git(self.new / CODE, "rev-parse", "HEAD"), self.head)
        self.assertIn(b"int main()", (self.new / CODE / "src/main.cpp").read_bytes())
        self.assertEqual((self.new / DATA).read_bytes(), PAYLOAD)
        self.assertEqual((self.new / DATA).stat().st_mtime_ns, (self.root / DATA).stat().st_mtime_ns)
        self.assertEqual((self.new / "example/legacy.cpp").read_bytes(), b"historical copy")
        self.assertTrue((self.new / "benchmark/空目录").is_dir())
        for item in ("result/output.csv", "tmp/history/src.cpp"):
            self.assertEqual((self.new / CODE / item).read_bytes(), PAYLOAD)
        for item in ("TFE-Direct/项目管理/外部依赖/资料/records/one.txt",
                     "TFE-Direct/.agents/skills/helper/SKILL.md"):
            self.assertEqual((self.new / item).read_bytes(), PAYLOAD)
        for item in ("example/.git", "TFE-Direct/.ssh", "TFE-Direct/.env",
                     "TFE-Direct/论文/~$draft.docx", CODE + "/build", CODE + "/build_extra",
                     CODE + "/.venv", CODE + "/tmp/history/.git"):
            self.assertFalse((self.new / item).exists(), item)
        self.cli("backup", "--root", self.new, bundle=self.base / "again.zip")

    def test_data_only_and_local_git_bundle(self):
        self.backup("--compression", "0")
        report = self.restore()
        self.assertFalse(report["cloned"])
        self.assertFalse((self.new / CODE / "src/main.cpp").exists())
        self.assertEqual((self.new / DATA).read_bytes(), PAYLOAD)
        pack = self.base / "code.bundle"
        git(self.repo, "bundle", "create", pack, "--all")
        self.new = self.base / "combined"
        result = self.restore("--repo", pack)
        self.assertTrue(result["cloned"])
        self.assertFalse(result["detached"])
        self.assertEqual(result["origin"], "local_bundle")
        self.assertEqual(Path(git(self.new / CODE, "remote", "get-url", "origin")), pack)
        self.assertEqual(git(self.new / CODE, "rev-parse", "--abbrev-ref", "HEAD"), "main")
        self.assertEqual(git(self.new / CODE, "rev-parse", "HEAD"), self.head)

    def test_standalone_workspace_uses_the_script_checkout(self):
        self.script = self.repo / "scripts/workspace_transfer.py"
        self.assertTrue(SCRIPT.is_file(), "missing workspace transfer CLI")
        write(self.script, SCRIPT.read_bytes())
        manager = self.script.with_name("workspace.py")
        write(manager, SCRIPT.with_name("workspace.py").read_bytes())
        shutil.copytree(SCRIPT.parents[1] / "tools/workspace", self.repo / "tools/workspace",
                        ignore=shutil.ignore_patterns("__pycache__"))
        git(self.repo, "add", "scripts", "tools")
        git(self.repo, "commit", "-qm", "tools")
        self.root = self.base / "fresh"
        subprocess.run([sys.executable, "-B", "-X", "utf8", manager, "init", "--root", self.root],
                       check=True, capture_output=True)
        write(self.root / DATA)
        marker = self.root / "TFE-Direct/项目管理/workspace.json"
        original = marker.read_bytes()
        write(marker, b"{}")
        self.backup(ok=False)
        write(marker, b'{"format":"bp-fem-workspace-1","outputs":{"missing":"abc"}}')
        self.backup(ok=False)
        write(marker, b'{"format":"bp-fem-workspace-1","outputs":{}}')
        self.backup(ok=False)
        write(marker, original)
        self.backup(bundle=self.repo / "private.zip", ok=False)
        self.assertFalse((self.repo / "private.zip").exists())
        self.backup()
        result = self.restore("--repo", self.repo)
        self.assertFalse(result["detached"])
        self.assertEqual(result["branch"], "main")
        self.assertEqual(git(self.new / CODE, "rev-parse", "--abbrev-ref", "HEAD"), "main")
        self.assertEqual((self.new / DATA).read_bytes(), PAYLOAD)
        self.assertEqual((self.new / CODE / "scripts/workspace_transfer.py").read_bytes(),
                         self.script.read_bytes())

    def test_declared_external_dependencies_cannot_go_missing_or_be_replaced(self):
        manifest = "example/files.csv"
        content = b"abc"
        digest = hashlib.sha256(content).hexdigest()
        write(self.root / manifest,
              ("absolute_path,bytes,sha256\nold/shared/sample,3," + digest + "\n").encode())
        declaration = {"format": "bp-fem-history-1", "required": [manifest],
                       "external": {"folder": "shared", "manifest": manifest, "count": 1}}
        write(self.root / MANAGER / "维护/history.json", json.dumps(declaration).encode())
        self.backup(ok=False)
        extra = self.base / "independent"
        write(extra / "sample", b"def")
        args = ("--external-name", "shared", "--external", extra)
        self.backup(*args, ok=False)
        self.assertFalse(self.archive.exists())
        write(extra / "sample", content)
        self.backup(*args)
        self.restore("--repo", self.repo)
        self.assertEqual((self.new / MANAGER / "外部依赖/shared/sample").read_bytes(), content)
        self.cli("backup", "--root", self.new, bundle=self.base / "again.zip")

    def test_dirty_or_missing_source_and_external_collisions_fail_before_publication(self):
        self.backup("--external-name", "..", "--external", self.base, ok=False)
        self.backup("--external-name", "a/b", "--external", self.base, ok=False)
        self.backup("--external", self.root, ok=False)
        self.backup("--external-name", "x", "--external", self.repo, ok=False)
        self.backup("--external-name", "x", "--external", self.base / "missing", ok=False)
        write(self.root / "TFE-Direct/项目管理/外部依赖/x/file")
        write(self.base / "extra/file2")
        self.backup("--external-name", "x", "--external", self.base / "extra", ok=False)
        self.backup("--external-name", "X", "--external", self.base / "extra", ok=False)
        self.backup("--external-name", ".git", "--external", self.base / "extra", ok=False)
        self.backup("--external-name", ".env", "--external", self.base / "extra", ok=False)
        write(self.repo / "src/main.cpp", b"uncommitted")
        self.backup(ok=False)
        git(self.repo, "add", "src/main.cpp")
        self.backup(ok=False)
        self.assertFalse(self.archive.exists())

    def test_missing_declarations_or_incomplete_and_unknown_trees_are_rejected(self):
        history = self.root / MANAGER / "维护/history.json"
        history.unlink()
        self.backup(ok=False)
        write(history, b'{"format":"bp-fem-history-1","required":["example/missing"]}')
        self.backup(ok=False)
        write(self.root / "example/missing")
        write(self.root / "other/source")
        self.backup(ok=False)
        (self.root / "other").rename(self.root / "example/other")
        benchmark = self.root / "benchmark"
        benchmark.rename(self.base / "moved")
        self.backup(ok=False)
        (self.base / "moved").rename(benchmark)
        (self.root / MANAGER / "登记/cases.csv").unlink()
        self.backup(ok=False)
        self.assertFalse(self.archive.exists())

    def test_local_clone_cannot_depend_on_another_object_store(self):
        self.backup()
        write(self.repo / ".git/objects/info/alternates", b"../other\n")
        self.restore("--repo", self.repo, ok=False)
        self.assertFalse(self.new.exists())

    def test_refuse_existing_destinations_and_recursive_backup(self):
        self.backup(bundle=self.root / "recursive.zip", ok=False)
        self.assertFalse((self.root / "recursive.zip").exists())
        self.backup()
        old = self.archive.read_bytes()
        self.backup(ok=False)
        self.assertEqual(self.archive.read_bytes(), old)
        self.new.mkdir()
        self.restore(ok=False)
        write(self.new / "existing")
        self.restore(ok=False)
        self.assertEqual((self.new / "existing").read_bytes(), PAYLOAD)

    def test_deep_paths_keep_their_full_names(self):
        nested = "benchmark/" + ("多层 文件/" * 48) + "内容.bin"

        def extended(path):
            return Path("\\\\?\\" + str(path)) if os.name == "nt" else path

        try:
            write(extended(self.root / nested))
            self.backup()
            self.restore()
            self.assertEqual(extended(self.new / nested).read_bytes(), PAYLOAD)
        finally:
            # TemporaryDirectory on older Windows cannot enumerate long children.
            for folder in (self.root, self.new):
                target = extended(folder / nested)
                target.unlink(missing_ok=True)
                for parent in target.parents:
                    if parent == extended(folder / "benchmark"):
                        break
                    if parent.is_dir():
                        parent.rmdir()

    def test_wrong_hash_or_wrong_repository_leaves_no_output(self):
        self.backup()
        self.cli("verify", "--sha256", "1" * 64, ok=False)
        self.restore("--sha256", "1" * 64, ok=False)
        other = self.base / "other"
        other.mkdir()
        git(other, "init", "-q")
        git(other, "commit", "--allow-empty", "-qm", "other")
        self.restore("--repo", other, ok=False)
        self.assertFalse(self.new.exists())

    def test_reject_symlink_or_reparse_sources(self):
        link = self.root / "benchmark/link"
        if os.name == "nt":
            import _winapi
            try:
                _winapi.CreateJunction(str(self.root / "example"), str(link))
            except PermissionError:
                self.skipTest("Windows host prohibits test junctions")
        else:
            link.symlink_to(self.root / "example", target_is_directory=True)
        self.backup(ok=False)
        self.assertFalse(self.archive.exists())
        self.assertTrue((self.root / "example/legacy.cpp").is_file())

    def test_mutated_or_unsafe_archives_never_publish_a_tree(self):
        self.backup()
        with zipfile.ZipFile(self.archive) as original:
            entries = {name: original.read(name) for name in original.namelist()}
        for problem in ("missing", "modified", "bad-index", "wrong-digest", "extra", "duplicate",
                        "link", "reparse", "traversal", "absolute", "drive", "stream", "backslash",
                        "git", "short-git", "reserved", "trailing-dot", "case", "tracked", "secret"):
            with self.subTest(problem=problem):
                faulty = self.base / (problem + ".zip")
                contents = entries.copy()
                member = "data/" + DATA
                extra = None
                if problem == "missing":
                    del contents[member]
                elif problem == "modified":
                    contents[member] = b"x" * len(PAYLOAD)
                elif problem == "bad-index":
                    contents["manifest.json"] += b" "
                elif problem == "wrong-digest":
                    contents["manifest.sha256"] = b"1" * 64 + b"\n"
                elif problem == "extra":
                    contents["data/example/unexpected"] = b"extra"
                elif problem == "duplicate":
                    extra = member
                elif problem in ("link", "reparse"):
                    extra = zipfile.ZipInfo(member)
                    extra.external_attr = (stat.S_IFLNK << 16) if problem == "link" else 0x400
                    del contents[member]
                else:
                    unsafe = {
                        "traversal": "example/../../outside", "absolute": "/outside",
                        "drive": "C:/outside", "stream": "example/file:private",
                        "backslash": "example\\file", "git": "example/.GiT/config",
                        "short-git": CODE + "/GIT~1",
                        "reserved": "example/AUX.txt", "trailing-dot": "example/path.",
                        "case": "example/LEGACY.cpp", "tracked": CODE + "/src/main.cpp",
                        "secret": "example/.env",
                    }[problem]
                    # Recompute the public digest to reach structural validation.
                    index = json.loads(contents["manifest.json"])
                    next(e for e in index["files"] if e["path"] == DATA)["path"] = unsafe
                    raw = json.dumps(index).encode()
                    contents["manifest.json"] = raw
                    contents["manifest.sha256"] = hashlib.sha256(raw).hexdigest().encode() + b"\n"
                    contents["data/" + unsafe] = contents.pop(member)
                with zipfile.ZipFile(faulty, "w") as damaged, warnings.catch_warnings():
                    warnings.simplefilter("ignore", UserWarning)
                    for name, value in contents.items():
                        damaged.writestr(name, value)
                    if extra:
                        damaged.writestr(extra, PAYLOAD)
                self.cli("verify", bundle=faulty, ok=False)
                self.restore(bundle=faulty, ok=False)
                self.assertFalse(self.new.exists())
                self.assertFalse((self.base / "outside").exists())


if __name__ == "__main__":
    if not shutil.which("git"):
        print("Git is required for temporary repository fixtures.")
        sys.exit(77)
    unittest.main()
