"""在临时目录用合成输入验证命令行。无需安装依赖或外部资料。"""
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


CODE = Path(__file__).resolve().parents[2]
ENTRY = CODE / "scripts/workspace.py"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def snapshot(folder):
    return {p.relative_to(folder): (digest(p), p.stat().st_mtime_ns) if p.is_file() else None
            for p in folder.rglob("*")}


class WorkspaceTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name).resolve()
        self.entry = self.copy_tools(self.base / "trusted")
        self.root = self.base / "项目 甲"
        self.home = self.root / "TFE-Direct/项目管理"
        self.registry = self.home / "登记"
        self.index = self.home / "索引/catalog.json"
        self.page = self.home / "项目总览.html"

    def cli(self, command, *args, entry=None, root=True, ok=True):
        flags = ["--root", str(self.root)] if root else []
        result = subprocess.run(
            [sys.executable, "-B", "-X", "utf8", str(entry or self.entry), command, *flags, *args],
            cwd=self.base, input="", capture_output=True, encoding="utf-8", timeout=30)
        self.assertNotIn("Traceback", result.stderr)
        self.assertEqual(result.returncode == 0, ok, result.stdout + result.stderr)
        return result.stdout + result.stderr

    def copy_tools(self, repo):
        (repo / "scripts").mkdir(parents=True)
        shutil.copy(ENTRY, repo / "scripts")
        shutil.copytree(CODE / "tools/workspace", repo / "tools/workspace",
                        ignore=shutil.ignore_patterns("__pycache__", "test_*", "transfer.py"))
        return repo / "scripts/workspace.py"

    def fixture(self):
        self.cli("init")
        p = self.root / "benchmark"
        self.project = p / "m.aedt"
        self.mesh = p / "m.ngmesh"
        self.pair = p / "m.txt"
        self.ref = p / "模态.s2p"
        self.project.write_bytes(b"test\r\n\x00\x80")
        self.mesh.write_bytes(
            b"body_id 0 body_name air\nbody_id 1 body_name BACKGROUND\n"
            b"veid 1 body_id 1 nv 4 vert_ids 1 2 3 4\nveid 2 body_id 0 nv 4 vert_ids 4 5 6 7\n")
        self.pair.write_text(
            f"format=bp-fem-input-pairing-1\naedt_sha256={digest(self.project)}\n"
            f"mesh_sha256={digest(self.mesh)}\nstart_hz=1e9\nend_hz=2e9\n"
            "port_line.1=a\nport_line.2=b\n", encoding="utf8")
        self.ref.write_text("# GHz S RI R 50\n1 1 0 0 0 0 0 1 0\n2 1 0 0 0 0 0 1 0\n", encoding="utf8")
        self.registration = [
            "--model", "模型A", "--stem", "DEMO", "--basis", "0", "--ref-type", "Fast",
            "--project", "benchmark/m.aedt", "--mesh", str(self.mesh), "--pair", "benchmark/m.txt",
            "--ref", "benchmark/模态.s2p", "--origin", "</script><script>unsafe()</script>"]
        self.experiment = ["--title", "复核 01", "--cases", "DEMO-1-F2"]
        self.registered = self.registry / "新增算例/DEMO-1-F2.json"

    def test_empty_workspace_is_ready_offline_and_doctor_is_read_only(self):
        self.cli("doctor", ok=False)
        self.assertFalse(self.root.exists())
        self.cli("init")
        for name in ["登记/cases.csv", "登记/experiments.csv", "使用说明.md", "刷新总览.cmd",
                     "登记算例.cmd", "新建实验.cmd", "项目总览.html", "索引/catalog.json"]:
            self.assertTrue((self.home / name).is_file(), name)
        self.assertTrue((self.root / "benchmark").is_dir())
        for name in ["登记/新增算例", "实验"]:
            self.assertTrue((self.home / name).is_dir())
        before = snapshot(self.root)
        self.cli("doctor")
        self.cli("init")
        self.assertEqual(before, snapshot(self.root))
        self.cli("refresh")
        data = json.loads(self.index.read_bytes())
        self.assertEqual((data["cases"], data["experiments"], data["runs"]), ([], [], []))
        self.assertEqual(Path(data["root"]), self.root)
        self.cli("new", ok=False)

    def test_clone_location_and_explicit_root(self):
        outside = self.copy_tools(self.base / "clone")
        self.cli("init", entry=outside, root=False, ok=False)
        self.assertFalse((self.base / "benchmark").exists())
        inside = self.copy_tools(self.root / "TFE-Direct/bp_filter")
        self.cli("init", entry=inside, root=False)
        self.cli("doctor", entry=inside, root=False)
        marker = snapshot(self.root)
        self.root = self.base / "another"
        self.cli("init", entry=inside)
        self.assertTrue((self.root / "TFE-Direct/项目管理/项目总览.html").is_file())
        self.assertEqual(marker, snapshot(self.home.parents[1]))

    def test_incomplete_or_untrusted_legacy_workspace_is_not_overwritten_or_loaded(self):
        scripts = self.home / "维护"
        scripts.mkdir(parents=True)
        (scripts / "manage.py").write_text("open('EXECUTED', 'wb').close()", encoding="ascii")
        self.page.write_bytes(b"private")
        self.registry.mkdir()
        (self.registry / "cases.csv").write_bytes(b"id,model\n")
        before = snapshot(self.base)
        for command in ("doctor", "init", "refresh"):
            self.cli(command, ok=False)
        self.assertEqual(snapshot(self.base), before)

    def test_missing_register_and_modified_page_block_writes(self):
        self.cli("init")
        self.page.write_bytes(b"custom")
        before = snapshot(self.root)
        self.cli("refresh", ok=False)
        self.assertEqual(snapshot(self.root), before)
        (self.registry / "experiments.csv").unlink()
        before = snapshot(self.root)
        for command in ("doctor", "init", "refresh"):
            self.cli(command, ok=False)
        self.assertEqual(snapshot(self.root), before)

    def test_register_experiment_and_refresh_follow_the_same_inputs(self):
        self.fixture()
        original = snapshot(self.root / "benchmark")
        before = snapshot(self.root)
        self.cli("register", *self.registration, "--preview")
        self.assertEqual(before, snapshot(self.root))
        self.cli("register", *self.registration)
        self.assertEqual(json.loads(self.registered.read_bytes())["project"], "benchmark/m.aedt")
        self.cli("register", *self.registration, ok=False)
        before = snapshot(self.root)
        self.cli("new", *self.experiment, "--preview")
        self.assertEqual(before, snapshot(self.root))
        self.cli("new", *self.experiment)
        batch, = (self.home / "实验").iterdir()
        q = json.loads((batch / "experiment.json").read_bytes())
        self.assertEqual(q["cases"][0]["active"], "1")
        self.assertEqual(q["cases"][0]["ref_sha"], digest(self.ref))
        self.assertEqual(q["id"], batch.name)
        self.cli("new", *self.experiment)
        self.assertEqual(len(list((self.home / "实验").iterdir())), 2)
        output = batch / "runs/s_matrix.csv"
        output.write_bytes(b"test")
        (batch / "runs/run.json").write_text(json.dumps(dict(
            status="ok", s_output="matrix", sweep=[{"freq_hz": 1e9}, {"freq_hz": 2e9}],
            inputs=dict(mesh_sha256=digest(self.mesh), aedt_sha256=digest(self.project)),
            input_pairing=dict(manifest_sha256=digest(self.pair)), outputs=dict(s_matrix_sha256=digest(output)))),
            encoding="utf8")
        self.cli("refresh")
        self.cli("doctor")
        data = json.loads(self.index.read_bytes())
        self.assertEqual(len(data["experiments"]), 2)
        self.assertEqual(sum(x["records"] for x in data["experiments"]), 1)
        self.assertEqual(data["runs"][0]["check"], "摘要相同")
        self.assertEqual(data["runs"][0]["candidates"], "DEMO-1-F2")
        self.assertFalse(data["runs"][0]["bound"])
        self.assertEqual(data["cases"][0]["state"], "文件相符")
        page = self.page.read_text("utf8")
        self.assertNotIn("<script>unsafe()", page)
        self.assertEqual(json.loads(re.search(r'<script id="payload" type="application/json">(.*?)</script>', page)[1]),
                         data)
        self.assertEqual(snapshot(self.root / "benchmark"), original)
        output.write_bytes(b"replaced")
        self.cli("refresh")
        self.assertEqual(json.loads(self.index.read_bytes())["runs"][0]["check"], "摘要不符")
        self.cli("doctor", ok=False)

    def test_registration_rejects_bad_inputs_and_escape(self):
        self.fixture()
        self.cli("register", *self.registration, "--mesh", "../m.ngmesh", ok=False)
        outside = self.base / "other.aedt"
        outside.write_bytes(self.project.read_bytes())
        self.cli("register", *self.registration, "--project", str(outside), ok=False)
        self.ref.write_bytes(b"# GHz S RI R 50\n1 0 0 0 0\n")
        self.cli("register", *self.registration, ok=False)
        self.assertFalse(self.registered.exists())

    def test_changed_input_blocks_experiment_and_diagnoses_current_bytes(self):
        self.fixture()
        self.cli("register", *self.registration)
        self.cli("new", *self.experiment, "--title", "../other", ok=False)
        self.project.write_bytes(b"changed")
        self.cli("doctor", ok=False)
        self.cli("new", *self.experiment, ok=False)
        self.assertFalse(list((self.home / "实验").iterdir()))
        self.cli("refresh")
        self.assertEqual(json.loads(self.index.read_bytes())["cases"][0]["state"], "需复查")

    def assert_loss_protected(self, source):
        self.cli("refresh")
        before = snapshot(self.home / "索引")
        original = digest(self.page)
        source.rename(self.base / "missing")
        self.cli("doctor", ok=False)
        self.cli("refresh", ok=False)
        self.assertEqual(snapshot(self.home / "索引"), before)
        self.assertEqual(digest(self.page), original)

    def test_removed_case_is_not_an_empty_library(self):
        self.fixture()
        self.cli("register", *self.registration)
        self.assert_loss_protected(self.registered)
        self.cli("register", *self.registration, "--stem", "OTHER")
        self.cli("doctor", ok=False)
        self.cli("refresh", ok=False)
        self.cli("refresh", "--accept-removed")
        self.cli("doctor")

    def test_removed_experiment_does_not_disappear_on_refresh(self):
        self.fixture()
        self.cli("register", *self.registration)
        self.cli("new", *self.experiment)
        batch, = (self.home / "实验").iterdir()
        self.assert_loss_protected(batch)
        self.cli("new", *self.experiment, "--title", "另一个实验")
        self.cli("doctor", ok=False)

    def test_missing_run_is_detected_even_if_a_different_run_exists(self):
        self.fixture()
        self.cli("register", *self.registration)
        self.cli("new", *self.experiment)
        batch, = (self.home / "实验").iterdir()
        (batch / "runs/r1").mkdir()
        run = batch / "runs/r1/run.json"
        run.write_bytes(b'{"status":"fatal"}')
        self.assert_loss_protected(run)
        (batch / "runs/r2").mkdir()
        (batch / "runs/r2/run.json").write_bytes(b'{"status":"fatal"}')
        self.cli("doctor", ok=False)
        self.cli("refresh", ok=False)

    def test_root_symlink_cannot_redirect_writes(self):
        self.root.mkdir()
        dest = self.base / "elsewhere"
        dest.mkdir()
        link = self.root / "TFE-Direct"
        if os.name == "nt":
            ret = subprocess.run(["cmd.exe", "/d", "/c", "mklink", "/j", link.name, str(dest)],
                                 cwd=self.root, capture_output=True)
            if ret.returncode:
                self.skipTest("系统无法在临时目录创建测试联接 " + repr(ret.stderr))
        else:
            link.symlink_to(dest, target_is_directory=True)
        self.cli("init", ok=False)
        self.root = link
        self.cli("init", ok=False)
        self.root = link / "nested"
        self.cli("init", ok=False)
        self.assertFalse(list(dest.iterdir()))

    def test_move_updates_only_trusted_launchers_and_regenerates_paths(self):
        outside = self.copy_tools(self.base / "外置 clone")
        self.cli("init", entry=outside)
        old = self.root
        self.root = self.base / "迁移目标"
        shutil.copytree(old, self.root)
        current = self.copy_tools(self.root / "TFE-Direct/bp_filter")
        before = snapshot(old)
        self.cli("doctor", entry=current, ok=False)
        self.cli("init", entry=current)
        self.cli("refresh", entry=current)
        self.cli("doctor", entry=current)
        moved = self.root / "TFE-Direct/项目管理"
        self.assertEqual(Path(json.loads((moved / "索引/catalog.json").read_bytes())["root"]), self.root)
        self.assertEqual(before, snapshot(old))

    def test_history_is_data_only_and_missing_migrated_files_do_not_fall_back(self):
        self.cli("init")
        (self.home / "workspace.json").unlink()
        scripts = self.home / "维护"
        scripts.mkdir()
        (scripts / "manage.py").write_text("open('EXECUTED', 'wb').close()", encoding="ascii")
        storage = self.home / "外部依赖/source"
        storage.mkdir(parents=True)
        item = storage / "item.csv"
        item.write_bytes(b"test")
        manifest = self.root / "TFE-Direct/manifest.csv"
        manifest.write_text(
            "absolute_path,bytes,sha256\n"
            f"/prior/TFE-Direct/file,4,{digest(item)}\n"
            f"/prior/elsewhere/source/item.csv,4,{digest(item)}\n", encoding="utf8")
        descriptor = dict(format="bp-fem-history-1", required=["TFE-Direct/manifest.csv"],
                          digests={"TFE-Direct/manifest.csv": digest(manifest)}, conflicts=[],
                          external=dict(manifest="TFE-Direct/manifest.csv", folder="source", count=1))
        (scripts / "history.json").write_text(json.dumps(descriptor), encoding="utf8")
        before = snapshot(self.base)
        self.cli("doctor")
        self.cli("refresh", ok=False)
        self.cli("init", ok=False)
        self.assertEqual(before, snapshot(self.base))
        item.write_bytes(b"fake")
        self.cli("doctor", ok=False)
        item.unlink()
        self.cli("doctor", ok=False)
        storage.rmdir()
        self.cli("doctor", ok=False)

    @unittest.skipUnless(os.name == "nt", "Windows 启动器")
    def test_windows_launcher_uses_its_own_root_and_the_trusted_clone(self):
        self.cli("init")
        (self.root / "benchmark/run.json").write_bytes(b'{"status":"fatal"}')
        launcher = self.home / "刷新总览.cmd"
        result = subprocess.run(["cmd.exe", "/d", "/c", str(launcher)], cwd=self.base,
                                capture_output=True, input=b"\r\n", timeout=30)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(json.loads(self.index.read_bytes())["runs"][0]["status"], "fatal")


if __name__ == "__main__":
    unittest.main(verbosity=2)
