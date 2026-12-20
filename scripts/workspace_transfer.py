"""Move private BP-FEM material between machines without putting it in Git.

Only use trusted local backups and code repositories. The manifest detects
corruption, not authorship. Keep the whole ZIP digest separately. The tool
does not encrypt, upload, rewrite or run project files. Close applications
that write to the project while making a snapshot.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import time
import unicodedata
import zipfile
import zlib


SCHEMA = "bp-fem-private-workspace-1"
CODE = "TFE-Direct/bp_filter"
MANAGER = "TFE-Direct/项目管理"
EXTERNAL = MANAGER + "/外部依赖"
WORKSPACE = MANAGER + "/workspace.json"
HISTORY = MANAGER + "/维护/history.json"
MANAGED_V1 = {"刷新总览.cmd", "登记算例.cmd", "新建实验.cmd", "索引/算例清单.csv",
              "索引/实验索引.csv", "索引/运行清单.csv", "索引/catalog.json", "项目总览.html"}
TOP = {"benchmark", "example", "TFE-Direct"}
INDEX = "manifest.json"
CHECKSUM = "manifest.sha256"
MAX_INDEX = 256 * 1024**2
BLOCK = 1024**2
RESERVED = re.compile(r"(?:con|prn|aux|nul|conin\$|conout\$|(?:com|lpt)[0-9¹²³])", re.I)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def local_path(value):
    """Use extended Windows paths for Python I/O, including nested experiment files."""
    name = os.path.abspath(value)
    if os.name == "nt" and not name.startswith("\\\\?\\"):
        name = "\\\\?\\UNC\\" + name[2:] if name.startswith("\\\\") else "\\\\?\\" + name
    return Path(name)


def git_path(path):
    name = str(path)
    if name.startswith("\\\\?\\UNC\\"):
        return "\\\\" + name[8:]
    return name.removeprefix("\\\\?\\")


def check_type(info, path):
    require(not (getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT)
            and (stat.S_ISREG(info.st_mode) or stat.S_ISDIR(info.st_mode)),
            f"Link, reparse point or special file is not allowed: {path}")


def check_local(path, *, new=False):
    for parent in reversed(path.parents):
        check_type(parent.lstat(), parent)
    if new:
        require(not os.path.lexists(path), f"Destination already exists: {path}")
    else:
        check_type(path.lstat(), path)


def key(path):
    return unicodedata.normalize("NFC", path).casefold()


def check_name(name):
    require(isinstance(name, str) and name and name == name.rstrip(" .")
            and not any(c in '<>:"/\\|?*' or ord(c) < 32 for c in name)
            and not RESERVED.fullmatch(name.split(".")[0].rstrip())
            and key(name) not in {".git", "git~1"},
            f"Unsafe or non-portable path component: {name!r}")


def excluded(path):
    """Rules apply equally on input and when checking untrusted member names."""
    name = path.rsplit("/", 1)[-1].casefold()
    if name == ".git":
        return "git_metadata"
    if name in {".ssh", ".aws", ".gnupg", ".azure", ".kube", ".netrc", "_netrc", ".npmrc",
                ".pypirc", ".git-credentials", "credentials", "credentials.json", ".env",
                "id_rsa", "id_dsa", "id_ed25519", "id_ecdsa", "secrets.json", "secrets.toml",
                "token.json", ".docker"} or name.startswith(".env.") or name.endswith(
                    (".key", ".pem", ".p12", ".pfx", ".kdbx", ".ppk", ".jks")):
        return "credential_name"
    if name in {".vs", ".idea", ".vscode", ".codex", ".venv", "__pycache__",
                ".pytest_cache", ".mypy_cache", ".ruff_cache", ".cache",
                ".ds_store", "thumbs.db"} or name.endswith((".pyc", ".pyo")):
        return "settings_or_cache"
    if name.startswith(("~$", ".~lock.")) or name.endswith(".aedt.lock"):
        return "application_lock"
    if path.rpartition("/")[0] == CODE and (
            name in {"build", "out", "cmakefiles", "cmakecache.txt", "testing"}
            or name.startswith(("build_", "cmake-build-"))):
        return "solver_build"
    return None


def git(*args):
    # A private bundle never supplies Git configuration, a remote URL or hook paths.
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    env.update(GIT_CONFIG_NOSYSTEM="1", GIT_CONFIG_GLOBAL=os.devnull,
               GIT_OPTIONAL_LOCKS="0", GIT_TERMINAL_PROMPT="0")
    run = subprocess.run(
        ["git", "-c", "core.hooksPath=" + os.devnull, "-c", "core.fsmonitor=false",
         "-c", "core.longpaths=true", "-c", "protocol.allow=never",
         "-c", "protocol.file.allow=always", *args],
        stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env,
    )
    require(run.returncode == 0, run.stderr.decode("utf-8", "replace").strip() or "Git failed")
    return run.stdout


def tracked_files(repo, head):
    paths = []
    tree = git("-C", git_path(repo), "ls-tree", "-rz", head)
    for record in tree.split(b"\0"):
        if record:
            mode, path = record.split(b"\t", 1)
            require(mode.split()[0] in (b"100644", b"100755"),
                    f"Unsupported Git link or submodule: {path!r}")
            paths.append(CODE + "/" + path.decode("utf-8"))
    return paths


def revision(repo):
    check_local(repo / ".git")
    location = git_path(repo)
    changes = git("-C", location, "status", "--porcelain=v1", "-z", "--untracked-files=normal")
    require(not changes, "Commit or safeguard local solver changes first. Check git status.")
    head = git("-C", location, "rev-parse", "--verify", "HEAD").strip().decode("ascii")
    return head, tracked_files(repo, head)


def clone(repo, target, index):
    check_local(repo)
    location = git_path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    source = git_path(repo)
    if repo.is_dir():
        metadata = repo / ".git" if os.path.lexists(repo / ".git") else repo
        check_local(metadata / "objects")
        for name in ("objects/info/alternates", "objects/info/http-alternates", "shallow"):
            require(not os.path.lexists(metadata / name), f"Incomplete local repository: {name}")
        require(not any((metadata / "objects/pack").glob("*.promisor")),
                "A partial clone is not a self-contained source")
        origin = "local_repository"
        # Some Git for Windows versions start a shell even for --local clones.
        # Export only HEAD and its branch, with no references created at source.
        branch = git("-C", source, "rev-parse", "--symbolic-full-name", "HEAD").strip().decode()
        refs = ["HEAD"] if branch == "HEAD" else ["HEAD", branch]
        source = git_path(target.parent / "source.bundle")
        git("-C", git_path(repo), "bundle", "create", source, *refs)
    else:
        with repo.open("rb") as stream:
            require(stream.readline(32) in (b"# v2 git bundle\n", b"# v3 git bundle\n"),
                    "Expected a local Git repository or Git bundle")
        origin = "local_bundle"
    git("clone", "--quiet", "--no-local", "--no-checkout", "--template=",
        "--", source, location)
    if repo.is_dir():
        git("-C", location, "remote", "set-url", "origin", git_path(repo))
        (target.parent / "source.bundle").unlink()
    require(not os.path.lexists(target / ".git/objects/info/alternates"),
            "Restored clone depends on an external object store")
    head = index["head"]
    require(tracked_files(target, head) == index["tracked"],
            "The supplied repository does not match the recorded tree")
    if git("-C", location, "rev-parse", "HEAD").strip().decode("ascii") == head:
        git("-C", location, "checkout", "--quiet", "HEAD")
    else:
        git("-C", location, "checkout", "--quiet", "--detach", head)
    require(git("-C", location, "rev-parse", "HEAD").strip().decode("ascii") == head,
            "Could not check out the recorded commit")
    branch = git("-C", location, "rev-parse", "--abbrev-ref", "HEAD").strip().decode("utf-8")
    return {"branch": branch, "detached": branch == "HEAD", "origin": origin}


def source_layout(root):
    check_local(root)
    for name in ("benchmark", "TFE-Direct"):
        check_local(root / name)
        require((root / name).is_dir(), f"Missing workspace directory: {name}")
    modern = os.path.lexists(root / WORKSPACE)
    require(modern != os.path.lexists(root / HISTORY), "Expected exactly one workspace declaration")
    if not modern:
        require((root / "example").is_dir(), "Missing example directory or valid workspace.json")
    repo = root / CODE
    if modern and not os.path.lexists(repo):
        repo = local_path(Path(__file__).absolute().parents[1])
    return repo


def check_manager(index, read):
    files = {entry["path"]: entry["size"] for entry in index["files"]}
    dirs = set(index["directories"])
    modern = WORKSPACE in files
    require(modern != (HISTORY in files), "Expected exactly one workspace declaration")
    marker = WORKSPACE if modern else HISTORY
    require(files[marker] <= 4 * 1024**2, "Oversized workspace declaration")
    declaration = json.loads(read(marker).decode("utf-8-sig"))
    folders = [MANAGER + "/索引", MANAGER + "/实验"]
    required = [MANAGER + "/登记/cases.csv", MANAGER + "/登记/experiments.csv"]
    if modern:
        require(declaration["format"] == "bp-fem-workspace-1"
                and isinstance(declaration["outputs"], dict)
                and set(declaration["outputs"]) == MANAGED_V1, "Incomplete workspace declaration")
        folders.append(MANAGER + "/登记/新增算例")
        required.extend(MANAGER + "/" + path for path in declaration["outputs"])
    else:
        require(declaration["format"] == "bp-fem-history-1"
                and isinstance(declaration["required"], list) and declaration["required"],
                "Incomplete history declaration")
        folders.extend(("example", CODE))
        required.extend(declaration["required"])
    known = set(files).union(index["tracked"])
    for path in folders:
        require(path in dirs, f"Missing workspace directory: {path}")
    for path in required:
        require(path.replace("\\", "/") in known, f"Missing declared file: {path}")
    # Bind external entries by their portable suffix. Never open an absolute
    # source path from a private manifest or fall back to the previous machine.
    expected = {}
    if not modern and declaration.get("external"):
        spec = declaration["external"]
        alias = spec["folder"]
        check_name(alias)
        manifest = spec["manifest"].replace("\\", "/")
        require(manifest in files and files[manifest] <= MAX_INDEX, "Missing external manifest")
        text = read(manifest).decode("utf-8-sig")
        for row in csv.DictReader(io.StringIO(text, newline="")):
            _, found, suffix = row["absolute_path"].replace("\\", "/").partition("/" + alias + "/")
            if not found:
                continue
            path = EXTERNAL + "/" + alias + "/" + suffix
            require(path not in expected and files.get(path) == int(row["bytes"]),
                    f"Missing, duplicate or wrong-size dependency: {path}")
            expected[path] = row["sha256"].lower()
        require(expected and len(expected) == int(spec["count"]), "Incomplete external manifest")
    return expected


def snapshot(root, tracked, external, alias):
    """Record a stable input plan without opening payloads or following junctions."""
    directories = set()
    files = {}
    skipped = Counter()
    controlled = set(tracked)

    def scan(folder, prefix):
        directories.add(prefix)
        with os.scandir(folder) as entries:
            for entry in entries:
                path = prefix + "/" + entry.name
                if path in controlled:
                    skipped["tracked"] += 1
                    continue
                reason = excluded(path)
                if reason:
                    skipped[reason] += 1
                    continue
                check_name(entry.name)
                info = entry.stat(follow_symlinks=False)
                check_type(info, path)
                if stat.S_ISDIR(info.st_mode):
                    scan(entry.path, path)
                else:
                    files[path] = (entry.path, info.st_size, info.st_mtime_ns)

    for name in sorted(os.listdir(root)):
        if name not in TOP:
            reason = excluded(name)
            require(reason, f"Unexpected top-level item: {name}")
            skipped[reason] += 1
            continue
        folder = root / name
        check_local(folder)
        scan(folder, name)
    if external:
        prefix = EXTERNAL + "/" + alias
        require(not os.path.lexists(root / prefix), f"External destination already exists: {prefix}")
        directories.update((MANAGER, EXTERNAL))
        scan(external, prefix)
    return sorted(directories), files, dict(skipped)


def check_layout(index):
    """A file and every one of its parent directories must have one spelling."""
    require(index["format"] == SCHEMA, "Unsupported workspace format")
    require(re.fullmatch(r"[0-9a-f]{40}(?:[0-9a-f]{24})?", index["head"]), "Invalid commit")
    require(all(isinstance(index[k], list) for k in ("directories", "files", "tracked"))
            and isinstance(index["skipped"], dict), "Invalid manifest collections")
    dirs = set(index["directories"])
    require({"benchmark", "TFE-Direct"} <= dirs, "Missing workspace root")
    names = {}

    def add(path, directory=False, controlled=False):
        parts = path.split("/")
        require(parts[0] in TOP, f"Unknown workspace root: {path}")
        if controlled:
            require(path.startswith(CODE + "/"), f"Invalid tracked path: {path}")
        for part in parts:
            check_name(part)
        if not controlled:
            parent = path.rpartition("/")[0]
            require(not parent or parent in dirs, f"Missing parent: {path}")
            require(not excluded(path), f"Excluded content: {path}")
        folded = key(path)
        require(folded not in names, f"Duplicate or case collision: {path}")
        names[folded] = (path, directory)

    for path in index["directories"]:
        add(path, directory=True)
    for entry in index["files"]:
        add(entry["path"])
        require(type(entry["size"]) is int and entry["size"] >= 0
                and type(entry["mtime_ns"]) is int
                and re.fullmatch(r"[0-9a-f]{64}", entry["sha256"]), "Invalid file metadata")
    for path in index["tracked"]:
        add(path, controlled=True)
    # A payload must not shadow any component of a tracked path, even on NTFS.
    for path in index["tracked"]:
        parent = path.rpartition("/")[0]
        while parent:
            expected = (parent, True)
            require(names.setdefault(key(parent), expected) == expected, f"Conflicting path: {parent}")
            parent = parent.rpartition("/")[0]


def free_space(parent, required):
    available = shutil.disk_usage(parent).free
    require(available >= required,
            f"Insufficient free space. Need approximately {required} bytes, available {available}.")


class Progress:
    def __init__(self, action, size):
        self.action = action
        self.size = size
        self.files = self.copied = 0
        self.next_update = 0
        self.update(0)

    def update(self, count):
        self.copied += count
        if time.monotonic() >= self.next_update:
            print(f"{self.action}: {self.files} files, {self.copied}/{self.size} bytes",
                  file=sys.stderr, flush=True)
            self.next_update = time.monotonic() + 45


def copy_bytes(source, progress, target=None):
    digest = hashlib.sha256()
    while chunk := source.read(BLOCK):
        digest.update(chunk)
        if target is not None:
            target.write(chunk)
        progress.update(len(chunk))
    progress.files += 1
    return digest.hexdigest()


class DigestWriter:
    """Non-seekable ZIP writer. Include the final ZIP64 directory in the digest."""
    def __init__(self, stream):
        self.stream = stream
        self.digest = hashlib.sha256()

    def write(self, data):
        self.digest.update(data)
        return self.stream.write(data)

    def flush(self):
        self.stream.flush()


def summary(index):
    return {
        "head": index["head"], "files": len(index["files"]),
        "directories": len(index["directories"]),
        "bytes": sum(f["size"] for f in index["files"]),
        "skipped": index["skipped"],
    }


def backup(args, bundle):
    root = local_path(args.root)
    check_local(bundle, new=True)
    require(not bundle.is_relative_to(root), "The backup must be outside the workspace")
    require(not any(os.path.lexists(parent / ".git") for parent in bundle.parents),
            "Keep the private backup outside Git working trees")
    require((args.external is None) == (args.external_name is None),
            "Use --external-name together with --external")
    external = None
    if args.external is not None:
        check_name(args.external_name)
        external = local_path(args.external)
        check_local(external)
        require(external.is_dir() and not external.is_relative_to(root)
                and not root.is_relative_to(external) and not bundle.is_relative_to(external),
                "Use an independent external directory and keep the ZIP outside it")
    repo = source_layout(root)
    require(not bundle.is_relative_to(repo), "Keep the private backup outside the code checkout")
    head, tracked = revision(repo)
    plan = snapshot(root, tracked, external, args.external_name)
    directories, files, skipped = plan
    index = {"format": SCHEMA, "created": datetime.now(timezone.utc).isoformat(),
             "head": head, "tracked": tracked, "directories": directories,
             "skipped": skipped, "files": [
                 {"path": p, "size": files[p][1], "mtime_ns": files[p][2], "sha256": "0" * 64}
                 for p in sorted(files, key=lambda p: (not p.startswith(EXTERNAL + "/"), p))]}
    check_layout(index)
    expected = check_manager(index, lambda path: Path(files[path][0]).read_bytes())
    total = summary(index)
    free_space(bundle.parent, total["bytes"] + len(files) * 1024)
    progress = Progress("Backup", total["bytes"])
    method = zipfile.ZIP_DEFLATED if args.compression else zipfile.ZIP_STORED
    stream = bundle.open("xb")
    try:
        with stream:
            writer = DigestWriter(stream)
            with zipfile.ZipFile(writer, "w", compression=method, compresslevel=args.compression,
                                 allowZip64=True) as archive:
                for item in index["files"]:
                    path, size, mtime = files[item["path"]]
                    with open(path, "rb") as source, archive.open(
                            "data/" + item["path"], "w", force_zip64=True) as output:
                        item["sha256"] = copy_bytes(source, progress, output)
                        if item["path"] in expected:
                            require(item["sha256"] == expected[item["path"]],
                                    f"External dependency SHA-256 mismatch: {path}")
                        info = os.fstat(source.fileno())
                        require((info.st_size, info.st_mtime_ns) == (size, mtime),
                                f"File changed during backup: {path}")
                require(revision(repo) == (head, tracked)
                        and snapshot(root, tracked, external, args.external_name) == plan,
                        "Workspace changed during backup. Close writers and retry.")
                raw = json.dumps(index, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
                require(len(raw) <= MAX_INDEX, "Manifest too large")
                archive.writestr(INDEX, raw)
                archive.writestr(CHECKSUM, hashlib.sha256(raw).hexdigest() + "\n")
            stream.flush()
            os.fsync(stream.fileno())
    except BaseException:
        bundle.unlink(missing_ok=True)
        raise
    return dict(total, sha256=writer.digest.hexdigest())


def read_manifest(archive):
    members = {}
    for info in archive.infolist():
        name = info.orig_filename
        mode = stat.S_IFMT(info.external_attr >> 16)
        require(name not in members and name == info.filename and not info.is_dir()
                and mode in (0, stat.S_IFREG) and not info.external_attr & 0x410
                and info.compress_type in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED)
                and not info.flag_bits & 1, f"Duplicate or unsupported ZIP member: {name}")
        members[name] = info
    require(members[INDEX].file_size <= MAX_INDEX and members[CHECKSUM].file_size == 65,
            "Invalid manifest or checksum size")
    raw = archive.read(INDEX)
    require(archive.read(CHECKSUM) == (hashlib.sha256(raw).hexdigest() + "\n").encode("ascii"),
            "Manifest SHA-256 mismatch")
    index = json.loads(raw.decode("utf-8"))
    check_layout(index)
    require(len(members) == len(index["files"]) + 2, "Unexpected or missing ZIP members")
    for item in index["files"]:
        member = members["data/" + item["path"]]
        require(member.file_size == item["size"], f"Size mismatch: {member.filename}")
    expected = check_manager(index, lambda path: archive.read("data/" + path))
    for item in index["files"]:
        if item["path"] in expected:
            require(item["sha256"] == expected[item["path"]],
                    f"External dependency SHA-256 mismatch: {item['path']}")
    return index


def transfer(archive, index, destination=None):
    progress = Progress("Verify" if destination is None else "Restore", summary(index)["bytes"])
    if destination is not None:
        for path in index["directories"]:
            (destination / path).mkdir(parents=True, exist_ok=True)
    for item in index["files"]:
        path = item["path"]
        with archive.open("data/" + path) as source:
            if destination is None:
                digest = copy_bytes(source, progress)
            else:
                target = destination / path
                with target.open("xb") as output:
                    digest = copy_bytes(source, progress, output)
                os.utime(target, ns=(time.time_ns(), item["mtime_ns"]))
        require(digest == item["sha256"], f"File SHA-256 mismatch: {path}")


def unpack(args, archive, index):
    root = local_path(args.root)
    check_local(root, new=True)
    free_space(root.parent, summary(index)["bytes"] + len(index["files"]) * 4096)
    details = {"cloned": args.repo is not None}
    # Work in a private sibling until every payload has passed its content check.
    with tempfile.TemporaryDirectory(prefix=".workspace-", dir=root.parent) as work:
        staged = Path(work) / "root"
        staged.mkdir()
        if args.repo is not None:
            details.update(clone(local_path(args.repo), staged / CODE, index))
        transfer(archive, index, staged)
        check_local(root, new=True)
        staged.rename(root)
    return details


def run(args):
    bundle = local_path(args.bundle)
    if args.command == "backup":
        return backup(args, bundle)
    check_local(bundle)
    with bundle.open("rb") as stream:
        result = {}
        if args.sha256 is not None:
            require(re.fullmatch("[0-9a-fA-F]{64}", args.sha256), "Invalid --sha256")
            result["sha256"] = copy_bytes(stream, Progress("ZIP SHA-256", bundle.stat().st_size))
            require(result["sha256"] == args.sha256.lower(), "Whole ZIP SHA-256 mismatch")
            stream.seek(0)
        with zipfile.ZipFile(stream, "r") as archive:
            index = read_manifest(archive)
            if args.command == "restore":
                result.update(unpack(args, archive, index))
            else:
                transfer(archive, index)
            return dict(summary(index), **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    save = commands.add_parser("backup", help="create a private ZIP64 file outside the project")
    save.add_argument("--root", required=True, help="project root containing benchmark and TFE-Direct")
    save.add_argument("--external-name", help="portable name for an additional local directory")
    save.add_argument("--external", help="additional directory outside the project")
    save.add_argument("--compression", type=int, choices=range(10), default=1,
                      help="DEFLATE level (default 1), 0 stores files without compression")
    verify = commands.add_parser("verify", help="read and verify every private file")
    restore = commands.add_parser("restore", help="restore to a new directory without overwriting")
    restore.add_argument("--root", required=True, help="new root in an existing parent directory")
    restore.add_argument("--repo", help="trusted local Git repository or Git bundle for the recorded "
                         "solver commit. Omit for private data only")
    for command in (save, verify, restore):
        command.add_argument("--bundle", required=True, help="private ZIP64 path")
    for command in (verify, restore):
        command.add_argument("--sha256", help="trusted SHA-256 of the entire ZIP from backup")
    args = parser.parse_args()
    try:
        result = run(args)
    except (OSError, ValueError, TypeError, KeyError, OverflowError, RuntimeError, AttributeError,
            zipfile.BadZipFile, zipfile.LargeZipFile, EOFError, zlib.error, csv.Error) as error:
        print(json.dumps({"ok": False, "error": str(error)}))
        return 1
    print(json.dumps({"ok": True, **result}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
