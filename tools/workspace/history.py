"""按私有工作区的 JSON 声明检查依赖。这里不导入或执行数据目录的程序。"""
from pathlib import Path

from .catalog import HOME, path, read_csv, sha


def external_files(root, spec):
    """只解析清单已列出的文件。迁移后只认工作区内的成套副本，绝不逐项回落。"""
    alias = spec["folder"]
    if not alias or "/" in alias:
        raise ValueError("外部依赖目录名无效")
    folder = path("外部依赖/" + alias, root / HOME)
    rows = read_csv(path(spec["manifest"], root), ("absolute_path", "bytes", "sha256"))
    origins = set()
    members = {}
    for row in rows:
        name = row["absolute_path"].replace("\\", "/")
        prefix, marker, suffix = name.partition("/" + alias + "/")
        if marker:
            if suffix in members:
                raise ValueError("外部清单路径重复 " + suffix)
            members[suffix] = row
        elif "/TFE-Direct/" in name:
            origins.add(Path(name.split("/TFE-Direct/", 1)[0]))
    if len(members) != int(spec["count"]) or not members:
        raise ValueError("外部依赖的清单数目不符")
    original = not folder.exists() and origins == {root}
    if original:
        # 仅原项目本机可使用 Documents 中明确登记的相对位置，不读取清单给出的任意绝对路径。
        parent = spec.get("documents_folder")
        if not parent:
            raise ValueError("缺少原机外部目录声明")
        folder = path("Documents/" + parent + "/" + alias, Path.home())
    if not folder.is_dir():
        raise ValueError("缺少外部依赖目录 " + str(folder))
    result = {}
    for suffix, row in members.items():
        target = path(suffix, folder)
        if original and Path(row["absolute_path"]) != target:
            raise ValueError("外部原路径与声明不一致 " + suffix)
        result[alias + "/" + suffix] = (target, int(row["bytes"]), row["sha256"])
    return result, original


def check_history(root, state):
    for name in state["required"]:
        if not path(name, root).is_file():
            raise ValueError("缺少历史工作区文件 " + name)
    for name, expected in state["digests"].items():
        if sha(path(name, root)) != expected:
            raise ValueError("历史资料摘要变化 " + name)
    if state.get("external"):
        files, original = external_files(root, state["external"])
        for name, (p, size, expected) in files.items():
            if not p.is_file() or p.stat().st_size != size or sha(p) != expected:
                raise ValueError("外部依赖缺失或摘要不符 " + name)
        print("外部依赖", "原机" if original else "项目内副本", len(files), "项相符")
    for name in state["conflicts"]:
        print("已登记的历史原位差异", name)
