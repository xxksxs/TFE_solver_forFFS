"""管理 BP-FEM 私有工作区。只创建登记、实验目录与离线索引，不执行求解。"""
import argparse
import csv
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

from . import catalog, records
from .catalog import CODE, HOME, data_bytes, linked, path, read_json, sha, table


PORTABLE = "bp-fem-workspace-1"
HISTORY = "bp-fem-history-1"
LAUNCHERS = {"刷新总览.cmd": "refresh", "登记算例.cmd": "register", "新建实验.cmd": "new"}
INDEX_FILES = ("索引/算例清单.csv", "索引/实验索引.csv", "索引/运行清单.csv", "索引/catalog.json", "项目总览.html")
HELP = """# BP-FEM 本地项目管理

所有工程、登记和实验保存在本机。双击 项目总览.html 离线查询。

1. 在项目总根的 benchmark 或 TFE-Direct 内准备已有工程、网格、配对清单和完整复数模态参考。
2. 双击 登记算例.cmd。工具核对文件摘要、有效体元数及参考频带。请自行确认物理端口、基阶和收敛情况。
3. 双击 新建实验.cmd。每次建档独立保存输入快照，在新目录 README.md 写明实验条件。
4. 双击 刷新总览.cmd 更新页面和索引。保留原始数据，勿手改程序生成的文件。

若代码目录改变，用可信新仓库运行 python -B scripts/workspace.py init --root <项目总根> 更新启动器，
再运行 refresh。doctor 仅读取当前资料。迁移前后请核实完整性，详见仓库 docs/development-workflow/workspace-migration.md。
"""


def workspace_root(value):
    if value is None:
        if CODE.name != "bp_filter" or CODE.parent.name != "TFE-Direct":
            raise ValueError("当前仓库不在标准布局。请用 --root 指定项目总根")
        root = CODE.parents[1]
    else:
        if not value.strip():
            raise ValueError("项目总根不能为空")
        raw = Path(value).expanduser().absolute()
        if any(linked(p) for p in (*reversed(raw.parents), raw)):
            raise ValueError("项目总根或其上级含链接或重解析点")
        root = raw.resolve()
    if root == root.parent or root.is_relative_to(CODE):
        raise ValueError("请指定独立于仓库、且不是驱动器根目录的项目总根")
    if root == CODE.parent and root.name == "TFE-Direct":
        raise ValueError("请使用 TFE-Direct 的上一级作为项目总根")
    path(HOME.as_posix(), root)
    path("benchmark", root)
    return root


def launchers(root):
    # 标准检出可整树移机。外置检出始终绑定执行 init 的仓库，绝不搜索数据目录中的程序。
    if CODE == root / "TFE-Direct/bp_filter":
        entry = r"%~dp0..\bp_filter\scripts\workspace.py"
    else:
        entry = str(CODE / "scripts/workspace.py").replace("%", "%%")
    result = {}
    for filename, command in LAUNCHERS.items():
        lines = ["@echo off", "setlocal DisableDelayedExpansion", "chcp 65001 >nul",
                 'set "NoDefaultCurrentDirectoryInExePath=1"',
                 f'python -I -B -X utf8 "{entry}" {command} --root "%~dp0..\\.."',
                 'set "rc=%errorlevel%"', "pause", "exit /b %rc%", ""]
        result[filename] = "\r\n".join(lines).encode()
    return result


def replace_generated(files, home):
    """在目标目录内先写临时文件，全部写成后逐个原子替换。"""
    staged = []
    try:
        for p, content in files.items():
            if p.parent not in (home, home / "索引"):
                raise ValueError("非法索引目标")
            path(p.relative_to(home).as_posix(), home)
            with tempfile.NamedTemporaryFile(prefix="生成-", suffix=".tmp", dir=p.parent, delete=False) as f:
                staged.append((Path(f.name), p))
                f.write(content)
        for source, dest in staged:
            os.replace(source, dest)
    finally:
        for source, dest in staged:
            source.unlink(missing_ok=True)


def render(data, template):
    marker = "@@BP_FEM_CATALOG@@"
    if template.count(marker) != 1:
        raise ValueError("页面模板不完整")
    obj = json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    obj = obj.replace("<", r"\u003c").replace(">", r"\u003e").replace("&", r"\u0026")
    return template.replace(marker, obj).encode()


def read_state(root):
    home = root / HOME
    portable = path("workspace.json", home)
    history = path("维护/history.json", home)
    if portable.is_file() == history.is_file():
        raise ValueError("工作区标识缺失或冲突。新目录请先 init，已有资料请核对整套登记及维护文件")
    legacy = history.is_file()
    state = read_json(history if legacy else portable)
    if state["format"] != (HISTORY if legacy else PORTABLE):
        raise ValueError("工作区标识格式不符")
    if not legacy and (set(state["outputs"]) != set(INDEX_FILES) | set(LAUNCHERS)):
        raise ValueError("缺少受管文件清单")
    dirs = ["登记", "实验", "索引"]
    if not legacy:
        dirs.append("登记/新增算例")
    for p in [root / "benchmark", *(path(name, home) for name in dirs)]:
        if not p.is_dir():
            raise ValueError("缺少目录 " + str(p))
    for name in ("登记/cases.csv", "登记/experiments.csv"):
        if not path(name, home).is_file():
            raise ValueError("缺少登记文件 " + name)
    return state


def check_owned(home, state, names, require=False):
    for name in names:
        p = path(name, home)
        if p.exists():
            if not p.is_file() or sha(p) != state["outputs"][name]:
                raise ValueError("受管文件被修改，请先另存并检查，未覆盖 " + name)
        elif require:
            raise ValueError("缺少受管文件 " + name)


def update_owned(home, state, files):
    outputs = dict(state["outputs"])
    outputs.update({name: hashlib.sha256(content).hexdigest() for name, content in files.items()})
    targets = {home / name: content for name, content in files.items()}
    targets[home / "workspace.json"] = data_bytes(dict(state, outputs=outputs))
    replace_generated(targets, home)


def init(root):
    home = root / HOME
    cmds = launchers(root)
    if home.exists() and any(home.iterdir()):
        state = read_state(root)
        if state["format"] == HISTORY:
            raise ValueError("已有历史库，请保留原管理程序，无需 init")
        check_owned(home, state, LAUNCHERS)
        if any(not (home / k).is_file() or (home / k).read_bytes() != v for k, v in cmds.items()):
            update_owned(home, state, cmds)
            print("已更新启动器，请运行 refresh 刷新路径。")
        else:
            print("工作区已初始化，未改动已有文件。")
        return
    for folder in [root / "benchmark", home / "登记/新增算例", home / "实验", home / "索引"]:
        folder.mkdir(parents=True, exist_ok=True)
    for name, keys in [("cases.csv", catalog.CASE_KEYS), ("experiments.csv", catalog.EXPERIMENT_KEYS)]:
        with (home / "登记" / name).open("xb") as out:
            out.write(table([], {k: k for k in keys}))
    with (home / "使用说明.md").open("xb") as out:
        out.write(HELP.encode())
    files = export(summary(root))
    files.update(cmds)
    for name in (*files, "workspace.json"):
        if path(name, home).exists():
            raise ValueError("拒绝覆盖已有文件 " + name)
    update_owned(home, dict(format=PORTABLE, outputs={}), files)
    print("工作区已创建", home)


def scan_runs(folder, root, warnings):
    def report(error):
        warnings.append(str(error))

    for base, dirs, files in os.walk(folder, onerror=report, followlinks=False):
        base = Path(base)
        dirs[:] = sorted(d for d in dirs if d not in {".git", ".agents", ".codex"} and not linked(base / d))
        if "run.json" in files:
            yield (base / "run.json").relative_to(root).as_posix()


def summary(root, *, history=False):
    home = root / HOME
    cache = {}
    cases = [catalog.verify_case(row, cache, root=root) for row in catalog.case_rows(home / "登记")]
    exps = catalog.read_experiments(root)
    for x in exps:
        x["issues"] = "；".join(x["issues"])
    data = dict(time=datetime.now().astimezone().isoformat(timespec="seconds"), root=str(root),
                cases=[catalog.display_case(q) for q in cases], experiments=exps, runs=[], warnings=[])
    records.add_local(data, home / "实验", lambda p: p.relative_to(root).as_posix())
    if history:
        return data
    data["git"] = catalog.provenance()
    maps = catalog.get_maps(cases)
    for folder, scope in [(root / "benchmark", "算例库存档"), (home / "实验", "新增实验")]:
        for name in scan_runs(folder, root, data["warnings"]):
            data["runs"].append(catalog.describe_run(name, scope, maps, root=root))
    for exp in data["experiments"]:
        runs = [r for r in data["runs"] if r["path"].startswith(exp["directory"] + "/")]
        exp.update(records=len(runs), bound=0, failed=sum(r["status"] == "fatal" for r in runs))
    return data


def export(data):
    cases = dict(id="算例编号", model="模型", group="用途", active="有效四面体", basis="基函数阶次代码",
                 ports="端口数", ref_type="参考类型", points="参考点数", start_hz="起始 Hz", end_hz="终止 Hz",
                 state="文件核验", note="适用条件", issues="待查")
    for k, label in catalog.FIELDS.items():
        cases.update({k: label + "相对路径", k + "_sha": label + " SHA-256"})
    exps = dict(id="批次", title="实验名称", group="分组", models="涉及模型", scope="对照范围",
                directory="实验目录", summary="汇总", evidence="核验入口", records="运行数", failed="失败记录",
                readme="说明", note="注意事项", issues="待查")
    runs = dict(path="运行文件", model="模型", method="方法", backend="后端", kind="端口处理", order="基阶",
                ports="输出范围", band="频段 GHz", points="频点数", status="记录状态", check="S 表核验",
                candidates="同输入同频点候选", relation="输入关系", csv="主 S 输出", output_sha="原记输出 SHA-256",
                actual_sha="实际输出 SHA-256", revision="运行时提交", source="源码 SHA-256",
                executable="可执行文件 SHA-256", notes="备注")
    template = Path(__file__).with_name("总览模板.html").read_text("utf8")
    return {"索引/算例清单.csv": table(data["cases"], cases), "索引/实验索引.csv": table(data["experiments"], exps),
            "索引/运行清单.csv": table(data["runs"], runs), "索引/catalog.json": data_bytes(data),
            "项目总览.html": render(data, template)}


def describe(data):
    print(f"登记 {len(data['cases'])} 条，实验 {len(data['experiments'])} 批，运行 {len(data['runs'])} 条")
    issues = list(data["warnings"])
    for row in data["cases"] + data["experiments"]:
        if row["issues"]:
            issues.append(row["id"] + " · " + row["issues"])
    for row in data["runs"]:
        if row["check"] in ("记录异常", "摘要不符") or (row["status"] == "ok" and row["check"] == "未见 S 表"):
            issues.append(row["path"] + " · " + row["check"])
    for issue in issues:
        print("待核实", issue)
    return bool(issues)


def protect_snapshot(saved, current, *, accept_removed=False, history=False):
    """按身份核对最近一次索引，允许新增，防止丢项或等量换名被刷新为正常。"""
    missing = []
    for key, fields in [("cases", ("id",)), ("experiments", ("id", "directory")), ("runs", ("path",))]:
        def keys(data):
            return {tuple(str(row[f]) for f in fields) for row in data[key]}

        lost = keys(saved) - keys(current)
        if lost:
            missing.append(f"{key} 少 {len(lost)} 项，例 " + "、".join(" / ".join(v) for v in sorted(lost)[:3]))
    if missing:
        detail = "与上次快照相比存在缺项或改名。" + "。".join(missing)
        if not accept_removed:
            tip = "请恢复原件或核实迁移包。"
            if not history:
                tip += "确认是预期移除后，可显式运行 refresh --accept-removed。"
            raise ValueError(detail + "。" + tip)
        print("本次显式接受变更。", detail)


def doctor(root, state):
    home = root / HOME
    legacy = state["format"] == HISTORY
    if legacy:
        from .history import check_history
        print("历史工作区。专用刷新入口", home / "维护/manage.py", "refresh")
        check_history(root, state)
    else:
        check_owned(home, state, state["outputs"], require=True)
        if any((home / k).read_bytes() != v for k, v in launchers(root).items()):
            raise ValueError("启动器仍指向其他检出，请在目标仓库运行 init")
    saved = read_json(path("索引/catalog.json", home))
    if Path(saved["root"]) != root:
        raise ValueError("快照包含迁移前的项目目录，请先刷新总览")
    data = summary(root, history=legacy)
    if legacy:
        print("历史运行仅核对原位记录或归档包的存在性。完整核验请用专用刷新入口。")
        data["runs"] = [r for r in saved["runs"] if path(r.get("archive") or r["path"], root).is_file()]
    protect_snapshot(saved, data, history=legacy)
    if describe(data):
        return 1
    print("工作区结构和本次核对的登记文件相符。")
    return 0


def arguments(argv):
    p = argparse.ArgumentParser(description=__doc__)
    options = argparse.ArgumentParser(add_help=False)
    options.add_argument("--root", help="项目总根（benchmark 与 TFE-Direct 的上一级）")
    sub = p.add_subparsers(dest="command", required=True)
    sub.add_parser("init", parents=[options], help="初始化空库或重新绑定受管启动器")
    sub.add_parser("doctor", parents=[options], help="只读核对工作区和登记文件")
    refresh = sub.add_parser("refresh", parents=[options], help="刷新通用工作区的 CSV、JSON 和离线页面")
    refresh.add_argument("--accept-removed", action="store_true", help="确认已核实快照中的移除或改名")
    new = sub.add_parser("new", parents=[options], help="用已登记输入建立独立实验")
    new.add_argument("--title")
    new.add_argument("--cases", nargs="+")
    reg = sub.add_parser("register", parents=[options], help="登记已有单模工程、网格、配对和参考")
    for name in ("model", "stem", "project", "mesh", "pair", "ref", "origin"):
        reg.add_argument("--" + name)
    reg.add_argument("--ref-type", choices=("Fast", "Discrete", "Interpolating"))
    reg.add_argument("--basis", choices=("0", "1"))
    for parser in (reg, new):
        parser.add_argument("--preview", action="store_true", help="预览并校验，不写文件")
    return p.parse_args(argv)


def main(argv=None):
    args = arguments(argv)
    try:
        root = workspace_root(args.root)
        home = root / HOME
        print("项目总根", root)
        if args.command == "init":
            init(root)
            return 0
        state = read_state(root)
        if args.command == "doctor":
            return doctor(root, state)
        if args.command == "register":
            records.register_command(args, root)
        elif args.command == "new":
            records.new_command(args, root)
        elif args.command == "refresh":
            if state["format"] == HISTORY:
                raise ValueError(f"历史工作区，请核实私有工具来源后运行 {home / '维护/manage.py'} refresh")
            check_owned(home, state, INDEX_FILES)
            data = summary(root)
            protect_snapshot(read_json(home / "索引/catalog.json"), data, accept_removed=args.accept_removed)
            update_owned(home, state, export(data))
            describe(data)
            print("已刷新", home / "项目总览.html")
        return 0
    except (ValueError, KeyError, TypeError, AttributeError, OSError, EOFError, csv.Error, OverflowError) as e:
        print("操作未完成。", e, file=sys.stderr)
        return 1
