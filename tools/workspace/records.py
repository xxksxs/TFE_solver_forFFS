"""登记已有算例和建立空白实验。创建用独占写入，预览不产生文件。"""
from datetime import datetime
from pathlib import Path
import re

from .catalog import (BINDINGS, HOME, case_rows, data_bytes, display_case, mesh_stats,
                      path, provenance, read_json, read_pair, read_reference, sha, verify_case)


def locate(value, suffix, root):
    name = value.strip().strip('"')
    if not name:
        raise ValueError("文件路径为空")
    p = Path(name)
    if p.is_absolute():
        name = p.relative_to(root).as_posix()
    p = path(name.replace("\\", "/"), root)
    if p.relative_to(root).parts[0] not in ("benchmark", "TFE-Direct"):
        raise ValueError("请将输入保存在项目内 benchmark 或 TFE-Direct 中")
    if not p.is_file() or not re.fullmatch(suffix, p.suffix, re.I):
        raise ValueError("请检查文件或格式 " + name)
    return p


def new_case(model, stem, ref_type, basis, project, mesh, pair, ref, origin, existing, *, root):
    modes = {"Fast": "F", "Discrete": "D", "Interpolating": "I"}
    if not re.fullmatch(r"[\w\u3400-\u9fff][\w\u3400-\u9fff.-]{0,39}", model):
        raise ValueError("模型短名需为文字或数字，可含点、下划线和连字符")
    if not re.fullmatch(r"[A-Z][A-Z0-9_-]{0,25}", stem):
        raise ValueError("编号前缀使用大写英文字母开头，后接大写字母、数字、横线或下划线")
    if basis not in ("0", "1") or ref_type not in modes or not origin.strip():
        raise ValueError("需给出基阶代码、参考类型及参考来源")
    files = dict(project=locate(project, r"\.aedt", root), mesh=locate(mesh, r"\.ngmesh", root),
                 pair=locate(pair, r"\.(?:txt|pairing|manifest)", root), ref=locate(ref, r"\.s[1-9]\d*p", root))
    row = dict(model=model, basis=basis, group="新增登记", aliases=stem, ref_type=ref_type,
               note="来源及适用条件由登记人提供。" + origin.strip(), ref_evidence="首次登记")
    for key in BINDINGS:
        row[key] = files[key].relative_to(root).as_posix() if key in files else ""
        row[key + "_sha"] = sha(files[key]) if key in files else ""
    ports, freq = read_reference(files["ref"])
    info = mesh_stats(files["mesh"])
    active = info["mesh_count"]
    row.update(ports=str(ports), points=str(len(freq)), start_hz=format(freq[0], ".16g"),
               end_hz=format(freq[-1], ".16g"), active=str(active))
    row["id"] = f"{stem}-{active}-{modes[ref_type]}{len(freq)}"
    for old in existing:
        if old["id"] == row["id"]:
            raise ValueError("此编号已存在 " + old["id"] + "。设置不同请换带版本的前缀。")
        if all(row[k] == old[k] for k in ("mesh_sha", "pair_sha", "project_sha", "ref_sha", "basis")):
            raise ValueError("相同输入与参考已登记为 " + old["id"])
    count = sum(k.startswith("port_line.") for k in read_pair(files["pair"]))
    if count and count != ports:
        raise ValueError("配对表方向线数量与参考端口数不同，请人工核对")
    verified = verify_case(row, {row["mesh_sha"]: info}, root=root)
    if verified["state"] != "文件相符":
        raise ValueError(" / ".join(verified["issues"]))
    return row


def register(row, dest):
    if not re.fullmatch(r"[A-Z0-9][A-Z0-9_-]{1,60}", row["id"]):
        raise ValueError("无效编号")
    path(dest.name, dest.parent).mkdir(exist_ok=True)
    output = path(row["id"] + ".json", dest)
    with output.open("xb") as file:
        file.write(data_bytes(row))
    return output


def register_command(args, root):
    def field(name, prompt):
        value = getattr(args, name)
        return value.strip() if value is not None else input(prompt).strip()

    print("登记单模输入。请核实基阶、参考类型和物理端口。路径相对", root)
    model = field("model", "模型短名  ")
    stem = field("stem", "编号前缀  ").upper()
    mode = field("ref_type", "参考类型，F 快扫 / D 离散 / I 插值  ")
    mode = {"F": "Fast", "D": "Discrete", "I": "Interpolating"}.get(mode.upper(), mode)
    reg = root / HOME / "登记"
    row = new_case(model, stem, mode, field("basis", "棱元基阶代码 0 或 1  "),
                   field("project", "输入工程 .aedt  "), field("mesh", "输入网格 .ngmesh  "),
                   field("pair", "配对清单 .txt  "), field("ref", "模态参考 .sNp  "),
                   field("origin", "参考来源、端口和收敛情况  "), case_rows(reg), root=root)
    if args.preview:
        print(data_bytes(row).decode())
    else:
        print("已登记", row["id"], register(row, reg / "新增算例"))
        print("请刷新总览，在算例库的“新增登记”中查看。")


def folder_label(title):
    title = title.strip()
    if not re.fullmatch(r"[\w\u3400-\u9fff][\w\u3400-\u9fff +().（）-]{0,39}", title) or title.endswith("."):
        raise ValueError("实验名限 1–40 个字。可用中英文、数字、空格、括号、点、下划线、加减号。")
    return title


def plan(title, ids, rows, stamp=None, git=None):
    now = stamp or datetime.now().astimezone()
    title = folder_label(title)
    codes = {x["id"]: x for x in rows}
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("请选择至少一个算例，编号不要重复")
    for code in ids:
        if code not in codes:
            raise ValueError("未登记的算例编号 " + code)
        if codes[code]["state"] != "文件相符":
            raise ValueError("该条仅供查阅或待复核 " + code)
    name = now.strftime("%Y%m%d-%H%M") + "-" + title
    return dict(format="bp-fem-local-experiment-1", title=title, id=name, created=now.isoformat(timespec="seconds"),
                stage="准备", root=".", git_at_creation=git if git is not None else provenance(),
                cases=[codes[v] for v in ids])


def note(d):
    lines = ["# " + d["title"], "", "建档时间 " + d["created"], "", "## 目的和条件", "",
             "- 要验证的判断（允许结论相反）", "- 方法、版本、可执行程序摘要及命令",
             "- 基函数阶次、材料、边界、端口模态和参考面", "- 入射列、实际输出范围、频点及 HFSS 参考类型",
             "- 阶数、展开点、容差、停止及回退条件", "- 误差定义、近零点处理和通过条件",
             "- 机器、线程、重复次数、计时起止、内存单位", "", "## 选用的算例", "",
             "| 编号 | 单元 | GHz | 点数 | 参考 |", "| --- | ---: | --- | ---: | --- |"]
    for case in d["cases"]:
        lines.append("| " + " | ".join(str(case[k]) for k in ("id", "active", "band", "points", "ref_type")) + " |")
    lines += ["", "输入路径及摘要见同目录 experiment.json，路径相对于项目总目录。建档代码版本不代表实际运行版本。",
              "", "## 运行与结论", "", "- 保留每轮及失败记录，分存 runs/算例编号/算法及后端/r01/。",
              "- 新 HFSS 参考放 hfss/，加工数据和图放 analysis/、figures/。", "- 复核人、日期、异常、限制及结论",
              "", "复核后可在 experiment.json 更新 stage 为“进行中”“待复核”“已归档”或“暂停”。请保留输入快照。", ""]
    return "\n".join(lines)


def create(d, where):
    path(where.name, where.parent).mkdir(exist_ok=True)
    base = folder_label(d["title"])
    if not re.fullmatch(r"\d{8}-\d{4}-" + re.escape(base), d["id"]):
        raise ValueError("批次名不符合规则")
    for i in range(1, 1000):
        name = d["id"] + ("" if i == 1 else f"-{i:02}")
        dest = path(name, where)
        try:
            dest.mkdir()
        except FileExistsError:
            continue
        item = dict(d, id=name)
        for key in ("runs", "hfss", "analysis", "figures"):
            (dest / key).mkdir()
        with (dest / "experiment.json").open("xb") as f:
            f.write(data_bytes(item))
        with (dest / "README.md").open("xb") as f:
            f.write(note(item).encode())
        return dest
    raise ValueError("同名批次过多")


def add_local(data, work, rel):
    known = {x["id"]: x for x in data["cases"]}
    items = []
    keys = ["model", "active", "basis", "ports", "points", "start_hz", "end_hz", "ref_type"]
    keys += [k + "_sha" for k in BINDINGS]
    for folder in sorted(work.iterdir(), reverse=True):
        if not path(folder.name, work).is_dir():
            continue
        record = path("experiment.json", folder)
        readme = path("README.md", folder)
        row = dict(id=folder.name, title=folder.name, directory=rel(folder), group="本地新增", models="",
                   scope="待登记", readme=rel(readme) if readme.is_file() else "", summary="", evidence="",
                   note="", issues="", records=0, bound=0, failed=0)
        try:
            q = read_json(record)
            if q["format"] != "bp-fem-local-experiment-1" or q["id"] != folder.name or not q["cases"]:
                raise ValueError("批次标识不符或缺少输入快照")
            row.update(title=q["title"], scope=q["stage"], models=" ".join(c["model"] for c in q["cases"]),
                       note="建档时选择 " + "、".join(c["id"] for c in q["cases"]), evidence=rel(record))
            for case in q["cases"]:
                current = known.get(case["id"])
                if (not current or current["state"] != "文件相符"
                        or any(current[k] != case[k] for k in keys)):
                    raise ValueError("登记与建档快照存在差异 " + case["id"])
                if any(current[k] != case[k] for k in BINDINGS):
                    raise ValueError("原路径已改变，请核对 " + case["id"])
            if not row["readme"]:
                raise ValueError("未见 README.md")
        except (OSError, KeyError, TypeError, ValueError, AttributeError) as e:
            row["issues"] = str(e)
        items.append(row)
    data["experiments"] = items + data["experiments"]


def new_command(args, root):
    registry = case_rows(root / HOME / "登记")
    choices = [display_case(dict(x, issues=[])) for x in registry
               if x["group"] != "历史保留" and x["pair"] and x["ref"]]
    if not choices:
        raise ValueError("没有可选择的算例，请先登记")
    title = args.title if args.title is not None else input("实验名称（无需输入日期）  ")
    ids = args.cases
    if not ids:
        for i, x in enumerate(choices, 1):
            print(f"{i:2}. {x['id']:23} {x['group']}  {x['band']} GHz  {x['points']}点  {x['ref_type']}")
        picks = re.split(r"[,，\s]+", input("输入序号，多个用空格分开  ").strip())
        if not all(k.isdigit() and 1 <= int(k) <= len(choices) for k in picks):
            raise ValueError("序号超出范围")
        ids = [choices[int(k) - 1]["id"] for k in picks]
    ids = [x.upper() for x in ids]
    cache = {}
    cases = [display_case(verify_case(x, cache, root=root)) for x in registry if x["id"] in ids]
    for item in cases:
        if item["issues"]:
            raise ValueError(item["id"] + " · " + item["issues"])
    proposed = plan(title, ids, cases)
    if args.preview:
        print(note(proposed))
    else:
        print("已新建", create(proposed, root / HOME / "实验"))
        print("请在 README.md 补充对照范围，随后刷新总览。")
