"""工程和运行记录只读核对。所有登记路径都以工作区总根为基准。"""
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import stat
import subprocess


CODE = Path(__file__).resolve().parents[2]
HOME = Path("TFE-Direct/项目管理")
FIELDS = dict(project="工程", mesh="网格", pair="配对表", ref="参考",
              project2="第二入射工程", pair2="第二配对表")
BINDINGS = tuple(FIELDS)
CASE_KEYS = ("id model group aliases active basis ports ref_type points start_hz end_hz note".split()
             + [key for name in FIELDS for key in (name, name + "_sha")] + ["ref_evidence"])
EXPERIMENT_KEYS = "id title group models scope directory summary evidence note".split()


def linked(p):
    if not os.path.lexists(p):
        return False
    attrs = p.lstat()
    return stat.S_ISLNK(attrs.st_mode) or bool(
        getattr(attrs, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT)


def path(name, base):
    """解析已登记的正斜线相对路径，不沿链接进入别的目录。"""
    if not isinstance(name, str) or any(c in name for c in ("\\", ":", "\x00")):
        raise ValueError(f"不是项目内的相对路径 {name!r}")
    p = base
    for part in name.split("/"):
        if part in ("", ".", "..") or part.endswith((" ", ".")):
            raise ValueError(f"不是项目内的相对路径 {name!r}")
        p = p / part
        if linked(p):
            raise ValueError(f"路径含链接或重解析点 {name!r}")
    if not p.resolve().is_relative_to(base.resolve()):
        raise ValueError(f"路径超出项目 {name}")
    return p


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def read_json(p):
    if p.stat().st_size > 32 * 1024 * 1024:
        raise ValueError("单个 JSON 超出 32 MiB，需单独核验")
    return json.loads(p.read_bytes())


def data_bytes(obj):
    return (json.dumps(obj, ensure_ascii=False, allow_nan=False, indent=2) + "\n").encode()


def read_csv(p, required=()):
    with p.open("r", encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source, strict=True)
        keys = reader.fieldnames or []
        if not set(required) <= set(keys) or len(set(keys)) != len(keys):
            raise ValueError(f"{p.name} 表头缺失或重复")
        rows = list(reader)
        if any(None in row or None in row.values() for row in rows):
            raise ValueError(f"{p.name} 列数不符")
        return rows


def safe_field(value):
    text = "" if value is None else str(value)
    return "'" + text if text.lstrip().startswith(("=", "+", "-", "@")) else text


def table(rows, fields):
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer)
    writer.writerow(fields.values())
    for x in rows:
        writer.writerow([safe_field(x.get(k, "")) for k in fields])
    return buffer.getvalue().encode("utf-8-sig")


def provenance():
    def git(*args):
        return subprocess.check_output(
            ["git", "--no-optional-locks", "-c", "core.fsmonitor=false", "-C", str(CODE), *args],
            cwd=CODE, timeout=30, stderr=subprocess.PIPE).decode("utf8", "replace").strip()

    try:
        if not (CODE / ".git").exists() or Path(git("rev-parse", "--show-toplevel")).resolve() != CODE:
            raise ValueError("没有当前检出的 Git 信息")
        return dict(branch=git("branch", "--show-current"), head=git("rev-parse", "HEAD"),
                    state="有本地改动" if git("status", "--porcelain=v1", "-uall") else "工作树干净")
    except (ValueError, OSError, subprocess.SubprocessError):
        return dict(branch="", head="", state="未读取 Git")


def read_pair(p):
    items = {}
    for line in p.read_text("utf-8-sig").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        key, eq, value = line.partition("=")
        key = key.strip()
        if not eq or not key or key in items:
            raise ValueError("配对表格式不明确")
        items[key] = value.strip()
    if items.get("format") != "bp-fem-input-pairing-1":
        raise ValueError("配对表格式未知")
    return items


def mesh_stats(p):
    """沿用 NGMeshParser 排除 background 的规则。这里仅计数，不验证几何。"""
    bodies = {}
    counts = Counter()
    with p.open("rb") as f:
        for raw in f:
            line = raw.lstrip()
            if line.startswith(b"body_id "):
                parts = line.split()
                if len(parts) < 4 or b"body_name" not in parts:
                    raise ValueError("体名称缺失")
                pos = parts.index(b"body_name")
                if pos + 1 >= len(parts) or parts[1] in bodies:
                    raise ValueError("体编号重复或名称异常")
                bodies[parts[1]] = parts[pos + 1].lower()
            elif line.startswith(b"veid "):
                parts = line.split(None, 6)
                if len(parts) < 7 or parts[2] != b"body_id" or parts[4:6] != [b"nv", b"4"]:
                    raise ValueError("无法识别的体元")
                counts[parts[3]] += 1
    if not counts or not counts.keys() <= bodies.keys():
        raise ValueError("缺少体元或体归属不明")
    bg = sum(n for k, n in counts.items() if bodies[k] == b"background")
    total = sum(counts.values())
    if total <= bg:
        raise ValueError("未见有效四面体")
    return dict(mesh_total=total, background=bg, mesh_count=total - bg,
                bodies=sum(bodies[k] != b"background" for k in counts))


def read_reference(p):
    """核对完整 Touchstone v1 S 矩阵的字段数、有限值和频率顺序。"""
    match = re.fullmatch(r"\.s(\d+)p", p.suffix, re.I)
    if not match or not 1 <= int(match[1]) <= 128:
        raise ValueError("参考文件后缀无效")
    if p.stat().st_size > 100 * 1024 * 1024:
        raise ValueError("参考文件较大，需单独核验")
    ports = int(match[1])
    stride = 1 + 2 * ports * ports
    scale, freq, pos = None, [], 0
    with p.open("r", encoding="utf-8-sig", errors="replace") as f:
        for line in f:
            line = line.partition("!")[0].strip()
            if not line:
                continue
            if line.startswith("#"):
                h = line[1:].upper().split()
                if scale or len(h) < 3 or h[1] != "S" or h[2] not in ("RI", "MA", "DB"):
                    raise ValueError("不支持的选项行")
                scale = {"HZ": 1, "KHZ": 1e3, "MHZ": 1e6, "GHZ": 1e9}.get(h[0])
                if not scale:
                    raise ValueError("未识别的频率单位")
                continue
            if not scale:
                raise ValueError("缺参考选项行")
            for token in line.split():
                value = float(token)
                if not math.isfinite(value):
                    raise ValueError("参考值非有限")
                if not pos:
                    value *= scale
                    if not math.isfinite(value) or value <= 0 or (freq and value <= freq[-1]):
                        raise ValueError("参考频率不递增")
                    freq.append(value)
                pos = (pos + 1) % stride
    if pos or not freq:
        raise ValueError("复数矩阵不完整")
    return ports, freq


def hz_equal(a, b):
    return math.isclose(float(a), float(b), abs_tol=.01, rel_tol=1e-12)


def verify_case(item, mesh_cache=None, *, root):
    q = dict(item)
    actual, issues, frequencies = {}, [], []
    for key, label in FIELDS.items():
        name, h = q.get(key, ""), q.get(key + "_sha", "")
        if not name:
            if h or key in ("project", "mesh"):
                issues.append(label + "未指定")
            continue
        try:
            p = path(name, root)
            if not p.is_file():
                raise ValueError("路径缺失")
            if not re.fullmatch("[a-fA-F0-9]{64}", h):
                raise ValueError("缺登记摘要")
            if sha(p) != h.lower():
                raise ValueError("摘要已变化")
            actual[key] = h.lower()
        except (OSError, ValueError) as e:
            issues.append(label + " · " + str(e))
    for suffix in ("", "2"):
        key = "pair" + suffix
        if not q.get(key):
            if q.get("project" + suffix) and (suffix or q.get("group") != "历史保留"):
                issues.append("未提供配对表" + suffix)
            continue
        if key not in actual:
            continue
        try:
            pair = read_pair(path(q[key], root))
            if (actual.get("project" + suffix) != pair["aedt_sha256"]
                    or actual.get("mesh") != pair["mesh_sha256"]):
                raise ValueError("与原始输入不一致")
            if q.get("ref") and not all(hz_equal(pair[k], q[k]) for k in ("start_hz", "end_hz")):
                raise ValueError("频带不一致")
            if not suffix:
                q.update(setup=pair.get("setup", ""), sweep=pair.get("sweep", ""))
        except (ValueError, KeyError, OSError) as e:
            issues.append(FIELDS[key] + " · " + str(e))
    if "mesh" in actual:
        try:
            cache = {} if mesh_cache is None else mesh_cache
            if actual["mesh"] not in cache:
                cache[actual["mesh"]] = mesh_stats(path(q["mesh"], root))
            q.update(cache[actual["mesh"]])
            if int(q["active"]) != q["mesh_count"]:
                raise ValueError("有效体元数量与记录不一致")
        except (ValueError, OSError, KeyError) as e:
            issues.append("网格计数 · " + str(e))
    if "ref" in actual:
        try:
            ports, frequencies = read_reference(path(q["ref"], root))
            if (ports != int(q["ports"]) or len(frequencies) != int(q["points"])
                    or not hz_equal(frequencies[0], q["start_hz"]) or not hz_equal(frequencies[-1], q["end_hz"])):
                raise ValueError("端口数、点数或频带不匹配")
        except (OSError, ValueError, KeyError) as e:
            issues.append("参考 · " + str(e))
    state = "仅索引" if q["group"] == "历史保留" or not q["ref"] or not q["pair"] else "文件相符"
    return dict(q, issues=issues, freq=frequencies, state="需复查" if issues else state)


def case_rows(reg):
    rows = read_csv(path("cases.csv", reg), CASE_KEYS)
    ids = set()
    extra = path("新增算例", reg)
    if extra.exists() and not extra.is_dir():
        raise ValueError("新增算例应为目录")
    if extra.is_dir():
        for p in sorted(extra.glob("*.json")):
            row = read_json(path(p.name, extra))
            if row["id"] != p.stem or not set(CASE_KEYS) <= row.keys():
                raise ValueError("算例编号与文件名不符或字段不全 " + p.name)
            rows.append(row)
    for row in rows:
        code = row["id"]
        if code in ids or not re.fullmatch(r"[A-Z0-9][A-Z0-9_-]{1,60}", code):
            raise ValueError("重复或非法编号 " + code)
        if not row["model"] or int(row["active"]) <= 0:
            raise ValueError("缺模型或单元数 " + code)
        ids.add(code)
    return rows


def display_case(q, models=None):
    item = {k: v for k, v in q.items() if k not in ("freq", "issues")}
    item["band"] = (f"{float(q['start_hz'])/1e9:.8g}–{float(q['end_hz'])/1e9:.8g}"
                    if q["start_hz"] and q["end_hz"] else "")
    item["issues"] = "；".join(q["issues"])
    item["title"] = (models or {}).get(item["model"], item["model"])
    return item


def read_experiments(root):
    records = []
    seen = set()
    for row in read_csv(path("experiments.csv", root / HOME / "登记"), EXPERIMENT_KEYS):
        if not row["id"] or row["id"] in seen:
            raise ValueError("实验登记缺编号或重复 " + row["id"])
        seen.add(row["id"])
        folder = path(row["directory"], root)
        issues = [] if folder.is_dir() else ["目录缺失"]
        for key in ("summary", "evidence"):
            if row[key]:
                p = path(row[key], folder)
                if not p.exists():
                    issues.append("缺 " + row[key])
                row[key] = p.relative_to(root).as_posix()
        readme = path("README.md", folder)
        row.update(issues=issues, readme=readme.relative_to(root).as_posix() if readme.is_file() else "")
        records.append(row)
    return records


def get_maps(cases):
    ids, meshes = defaultdict(list), defaultdict(set)
    for q in cases:
        if q["state"] == "需复查":
            continue
        meshes[q["mesh_sha"]].add(q["model"])
        for suffix in ("", "2"):
            h = q.get("project" + suffix + "_sha")
            if h:
                ids[(h, q["mesh_sha"])].append((q, suffix))
    return ids, meshes


def match_inputs(row, freq, maps):
    """文件和频率匹配仅给出候选，不能由此推断实际对照关系。"""
    ids, meshes = maps
    rows = ids.get((row["aedt"], row["mesh"]), [])
    models = sorted(meshes.get(row["mesh"], []))
    row.update(model=" / ".join(models), relation="仅网格相同" if models else "未匹配")
    if not rows:
        return
    row["relation"] = "工程与网格相同"
    candidates = [x for x, suffix in rows if x["state"] == "文件相符" and row["pair"]
                  and x["pair" + suffix + "_sha"] == row["pair"]]
    if candidates:
        row["relation"] = "配对表相同"
    options = [x for x in candidates if freq and len(x["freq"]) == len(freq)
               and all(hz_equal(i, j) for i, j in zip(x["freq"], freq))]
    if options:
        row["relation"] = "输入及频点相同" if len(options) == 1 else "多份参考同频"
    row["candidates"] = " ".join(x["id"] for x in options)
    if any(suffix == "2" for x, suffix in rows):
        row["notes"] = "旧双启动第二入射"


def describe_run(name, scope, maps, shelf=None, *, root):
    """读取一条记录及同目录的主 S 表。若给出归档读取器，两份文件必须同源。"""
    p = root / name
    folder = p.parent
    row = dict(path=name, directory=folder.relative_to(root).as_posix(), scope=scope,
               storage="原位", archive="", model="", candidates="", relation="", kind="", backend="",
               method="", order="", ports="", points="", band="", schema="", status="", csv="",
               check="", mesh="", aedt="", pair="", output_sha="", actual_sha="", revision="",
               source="", executable="", notes="", bound="", reference="", proof="", round="", reference_sha="")

    def present(filename):
        if shelf is not None:
            return (folder / filename).relative_to(root).as_posix() in shelf.entries
        return path(filename, folder).is_file()

    if shelf is not None:
        row.update(storage="已归档", archive=shelf.location(name))
        raw = shelf.read_record(name)
    try:
        data = json.loads(raw) if shelf is not None else read_json(path(name, root))
        if not isinstance(data, dict):
            raise ValueError("无运行对象")

        def fields(key):
            value = data.get(key)
            return value if isinstance(value, dict) else {}

        opts, prov = fields("options"), fields("provenance")
        row.update(schema=str(data.get("schema", "")), status=str(data.get("status", "未记录")),
                   revision=prov.get("git_revision", ""), source=prov.get("source_sha256", ""),
                   executable=prov.get("executable_sha256", ""),
                   backend=data.get("linear_solver_backend") or opts.get("linearSolver", ""),
                   method=str(data.get("sweep_strategy") or opts.get("sweepStrategy") or "未记录").upper(),
                   order=str(opts.get("basisOrder", "")), mesh=fields("inputs").get("mesh_sha256", ""),
                   aedt=fields("inputs").get("aedt_sha256", ""),
                   pair=fields("input_pairing").get("manifest_sha256", ""))
        row["kind"] = opts.get("portMethod", "")
        if row["kind"] == "tfe":
            row["kind"] += " / " + str(opts.get("tfeFormulation", "未记"))
        if row["method"] == "ALPS" and str(opts.get("alpsEigenAdaptive", "")).lower() == "true":
            row["method"] += " 自适应"
        sweep = data.get("sweep", [])
        freq = []
        if isinstance(sweep, list) and all(isinstance(q, dict) and "freq_hz" in q for q in sweep):
            freq = [float(q["freq_hz"]) for q in sweep]
        if freq and all(math.isfinite(x) for x in freq):
            row.update(points=len(freq), band=f"{freq[0]/1e9:.9g}–{freq[-1]/1e9:.9g}")
        else:
            freq = []
        match_inputs(row, freq, maps)
        matrix = data.get("s_output") == "matrix" or present("s_matrix.csv")
        n = data.get("s_matrix_port_count")
        if matrix:
            row["ports"] = f"{n}×{n}" if n else "矩阵"
        else:
            row["ports"] = "单列" if present("s_parameters.csv") else "未标明"
        filename = "s_matrix.csv" if matrix else "s_parameters.csv"
        row["output_sha"] = fields("outputs").get(filename[:-4] + "_sha256", "")
        row["check"] = "未见 S 表"
        if present(filename):
            out = folder / filename
            row["csv"] = out.relative_to(root).as_posix()
            row["actual_sha"] = shelf.checked_digest(row["csv"]) if shelf is not None else sha(out)
            row["check"] = "无原始摘要"
            if row["output_sha"]:
                row["check"] = "摘要相同" if row["actual_sha"] == row["output_sha"] else "摘要不符"
    except (OSError, ValueError, TypeError, AttributeError, OverflowError) as err:
        row.update(check="记录异常", notes=str(err)[:240])
    return row
