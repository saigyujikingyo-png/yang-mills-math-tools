"""Index the primary notes without importing or executing research code."""

import fcntl
import hashlib
import json
import os
import re
import shlex
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import unquote, urlsplit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
STATE = HERE / ".runtime"
CATALOG = HERE / "catalog.json"
LINK = re.compile(r"(?<!!)\[([^\[\]\n]+)\]\(")
STAGE = re.compile(r"(?:[零〇一二两三四五六七八九十百千万]+|\d+)")
CODE = {".py", ".cpp", ".cc", ".hpp", ".inc", ".lean", ".jl", ".ipynb", ".wl"}
CARD_REVIEW = {"next_step": "正向衔接", "skeptic": "怀疑派核查",
               "falsifiers": "反例或否证条件", "reproduce": "复算入口"}


def utc(seconds):
    return datetime.fromtimestamp(seconds, timezone.utc).strftime("%Y-%m-%d %H:%M UTC")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_json(path, default=None):
    return json.loads(path.read_text()) if path.exists() else default


def write_changed(path, content):
    if path.exists() and path.read_text() == content:
        return False
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                     delete=False) as tmp:
        name = tmp.name
        try:
            tmp.write(content)
            tmp.flush()
            os.fchmod(tmp.fileno(), 0o644)
        except BaseException:
            Path(name).unlink(missing_ok=True)
            raise
    try:
        os.replace(name, path)
    finally:
        Path(name).unlink(missing_ok=True)
    return True


def links(line):
    """Read ordinary Markdown destinations, including balanced URL parentheses."""
    for match in LINK.finditer(line):
        start = match.end()
        depth = 1
        for end in range(start, len(line)):
            char = line[end]
            if char == "\n":
                break
            if char == "(":
                depth += 1
            elif char == ")":
                depth -= 1
                if depth == 0:
                    yield match[1], line[start:end].strip("<>")
                    break


def local_link(origin, target):
    try:
        parts = urlsplit(target)
    except ValueError:
        return None
    if parts.scheme or parts.netloc or not parts.path:
        return None
    resolved = (ROOT / origin).parent / unquote(parts.path)
    relative = os.path.relpath(resolved, ROOT)
    return relative if relative != ".." and not relative.startswith("../") else None


def stages(body):
    result = []
    for line in body.splitlines():
        cells = re.split(r"\s+\|\s+", line.strip().strip("|").strip(), maxsplit=2)
        if len(cells) == 3 and line.startswith("|") and STAGE.fullmatch(cells[0]):
            result.append({"id": cells[0], "entry": cells[1], "scope": cells[2],
                           "paths": [p for _, target in links(cells[1])
                                     if (p := local_link("README.md", target))]})
    return result


def note_info(path, data, mtime):
    body = data.decode("utf-8", errors="replace")
    lines = body.splitlines()
    headings = [s.partition(" ")[2].strip() for s in lines if s.startswith(("## ", "### "))]
    title = next((s[2:].strip() for s in lines if s.startswith("# ")), path)
    intro = next((s for s in lines if len(s) > 22 and not s.startswith(("#", "|", "!", " "))), "")
    local, external = {}, {}
    for label, target in links(body):
        if target.startswith(("http://", "https://")):
            external.setdefault(target, label)
        elif item := local_link(path, target):
            local.setdefault(item, label)
    excerpt = intro.partition("](")[0].rsplit("[", 1)[0] if "](" in intro else intro
    return {"path": path, "title": title, "intro": excerpt[:260].rstrip(),
            "headings": headings, "local": local, "external": external,
            "hash": digest(data), "mtime": mtime}


def inventory():
    catalog = read_json(CATALOG)
    baseline = read_json(HERE / "revisions.json", {})
    notes, hashes, code = {}, {}, set()
    for folder, dirs, names in os.walk(ROOT):
        dirs[:] = sorted(d for d in dirs if not d.startswith(".") and d not in
                         {"math_tools", "__pycache__", "node_modules", "build", "target"})
        for name in sorted(names):
            path = Path(folder) / name
            rel = path.relative_to(ROOT).as_posix()
            if path.is_symlink() or path.suffix not in CODE | {".md"}:
                continue
            if path.suffix in CODE:
                code.add(rel)
                if rel not in baseline:
                    continue
            try:
                with path.open("rb") as f:
                    data = f.read()
                    mtime = os.fstat(f.fileno()).st_mtime
            except FileNotFoundError:
                continue
            hashes[rel] = digest(data)
            if path.suffix == ".md":
                notes[rel] = note_info(rel, data, mtime)
                if rel == "README.md":
                    progress = stages(data.decode("utf-8", errors="replace"))
    if "README.md" not in notes:
        raise ValueError("研究目录缺少 README.md")
    index = {}
    for row in progress:
        for p in row["paths"]:
            index.setdefault(p, []).append(row["id"])
    for card in catalog["cards"].values():
        files = card["notes"] + card["code"]
        for p in files:
            if p not in hashes and (ROOT / p).is_file() and (p.startswith("math_tools/") or Path(p).suffix in {".json", ".gz", ".npz"}):
                hashes[p] = digest((ROOT / p).read_bytes())
        card["changed"] = [p for p in files if hashes.get(p) != baseline.get(p) or
                           p not in hashes or p not in baseline]
    for p, note in notes.items():
        note["stages"] = index.get(p, [])
        note["code"] = sorted(c for c in code if Path(c).with_suffix(".md").as_posix() == p or
                              c in note["local"])
        note["cards"] = [k for k, v in catalog["cards"].items() if p in v["notes"]]
        note["related"] = [k for k, v in catalog["cards"].items() if k not in note["cards"]
                           and any(n in note["local"] for n in v["notes"])]
        note["cited_by"] = [k for k, other in notes.items() if k != p and p in other["local"]]
        cited = {url.split("#")[0] for url in note["external"]}
        note["known_sources"] = [s for s, (_, url, _) in catalog["sources"].items()
                                 if url.split("#")[0] in cited]
    return catalog, notes, progress


def stage_number(label):
    if label.isdecimal():
        return int(label)
    if not STAGE.fullmatch(label):
        raise ValueError("请输入目录中的中文或阿拉伯阶段编号")
    digits = {c: i for i, c in enumerate("零一二三四五六七八九")}
    digits.update({"两": 2, "〇": 0})
    total = section = part = 0
    for c in label:
        if c in digits:
            part = 10*part + digits[c]
        elif c == "万":
            total += (section + part or 1)*10000
            section = part = 0
        else:
            section += (part or 1)*{"十": 10, "百": 100, "千": 1000}[c]
            part = 0
    return total + section + part


def stage_tools(catalog, notes, rows, label=None):
    if not rows:
        raise ValueError("当前目录没有登记阶段")
    number = stage_number(label if label is not None else rows[-1]["id"])
    sections = {key: topic for key, route in catalog["routes"].items()
                for start, end, topic in route.get("stage_groups", []) if start <= number <= end}
    row = next((r for r in rows if stage_number(r["id"]) == number), None)
    has_row = row is not None
    if not has_row:
        if not sections:
            raise ValueError(f"当前目录没有登记第 {label} 阶段")
        row = {"id": str(number), "scope": "阶段摘要的主题导航", "paths": []}
    stage_notes = {p: notes[p] for p in row["paths"] if p in notes}
    stage_paths = {p for p in row["paths"] if (ROOT / p).is_file()}
    direct = {k for k, card in catalog["cards"].items() if stage_paths.intersection(card.get("notes", ()))}
    # A compact in-memory catalogue can supply membership only on the note side.
    direct.update(k for note in stage_notes.values() for k in note.get("cards", ())
                  if k in catalog["cards"] and "notes" not in catalog["cards"][k])
    covered = {p for k in direct for field in ("notes", "code") for p in catalog["cards"][k].get(field, ())}
    related = {k for note in stage_notes.values() for k in note["related"]} - direct
    cited_stages = {stage_number(s) for n in stage_notes.values() for p in n.get("local", [])
                    if p in notes and p != "README.md" for s in notes[p].get("stages", [])}
    routes = {}
    for key, route in catalog["routes"].items():
        groups = route.get("stage_groups", [])
        if groups and key not in sections:
            if not any(start <= cited <= end for start, end, _ in groups for cited in cited_stages):
                continue
            basis = "由稿件引用找到的候选"
        elif route["check"] in direct or (key in sections and direct.intersection(route.get("cards", []))):
            basis = "本阶段工具卡"
        elif key in sections:
            basis = "按主索引摘要编排"
        elif route["check"] in related:
            basis = "由稿件引用找到的候选"
        else:
            continue
        routes[key] = {"basis": basis, "section": sections.get(key),
                       "command": f"python3 -B math_tools/tool.py route {key}", "open_input": route["need"]}
    code = sorted({p for n in stage_notes.values() for p in n["code"]} |
                  {p for k in direct for p in catalog["cards"][k]["code"]})
    workspace_lean = {}
    for p in code:
        if p.endswith(".lean") and not p.startswith("math_tools/") and (ROOT/p).is_file():
            source = (ROOT/p).read_text()
            workspace_lean[p] = {
                "declarations": [{"name": m.group(1), "line": i}
                                 for i, line in enumerate(source.splitlines(), 1)
                                 if (m := re.match(r"^theorem\s+([\w']+)", line))],
                "axiom_queries": re.findall(r"^\s*#print\s+axioms\s+([\w.']+)", source, re.M),
                "check": "python3 -B math_tools/tool.py explore " + shlex.quote(p)}
    return {"stage": row["id"], "in_stage_table": has_row, "scope": row["scope"], "notes": row["paths"],
            "cards": {k: {"lean": catalog["cards"][k].get("lean", []),
                          "changed_sources": catalog["cards"][k].get("changed", []),
                          "open_input": catalog["cards"][k]["open"],
                          "command": f"python3 -B math_tools/tool.py show {k}",
                          **{field: catalog["cards"][k][field] for field in CARD_REVIEW
                             if field in catalog["cards"][k]}} for k in sorted(direct)},
            "cited_cards": sorted(related), "routes": routes,
            "code": code, "workspace_lean": workspace_lean,
            "awaiting_card": [p for p in row["paths"] if p not in stage_paths or p not in covered]}


def link(path, title=None):
    return f"[{title or Path(path).name}](../{path})"


def show_card(key, card, sources):
    lines = [f"### {key} · {card['title']}", "", f"**性质**　{card['kind']}",
             "", f"**所需假设**　{card['assumes']}", "", f"**可得结论**　{card['gives']}"]
    for field, title in CARD_REVIEW.items():
        if value := card.get(field):
            if isinstance(value, list):
                lines += ["", f"**{title}**", "", *(f"- {item}" for item in value)]
            else:
                lines += ["", f"**{title}**　{value}"]
    lines += [
             "", f"**待补或适用边界**　{card['open']}", "",
             "原稿　" + " · ".join(link(p) for p in card["notes"]), "",
             "代码与证书　" + " · ".join(link(p) for p in card["code"])]
    if card.get("lean"):
        lines += ["", "Lean　" + "、".join(f"`YMTools.{name}`" for name in card["lean"])]
    lines += ["", "对照　" + " · ".join(f"[{sources[s][0]}]({sources[s][1]})" for s in card["refs"])]
    if card["changed"]:
        lines += ["", "整理后发生变更或尚未登记　" + " · ".join(link(p) for p in card["changed"])]
    return "\n".join(lines)


def render_stage_cards(catalog, notes, rows, start, end=None):
    first = stage_number(start)
    last = first if end is None else stage_number(end)
    if last < first:
        raise ValueError("结束阶段须不早于起始阶段")
    lines = [f"# 第 {first}–{last} 阶段的数学工具卡" if first < last else f"# 第 {first} 阶段的数学工具卡",
             "", "复算命令从项目根目录运行。卡片中的正向结论以各自的输入为前提。", ""]
    seen = set()
    for number in range(first, last + 1):
        stage = stage_tools(catalog, notes, rows, str(number))
        explicit = {k for k in stage["cards"] if catalog["cards"][k].get("stage") == number}
        keys = explicit or set(stage["cards"])
        if stage["awaiting_card"] or not keys:
            raise ValueError(f"第 {number} 阶段还有原稿没有配套工具卡")
        for key in sorted(keys - seen):
            card = catalog["cards"][key]
            missing = [field for field in CARD_REVIEW if not card.get(field)]
            if missing:
                raise ValueError(f"{key} 缺少核查字段 {'、'.join(missing)}")
            lines += [show_card(key, card, catalog["sources"]), ""]
        seen.update(keys)
    return "\n".join(lines)


def route_stage_lines(route):
    return [f"- 第 {start}–{end} 阶段　{topic}" for start, end, topic in route.get("stage_groups", [])]


def render_guide(catalog):
    lines = ["# 数学工具与组合条件", "",
             "按命题查假设、结论及未闭合的条件；每个代号也可交给命令行的 show 或 route。", ""]
    for key, route in catalog["routes"].items():
        lines += [f"## {route['title']}", "", f"`{key}`　" + " → ".join(route["cards"]),
                  "", route["match"], "", "**待证输入**　" + route["need"], ""]
        if groups := route_stage_lines(route):
            lines += ["阶段摘要导航", "", *groups, ""]
    lines += ["## 命题与复算", ""]
    for key, card in catalog["cards"].items():
        lines.extend([show_card(key, card, catalog["sources"]), ""])
    lines += ["## 外部原始材料的用途", ""]
    for title, url, purpose in catalog["sources"].values():
        lines.append(f"- {purpose} [{title}]({url})")
    return "\n".join(lines) + "\n"


def stage_link_text(entry):
    return re.sub(r"(\]\()(?!(?:https?://|#|/))", r"\1../", entry)


def live_text(catalog, notes, progress, feeds, lean):
    navigation = "[可调用的数学工具](TOOLS.md) · [命令和复核方法](README.md)"
    receipt = read_json(STATE / "public.json", {})
    sha, url = receipt.get("public_commit"), receipt.get("public_url")
    if url and sha:
        navigation += f" · [已核对的开源版 {sha[:8]}]({url}/tree/{sha})"
    lines = ["# 主控研究动态", "", f"主索引最新编号为**{progress[-1]['id'] if progress else '未编号'}**，"
             f"共收录 {len(progress)} 个已编号阶段和 {len(notes)} 份研究稿。"
             "日期来自源文件或公开源。直接共引或引用给出候选组合，命题的适用范围见专项工具。",
             "", navigation, "",
             "从项目根目录运行 `python3 -B math_tools/tool.py stage`，可读出最新编号的工具、Lean 定理及待证输入。"
             "命令末尾可接任意已收录的阶段编号。", ""]
    if progress:
        current = stage_tools(catalog, notes, progress)
        active = [f"`{r['command']}`" for r in current["routes"].values()
                  if r["basis"] in ("本阶段工具卡", "按主索引摘要编排")]
        if active:
            lines += ["本阶段可直接查阅的路线　" + " · ".join(active), ""]
        missing = [row["id"] for row in progress if not any(notes.get(p, {}).get("cards") for p in row["paths"])]
        if missing:
            lines += ["近六个已有阶段记录、尚待整理为工具卡的编号　" + "、".join(missing[-6:]), ""]
    lines += ["## 最近改动的研究稿", ""]
    recent = sorted((n for p, n in notes.items() if p != "README.md"), key=lambda n: -n["mtime"])[:9]
    for n in recent:
        stage = "、".join(n["stages"]) if n["stages"] else "未在阶段表中单列"
        lines += [f"### {link(n['path'], n['title'])}", "", f"{utc(n['mtime'])} · {stage}", ""]
        if n["intro"]:
            lines += [n["intro"] + ("…" if len(n["intro"]) == 260 else ""), ""]
        if n["headings"]:
            lines += ["原稿小节　" + " · ".join(n["headings"][:3]), ""]
        if n["cards"] or n["related"]:
            lines += ["已有工具　" + "、".join(n["cards"] or ["本稿尚未单列"]) +
                      ("。原稿直接引用相关工具的材料　" + "、".join(n["related"]) if n["related"] else ""), ""]
        if n["code"]:
            lines += ["关联代码　" + " · ".join(link(x) for x in n["code"][:4]), ""]
        if n["external"]:
            lines += ["原稿引用　" + " · ".join(f"[{label}]({url})" for url, label in
                       list(n["external"].items())[:3]), ""]
        if n["cited_by"]:
            lines += ["引用本稿的研究稿　" + " · ".join(link(p) for p in n["cited_by"][:4]), ""]
    lines += ["## 需要回读的工具卡", ""]
    changed = [f"- {key}　" + " · ".join(link(p) for p in card["changed"])
               for key, card in catalog["cards"].items() if card["changed"]]
    lines += (changed or ["本次扫描中，已登记的原稿与复算代码均与整理时指纹相符。"])
    lines += ["", "## Lean 内核最近检查", "", (lean or {}).get("summary", "等待首次检查。"), "",
              "## 公开材料的新增候选", ""]
    for label, feed in (feeds or {}).items():
        lines.append(f"- {label}　{feed['status']} · {utc(feed['checked'])}")
        for entry in feed.get("items", [])[:5]:
            lines.append(f"  - [{entry['title']}]({entry['url']})")
    if not feeds:
        lines.append("公开源等待首次读取。")
    lines += ["", "## 已编号阶段", "", "以下标题和适用范围取自主控的阶段表。", ""]
    for row in reversed(progress):
        lines.append(f"- **{row['id']}**　{stage_link_text(row['entry'])}　{row['scope']}")
    return "\n".join(lines) + "\n"


def refresh():
    STATE.mkdir(exist_ok=True)
    with (STATE / "refresh.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        catalog, notes, progress = inventory()
        feeds = read_json(STATE / "feeds.json", {})
        lean = read_json(STATE / "lean.json")
        write_changed(HERE / "TOOLS.md", render_guide(catalog))
        write_changed(HERE / "LIVE.md", live_text(catalog, notes, progress, feeds, lean))
    return len(notes), len(progress)
