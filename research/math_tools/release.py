"""Build a standalone public source distribution and publish fast-forward updates."""

import argparse
import fcntl
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import formal
from library import CATALOG, HERE, ROOT, STATE, digest, inventory, read_json, route_stage_lines, write_changed

CHECKOUT = HERE / "open_source"
TARGET = STATE / "public-target.json"
RECEIPT = STATE / "public.json"
NAME = "yang-mills-math-tools"
DESCRIPTION = "Lean certificates and reproducible mathematical tools for four-dimensional Yang-Mills research"
TOOL_FILES = ["tool.py", "formal.py", "library.py", "feeds.py", "test_math_tools.py", "release.py",
              "lean/YMTools.lean", "lean/Audit.lean", "lean/lean-toolchain", "lean/lakefile.toml",
              "lean/lake-manifest.json", "publication/LICENSE", "publication/README.md"]
CALCULATIONS = ["bridge_recursion", "opposite_slice_purity", "physical_phase_pressure", "physical_spin_cutoff"]


def serial(value):
    return json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n"


def command(argv, *, cwd=CHECKOUT, env=None, check=True, timeout=120):
    proc = subprocess.run(argv, cwd=cwd, env=env, text=True, capture_output=True, timeout=timeout)
    if check and proc.returncode:
        raise RuntimeError((proc.stderr or proc.stdout or "命令失败")[-2300:].strip())
    return proc


def select_public_methods(catalog, allowed):
    pending = [k for k in catalog["cards"] if f"methods/{k}.md" not in allowed]
    if pending:
        for key in pending:
            del catalog["cards"][key]
        catalog["routes"] = {name: route for name, route in catalog["routes"].items()
                             if all(card in catalog["cards"] for card in route["cards"])}
        cited = {ref for card in catalog["cards"].values() for ref in card["refs"]}
        catalog["sources"] = {key: entry for key, entry in catalog["sources"].items() if key in cited}
    return sorted(f"methods/{key}.md" for key in pending)


def payload(catalog=None):
    if catalog is None:
        catalog = read_json(CATALOG)
    _, notes, stages = inventory()
    paths = ["math_tools/" + n for n in TOOL_FILES] + ["scalar/" + n + ".py" for n in CALCULATIONS]
    files = {p: (ROOT / p).read_bytes() for p in paths}
    files["LICENSE"] = files["math_tools/publication/LICENSE"]
    files[".gitignore"] = (b"__pycache__/\n.lake/\n.runtime/\nmath_tools/open_source/\n"
                            b"math_tools/yang-mills-math-tools.zip\nmath_tools/LIVE.md\nmath_tools/TOOLS.md\n")
    files["requirements-computations.txt"] = b"numpy==1.26.4\nscipy==1.11.4\nmpmath==1.2.1\n"
    files["scalar/__init__.py"] = b'"""Numerical checks for the Yang-Mills mathematical tools."""\n'
    files["math_tools/README.md"] = b"[Project, usage and license](../README.md) | [Methods](../METHODS.md)\n"
    by_stage = {}
    guide = ["# Mathematical tools / 数学工具", "", "## 组合路线", ""]
    for key, route in catalog["routes"].items():
        guide.extend([f"### {route['title']}", "", " → ".join(
            f"[{c}](methods/{c}.md)" for c in route["cards"]), "",
            route["match"], "", route["need"], ""])
        if groups := route_stage_lines(route):
            guide.extend(["阶段摘要导航", "", *groups, ""])
    guide.extend(["## 具体工具", ""])
    revisions = {}
    for key, card in catalog["cards"].items():
        path = f"methods/{key}.md"
        labels = {s for n in card["notes"] if n in notes for s in notes[n]["stages"]}
        for s in labels:
            by_stage.setdefault(s, []).append(key)
        card["notes"] = [path]
        card["code"] = [p for p in card["code"] if p in files]
        body = [f"# {card['title']}", "", card["kind"], "", "## 假设", "", card["assumes"],
                "", "## 结论", "", card["gives"], "", "## 适用范围和待证输入", "", card["open"], ""]
        if card.get("lean"):
            body.extend(["## Lean", "", " · ".join(f"`YMTools.{a}`" for a in card["lean"]),
                         "", "[Source](../math_tools/lean/YMTools.lean)", ""])
        if card["code"]:
            body.extend(["## 可复算代码", "", *[f"- [{p}](../{p})" for p in card["code"]], ""])
        body.extend(["## 外部参照", ""])
        for ref in card["refs"]:
            name, url, use = catalog["sources"][ref]
            body.append(f"- {use} [{name}]({url})")
        files[path] = ("\n".join(body) + "\n").encode()
        for p in [path, *card["code"]]:
            revisions[p] = digest(files[p])
        guide.append(f"- [{card['title']}]({path})　{card['kind']}")
    files["METHODS.md"] = ("\n".join(guide) + "\n").encode()
    files["math_tools/catalog.json"] = serial(catalog).encode()
    files["math_tools/revisions.json"] = serial(revisions).encode()
    readme = files["math_tools/publication/README.md"].decode() + "\n## 研究阶段与公开工具\n\n"
    readme += "| 阶段 | 本版关联的工具 | 可调用范围 |\n|---|---|---|\n"
    for row in stages:
        if row["id"] in by_stage:
            entries = " · ".join(f"[{k}](methods/{k}.md)" for k in by_stage[row["id"]])
            readme += f"| {row['id']} | {entries} | 假设和适用条件见相应工具卡 |\n"
    files["README.md"] = readme.encode()
    manifest = {p: digest(b) for p, b in sorted(files.items())}
    files["release-manifest.json"] = serial(manifest).encode()
    return files, digest(files["release-manifest.json"])


def write_files(root, files):
    for name, data in files.items():
        dest = root / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        if not dest.exists() or dest.read_bytes() != data:
            dest.write_bytes(data)


def verify(files):
    private_value = re.compile(rb"(?:gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{40,}|"
                               rb"-----BEGIN (?:OPENSSH |RSA |EC )?PRIVATE KEY-----|"
                               rb"/home/[^/\s]+/(?:Documents|\.codex)/)")
    for name, data in files.items():
        if private_value.search(data):
            raise ValueError(f"{name} 含有不属于公开包的本机路径或凭证格式")
    _, env, _ = formal.compiler()
    env = {**env, "PYTHONDONTWRITEBYTECODE": "1", "OPENBLAS_NUM_THREADS": "1"}
    with tempfile.TemporaryDirectory(dir=STATE, prefix="public-check-") as tmp:
        root = Path(tmp)
        write_files(root, files)
        command([sys.executable, "-B", "math_tools/tool.py", "lean"], cwd=root, env=env)
        command([sys.executable, "-B", "-m", "unittest", "discover", "-s", "math_tools",
                 "-p", "test_math_tools.py", "-q"], cwd=root, env=env)
        for module in CALCULATIONS:
            command([sys.executable, "-B", "-m", "scalar." + module], cwd=root, env=env)
        # Exercise the exported catalogue even when the original research tree is absent.
        catalog = read_json(root / "math_tools/catalog.json")
        audited = read_json(root / "math_tools/.runtime/lean.json")["axioms"]
        for key, card in catalog["cards"].items():
            if not all((root/p).is_file() for p in card["notes"] + card["code"]):
                raise RuntimeError(f"公开工具 {key} 有失效的代码或文档链接")
            if set(card.get("lean", [])) - audited.keys():
                raise RuntimeError(f"公开工具 {key} 引用了未通过公理核验的 Lean 定理")
        for key in catalog["routes"]:
            command([sys.executable, "-B", "math_tools/tool.py", "route", key], cwd=root, env=env)


def local_commit(files, fingerprint, prev):
    CHECKOUT.mkdir(exist_ok=True)
    if not (CHECKOUT / ".git").is_dir():
        if any(CHECKOUT.iterdir()):
            raise RuntimeError("独立发布目录已有其它文件")
        command(["git", "init", "-b", "main"])
    head = command(["git", "rev-parse", "--verify", "HEAD"], check=False).stdout.strip()
    if head and prev.get("local_commit") not in (head, None):
        raise RuntimeError("公开工作副本有独立的新提交，需要合并后再同步")
    for option in ([], ["--cached"]):
        if command(["git", "diff", *option, "--quiet"], check=False).returncode:
            raise RuntimeError("独立发布工作副本有待保留的修改")
    archive = HERE / (NAME + ".zip")
    if head and prev.get("signature") == fingerprint and archive.is_file():
        return head
    verify(files)
    old = read_json(CHECKOUT / "release-manifest.json", {})
    removed = sorted(set(old) - files.keys())
    write_files(CHECKOUT, files)
    if removed:
        command(["git", "rm", "--", *removed])
    command(["git", "add", "--", *sorted(files)])
    if command(["git", "diff", "--cached", "--quiet"], check=False).returncode:
        command(["git", "-c", "user.name=Yang-Mills Math Tools contributors",
                 "-c", "user.email=math-tools@contributors.invalid", "commit", "-m",
                 f"Publish verified mathematical tools {fingerprint[:12]}"])
    head = command(["git", "rev-parse", "HEAD"]).stdout.strip()
    with tempfile.NamedTemporaryFile(dir=STATE, delete=False) as tmp:
        path = Path(tmp.name)
    try:
        command(["git", "archive", "--format=zip", "--prefix=" + NAME + "/",
                 "--output=" + str(path), head])
        path.chmod(0o644)
        os.replace(path, archive)
    finally:
        path.unlink(missing_ok=True)
    return head


def gh_settings():
    private = STATE / "bin/gh"
    gh = str(private) if private.is_file() else shutil.which("gh")
    if not gh:
        raise RuntimeError("等待 GitHub CLI")
    env = {**os.environ, "GH_PROMPT_DISABLED": "1", "GIT_TERMINAL_PROMPT": "0",
           "GH_CONFIG_DIR": str(STATE / "gh-config")}
    return gh, env


def tree_paths(commit):
    return set(command(["git", "ls-tree", "-r", "-z", "--name-only", commit]).stdout.split("\0")) - {""}


def check_update_history(base, published, head, allowed):
    for earlier, later in ((base, published), (published, head)):
        if command(["git", "merge-base", "--is-ancestor", earlier, later], check=False).returncode:
            raise RuntimeError("待发布历史与已确认的远端版本分叉")
    # A file added and removed between releases would still travel in the Git history.
    for commit in command(["git", "rev-list", f"{published}..{head}"]).stdout.splitlines():
        extra = tree_paths(commit) - allowed
        if extra:
            raise RuntimeError(f"暂存历史 {commit[:12]} 含有清单外路径 " + ", ".join(sorted(extra)))


def enable_updates(base):
    STATE.mkdir(exist_ok=True)
    with (STATE / "public.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        config, receipt = read_json(TARGET, {}), read_json(RECEIPT, {})
        url = f"https://github.com/{config.get('owner')}/{config.get('name')}"
        if not re.fullmatch(r"[a-f0-9]{40}", base) or not config.get("created") or receipt.get("public_url") != url:
            raise ValueError("请提供本机已核对的公开仓完整提交号")
        if config.get("updates_from") == base:
            return
        if config.get("updates_from") or receipt.get("public_commit") != base:
            raise ValueError("持续更新的基准须为首次登记时已核对的公开版本")
        if "release-manifest.json" not in tree_paths(base):
            raise ValueError("公开版本缺少发布清单")
        config["updates_from"] = base
        write_changed(TARGET, serial(config))


def publish(head, config):
    gh, env = gh_settings()
    login = command([gh, "api", "user", "--jq", ".login"], env=env, check=False)
    if login.returncode:
        raise RuntimeError("未能核验 GitHub 登录，等待恢复后重试")
    owner = login.stdout.strip()
    if not re.fullmatch(r"[A-Za-z0-9-]+", owner):
        raise RuntimeError("GitHub 未返回有效登录名")
    if not config.get("owner") or owner.lower() != config["owner"].lower():
        raise RuntimeError("当前账户与已选发布账户不同")
    full = f"{owner}/{config['name']}"
    api = ["repos/" + full]
    info = command([gh, "api", *api], env=env, check=False)
    if info.returncode:
        if "404" not in info.stderr + info.stdout:
            raise RuntimeError("GitHub 尚未确认目标仓库状态")
        if config.get("created"):
            raise RuntimeError("已登记仓库当前不可见，等待核对原仓")
        command([gh, "repo", "create", full, "--public", "--description", DESCRIPTION], env=env)
        config.update(owner=owner, created=True)
        write_changed(TARGET, serial(config))
        info = command([gh, "api", *api], env=env)
    repo = json.loads(info.stdout)
    if (repo.get("private") is not False or repo["owner"]["login"].lower() != owner.lower() or
            not repo.get("permissions", {}).get("push")):
        raise RuntimeError("目标仓的公开性、所有者或可写权限与发布配置不符")
    if not config.get("created"):
        raise RuntimeError(f"{full} 已存在，本地没有该仓的发布记录。请另选新仓名或核对原仓。")
    if config.get("repo_id", repo["id"]) != repo["id"]:
        raise RuntimeError("同名仓库的 GitHub ID 已变化，等待核对原仓")
    if "repo_id" not in config:
        config["repo_id"] = repo["id"]
        write_changed(TARGET, serial(config))
    url = "https://github.com/" + full
    git = ["git", "-c", "credential.helper=", "-c",
           "credential.helper=!" + shlex.quote(gh) + " auth git-credential"]
    origins = command(["git", "remote"]).stdout.splitlines()
    if "origin" not in origins:
        command(["git", "remote", "add", "origin", url + ".git"])
    elif command(["git", "remote", "get-url", "origin"]).stdout.strip() != url + ".git":
        raise RuntimeError("独立仓已有不同的 origin")
    branch = repo["default_branch"] or "main"
    if branch != "main":
        raise RuntimeError("公开仓默认分支已改变，需要核对更新目标")
    command([*git, "push", "--porcelain", "--no-follow-tags", "--recurse-submodules=no",
             "origin", head + ":refs/heads/main"], env=env)
    remote = command([gh, "api", f"repos/{full}/git/ref/heads/main", "--jq", ".object.sha"], env=env)
    if remote.stdout.strip() != head:
        raise RuntimeError("远端提交与本次受测版本不同")
    return {"remote_status": "公开仓提交已核对", "public_url": url,
            "public_commit": head, "published": time.time()}


def sync(force=False, local_only=False, automatic=False):
    STATE.mkdir(exist_ok=True)
    with (STATE / "public.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        prev = read_json(RECEIPT, {})
        try:
            config = read_json(TARGET, {})
            base = config.get("updates_from")
            allowed = tree_paths(base) if base else None
            catalog = read_json(CATALOG)
            pending = select_public_methods(catalog, allowed) if base else []
            files, signature = payload(catalog)
            if base and (extra := set(files) - allowed):
                raise ValueError("发布候选含有清单外路径 " + ", ".join(sorted(extra)))
            head = local_commit(files, signature, prev)
            record = {**prev, "signature": signature, "local_commit": head,
                      "verified_files": len(files), "checked": time.time(),
                      "updates_from": base, "pending_paths": pending}
            record.pop("error", None)
            if config and not local_only and (not automatic or base):
                if force or head != prev.get("public_commit") or time.time()-prev.get("published", 0) > 6*3600:
                    try:
                        if base:
                            check_update_history(base, prev.get("public_commit") or base, head, allowed)
                        record.update(publish(head, config))
                    except (RuntimeError, OSError, subprocess.TimeoutExpired) as exc:
                        record.update(remote_status="公开更新待重试", error=str(exc))
            elif not config:
                record["remote_status"] = "本地公开包已核验"
        except (RuntimeError, OSError, ValueError, subprocess.TimeoutExpired) as exc:
            record = {**prev, "error": str(exc), "checked": time.time()}
        write_changed(RECEIPT, serial(record))
        return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--enable", metavar="OWNER/NEW_REPOSITORY")
    mode.add_argument("--follow-published", metavar="COMMIT",
                      help="以已核对的公开版本登记持续更新的路径范围")
    mode.add_argument("--local-only", action="store_true",
                      help="生成并独立验证本地开源包，全程禁用远端发布")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    if args.follow_published:
        try:
            enable_updates(args.follow_published)
        except (ValueError, OSError, RuntimeError) as exc:
            parser.exit(1, f"{exc}\n")
        print(serial({"updates_from": args.follow_published, "paths": len(tree_paths(args.follow_published))}))
        sys.exit(0)
    if args.enable:
        name = re.fullmatch(r"([A-Za-z0-9][A-Za-z0-9-]*)/([A-Za-z0-9][A-Za-z0-9._-]{0,98})", args.enable)
        if not name:
            parser.error("需要明确指定 OWNER/REPOSITORY")
        owner, repo = name.groups()
        target = read_json(TARGET, {})
        if target and (target.get("name") != repo or target.get("owner", "").lower() != owner.lower()):
            parser.error("已指定其他仓，不会自动改址")
        write_changed(TARGET, serial({**target, "owner": owner, "name": repo}))
    result = sync(force=args.force, local_only=args.local_only)
    print(serial(result))
    sys.exit(1 if result.get("error") else 0)
