"""Use the pinned Lean package and inspect the axioms of its public theorems."""

import fcntl
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from library import HERE, STATE, read_json, utc, write_changed

PACKAGE = HERE / "lean"
ALLOW = {"propext", "Classical.choice", "Quot.sound"}


def fingerprint():
    h = hashlib.sha256()
    for name in ("lean-toolchain", "lakefile.toml", "YMTools.lean", "Audit.lean"):
        h.update((PACKAGE / name).read_bytes())
        h.update(b"\0")
    return h.hexdigest()


def compiler():
    spec = (PACKAGE / "lean-toolchain").read_text().strip()
    version = spec.split(":v")[1]
    folder = spec.replace("/", "--").replace(":", "---")
    bins = [STATE / "elan/toolchains" / folder / "bin",
            Path.home() / ".elan/toolchains" / folder / "bin"]
    if p := shutil.which("lean"):
        bins.append(Path(p).parent)
    for b in bins:
        if (b / "lean").is_file() and (b / "lake").is_file():
            result = subprocess.run([b / "lean", "--version"], cwd=PACKAGE,
                                    capture_output=True, text=True)
            if result.returncode == 0 and f"version {version}," in result.stdout:
                env = {**os.environ, "PATH": str(b) + os.pathsep + os.environ["PATH"]}
                return b / "lake", env, result.stdout.strip()
    raise RuntimeError(f"缺少 {spec}。项目私有安装方法见 math_tools/README.md。")


def check(force=False, verbose=False):
    STATE.mkdir(exist_ok=True)
    with (STATE / "lean.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        return _check(force, verbose)


def _check(force, verbose):
    source = fingerprint()
    cached = read_json(STATE / "lean.json", {})
    if not force and cached.get("hash") == source and cached.get("ok"):
        return cached
    now = time.time()
    try:
        lake, env, version = compiler()
        for args in ([lake, "build"], [lake, "env", "lean", "-DwarningAsError=true", "Audit.lean"]):
            result = subprocess.run(args, cwd=PACKAGE, env=env, text=True, capture_output=True)
            output = result.stdout + result.stderr
            if verbose:
                print(output, end="")
            if result.returncode:
                raise RuntimeError(output[-5000:])
        found = {}
        for name, names in re.findall(r"'YMTools\.(\w+)' depends on axioms: \[([^\]]*)\]", output):
            found[name] = {s.strip() for s in names.split(",") if s.strip()}
        for name in re.findall(r"'YMTools\.(\w+)' does not depend on any axioms", output):
            found[name] = set()
        public = set(re.findall(r"^theorem\s+(\w+)", (PACKAGE / "YMTools.lean").read_text(), re.M))
        if public != found.keys() or any(items - ALLOW for items in found.values()):
            raise RuntimeError(f"公理检查未覆盖全部公开定理，或引入了额外公理。{found}")
        record = {"hash": source, "ok": True, "version": version,
                  "axioms": {k: sorted(v) for k, v in found.items()}, "checked": now,
                  "summary": f"{utc(now)}，Lean {version.split('version ')[1].split(',')[0]} "
                             f"已编译 {len(found)} 个公开定理并复核运用例。公理清单见 lean 命令。"}
    except (RuntimeError, OSError) as exc:
        record = {"hash": source, "ok": False, "checked": now, "error": str(exc),
                  "summary": f"{utc(now)}，当前 Lean 源码的核验未通过。详见 status 的 lean.error。"}
    write_changed(STATE / "lean.json", json.dumps(record, ensure_ascii=False, indent=2) + "\n")
    return record


def explore(path, module=None):
    record = check()
    if not record["ok"]:
        raise RuntimeError(record["error"])
    lake, env, _ = compiler()
    source = sys.stdin.read() if path == "-" else Path(path).read_text()
    lean = [lake, "env", "lean", "-DwarningAsError=true"]
    if not module:
        return subprocess.run([*lean, "--stdin"], cwd=PACKAGE, env=env, text=True, input=source).returncode
    module = Path(module)
    if module.suffix != ".lean":
        raise ValueError("本地模块需要一份 .lean 源文件")
    with tempfile.TemporaryDirectory(dir=STATE, prefix="lean-module-") as folder:
        copy = Path(folder) / module.name
        shutil.copyfile(module, copy)
        env["LEAN_PATH"] = os.pathsep.join(filter(None, (folder, env.get("LEAN_PATH"))))
        built = subprocess.run([*lean, "--root="+folder, "-o", copy.with_suffix(".olean"), copy],
                               cwd=PACKAGE, env=env, text=True, capture_output=True)
        if built.returncode:
            sys.stderr.write(built.stdout + built.stderr)
            return built.returncode
        return subprocess.run([*lean, "--stdin"], cwd=PACKAGE, env=env, text=True, input=source).returncode
