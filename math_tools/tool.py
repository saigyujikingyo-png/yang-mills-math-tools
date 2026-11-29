"""Command-line entry point for the shared Yang–Mills research library."""

import argparse
import fcntl
import json
import os
import signal
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

import feeds
import formal
from library import CATALOG, HERE, ROOT, STATE, digest, inventory, read_json, refresh, stage_tools, write_changed

PERIOD = 60
PROCESS_LOCK = STATE / "monitor.lock"


def report(value):
    print(json.dumps(value, ensure_ascii=False, indent=2))


def monitor_pid():
    STATE.mkdir(exist_ok=True)
    with PROCESS_LOCK.open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            lock.seek(0)
            text = lock.read().strip()
            return int(text) if text.isdigit() else -1
        return None


def watch():
    with PROCESS_LOCK.open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return 0
        lock.seek(0)
        lock.truncate()
        lock.write(str(os.getpid()))
        lock.flush()
        running = True

        def stop(_signum, _frame):
            nonlocal running
            running = False

        signal.signal(signal.SIGTERM, stop)
        signal.signal(signal.SIGINT, stop)
        while running:
            start = time.monotonic()
            try:
                record = read_json(STATE / "lean.json", {})
                if (record.get("hash") != formal.fingerprint() or
                        (not record.get("ok") and time.time() - record.get("checked", 0) >= 600)):
                    formal.check()
                if (STATE / "public.json").exists() and (HERE / "release.py").is_file():
                    import release
                    release.sync(automatic=True)
                feeds.update()
                notes, stages = refresh()
                state = {"last_success": time.time(), "notes": notes, "stages": stages}
            except Exception as exc:
                state = read_json(STATE / "monitor.json", {})
                state["last_error"] = str(exc)
                state["last_error_time"] = time.time()
            write_changed(STATE / "monitor.json", json.dumps(state, ensure_ascii=False) + "\n")
            while running and time.monotonic() - start < PERIOD:
                time.sleep(min(1, max(0, PERIOD - (time.monotonic() - start))))
    return 0


def follow():
    if (pid := monitor_pid()) is not None:
        return pid
    with (STATE / "monitor.log").open("ab") as log:
        child = subprocess.Popen([sys.executable, "-B", str(Path(__file__).resolve()), "_watch"],
                                 cwd=ROOT, stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                                 start_new_session=True, close_fds=True)
    for _ in range(60):
        pid = monitor_pid()
        if pid and pid > 0:
            return pid
        if child.poll() not in (None, 0):
            raise RuntimeError("监视进程启动失败，见 .runtime/monitor.log")
        time.sleep(0.1)
    raise RuntimeError("监视进程尚未取得本地锁")


def show(key, want_route):
    catalog, _, _ = inventory()
    choices = catalog["routes" if want_route else "cards"]
    if key not in choices:
        raise ValueError("可用代号有 " + "、".join(choices))
    item = choices[key].copy()
    cards = item["cards"] if want_route else [key]
    if want_route:
        item["steps"] = [{"id": k, **catalog["cards"][k]} for k in cards]
    names = dict.fromkeys(r for k in cards for r in catalog["cards"][k]["refs"])
    item["sources"] = {r: catalog["sources"][r] for r in names}
    report(item)


def search(term):
    catalog, notes, stages = inventory()
    needle = term.casefold()
    hits = lambda v: needle in json.dumps(v, ensure_ascii=False).casefold()
    relevant = [n for n in notes.values() if hits([n["path"], n["title"], n["intro"],
                                                   n["headings"], n["external"], n["code"]])]
    report({"cards": [k for k, v in catalog["cards"].items() if hits([k, v])],
            "stages": [r for r in stages if hits(r)],
            "notes": sorted(relevant, key=lambda n: -n["mtime"])})


def record_revision(path, expected):
    cards = read_json(CATALOG)["cards"].values()
    if not any(path in c["notes"] or path in c["code"] for c in cards):
        raise ValueError("给定文件尚未被工具卡引用")
    STATE.mkdir(exist_ok=True)
    with (STATE / "revisions.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if digest((ROOT / path).read_bytes()) != expected:
            raise ValueError("源文件已继续变化，请对照所读版本的 SHA-256")
        revisions = read_json(HERE / "revisions.json", {})
        revisions[path] = expected
        write_changed(HERE / "revisions.json",
                      json.dumps(revisions, ensure_ascii=False, indent=2, sort_keys=True) + "\n")
    refresh()


def lean_rat(value):
    return f"({value.numerator}/{value.denominator} : Rat)"


def fraction_arg(value):
    try:
        return Fraction(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise argparse.ArgumentTypeError("请输入有理数，分母须非零") from exc


def bound(args):
    if args.k < 1:
        raise ValueError("倍数 k 至少为 1")
    if args.delta is not None:
        d = args.delta
    else:
        if args.blocks is None or args.per_block is None or args.blocks < 1:
            raise ValueError("请提供 --delta，或同时给出正块数 --blocks 与 --per-block")
        if not 0 <= args.per_block <= 1:
            raise ValueError("每块的平方 Hellinger 上界须在 [0,1] 内")
        d = min(Fraction(1), 28 * args.blocks * args.per_block)
    if (args.delta is not None and args.per_block is not None) or not 0 <= d <= 1:
        raise ValueError("请选用一种输入；纯度误差上界须在 [0,1] 内")
    if not 0 <= args.cut_error <= 1:
        raise ValueError("相对迹误差须在 [0,1] 内")
    if args.blocks is not None and args.cut_error:
        raise ValueError("块距离使用原正路径律；截断矩阵的纯度上界请通过 --delta 单独输入。")
    # If the supplied d bounds the truncated deficit, the one-sided trace
    # comparison yields a full deficit ≤ d + 2e. Keep the rational certificate.
    full = min(Fraction(1), d + 2*args.cut_error)
    if full >= Fraction(1, 2):
        if args.emit_lean:
            raise ValueError("该预算没有给出 q<1，不能导出收缩的 Lean 实例")
        report({"input_deficit_bound": str(d), "full_deficit_bound": str(full),
                "contraction": False, "reason": "当前误差预算未给出 q<1"})
        return
    q = full / (1-full)
    if args.emit_lean:
        print("import YMTools\n")
        print("example (xs : List Rat) (hx : ∀ x ∈ xs, 0 ≤ x ∧ x ≤ 1)")
        ceiling = min(Fraction(1), 2*q**args.k)
        if 2*q**args.k > 1:
            print("    :")
        elif args.blocks is not None:
            total = args.blocks * args.per_block
            print("    (joint : Rat) (hpur : 1 - YMTools.purity xs ≤ 4*joint)")
            print(f"    (hchain : joint ≤ 7*{lean_rat(total)}) :")
        elif args.cut_error:
            print("    (cut r r₂ : Rat) (hu : 0 ≤ YMTools.purity xs) (hc : 0 ≤ cut)")
            print(f"    (hret : 1-{lean_rat(args.cut_error)} ≤ r) (h₂ : r₂ ≤ 1)")
            print(f"    (hcut : 1-{lean_rat(d)} ≤ cut) (hid : r^2*cut = YMTools.purity xs*r₂) :")
        else:
            print(f"    (hp : 1 - {lean_rat(full)} ≤ YMTools.purity xs) :")
        print(f"    1 - YMTools.purity (xs.map (· ^ {args.k})) ≤ {lean_rat(ceiling)} := by")
        if 2*q**args.k > 1:
            print(f"  have hn : ∀ y ∈ xs.map (· ^ {args.k}), 0 ≤ y := by")
            print("    intro y hy\n    obtain ⟨x, h, rfl⟩ := List.mem_map.mp hy")
            print("    exact Rat.pow_nonneg (hx x h).1")
            print("  have h := YMTools.purity_nonneg _ hn\n  grind")
            return
        if args.blocks is not None or args.cut_error:
            if args.blocks is not None:
                print(f"  have hb := YMTools.block_purity_budget (1-YMTools.purity xs) joint "
                      f"{lean_rat(total)} hpur hchain")
                expr = "28*" + lean_rat(total)
            else:
                print(f"  have hb := YMTools.trace_cutoff_deficit (YMTools.purity xs) cut r r₂ "
                      f"{lean_rat(args.cut_error)} {lean_rat(d)} hu hc "
                      "(by decide +kernel) (by decide +kernel) (by decide +kernel) "
                      "(by decide +kernel) hret h₂ hcut hid")
                expr = lean_rat(d) + "+2*" + lean_rat(args.cut_error)
            print(f"  rw [show {expr} = {lean_rat(full)} by decide +kernel] at hb")
            print(f"  have hp : 1-{lean_rat(full)} ≤ YMTools.purity xs := by grind")
        print(f"  have h := YMTools.long_circle_deficit xs {lean_rat(full)} {lean_rat(q)} "
              f"{args.k-1} hx (by decide +kernel) hp (by decide +kernel)")
        print("  exact Rat.le_trans h (by decide +kernel)")
        return
    report({"input_deficit_bound": str(d), "relative_trace_error": str(args.cut_error),
            "full_deficit_bound": str(full), "q": str(q), "k": args.k,
            "excited_weight_bound": str(q**args.k),
            "long_deficit_bound": str(min(Fraction(1), 2*q**args.k)), "contraction": True,
            "hypotheses": "同一转移的整数倍时长。块预算要求真实条件平方 Hellinger 上界；截断预算要求同一转移的相对迹比较。Lean 实例的谱列表为有限有理数。"})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)
    for name in ("show", "route", "find", "note"):
        sub.add_parser(name).add_argument("key")
    for name in ("list", "status", "follow", "stop", "_watch", "lean"):
        sub.add_parser(name)
    sub.add_parser("stage").add_argument("number", nargs="?")
    sub.add_parser("refresh").add_argument("--feeds", action="store_true")
    explore = sub.add_parser("explore")
    explore.add_argument("path", nargs="?", default="-")
    explore.add_argument("--with-module", metavar="FILE.lean", help="同时导入一份研究工作区模块")
    reviewed = sub.add_parser("record-revision")
    reviewed.add_argument("path")
    reviewed.add_argument("sha256")
    b = sub.add_parser("bound")
    inputs = b.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--delta", type=fraction_arg)
    inputs.add_argument("--blocks", type=int)
    b.add_argument("--per-block", type=fraction_arg)
    b.add_argument("--cut-error", type=fraction_arg, default=Fraction(0))
    b.add_argument("--k", type=int, required=True)
    b.add_argument("--emit-lean", action="store_true")
    a = p.parse_args()
    if a.cmd == "bound":
        bound(a)
    elif a.cmd in {"show", "route"}:
        show(a.key, a.cmd == "route")
    elif a.cmd == "find":
        search(a.key)
    elif a.cmd == "record-revision":
        record_revision(a.path, a.sha256)
    elif a.cmd == "note":
        _, notes, _ = inventory()
        if a.key not in notes:
            raise ValueError("请使用相对项目根目录的稿件路径，可先用 find 检索。")
        report(notes[a.key])
    elif a.cmd == "list":
        c, _, rows = inventory()
        report({"latest_stage": rows[-1]["id"] if rows else None,
                "cards": {k: v["title"] for k, v in c["cards"].items()},
                "routes": {k: v["title"] for k, v in c["routes"].items()}})
    elif a.cmd == "stage":
        report(stage_tools(*inventory(), a.number))
    elif a.cmd == "refresh":
        if a.feeds:
            feeds.update(force=True)
        n, s = refresh()
        report({"notes": n, "stages": s})
    elif a.cmd == "lean":
        record = formal.check(force=True, verbose=True)
        refresh()
        if not record["ok"]:
            raise RuntimeError(record["error"])
        print(record["summary"])
    elif a.cmd == "explore":
        return formal.explore(a.path, a.with_module)
    elif a.cmd == "follow":
        report({"pid": follow(), "local_seconds": PERIOD, "public_hours": 6})
    elif a.cmd == "_watch":
        return watch()
    elif a.cmd == "stop":
        pid = monitor_pid()
        if pid is not None and pid > 0:
            os.kill(pid, signal.SIGTERM)
        report({"stop_requested": pid})
    else:
        record = read_json(STATE / "lean.json", {})
        report({"monitor_pid": monitor_pid(), **read_json(STATE / "monitor.json", {}),
                "lean_current": record.get("hash") == formal.fingerprint() and bool(record.get("ok")),
                "lean": record, "feeds": read_json(STATE / "feeds.json", {}),
                "public": read_json(STATE / "public.json", {})})
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, RuntimeError) as exc:
        sys.exit(str(exc))
