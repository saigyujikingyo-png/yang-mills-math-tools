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
from itertools import product
from math import ceil, comb, factorial, floor, isqrt, prod
from pathlib import Path

import feeds
import formal
from library import (CATALOG, HERE, ROOT, STATE, digest, inventory, read_json,
                     refresh, render_stage_cards, stage_tools, write_changed)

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


def paired_count_scores(counts):
    """Per endpoint, return (active, lower retained, upper retained)."""
    if (not isinstance(counts, list) or len(counts) != 3
            or any(type(x) is not int or x < 0 for x in counts)):
        raise ValueError("计数须为三个非负整数 [正, 负, 零]。")
    plus, minus, zero = counts
    live = plus + minus
    total = live + zero
    if total < 2:
        raise ValueError("每一臂至少须有两份预定的独立提议。")
    active = Fraction(live, total)
    # Average the first active anchor and its first active partner over all orders.
    seen = Fraction(2 * plus * minus, total * (live - 1)) if live >= 2 else Fraction(0)
    missing = Fraction(1, total) if live == 1 else Fraction(0)
    upper = active - seen
    return active, upper - missing / 2, upper


def paired_law_scores(probabilities, draws):
    """Conditional mean scores and exact retained mass for a finite endpoint law."""
    if not isinstance(probabilities, list) or len(probabilities) != 2:
        raise ValueError("每臂需要 [正签概率, 负签概率]。")
    if any(type(x) not in (str, int, Fraction) for x in probabilities):
        raise ValueError("正负签概率请使用整数或有理数。")
    plus, minus = map(Fraction, probabilities)
    active = plus + minus
    if min(plus, minus) < 0 or active > 1:
        raise ValueError("正负签概率须非负且和至多为一。")
    conflict = 2 * plus * minus / active**2 if active else Fraction(0)
    missing = active * (1 - active)**(draws - 1)
    exact = active * (1 - conflict)
    upper = exact + missing * conflict
    return active, upper - missing / 2, upper, exact


def paired_block(rows, draws=None, risk=None):
    """Bound next/current survival on the unfiltered positive endpoint-pair law."""
    if not isinstance(rows, list) or not rows:
        raise ValueError("输入应为非空的端点对数组。")
    if (draws is None) == (risk is None):
        raise ValueError("请选择精确端点律或独立端点样本。")
    if draws is not None and (type(draws) is not int or draws < 2):
        raise ValueError("每臂的预定提议数至少为二。")
    if risk is not None and not 0 < risk < 1:
        raise ValueError("独立端点样本的总失败概率须严格介于零与一。")
    denomin = low = high = exact = total_weight = Fraction(0)
    for row in rows:
        fields = {"weight", "left", "right"} if draws is not None else {"left", "right"}
        if not isinstance(row, dict) or set(row) != fields:
            raise ValueError("每行须含 " + ", ".join(sorted(fields)) + "。")
        try:
            if draws is None:
                weight = 1
                left = paired_count_scores(row["left"])
                right = paired_count_scores(row["right"])
            else:
                if type(row["weight"]) not in (str, int, Fraction):
                    raise ValueError("端点权重请使用整数或有理数。")
                weight = Fraction(row["weight"])
                if weight < 0:
                    raise ValueError("端点权重须非负。")
                left = paired_law_scores(row["left"], draws)
                right = paired_law_scores(row["right"], draws)
                exact += weight * left[3] * right[3]
        except (TypeError, ZeroDivisionError) as exc:
            raise ValueError("端点权重和概率请使用整数或有理数字符串。") from exc
        total_weight += weight
        denomin += weight * left[0] * right[0]
        low += weight * left[1] * right[1]
        high += weight * left[2] * right[2]

    if draws is not None:
        if not denomin:
            raise ValueError("两端共同活跃的总体质量为零，留存比未定义。")
        return {"mode": "exact_endpoint_law", "draws_per_arm": draws,
                "active_pair_mass": str(denomin / total_weight),
                "retention_interval": [str(low / denomin), str(high / denomin)],
                "exact_retention": str(exact / denomin)}

    # At the true ratio r, each contrast (score - r * active) lies in
    # [-r, 1-r]. Two one-sided Hoeffding bounds share the error budget.
    n = len(rows)
    bits = ((2 * risk.denominator - 1) // risk.numerator).bit_length()
    radius_count = isqrt((n * bits) // 2)
    if 2 * radius_count**2 < n * bits:
        radius_count += 1
    lower, upper = Fraction(1, 4), Fraction(1)
    status = "no_observed_joint_activity"
    if denomin:
        lower = max(lower, (low - radius_count) / denomin)
        upper = min(upper, (high + radius_count) / denomin)
        status = "iid_bound"
        if lower > upper:
            lower, upper = Fraction(1, 4), Fraction(1)
            status = "outside_structural_range"
    return {"mode": "independent_endpoint_pairs", "endpoint_pairs": n,
            "risk_at_most": str(risk), "score_radius": str(Fraction(radius_count, n)),
            "observed_active_pair_mass": str(denomin / n),
            "retention_interval": [str(lower), str(upper)], "status": status}


def offcenter_block(signed_upper, energy_upper=None, target=None):
    """Certified upper inputs must use the same paired survivor law."""
    signed_upper = Fraction(signed_upper)
    if (energy_upper is None) == (target is None) or not 0 <= signed_upper <= 1:
        raise ValueError("需要 [0,1] 中的有符号谱比上界及一种非中心偏差预算。")
    if target is not None:
        target = Fraction(target)
        if not 0 < target <= Fraction(1,2):
            raise ValueError("目标异号概率须在 (0,1/2]。")
        budget = 2-2*signed_upper-4*target
        return {"target_mismatch": str(target), "feasible_with_this_cap": budget >= 0,
                "max_drift_upper": str(budget) if budget >= 0 else None}
    energy_upper = Fraction(energy_upper)
    if not 0 <= energy_upper <= 4:
        raise ValueError("有符号谱比上界须在 [0,1]，两端偏差平方差的上界须在 [0,4]。")
    mismatch = max(Fraction(0), (2-2*signed_upper-energy_upper)/4)
    return {"mismatch_lower": str(mismatch), "retention_upper": str(1-Fraction(3,2)*mismatch),
            "input_scope": "同一段的双臂幸存律 Γ 和同一签名归一。第一项为终端有符号平方范数与该段开始时幸存质量的比。"}


def tilt_blocks(rows, blocks):
    """Bound a positive circle's Laplace transform with certified prefix-tilt means."""
    if type(blocks) is not int or blocks < 1 or not isinstance(rows, list) or not rows:
        raise ValueError("需要正的物理段数和非空的倾斜层数组。")
    reached = score = Fraction(0)
    factors = {}
    for row in rows:
        if not isinstance(row, dict) or set(row) != {"s", "h", "mean_lower"}:
            raise ValueError("每层需要左端 s、宽度 h 和该倾斜律下的 mean_lower。")
        try:
            if any(type(x) not in (str, int, Fraction) for x in row.values()):
                raise ValueError("倾斜参数与均值下界应为有理数。")
            start, width, lower = (Fraction(row[key]) for key in ("s", "h", "mean_lower"))
        except ZeroDivisionError as exc:
            raise ValueError("有理数分母须非零。") from exc
        if start != reached:
            raise ValueError("此均值的倾斜律与前一层的终点不符。")
        if width <= 0 or not 0 <= lower <= 1:
            raise ValueError("宽度须为正，均值下界须在 [0,1]。")
        reached += width / blocks
        if reached > Fraction(1, 2):
            raise ValueError("公共字符判据要求最终倾斜参数至多为 1/2。")
        coefficient = 1 - 2 / (2 + 2*width + width**2)
        gain = coefficient * lower
        factor = 1 - gain
        factors[factor] = factors.get(factor, 0) + 1
        score += gain
    return {"blocks": blocks, "tilt_levels": len(rows), "tilt_reached": str(reached),
            "ratio_upper_product": [{"factor": str(f), "power": n} for f, n in factors.items()],
            "per_block_log_rate_lower": str(score / blocks),
            "input_scope": "各层 mean_lower 是该层正倾斜整圆律的总体下界，同时成立。"}


def shell_affinity(rows, tail_upper=None):
    """Bound the squared swap affinity for independent real Gaussian mode pairs."""
    if not isinstance(rows, list):
        raise ValueError("球谐模式输入须为 JSON 数组。")
    if tail_upper is not None and tail_upper < 0:
        raise ValueError("未计入模式的平方相关总和上界须非负。")
    lower_sum = upper_sum = Fraction(0)
    lower_factors, upper_factors = [], []
    for row in rows:
        if not isinstance(row, dict) or set(row) != {"multiplicity", "rho2_lower", "rho2_upper"}:
            raise ValueError("每组须给 multiplicity、rho2_lower 与 rho2_upper。")
        n = row["multiplicity"]
        if type(n) is not int or n <= 0:
            raise ValueError("每组模式的重数须为正整数。")
        try:
            lower = Fraction(row["rho2_lower"])
            upper = Fraction(row["rho2_upper"])
        except (ValueError, ZeroDivisionError, TypeError, OverflowError) as exc:
            raise ValueError("平方相关界须为有限有理数。") from exc
        if isinstance(row["rho2_lower"], bool) or isinstance(row["rho2_upper"], bool) or not 0 <= lower <= upper <= 1:
            raise ValueError("平方相关界须满足 0 ≤ lower ≤ upper ≤ 1。")
        lower_sum += n * lower
        upper_sum += n * upper
        lower_factors.append({"factor": str(1-upper), "power": n})
        upper_factors.append({"factor": str(1-lower), "power": n})
    tail_factor = Fraction(0) if tail_upper is None else max(Fraction(0), 1-tail_upper)
    full_lower = Fraction(0) if tail_upper is None else max(Fraction(0), 1-upper_sum-tail_upper)
    full_upper = Fraction(1, 1)/(1+lower_sum)
    if any(row["factor"] == "0" for row in upper_factors):
        full_upper = Fraction(0)
    return {"projected_sum_rho2": [str(lower_sum), str(upper_sum)],
            "full_squared_affinity_interval": [str(full_lower), str(full_upper)],
            "full_squared_lower_product": [{"factor": str(tail_factor), "power": 1}, *lower_factors],
            "full_squared_upper_product": upper_factors}


def spectral_window(q, purity_lower, combination_lower=None, correlator_bounds=None, *, midpoint=False):
    """Bound vacuum spectral weight in (0, -log(q)/h) for a contraction."""
    q, purity_lower = Fraction(q), Fraction(purity_lower)
    if not 0 < q < 1 or not 0 < purity_lower <= 1:
        raise ValueError("需要 0 < q < 1 和同扇区的正纯度下界 u ≤ 1。")
    if (combination_lower is None) == (correlator_bounds is None):
        raise ValueError("请提供组合下界或三个同时成立的关联界。")
    if midpoint:
        edge = (q + 1/q) / 2
        early, middle, late = Fraction(1, 2), 1 + edge, edge + Fraction(1, 2)
        cap = (edge - 1)**2 / 4
        vacuum_factor = 2
    else:
        early, middle, late = q, 1 + q, 1
        cap = (1 - q)**2 / 4
        vacuum_factor = 1
    if correlator_bounds is not None:
        early_upper, middle_lower, late_upper = map(Fraction, correlator_bounds)
        if early_upper < 0 or late_upper < 0 or middle_lower > 1:
            raise ValueError("三个单侧界必须与收缩探针的热关联范围 [0,1] 相容。")
        combination_lower = middle*middle_lower - early*early_upper - late*late_upper
    else:
        combination_lower = Fraction(combination_lower)
    if combination_lower > cap:
        raise ValueError("组合下界超过范数至多为 1 的探针所允许的核上界。")
    thermal_allowance = (1 - purity_lower)*cap
    vacuum_lower = (combination_lower - thermal_allowance) / (vacuum_factor * purity_lower)
    return {"thermal_combination_lower": str(combination_lower), "kernel_cap": str(cap),
            "thermal_allowance": str(thermal_allowance),
            "vacuum_combination_lower": str(vacuum_lower),
            "window_weight_lower": str(max(Fraction(0), vacuum_lower / cap))}


def spectral_band_upper(transfer_band, start, period, curvature_upper, vacuum_prob_lower=None,
                        *, sharp=False):
    """Bound the closed-band vacuum weight times its Gibbs probability on one circle."""
    low, high = map(Fraction, transfer_band)
    upper = Fraction(curvature_upper)
    if not isinstance(start, int) or not isinstance(period, int):
        raise ValueError("n=t/h 和 N=T/h 必须是整数。")
    if not 0 < low <= high < 1 or start < 0 or start + 2 >= period:
        raise ValueError("需要 0 < X_MIN ≤ X_MAX < 1，n ≥ 0，且 n+2 < N。")
    if upper < 0:
        raise ValueError("真实二阶差分非负，所给上界不能为负。")
    reflected_step = period - start - 2
    if sharp:
        # The paired kernel is log-concave in hE for these integer time steps.
        kernel_floor = min((x**start + x**reflected_step) * (1-x)**2 for x in (low, high))
    else:
        kernel_floor = (low**start + low**reflected_step) * (1-high)**2
    weighted_upper = min(Fraction(1), upper / kernel_floor)
    vacuum_upper = None
    if vacuum_prob_lower is not None:
        probability = Fraction(vacuum_prob_lower)
        if not 0 < probability <= 1:
            raise ValueError("同一扇区的真空概率下界须在 (0,1] 中。")
        vacuum_upper = str(min(Fraction(1), weighted_upper / probability))
    return {"paired_kernel_lower": str(kernel_floor),
            "gibbs_weighted_vacuum_band_upper": str(weighted_upper),
            "vacuum_band_upper": vacuum_upper}


def casimir_coercivity(margin=None):
    """Certify the optimal forward-cone comparison for the fixed 32-node stencil."""
    low, high = Fraction(75020, 10**7), Fraction(75025, 10**7)
    cells, root_scale = 4096, 2**24
    grid = 4*cells
    weight_lo, weight_hi = [], []
    previous_lo = 0
    for k in range(32):
        left_sum = right_sum = 0
        for j in range(k*cells+1, (k+1)*cells+1):
            rad = max(0, j*j-grid*grid)
            root = isqrt(rad*root_scale**2)
            upper_root = root + (root*root < rad*root_scale**2)
            left_sum += previous_lo
            previous_lo = j**3*root_scale - rad*upper_root
            right_sum += j**3*root_scale - rad*root
        denom = 6*grid**4*root_scale
        weight_lo.append(Fraction(left_sum, denom))
        weight_hi.append(Fraction(right_sum, denom))

    witness = Fraction(8902, 10000)
    at_witness = (256*witness**14*(1-witness)**3 *
                  sum(w*witness**k for k, w in enumerate(weight_lo, 1)) /
                  sum(witness**k for k in range(16)))
    if at_witness <= low:
        raise ArithmeticError("下界见证未越过目标")
    # high*(1+...+y^15) - 256*y^14*(1-y)^3*sum W_k^+ y^k.
    power = [high]*16 + [Fraction(0)]*34
    for k, weight in enumerate(weight_hi, 1):
        for j, coefficient in enumerate((1, -3, 3, -1)):
            power[14+k+j] -= 256*weight*coefficient
    degree = len(power)-1
    bernstein = [sum(power[k]*Fraction(comb(j, k), comb(degree, k)) for k in range(j+1))
                 for j in range(degree+1)]
    todo = [(bernstein, 0)]
    leaves = 0
    while todo:
        coefficients, depth = todo.pop()
        if min(coefficients) >= 0:
            leaves += 1
            continue
        if depth >= 20:
            raise ArithmeticError("全区间 Bernstein 上界未认证")
        left, right = [coefficients[0]], [coefficients[-1]]
        while len(coefficients) > 1:
            coefficients = [(a+b)/2 for a, b in zip(coefficients, coefficients[1:])]
            left.append(coefficients[0])
            right.append(coefficients[-1])
        todo.extend(((left, depth+1), (right[::-1], depth+1)))
    result = {"relative_gain_lower": str(low), "relative_gain_upper": str(high),
              "certified_cells": leaves, "rest_witness_y": str(witness)}
    if margin is not None:
        margin = Fraction(margin)
        if not 0 <= margin <= 1:
            raise ValueError("共同范数余量需位于 [0,1]")
        result["time_defect_lower_if_uniform_margin"] = str(margin/(1+high))
    return result


def positive_semidefinite(matrix):
    """Exact symmetric elimination, retaining null directions in a moment cone."""
    a = [list(row) for row in matrix]
    for i, row in enumerate(a):
        pivot = row[i]
        if pivot < 0 or (pivot == 0 and any(row[i+1:])):
            return False
        if pivot:
            for j in range(i+1, len(a)):
                ratio = row[j]/pivot
                for k in range(j, len(a)):
                    a[j][k] -= ratio*row[k]
    return True


def check_moment_cone(s):
    order = len(s)-1
    size = order//2+1
    if order % 2:
        tests = [(size, lambda j: s[j+1]), (size, lambda j: s[j]-s[j+1])]
    else:
        tests = [(size, lambda j: s[j]), (size-1, lambda j: s[j+1]-s[j+2])]
    for count, entry in tests:
        if not positive_semidefinite([[entry(i+j) for j in range(count)] for i in range(count)]):
            raise ValueError("输入违反 [0,1] 上的矩正性；原始热能差或含噪中心值须单独处理")


def transfer_strip(intervals, threshold, probe=None, vertex_budget=256):
    """Check a finite translated strip, or a soft trial state, on simultaneous moment bounds."""
    rho = Fraction(threshold)
    bounds = [tuple(map(Fraction, pair)) for pair in intervals]
    if not 0 < rho < 1 or len(bounds) < 2 or len(bounds) % 2:
        raise ValueError("需要 0 < ρ < 1 和 s₀ 至 s₂ᵣ₋₁ 的偶数个联合区间")
    if any(len(b) != 2 or b[0] > b[1] for b in bounds) or bounds[0][1] <= 0:
        raise ValueError("各矩需要有序的双端区间，零阶质量的上界须为正")
    if type(vertex_budget) is not int or vertex_budget < 0:
        raise ValueError("顶点检查预算应为非负整数")
    middle = [(lo+hi)/2 for lo, hi in bounds]
    error = [(hi-lo)/2 for lo, hi in bounds]
    if not any(error):
        check_moment_cone(middle)
    size = len(bounds)//2
    if probe is not None:
        probe = list(map(Fraction, probe))
        if len(probe) > size or not any(probe):
            raise ValueError("反向测试需要非零且次数小于时间平移数的多项式")

    def product_coeff(p, q):
        c = [Fraction(0)]*(len(p)+len(q)-1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                c[i+j] += a*b
        return c

    def contrast(p, q):
        c = product_coeff(p, q)
        return [rho*a-b for a,b in zip([*c,0], [0,*c])]

    def value(c, data):
        return sum(a*b for a,b in zip(c, data))

    # Monic center polynomials keep exact rank even for a singular midpoint.
    basis, norms = [], []
    for n in range(size):
        p = [Fraction(0)]*n+[Fraction(1)]
        for q, norm in zip(basis, norms):
            if norm > 0:
                ratio = value(contrast(p,q), middle)/norm
                for i, a in enumerate(q):
                    p[i] -= ratio*a
        basis.append(p)
        norms.append(value(contrast(p,p), middle))
    answer = {"translates": size, "threshold": str(rho)}
    for p in ([probe] if probe is not None else [])+basis:
        c = contrast(p,p)
        gain = -value(c,middle)-value(list(map(abs,c)),error)
        if gain > 0:
            square = product_coeff(p,p)
            norm_hi = value(square,middle)+value(list(map(abs,square)),error)
            if norm_hi <= 0:
                raise ValueError("区间与正的测试词范数不相容")
            ratio = rho+gain/norm_hi
            if ratio > 1:
                raise ValueError("区间与 [0,1] 上的谱支撑不相容")
            weight = gain/((1-rho)*sum(map(abs,p))**2)
            result = {**answer, "status": "soft_word", "polynomial": list(map(str,p)),
                    "contrast_lower": str(gain), "transfer_mean_lower": str(ratio),
                    "soft_weight_lower": str(weight),
                    "h2_normalized_energy_squared_upper_after_half_step": str((1-ratio)/ratio)}
            if weight <= 1:
                word_count = max(0, weight.denominator.bit_length()-weight.numerator.bit_length())
                if 2**word_count*weight <= 1:
                    word_count += 1
                result["sufficient_prefix_if_geometric_dense_mixture"] = word_count
            return result
    lower = []
    for i, p in enumerate(basis):
        row = [contrast(p,q) for q in basis]
        central = [value(c,middle) for c in row]
        central[i] -= sum(value(list(map(abs,c)),error) for c in row)
        lower.append(central)
    method = None
    if positive_semidefinite(lower):
        method = "matrix_interval_bound"
    elif 2**sum(e > 0 for e in error) <= vertex_budget:
        choices = [(lo,) if lo == hi else (lo,hi) for lo,hi in bounds]
        def positive_vertex(s):
            return positive_semidefinite([[rho*s[i+j]-s[i+j+1] for j in range(size)] for i in range(size)])
        if all(positive_vertex(s) for s in product(*choices)):
            method = "all_box_vertices"
    if method:
        return {**answer, "status": "finite_strip_upper", "certificate": method,
                "visible_pivot_lower_if_independent": str(1-rho),
                "visible_step_squared_upper_if_independent": str(rho**2/(4*(1-rho)))}
    return {**answer, "status": "unresolved"}


def transfer_chebyshev(degree, edge, compare=None, *, moments=None, square=None, source_mass=None,
                       missing_mass=0):
    """Enclose one positive reflection square and the transfer weight above a second edge."""
    a = Fraction(edge)
    b = a if compare is None else Fraction(compare)
    missing = Fraction(missing_mass)
    if type(degree) is not int or degree < 1 or not 0 < a <= b < 1 or missing < 0:
        raise ValueError("需要正整数阶数、0 < a ≤ b < 1 和非负的遗漏源总质量上界")
    def chebyshev(x):
        previous, current = Fraction(1), x
        for _ in range(1, degree):
            previous, current = current, 2*x*current-previous
        return current
    full_cap = chebyshev(2/a-1)**2
    band_cap = chebyshev(2*b/a-1)**2
    result = {"degree": degree, "edge": str(a), "comparison_edge": str(b),
              "max_square_on_unit_interval": str(full_cap), "max_square_to_comparison": str(band_cap),
              "ordinary_moment_error_amplification": str(chebyshev(1+2/a)**2),
              "missing_square_upper": str(missing*full_cap)}
    if moments is not None:
        if square is not None or source_mass is not None:
            raise ValueError("普通矩与直接测得的反射平方请分别输入")
        bounds = [tuple(map(Fraction,pair)) for pair in moments]
        if len(bounds) != 2*degree+1 or any(len(pair)!=2 or pair[0]>pair[1] for pair in bounds):
            raise ValueError("n 阶平方需零至 2n 阶的联合双端矩区间")
        if all(lo == hi for lo,hi in bounds):
            check_moment_cone([lo for lo,hi in bounds])
        # T_n(2x/a-1) in ordinary time translations. The same moment only appears once in its square.
        prev, p = [Fraction(1)], [Fraction(-1),2/a]
        for _ in range(1, degree):
            nxt = [Fraction(0)]*(len(p)+1)
            for j, value in enumerate(p):
                nxt[j] -= 2*value
                nxt[j+1] += 4*value/a
            for j, value in enumerate(prev):
                nxt[j] -= value
            prev, p = p, nxt
        coeff = [Fraction(0)]*(2*degree+1)
        for i, ci in enumerate(p):
            for j, cj in enumerate(p):
                coeff[i+j] += ci*cj
        lo = sum(c*(u if c < 0 else l) for c,(l,u) in zip(coeff,bounds))
        hi = sum(c*(l if c < 0 else u) for c,(l,u) in zip(coeff,bounds))
        square, source_mass = (lo,hi), bounds[0]
    if square is None and source_mass is None:
        return result
    if square is None or source_mass is None:
        raise ValueError("直接反射平方需同时给测到的源总质量区间")
    lo, hi = map(Fraction,square)
    mass_lo, mass_hi = map(Fraction,source_mass)
    if lo > hi or hi < 0 or not 0 < mass_lo <= mass_hi or lo > full_cap*mass_hi:
        raise ValueError("反射平方或源质量区间与正谱的范围不相容")
    lower = max(Fraction(0),lo)/(mass_hi+missing)
    upper = min(full_cap,(hi+missing*full_cap)/mass_lo)
    weight = max(Fraction(0),(lower-band_cap)/(full_cap-band_cap))
    return {**result, "normalized_square_interval": [str(lower),str(upper)],
            "weight_above_comparison_lower": str(weight),
            "single_order_excludes_comparison_edge": weight > 0}


def energy_square_depth(depth, degree, edge=Fraction(3,4)):
    """Exact Gamma(6) comparison for a point energy density with d fixed time differences."""
    edge = Fraction(edge)
    if type(depth) is not int or depth < 0 or type(degree) is not int or degree < 1 or not 0 < edge < 1:
        raise ValueError("时间差次数需非负，最大阶需为正，候选端点需在 (0,1) 内")
    coefficients = [(-1)**i*comb(2*depth,i) for i in range(2*depth+1)]
    moments = [sum(Fraction(c,(1+j+i)**6) for i,c in enumerate(coefficients)) for j in range(2*degree+1)]
    # T_n^2=(1+T_(2n))/2 avoids squaring two long time-translation lists.
    previous, current = [Fraction(1)], [Fraction(-1),2/edge]
    rows = []
    for k in range(2,2*degree+1):
        following = [Fraction(0)]*(k+1)
        for i, c in enumerate(current):
            following[i] -= 2*c
            following[i+1] += 4*c/edge
        for i, c in enumerate(previous):
            following[i] -= c
        previous, current = current, following
        if k % 2 == 0:
            mean = sum(c*m for c,m in zip(current,moments))/moments[0]
            square = (1+mean)/2
            rows.append({"degree": k//2, "comparison_square": str(square),
                         "certifies_physical_square_below_one": square < 1})
    return {"fixed_difference_depth": depth, "edge": str(edge), "orders": rows}


def energy_depth_rate(edge, slope, radius, rate):
    """Calibrate a growing difference depth against the full interval support of the T00 source."""
    edge, slope, radius, rate = map(Fraction,(edge,slope,radius,rate))
    if not 0 < edge < 1 or slope < 0 or radius <= 1 or rate < 1:
        raise ValueError("需有 0<a<1、非负时间差增长斜率、r>1、G≥1")
    x = edge*(radius+1)**2/(4*radius)
    if x >= 1:
        raise ValueError("所选 Chebyshev 参数对应的谱点必须位于候选边与 1 之间")
    power = slope.denominator
    required = radius**power*(1-x)**slope.numerator
    passed = rate**power < required
    return {"trial_transfer_point": str(x), "comparison_power": power,
            "required_growth_power_if_point_in_support": str(required),
            "proposed_asymptotic_growth_power_upper": str(rate**power),
            "excludes_point_if_asymptotic_bound_proved": passed,
            "exp_minus_2h_gap_upper_if_proved_for_point_energy_density": str(x) if passed else None}


def range_projection(s, penalty):
    """Riesz representer on the polynomial span with weight ((1-2x)^2+penalty) dμ."""
    weights = [(1+penalty)*s[i]-4*s[i+1]+4*s[i+2] for i in range(len(s)-2)]
    previous, polynomial = [], [Fraction(1)]
    previous_norm, cost = Fraction(1), Fraction(0)
    representer, levels, null = [], [], None
    for j in range((len(s)-1)//2):
        norm = sum(c*weights[j+k] for k,c in enumerate(polynomial))
        hit = sum(c*s[k] for k,c in enumerate(polynomial))
        if norm <= 0:
            if norm == 0 and hit:
                null = [c/hit for c in polynomial]
            break
        representer.append(Fraction(0))
        for k,c in enumerate(polynomial):
            representer[k] += hit*c/norm
        cost += hit**2/norm
        levels.append(cost/s[0])
        if 2*j+1 >= len(weights):
            break
        alpha = sum(c*weights[j+k+1] for k,c in enumerate(polynomial))/norm
        if j:
            alpha += polynomial[-2]
        following = [Fraction(0),*polynomial]
        for k,c in enumerate(polynomial):
            following[k] -= alpha*c
        for k,c in enumerate(previous):
            following[k] -= norm*c/previous_norm
        previous, polynomial, previous_norm = polynomial, following, norm
    return representer, levels, null


def energy_range_test(intervals, budget=Fraction(533,500), penalty=0, probe=None, vertex_budget=64):
    """Test finite linear matrix inequalities for (1-2X)u=v using simultaneous moments."""
    cap, lam = Fraction(budget), Fraction(penalty)
    bounds = [tuple(map(Fraction,pair)) for pair in intervals]
    if len(bounds)<3 or len(bounds)%2==0 or any(len(p)!=2 or p[0]>p[1] for p in bounds):
        raise ValueError("需要从零阶至 2r+2 阶的一组联合双端矩区间")
    if bounds[0][0]<=0 or cap<0 or lam<0 or type(vertex_budget) is not int or vertex_budget<0:
        raise ValueError("源总质量下界须为正，范数预算、正则参数和顶点预算须非负")
    middle = [(lo+hi)/2 for lo,hi in bounds]
    errors = [(hi-lo)/2 for lo,hi in bounds]
    exact = not any(errors)
    if exact:
        check_moment_cone(middle)
    optimum, levels, null = range_projection(middle,lam)
    size = (len(bounds)-1)//2
    def down(x):
        return Fraction(floor(x*10**12),10**12)
    result = {"degree": size-1, "budget": str(cap), "penalty": str(lam)}
    if exact:
        result["optimal_finite_cost_lower_rounded"] = list(map(str,map(down,levels)))
        result["annihilating_probe_with_nonzero_mean"] = null is not None
    candidates = []
    if probe is not None:
        p = list(map(Fraction,probe))
        if not any(p) or len(p)>size:
            raise ValueError("试词须非零，且给足至其次数两倍再加二的时间矩")
        candidates.append(("supplied",p))
    if null is not None:
        candidates.append(("null_direction",[(cap+1)*middle[0]*c for c in null]))
    if optimum:
        candidates.append(("midpoint_projection",optimum))
    for origin,p in candidates:
        square = [Fraction(0)]*(2*len(p)-1)
        for i,a in enumerate(p):
            for j,b in enumerate(p):
                square[i+j] += a*b
        # Gain is linear in the original s_k. Combine repeated times before taking interval bounds.
        gain = [Fraction(0)]*(len(square)+2)
        gain[0] -= cap
        for i,c in enumerate(p):
            gain[i] += 2*c
        for i,c in enumerate(square):
            gain[i] -= (1+lam)*c
            gain[i+1] += 4*c
            gain[i+2] -= 4*c
        lower = sum(c*(hi if c<0 else lo) for c,(lo,hi) in zip(gain,bounds))
        if lower>0:
            norm_upper = sum(c*(lo if c<0 else hi) for c,(lo,hi) in zip(square,bounds))
            if norm_upper<=0:
                raise ValueError("区间与非零测试词的正范数不相容")
            mass_upper = bounds[0][1]
            residual_squared = max(lam*lower/mass_upper, lower**2/(4*mass_upper*norm_upper))
            result.update(status="budget_excluded", witness=origin, normalized_gain_lower=str(down(lower/mass_upper)),
                          relative_residual_squared_lower=str(down(residual_squared)))
            if origin=="supplied":
                result["linear_moment_coefficients"] = list(map(str,gain))
            return result
    def matrix(s):
        weights = [(1+lam)*s[i]-4*s[i+1]+4*s[i+2] for i in range(len(s)-2)]
        return [[cap*s[0],*s[:size]]] + [[s[i],*weights[i:i+size]] for i in range(size)]
    lower_matrix = matrix(middle)
    radii = [(1+lam)*errors[i]+4*errors[i+1]+4*errors[i+2] for i in range(len(errors)-2)]
    lower_matrix[0][0] -= cap*errors[0]+sum(errors[:size])
    for i in range(size):
        lower_matrix[i+1][i+1] -= errors[i]+sum(radii[i:i+size])
    if positive_semidefinite(lower_matrix):
        return {**result,"status":"finite_matrix_positive","certificate":"matrix_lower_bound"}
    if not exact and 2**sum(v>0 for v in errors)<=vertex_budget:
        endpoints = [(lo,) if lo==hi else (lo,hi) for lo,hi in bounds]
        if all(positive_semidefinite(matrix(s)) for s in product(*endpoints)):
            return {**result,"status":"finite_matrix_positive","certificate":"all_box_vertices"}
    return {**result,"status":"unresolved"}


def energy_range_trial():
    """Certify the regularized trial on every decreasing tilt of the point-energy reference law."""
    grid, scale = 4096, 2**80
    d = Fraction(9,125)
    cap, residual = Fraction(533,500), Fraction(743,100000)
    targets = (cap,residual**2)
    # Enclose exp(-j/grid) in a common fixed-point arithmetic; alternating Taylor bounds at one step.
    step = Fraction(1,grid)
    exp_hi = sum((-step)**k/factorial(k) for k in range(9))
    decay_lo = floor(scale*(exp_hi-step**9/factorial(9)))
    decay_hi = ceil(scale*exp_hi)
    exp_bounds = [(scale,scale)]
    for _ in range(24*grid):
        lo,hi = exp_bounds[-1]
        exp_bounds.append((lo*decay_lo//scale,(hi*decay_hi+scale-1)//scale))

    def max_multipliers(low_a,high_a):
        if low_a*high_a<=0:
            qlo = 0
        else:
            qlo = min(abs(low_a),abs(high_a))*d.denominator
        qhi = max(abs(low_a),abs(high_a))*d.denominator
        ds = d.numerator*scale
        peak = min(qhi,max(qlo,ds))
        norm_num = (peak*scale*d.denominator)**2
        norm_den = (peak**2+ds**2)**2
        residual_den = (qlo**2+ds**2)**2
        return ((scale*norm_num+norm_den-1)//norm_den,
                (scale*ds**4+residual_den-1)//residual_den)

    outside = max_multipliers(scale-2*exp_bounds[-1][1],scale)
    if any(out*t.denominator>=scale*t.numerator for out,t in zip(outside,targets)):
        raise ArithmeticError("尾区间未能严格控制")
    tail_upper = [0,0]
    for j in reversed(range(24*grid)):
        left_lo,left_hi = exp_bounds[j]
        right_lo,right_hi = exp_bounds[j+1]
        mass_lo = right_lo * (scale-left_hi)**2 * j**5
        mass_hi = left_hi * (scale-right_lo)**2 * (j+1)**5
        maxima = max_multipliers(scale-2*left_hi,scale-2*right_lo)
        for i,(upper,target) in enumerate(zip(maxima,targets)):
            signed = upper*target.denominator-scale*target.numerator
            cell = signed*(mass_hi if signed>0 else mass_lo)
            # A layer-cake threshold may cut this cell at any point.
            if tail_upper[i]+max(0,cell)>0:
                raise ArithmeticError(f"第 {j} 段的第 {i+1} 个截尾期望上界未通过")
            tail_upper[i] += cell
    # Squared Chebyshev damping preserves the norm budget at every finite approximant.
    count = 40
    arg = 1+2*d**2
    prev,current = Fraction(1),arg
    for _ in range(1,count):
        prev,current = current,2*arg*current-prev
    finite_upper = Fraction(3,400)
    if residual+1/current**2>=finite_upper:
        raise ArithmeticError("有限平移多项式的余项过大")
    # On the gapless control use the dual variational inequality, entirely in rational moments.
    penalty, degree = Fraction(1,196), 42
    moments = [Fraction(1,(j+1)**6)-2*Fraction(1,(j+2)**6)+Fraction(1,(j+3)**6)
               for j in range(2*degree+3)]
    _, levels, _ = range_projection(moments,penalty)
    control_floor = Fraction(73,10000)
    if penalty*(levels[-1]-cap)<=control_floor**2:
        raise ArithmeticError("无隙参考谱的对偶下界未通过")
    return {"squared_norm_budget":str(cap),"ridge_square_root":str(d),
            "relative_residual_upper_for_rational_function":str(residual),
            "finite_translate_degree":4*count-1,"relative_residual_upper_for_finite_trial":str(finite_upper),
            "reference_relative_residual_lower_for_any_trial":str(control_floor),
            "reference_dual_degree":degree,"certified_integration_cells":grid*24}


def energy_range_trace(source_mass_upper, contrast_lower=None, readings=None):
    """Use a connected point-trace pair at 16h,32h to obstruct a point-T00 range solution at h."""
    cap = Fraction(533,500)
    mass = Fraction(source_mass_upper)
    if mass<=0 or (contrast_lower is None)==(readings is None):
        raise ValueError("需要能量密度源平方范数的正上界，以及迹配对或其组合的联合下界")
    if readings is not None:
        early,late = map(Fraction,readings)
        if early<0 or late>early:
            raise ValueError("中心化点迹的 16h 上界与 32h 下界同谱单调性不相容")
        contrast_lower = late-early/2048
    contrast = Fraction(contrast_lower)
    ratio = max(Fraction(0),contrast)/mass
    if ratio>64:
        raise ValueError("谱密度下界在窗口上的积分已超过一，请检查归一")
    theta = min(Fraction(1),ratio)
    return {"trace_contrast_lower":str(contrast),"source_weight_density_lower_on_central_interval":str(ratio/8),
            "window_half_width":str(theta/(64*cap)),"relative_residual_squared_lower":str(theta**2/(1024*cap)),
            "strict_upper_h_gap_if_positive":"11*log(2)/16" if contrast>0 else None}


def energy_dyadic(intervals, first_time=1, tail=None, tail_start=0, thermal=False):
    """Bound the spectral edge from one positive source at t, 2t, 4t, ... ."""
    first_time = Fraction(first_time)
    if first_time <= 0 or len(intervals) < 2:
        raise ValueError("需要正的首时距和至少两组同源配对")
    bounds = []
    for pair in intervals:
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError("每项须为同一源在相应时距的联合上下界")
        low, high = map(Fraction, pair)
        if high <= 0 or low > high:
            raise ValueError("读数排除了非零源的正配对，或区间次序错误")
        bounds.append((max(Fraction(0), low), high))
    if not thermal:
        # Vacuum Laplace transforms decrease. Propagate this known order through the box.
        for j in range(1, len(bounds)):
            bounds[j] = (bounds[j][0], min(bounds[j][1], bounds[j-1][1]))
        for j in reversed(range(len(bounds)-1)):
            bounds[j] = (max(bounds[j][0], bounds[j+1][0]), bounds[j][1])
        if any(low > high for low, high in bounds):
            raise ValueError("读数与真空时间谱的单调性不相容")
    if type(tail_start) is not int or not 0 <= tail_start <= len(bounds)-2:
        raise ValueError("尾界起点应为有相邻配对的非负层号")
    if tail is not None:
        cap, growth = map(Fraction, tail)
        if thermal or cap < 1 or growth < 1:
            raise ValueError("无界尾假设只适用于真空，两项倍数均须至少为一")
    elif tail_start:
        raise ValueError("指定尾界起点时须提供尾界")
    rows, candidates, excluded = [], [], []
    for j in range(len(bounds)-1):
        lo, hi = bounds[j]
        next_lo, next_hi = bounds[j+1]
        ratio_lo = lo / next_hi
        if not thermal:
            ratio_lo = max(Fraction(1), ratio_lo)
        scale = first_time * 2**j
        row = {"index": j, "time": str(scale), "ratio_lower": str(ratio_lo),
               "ratio_upper": str(hi/next_lo) if next_lo else None}
        if j+2 < len(bounds):
            far_lo, far_hi = bounds[j+2]
            bend_lo = max(Fraction(1), lo**2*far_lo/next_hi**3)
            bend_hi = hi**2*far_hi/next_lo**3 if next_lo else None
            if bend_hi is not None and bend_hi < bend_lo:
                raise ValueError("三时距读数与正谱的对数凸性不相容")
            row.update(curvature_ratio_lower=str(bend_lo),
                       curvature_ratio_upper=str(bend_hi) if bend_hi is not None else None)
            if tail is not None and j >= tail_start and bend_lo > cap*growth**(j-tail_start):
                excluded.append(j)
        if tail is not None and j >= tail_start:
            # Sum 2^(-i-1) log(K L^(j-tail_start+i)) = log(K L^(j-tail_start+1)).
            gain = ratio_lo / (cap * growth**(j-tail_start+1))
            if gain > 1:
                candidates.append({"time": str(scale), "exp_time_times_source_edge_lower": str(gain)})
        rows.append(row)
    result = {"mode": "finite_thermal" if thermal else "vacuum", "levels": rows}
    if tail is not None:
        result.update(tail_cap=str(cap), tail_growth=str(growth), tail_start=tail_start,
                      excluded_tail_at=excluded,
                      conditional_lower_bounds=[] if excluded else candidates)
        result["status"] = ("tail_contradicted" if excluded else
                            "positive_if_all_future_curvatures_obey_tail" if candidates else
                            "no_positive_margin")
    else:
        result["status"] = "finite_readings_only"
    return result


def energy_dyadic_objective(step, buffer, cap, growth=1, period=None, loop_table=None, plaquette=False):
    """Compile the unnormalized propagation and anchor tests while retaining replica factors."""
    cap, growth = Fraction(cap), Fraction(growth)
    if any(type(n) is not int or n < 1 for n in (step, buffer)) or min(cap, growth) < 1:
        raise ValueError("时距和固定缓冲步须为正整数，尾界倍数须至少为一")
    if period is not None and (type(period) is not int or 4*step+3*buffer >= period):
        raise ValueError("原热圆必须在最远的点源配对之外还保有正空弧")
    if plaquette and loop_table is not None:
        raise ValueError("单迹表与内置磁方环只能选一项")
    if plaquette:
        face = [1,2,-1,-2]
        inverse_face = [-a for a in reversed(face)]
        loop_table = {}
        for delay in (step, 2*step, 4*step):
            for lag in (delay+buffer, delay+2*buffer, delay+3*buffer):
                offset = lag-period if period is not None and 2*lag > period else lag
                route = [4 if offset > 0 else -4]*abs(offset)
                back = [-a for a in reversed(route)]
                loop_table[str(lag)] = [{"path":face+route+other+back, "coefficient":"1/2"}
                                        for other in (face, inverse_face)]
    factors = {}
    for delay in (step, 2*step, 4*step):
        lags = {delay+buffer: 1, delay+2*buffer: -2, delay+3*buffer: 1}
        factor = {"raw_time_coefficients": {str(k): c for k, c in lags.items()}}
        if loop_table is not None:
            if not isinstance(loop_table, dict):
                raise ValueError("单迹表应按原始时距索引")
            words = {}
            for lag, weight in lags.items():
                if str(lag) not in loop_table:
                    raise ValueError(f"单迹表缺少时距 {lag}")
                entries = loop_table[str(lag)]
                if not isinstance(entries, list):
                    raise ValueError("每个时距的单迹展开应是一组路径与有理系数")
                for item in entries:
                    if not isinstance(item, dict) or "path" not in item or "coefficient" not in item:
                        raise ValueError("单迹项缺少路径或系数")
                    path = item["path"]
                    if not isinstance(path, list) or any(type(i) is not int or not 1 <= abs(i) <= 4 for i in path):
                        raise ValueError("单迹路径需由四个有向坐标轴组成")
                    word = tuple(path)
                    words[word] = words.get(word, Fraction(0))+weight*Fraction(item["coefficient"])
            factor["single_traces"] = [{"path": list(word), "coefficient": str(c)}
                                       for word, c in sorted(words.items()) if c]
        factors[str(delay)] = factor
    return {"period": period, "source_factors": factors,
            "propagation_require_upper_at_most_zero": [
                {"coefficient": "1", "independent_copy_delays": [step,step,4*step]},
                {"coefficient": str(-cap), "independent_copy_delays": [2*step]*3}],
            "anchor_require_strictly_positive": [
                {"coefficient": "1", "delay": step}, {"coefficient": str(-cap*growth), "delay": 2*step}]}


def energy_casimir_propagation(time_value, buffer, center, gamma, grams=None, residual_upper=None,
                              ratio_lower=None, growth=1, source="t00"):
    """Use local Casimir Gram bounds to control spreading between invariant-mass shells."""
    t, b, center, gamma = map(Fraction,(time_value,buffer,center,gamma))
    growth = Fraction(growth)
    if t <= 0 or b <= 0 or center < 0 or gamma < 0 or growth < 1 or source not in ("t00","diagonal"):
        raise ValueError("需要正时距和固定缓冲，以及非负的质量平方中心和方差预算")
    result = {"time":str(t), "buffer":str(b), "center":str(center), "gamma":str(gamma),
              "source":source, "mixing_growth_factor":str(growth),
              "linear_coefficients_C_B_D":list(map(str,(t*t*center**2,-2*t*t*center-gamma,t*t))),
              "require_linear_upper_at_most_zero":True}
    local_impossible = False
    if grams is not None:
        if len(grams) != 6:
            raise ValueError("需要 C、B、D 的三对联合上下界")
        c0,c1,b0,b1,d0,d1 = map(Fraction,grams)
        if c0 <= 0 or c0 > c1 or b1 < max(0,b0) or d1 < max(0,d0):
            raise ValueError("配对 C 的下界须为正，B 和 D 为非负矩")
        b0,d0 = max(Fraction(0),b0), max(Fraction(0),d0)
        if c1*d1 < b0*b0 or (b1 == 0 and d0 > 0):
            raise ValueError("质量平方矩与同源正谱不相容")
        residual_lo = max(Fraction(0),d0-2*center*b1+center**2*c0)
        residual_hi = d1-2*center*b0+center**2*c1
        if residual_upper is not None:
            residual_hi = min(residual_hi,Fraction(residual_upper))
        if residual_hi < residual_lo:
            raise ValueError("余项平方的联合上界与输入矩不相容")
        var_upper = b1/c0
        if d1 == 0:
            var_upper = Fraction(0)
        elif d0:
            var_s = d1/c0-(b0/c1)**2
            var_upper = min(var_upper,b1/d0*var_s)
        if b0:
            var_upper = min(var_upper,residual_hi/b0)
        curvature = t*t*var_upper
        local_impossible = t*t*residual_lo > gamma*b1
        kinetic = (8*(t/(t+b))**2+curvature if source == "t00" else
                   Fraction(233,8)*(t/(t+b))**2+2*curvature)
        result.update(mixing_variance_times_time_squared_upper=str(curvature),
                      energy_variance_times_time_squared_upper=str(kinetic),
                      local_mixing_budget_proved=curvature <= gamma,
                      local_linear_upper=str(t*t*residual_hi-gamma*b0),
                      local_linear_lower=str(t*t*residual_lo-gamma*b1))
    elif residual_upper is not None:
        raise ValueError("代入独立的余项平方上界时需要提供同源 Gram 区间")
    if ratio_lower is not None:
        r = Fraction(ratio_lower)
        if r < 0:
            raise ValueError("源的近远比下界须为非负数")
        # For the positive-energy Laplace transform, the near/far ratio is at least one.
        anchor = max(r,Fraction(1))*((t+b)/(2*t+b))**8
        result["anchor_after_kinetic_factor_lower"] = str(anchor)
        scale_factor = anchor/growth
        exponent = gamma
        if source == "diagonal":
            log_ceiling = (ceil(growth)-1).bit_length()
            square = 16*(gamma+log_ceiling)
            quarter_root = isqrt(floor(square))
            if quarter_root**2 < square:
                quarter_root += 1
            spread = Fraction(quarter_root,4)
            exponent += Fraction(13,4)*spread
            result["root_mean_budget_upper"] = str(spread)
        den = exponent.denominator
        gain = scale_factor**den / 2**exponent.numerator
        result.update(exp_two_den_time_gap_lower_if_uniform=str(max(Fraction(1),gain)),
                      gamma_denominator=gamma.denominator, exponent_denominator=den,
                      anchor_has_strict_margin=gain > 1,
                      condition="same_phase_mixing_budget_gamma_plus_j_log_growth_on_every_dyadic_slab")
        if local_impossible:
            result["chosen_linear_trial_excluded_at_anchor"] = True
    return result


def energy_anchor_search(first_time, buffer, target, intervals):
    """Locate a kinetic-corrected near/far anchor, allowing unmeasured interior times."""
    first,b,c = map(Fraction,(first_time,buffer,target))
    if min(first,b,c) <= 0 or len(intervals) < 2:
        raise ValueError("需要正的时距、缓冲、目标与至少两个时间位置")
    if intervals[0] is None or intervals[-1] is None:
        raise ValueError("区间两端需要原源配对读数，内部允许暂缺")
    known = []
    for j,pair in enumerate(intervals):
        if pair is None:
            continue
        if not isinstance(pair,(tuple,list)) or len(pair) != 2:
            raise ValueError("每个已测时距需要一对上下界")
        lo,hi = map(Fraction,pair)
        if hi <= 0 or lo > hi:
            raise ValueError("原源配对区间须容许正的真空读数")
        known.append([j,max(lo,Fraction(0)),hi])
    for row,previous in zip(known[1:],known):
        row[2] = min(row[2],previous[2])
    for i in reversed(range(len(known)-1)):
        known[i][1] = max(known[i][1],known[i+1][1])
    if any(lo > hi for _,lo,hi in known):
        raise ValueError("输入排除了同一真空源的时间单调性")
    best = None
    # A wide intermediate reading can obscure both adjacent comparisons; retain longer blocks.
    for i,(j,lo,_) in enumerate(known):
        u = first*2**j
        for k,_,hi in known[i+1:]:
            if best is not None and k-j >= best[0]:
                break
            v = first*2**k
            lower = max(Fraction(1),lo/hi)*((u+b)/(v+b))**8
            if lower > c**(k-j):
                best = (k-j,j,k,lower)
                break
    result = {"buffer":str(b), "first_time":str(first), "target":str(c), "status":"no_certified_block"}
    if best is not None:
        width,j,k,lower = best
        result.update(status="anchor_located" if width == 1 else "anchor_in_block",
                      first_candidate_time=str(first*2**j),last_candidate_time=str(first*2**(k-1)),
                      product_lower=str(lower), steps=width,
                      next_midpoint_reading=str(first*2**((j+k)//2)) if width > 1 else None)
    return result


def casimir_pair_stencil(delay, buffer, spacing, center=None):
    """Signed raw W(x,y,z,time) coefficients for B or R at a positive separation."""
    identity = (0,0,0,0)
    laplace = {identity: -8/spacing**2}
    for axis in range(4):
        for sign in (-1,1):
            step = tuple(sign*spacing if k == axis else 0 for k in range(4))
            laplace[step] = 1/spacing**2
    operator = laplace
    if center is not None:
        laplace[identity] -= center
        operator = {}
        for x,a in laplace.items():
            for y,b in laplace.items():
                offset = tuple(i+j for i,j in zip(x,y))
                operator[offset] = operator.get(offset,0) + a*b
    terms = {}
    for (x,y,z,time),coefficient in operator.items():
        for k,weight in ((1,1),(2,-2),(3,1)):
            point = (x,y,z,time+delay+k*buffer)
            terms[point] = terms.get(point,0) + weight*coefficient
    return [{"offset":list(map(str,point)), "coefficient":str(value)}
            for point,value in sorted(terms.items()) if value]


def energy_casimir_slab(left, right, gamma, center=None, readings=None, fit=None,
                       spacing=None, buffer=None, rulers=None):
    """Control the invariant-mass variance throughout a time interval using two replicas."""
    u,v,cap = map(Fraction,(left,right,gamma))
    if u <= 0 or u >= v or cap < 0 or (fit is None) == (center is None):
        raise ValueError("需要 0<u<v、非负预算，并须指定一个试中心或两端的矩区间")
    mid = (u+v)/2
    fit_bracket = None
    if fit is not None:
        if readings is not None or len(fit) != 9:
            raise ValueError("自动选中心需两端各四个矩界以及一个中点下界")
        cu,blu,bu,du,bm,cv,blv,bv,dv = map(Fraction,fit)
        ends = [(cu,blu,bu,du),(cv,blv,bv,dv)]
        if any(c <= 0 or bl < 0 or bh < bl or d < 0 or bl**2 > c*d for c,bl,bh,d in ends):
            raise ValueError("端点矩界与正谱不相容")
        if blv > bu or bm <= 0 or bm > bu or bm**2 > bu*bv:
            raise ValueError("两个端点和中点的 B 矩界须与同一个真空正谱相容")

        def values(x):
            return [d-2*bl*x+c*x*x for c,bl,_,d in ends]

        def objectives(x):
            ru,rv = values(x)
            return (bv*ru/v**2,bu*rv/u**2)

        # A minimizer of the maximum of the two upper quadratics lies between their centers.
        lo,hi = sorted([blu/cu,blv/cv])
        for _ in range(40):
            if lo == hi:
                break
            x = (lo+hi)/2
            costs = objectives(x)
            slopes = (bv*(cu*x-blu)/v**2,bu*(cv*x-blv)/u**2)
            active = [s for cost,s in zip(costs,slopes) if cost == max(costs)]
            if min(active) > 0:
                hi = x
            elif max(active) < 0:
                lo = x
            else:
                lo = hi = x
        fit_bracket = list(map(str,(lo,hi)))
        center = min((lo,(lo+hi)/2,hi), key=lambda x:max(objectives(x)))
        readings = (bu,bm,bv,*values(center))
    center = Fraction(center)
    if center < 0:
        raise ValueError("试中心是非负的不变质量平方")
    result = {"interval":list(map(str,(u,mid,v))), "center":str(center), "gamma":str(cap),
              "residual_coefficients_C_B_D":list(map(str,(center**2,-2*center,1))),
              "two_copy_objectives_require_upper_at_most_zero":[]}
    for time,other in ((u,v),(v,u)):
        result["two_copy_objectives_require_upper_at_most_zero"].append([
            {"coefficient":str(mid**4), "independent_factors":[["R",str(time)],["B",str(other)]]},
            {"coefficient":str(-cap*other**2), "independent_factors":[["B",str(mid)],["B",str(mid)]]}])
    if spacing is not None or buffer is not None:
        if spacing is None or buffer is None:
            raise ValueError("展开原场系数时须同时指定差分步长和固定时间缓冲")
        delta,b = map(Fraction,(spacing,buffer))
        if min(delta,b) <= 0 or 2*delta >= u+b:
            raise ValueError("需在两次拉普拉斯差分之后仍保留正原场时距")
        result["raw_pair_stencils"] = {
            name: {str(time):casimir_pair_stencil(time,b,delta,trial) for time in times}
            for name,trial,times in (("B",None,(u,mid,v)),("R",center,(u,v)))}
        result["stencil_scope"] = "separated_centered_differences_take_continuum_then_spacing_to_zero_or_bound_error"
    if fit_bracket is not None:
        result["quadratic_minimizer_bracket"] = fit_bracket
    result["status"] = "objectives_only"
    if readings is not None:
        if len(readings) != 5:
            raise ValueError("需要两端 B 上界、中点 B 正下界和两端 R 上界")
        bu,bm,bv,ru,rv = map(Fraction,readings)
        if bm <= 0 or min(bu,bv,ru,rv) < 0 or bm > bu or bm**2 > bu*bv:
            raise ValueError("需要正的中点 B 下界，且各读数须与正真空转移相容")
        # One zero of a positive Laplace transform forces it to vanish at every positive time.
        if min(ru,rv) == 0:
            ru = rv = Fraction(0)
        rv,bv = min(ru,rv),min(bu,bv)
        upper = mid**4/bm**2 * max(bv*ru/v**2,bu*rv/u**2)
        result.update(mixing_budget_upper=str(upper), squared_mass_residual_over_mean_times_time_squared_upper=str(upper),
                      status="whole_slab_certified" if upper <= cap else "readings_inconclusive")
        if rulers is None and cap:
            rulers = []
            for other,b_hi,r_hi in ((v,bv,ru),(u,bu,rv)):
                if r_hi == 0:
                    rulers.append(bm/b_hi)
                    continue
                square = mid**4*r_hi/(cap*other**2*b_hi)
                bits = 36 + max(0,(square.denominator.bit_length()-square.numerator.bit_length()+1)//2)
                scale = 2**bits
                rulers.append(Fraction(isqrt(floor(square*scale**2)),scale))
    if rulers is not None:
        if cap == 0 or len(rulers) != 2 or min(map(Fraction,rulers)) <= 0:
            raise ValueError("线性化尺规需正预算和两个正有理数")
        rulers = list(map(Fraction,rulers))
        result["rulers"] = list(map(str,rulers))
    if cap == 0 or rulers is not None:
        linear = []
        linear_raw = []
        for j,(time,other) in enumerate(((u,v),(v,u))):
            terms = [("R",time,Fraction(1))]
            if cap:
                z = rulers[j]
                terms = [("B",other,z),("R",time,mid**4/(z*cap*other**2)),("B",mid,Fraction(-2))]
            linear.append([{"factor":[name,str(s)], "coefficient":str(c)} for name,s,c in terms])
            if "raw_pair_stencils" in result:
                signed = {}
                for name,s,c in terms:
                    for item in result["raw_pair_stencils"][name][str(s)]:
                        point = tuple(item["offset"])
                        signed[point] = signed.get(point,0)+c*Fraction(item["coefficient"])
                linear_raw.append([{"offset":list(p), "coefficient":str(w)} for p,w in signed.items() if w])
        result["one_copy_objectives_require_upper_at_most_zero"] = linear
        if linear_raw:
            result["one_copy_raw_objectives"] = linear_raw
        if readings is not None:
            if cap:
                remainders = [z*bh+mid**4*rh/(z*cap*other**2)-2*bm
                              for z,other,bh,rh in zip(rulers,(v,u),(bv,bu),(ru,rv))]
            else:
                remainders = [ru,rv]
            result["one_copy_objective_uppers"] = list(map(str,remainders))
    return result


def ward_ir_rows(levels, first_step=1, origin=0, buffer=1, differences=1, prefactor=1,
                 cycle=(1,), readings=None, rulers=(), thermal_period=None, inverse_power=None, harmonic=False):
    """Compile long-time rest-source comparisons using its negative mass moment."""
    h,t0,b,D = map(Fraction,(first_step,origin,buffer,prefactor))
    if type(differences) is not int or differences < 1 or h <= 0 or b <= 0 or t0 < 0 or D <= 0:
        raise ValueError("需要正的物理步长、缓冲、差分阶和系数，以及非负参考时刻")
    power = 2*differences+3 if inverse_power is None else inverse_power
    if type(power) is not int or power <= 0:
        raise ValueError("一般源需要已由外部证明的正整数阶负矩")
    if not levels or any(type(j) is not int or j < 0 for j in levels):
        raise ValueError("每个倍距层号应为非负整数")
    cycle,rulers = list(map(Fraction,cycle)),list(map(Fraction,rulers))
    if not cycle or min(cycle) <= 0 or prod(cycle) > 1 or any(z <= 0 for z in rulers):
        raise ValueError("曲率周期的各项须正、乘积至多为一，线性尺规也须正")
    period = Fraction(thermal_period) if thermal_period is not None else None
    if period is not None and period <= 0:
        raise ValueError("有限热圆的周期须为正")
    pairs = {}
    if readings is not None and not isinstance(readings,dict):
        raise ValueError("需以物理时距为键给出同源相关的联合区间")
    for s,interval in (readings or {}).items():
        s = Fraction(s)
        if s < 0 or s in pairs or not isinstance(interval,(list,tuple)) or len(interval) != 2:
            raise ValueError("时距须唯一且非负，各读数需要一对上下界")
        lo,hi = map(Fraction,interval)
        if hi <= 0 or lo > hi:
            raise ValueError("同源正配对的区间应容许正值")
        pairs[s] = [max(Fraction(0),lo),hi]
    if period is None:
        times = sorted(pairs)
        for x,y in zip(times,times[1:]):
            pairs[y][1] = min(pairs[y][1],pairs[x][1])
        for x,y in reversed(list(zip(times,times[1:]))):
            pairs[x][0] = max(pairs[x][0],pairs[y][0])
        if any(lo > hi for lo,hi in pairs.values()):
            raise ValueError("区间与同源真空时间单调性不相容")
    rows = []
    for j in sorted(set(levels)):
        s = h*2**j
        harmonic_j = sum((Fraction(1,i) for i in range(1,j+2)),Fraction(0)) if harmonic else 1
        weight = (j+1)*harmonic_j
        next_weight = (j+2)*(harmonic_j+Fraction(1,j+2)) if harmonic else j+2
        settings = (("overlap",1,(t0,t0+s,t0+2*s),D*2**(power*j)*weight),
                    ("curvature",2,(t0+s,t0+2*s,t0+4*s),
                     2**power*Fraction(next_weight,weight)*cycle[j%len(cycle)]))
        for family,d,times,cap in settings:
            row = {"family":family,"level":j,"separation":str(s),"cap":str(cap),
                   "times":list(map(str,times)),"linear_trials":[]}
            rows.append(row)
            if period is not None and times[-1]+(2*differences+1)*b >= period:
                row["status"] = "outside_separated_thermal_circle"
                continue
            trial_values = dict.fromkeys(rulers)
            use = all(x in pairs for x in times)
            if use:
                (al,ah),(ml,mh),(fl,fh) = (pairs[x] for x in times)
                lower = max(Fraction(1),al**d*fl/mh**(d+1))
                upper = ah**d*fh/ml**(d+1) if ml else None
                if upper is not None and upper < lower:
                    raise ValueError("读数与正转移的对数凸性不相容")
                row.update(product_ratio_lower=str(lower),product_ratio_upper=str(upper) if upper is not None else None,
                           status="level_proved_from_bounds" if upper is not None and upper <= cap else
                                  "level_excluded_from_bounds" if lower > cap else "bounds_inconclusive")
                if ml:
                    trial_values[ml/ah] = "from_bounds"
                if family == "overlap" and period is None and al:
                    crossing = 2**(power*(j+1))*D*next_weight*mh/al
                    row["quadratic_iteration_start_upper"] = str(crossing)
                    if crossing < 1 and lower <= cap:
                        row["exp_s_times_source_edge_lower_if_overlap_tail"] = str(1/crossing)
            else:
                row["status"] = "targets_only"
            for z,method in trial_values.items():
                coefficients = (d*z,Fraction(-d-1),1/(cap*z**d))
                raw = {}
                for at,c in zip(times,coefficients):
                    for k in range(2*differences+1):
                        lag = at+(k+1)*b
                        raw[lag] = raw.get(lag,0)+c*(-1)**k*comb(2*differences,k)
                trial = {"ruler":str(z),"selection":method or "given",
                         "source_coefficients":list(map(str,coefficients)),
                         "raw_W_upper_target":{str(lag):str(c) for lag,c in sorted(raw.items()) if c}}
                if use:
                    trial["row_upper"] = str(sum(c*pairs[x][int(c>0)] for c,x in zip(coefficients,times)))
                if period is not None:
                    trial["reverse_branch_nonnegative_on_X_ge_one"] = (cap <= 1 or
                        (cap*z <= 1 and z+1/(cap*z) >= 2 if d == 1 else
                         cap*z**3 <= 1 and 2*z+1/(cap*z**2) >= 3))
                row["linear_trials"].append(trial)
    return {"mode":"finite_thermal" if period is not None else "vacuum",
            "inverse_moment_power":power,"inverse_moment_source":"assumed_for_this_source" if inverse_power is not None
                  else "rest_diagonal_Ward_with_frozen_time_differences",
            "tail_implication":None if period is not None else
                      "positive_source_edge_if_one_family_holds_on_every_sufficiently_late_level_and_inverse_moment_is_finite",
            "rows":rows}


def ward_window_rows(levels, ruler, scale=64, first_step=1, origin=1, buffer=1, differences=1):
    """Compile comparisons along a chosen subsequence of physical dyadic distances."""
    levels = list(levels)
    z, scale, h, t0, b = map(Fraction, (ruler, scale, first_step, origin, buffer))
    if (len(levels) < 2 or any(type(j) is not int or j < 0 for j in levels)
            or any(end <= start for start, end in zip(levels, levels[1:]))):
        raise ValueError("需至少两个严格递增的非负倍距层号")
    if z <= 0 or scale < 1 or min(h,b) <= 0 or t0 < 0 or type(differences) is not int or differences < 1:
        raise ValueError("尺规、缓冲、步长和差分阶须正，权重倍数至少为一，起始时刻非负")
    power = 2*differences+3
    rows = []
    for i, (start, end) in enumerate(zip(levels, levels[1:])):
        stride = end-start
        k = 2**stride
        weight, next_weight = scale*(i+1), scale*(i+2)
        cap = Fraction(2**(power*start*(k-1)), 2**(power*stride))*weight**k/next_weight
        times = (t0, t0+h*2**start, t0+h*2**end)
        coefficients = ((k-1)*z, -k, 1/(cap*z**(k-1)))
        raw = {}
        for at, coeff in zip(times, coefficients):
            for d in range(2*differences+1):
                lag = at+(d+1)*b
                raw[lag] = raw.get(lag,0)+coeff*(-1)**d*comb(2*differences,d)
        rows.append({"from_level":start, "to_level":end, "time_multiplier":k, "cap":str(cap),
                     "cap_allows_a_positive_spectrum":cap >= 1,
                     "C_coefficients":{str(at):str(c) for at,c in zip(times,coefficients)},
                     "raw_W_coefficients":{str(at):str(c) for at,c in sorted(raw.items()) if c}})
    return {"scope":"finite_vacuum_targets_only", "ward_inverse_power":power,
            "weight_at_chosen_index":"scale*(i+1)", "rows":rows,
            "required_for_gap":"one fixed matched source, finite inverse moment, and all late edges of one unbounded increasing chain"}


def positive_row_correction(objective, positive_row, radii):
    """Minimize the exact box upper bound after adding a nonnegative observable."""
    c = {key:Fraction(value) for key,value in objective.items() if Fraction(value)}
    g = {key:Fraction(value) for key,value in positive_row.items() if Fraction(value)}
    keys = c.keys() | g.keys()
    if not keys <= radii.keys() or any(Fraction(radii[key]) < 0 for key in keys):
        raise ValueError("目标与正行的每个坐标都需要非负的已证幅度半径")
    bounds = {key:Fraction(radii[key]) for key in keys}
    breaks = {}
    for key, coeff in g.items():
        at = -c.get(key,0)/coeff
        breaks[at] = breaks.get(at,0) + bounds[key]*abs(coeff)
    mass = sum(breaks.values())
    multiplier, partial = Fraction(0), Fraction(0)
    for at, weight in sorted(breaks.items()):
        partial += weight
        if 2*partial >= mass:
            multiplier = max(Fraction(0),at)
            break
    residual = {key:c.get(key,0)+multiplier*g.get(key,0) for key in keys}
    initial = sum(abs(value)*bounds[key] for key,value in c.items())
    upper = sum(abs(value)*bounds[key] for key,value in residual.items())
    return multiplier, initial, upper


def ir_action_budget(power, base, segments):
    """Transport a uniform overlap bound along a magnetic-coupling interpolation."""
    if type(power) is not int or power < 1 or len(base) != 3:
        raise ValueError("需给正整数阶逆矩及初始常数、距离幂和对数幂的三项预算")
    constant,degree,log_degree = map(Fraction,base)
    endpoint = Fraction(0)
    for segment in segments:
        if not isinstance(segment,(list,tuple)) or len(segment) != 4:
            raise ValueError("每段需给磁耦合宽度和三个一致导数上界系数")
        width,offset,slope,log_slope = map(Fraction,segment)
        if width <= 0:
            raise ValueError("耦合步长须为正")
        endpoint += width
        constant += width*offset
        degree += width*slope
        log_degree += width*log_slope
    return {"endpoint_coupling":str(endpoint), "log2_prefactor_upper":str(constant),
            "distance_power_upper":str(degree),"log_distance_power_upper":str(log_degree),
            "implies_positive_edge_if_uniform":degree < power or (degree == power and log_degree <= 1),
            "requires":"same_reader_uniform_response_on_each_coupling_segment_and_all_late_physical_scales"}


def ir_channel_envelope(weights, caps, posterior=None):
    """Combine orthogonal probe channels without expanding the mixed decay rates."""
    w = list(map(Fraction,weights))
    g = list(map(Fraction,caps))
    if not w or len(w) != len(g) or min(w) <= 0 or sum(w) != 1 or min(g) < 1:
        raise ValueError("基准通道须有和为一的正权，每个重叠上界至少为一")
    out = {"mixed_overlap_upper":str(max(k/p for k,p in zip(g,w)))}
    if posterior is not None:
        q = list(map(Fraction,posterior))
        if len(q) != len(w) or min(q) < 0 or sum(q) != 1:
            raise ValueError("倾斜后通道概率须非负且归一")
        out["with_measured_channel_shares_upper"] = str(sum(v*v*k/p for v,k,p in zip(q,g,w)))
    return out


def electric_overlap_response(beta, channel="mixed", lag=None, buffer_steps=1, origin_steps=1, differences=1):
    """Enclose the actual magnetic Taylor coefficients on the purely electric Wilson axis."""
    beta = Fraction(beta)
    adjacency = {"plaquette":12,"shear":12,"scalar":24,"mixed":20}
    if beta <= 0 or channel not in adjacency or any(type(n) is not int or n < 0
            for n in (buffer_steps,origin_steps,differences)) or not buffer_steps:
        raise ValueError("需正时间耦合、正缓冲步数及非负整数阶、参考步数")
    if lag is not None and (type(lag) is not int or lag < 0):
        raise ValueError("传播须取非负整数物理格步")
    # R_j = I_(j+1)/I_j; the positive continued fraction reverses the interval at each step.
    depth = 24
    while True:
        lo,hi = Fraction(0),beta/(2*(depth+1))
        for j in range(depth-1,0,-1):
            lo,hi = beta/(2*(j+1)+beta*hi),beta/(2*(j+1)+beta*lo)
            if j == 2:
                second = (lo,hi)
        q = (lo*second[0],hi*second[1])
        x = (lo**4,hi**4)
        modes = [(q[0]**4,q[1]**4), (lo**6,hi**6), (lo**6*q[0],hi**6*q[1])]
        if x[1] < 1 and max(y[1] for y in modes) < x[0]:
            break
        depth *= 2

    def tilt(a):
        return (1+a)/(2*(1-a))

    def square(interval):
        l,u = interval
        return (0 if l<=0<=u else min(l*l,u*u),max(l*l,u*u))

    def display(interval):
        scale = 10**12
        return [str(Fraction(floor(interval[0]*scale),scale)),str(Fraction(ceil(interval[1]*scale),scale))]

    bond = channel != "plaquette"
    prep = origin_steps+buffer_steps-int(bond)
    deltas, contributions = [],[]
    for yl,yu in modes:
        rl,ru = yl/x[1],yu/x[0]
        delta = (tilt(rl)-tilt(x[1]),tilt(ru)-tilt(x[0]))
        deltas.append(delta)
        low,high = square(delta)
        low *= rl**prep*((1-yu**buffer_steps)/(1-x[0]**buffer_steps))**(2*differences)
        high *= ru**prep*((1-yl**buffer_steps)/(1-x[1]**buffer_steps))**(2*differences)
        if bond:
            low *= ((1+yl)/(1+x[1]))**2
            high *= ((1+yu)/(1+x[0]))**2
        if lag is not None:
            low *= (1-ru**lag)**2
            high *= (1-rl**lag)**2
        contributions.append((low,high))
    total = [contributions[0][i]/4 + Fraction(adjacency[channel],16)*
             (contributions[1][i]+3*contributions[2][i]) for i in (0,1)]
    coupling = [(deltas[1][i]+3*deltas[2][i])/16 for i in (0,1)]
    fourth = {"mixed":32,"plaquette":12,"shear":0,"scalar":0}[channel]
    return {"temporal_beta":str(beta),"spatial_beta":"0","channel":channel,"lag":lag,
            "second_order_scope":"all_lag_supremum" if lag is None else "at_supplied_lag",
            "overlap_on_electric_axis":"1","first_magnetic_derivative_of_log_overlap":"0",
            "log_overlap_lambda_squared_coefficient":display(total),
            "adjacent_plaquette_mixing":display(coupling),
            "log_transfer_scalar_minus_shear_lambda_squared_coefficient":display([12*k for k in coupling]),
            "limiting_log_overlap_lambda_fourth_coefficient_divided_by_lag_squared":
                display([fourth*k for k in square(coupling)]),
            "joint_limits":"Taylor_at_zero_first_then_large_lag_at_fixed_volume_period_at_least_five"}


def wilson_dyadic_anchor(beta, period=12, lag=1):
    """Use an exact heat-bath second moment and both thermal directions of a spatial plaquette."""
    beta = Fraction(beta)
    if beta < 0 or type(period) is not int or period < 4 or type(lag) is not int or lag < 1:
        raise ValueError("需要非负 Wilson 耦合、正整数倍距和至少四步的周期")
    reverse = period-3*lag-4
    if reverse < 0:
        raise ValueError("该非负近远差需要时间圆长至少为 3k+4")
    field = 6*beta
    low, high = Fraction(0), field/50
    for order in range(23, 0, -1):
        low, high = field/(2*(order+1)+field*high), field/(2*(order+1)+field*low)
    equal_time = 1-3*low/field if field else Fraction(1,4)

    def peak(power, differences):
        return Fraction(power**power * differences**differences, (power+differences)**(power+differences))

    def folded_cap(power):
        # Use 1-x^q <= 1 and <= q(1-x) for each of the two difference factors.
        return min(peak(power,2), min(lag,reverse)*peak(power,3), lag*reverse*peak(power,4))

    equal_bound = equal_time*folded_cap(lag+1)
    separated_bound = high**2*folded_cap(lag)
    def upward(value):
        return str(Fraction(ceil(value*10**12),10**12))
    result = {"period": period, "lag": lag, "beta": str(beta),
              "equal_time_plaquette_square_upper": upward(equal_time),
              "difference_lower": "0", "difference_upper": upward(min(equal_bound,separated_bound)),
              "equal_time_route_upper": upward(equal_bound), "one_step_route_upper": upward(separated_bound)}
    if lag == 1:
        result["unnormalized_gain_one_upper"] = upward(16*min(equal_bound,separated_bound))
    return result


def transfer_hardy(moments, growth=2, uniform_upper=None, block_length=1, factor_bounds=None):
    """Finite resistance tests on exact moments of the vacuum transfer x=exp(-hE)."""
    s = list(map(Fraction, moments))
    growth = Fraction(growth)
    if len(s) < 2 or s[0] <= 0 or growth <= 1:
        raise ValueError("需要从零阶开始的至少两个矩、正源质量及大于一的增长因子")
    if type(block_length) is not int or block_length < 1:
        raise ValueError("枢轴窗口长度需为正整数")
    order = len(s)-1
    size = order//2+1
    check_moment_cone(s)
    prefix, resist, masses, pivots = [], [], [], []
    previous, polynomial, previous_norm = [], [Fraction(1)], Fraction(1)
    closed = False
    for n in range(size):
        # P_n is monic. Orthogonality gives its norm and alpha_n without squaring coefficients.
        norm = sum(c*s[n+j] for j, c in enumerate(polynomial))
        if norm == 0:
            closed = True
            break
        value = sum(polynomial)
        if norm < 0 or value <= 0:
            raise ValueError("单点规范或端点多项式不相容")
        masses.append(value**2/norm)
        prefix.append((prefix[-1] if prefix else 0) + masses[-1])
        if 2*n+1 > order:
            break
        alpha = sum(c*s[n+1+j] for j, c in enumerate(polynomial))/norm
        if n:
            alpha += polynomial[-2]
        following = [Fraction(0), *polynomial]
        for j, c in enumerate(polynomial):
            following[j] -= alpha*c
        for j, c in enumerate(previous):
            following[j] -= (norm/previous_norm)*c
        next_value = sum(following)
        if next_value <= 0:
            raise ValueError("端点 1 的原子或不相容的输入；请核对真空零能扣除")
        pivots.append(next_value/value)
        resist.append(norm/(value*next_value))
        previous, polynomial, previous_norm = polynomial, following, norm
    cumulative = [Fraction(0)]
    for r in resist:
        cumulative.append(cumulative[-1]+r)
    windows = []
    for n in range(len(resist)):
        end = n+1
        while end < len(prefix) and prefix[end] < growth*prefix[n]:
            end += 1
        doubled = end < len(prefix)
        end = min(end, len(resist))
        budget = prefix[n]*(cumulative[end]-cumulative[n])
        windows.append((n, end, doubled, budget))
    tested = max(row[3] for row in windows)
    partial = max(prefix[i]*(cumulative[-1]-cumulative[i]) for i in range(len(resist)))
    result = {"data_status": "finite_support_forced" if closed else "finite_prefix",
              "edges": len(resist), "resistance_product_lower": str(partial),
              "defect_upper": str(min(Fraction(1), 1/partial)),
              "windows": [{"start": n, "end_exclusive": end, "closed": hit or closed,
                           "budget_seen": str(budget)} for n, end, hit, budget in windows]}
    if closed:
        result["defect_lower_finite_support"] = str(1/(4*partial))
    if uniform_upper is not None:
        cap = Fraction(uniform_upper)
        if cap < tested or growth*cap < (growth-1)*partial:
            raise ValueError("所设全层预算已被有限前缀排除")
        result["defect_lower_if_all_windows_bounded"] = str((growth-1)/(4*growth*cap))
    # t_n^2 = m_n/m_(n+1). Consecutive products telescope, including when t_n>1.
    ratios = [left/right for left, right in zip(masses, masses[1:])]
    blocks = [masses[i]/masses[i+block_length] for i in range(len(masses)-block_length)]
    result["factor_windows"] = {
        "length": block_length, "pivot_min_seen": str(min(pivots)),
        "step_ratio_squared_max_seen": str(max(ratios)) if ratios else None,
        "block_ratio_squared_max_seen": str(max(blocks)) if blocks else None,
        "complete_blocks_seen": len(blocks)}
    if factor_bounds is not None:
        floor, step, block = map(Fraction, factor_bounds)
        if not 0 < floor <= 1 or step < 0 or not 0 <= block < 1:
            raise ValueError("全层界需满足 0 < b ≤ 1，L ≥ 0，0 ≤ q < 1")
        if min(pivots) < floor or any(t > step**2 for t in ratios) or any(t > block**2 for t in blocks):
            raise ValueError("所设全层枢轴或乘积界已被有限前缀排除")
        geometric = sum(step**j for j in range(block_length))
        result["defect_lower_if_all_factor_bounds_hold"] = str(floor*((1-block)/geometric)**2)
    return result


def local_block_contraction(row_sum, distance, links, next_acceptance=Fraction(1)):
    """Bound squared maximal correlation for a past-weighted local Gibbs block."""
    row_sum, acceptance = Fraction(row_sum), Fraction(next_acceptance)
    if row_sum < 0 or not 0 < acceptance <= 1:
        raise ValueError("影响矩阵行和须非负，逐边界条件接受率下界须在 (0,1] 中。")
    if type(distance) is not int or distance < 1 or type(links) is not int or links < 1:
        raise ValueError("共面图距离下界和输出链接数均须为正整数。")
    unit = Fraction(1)
    channel = min(unit, links * row_sum**distance) if row_sum < 1 else unit
    return {"row_sum_upper": str(row_sum), "channel_tv_upper": str(channel),
            "weighted_rho_squared_upper": str(min(unit, channel / acceptance))}


def orbit_merge(weights):
    """Sharp single-arm upper factor after averaging a zero-sum cyclic sign source."""
    weights = tuple(map(Fraction, weights))
    order = len(weights)
    total = sum(weights)
    if order < 2 or total <= 0 or any(w < 0 for w in weights):
        raise ValueError("需要至少两个按循环顺序排列的非负移位短桥权，且总权须为正。")
    # Opposite shifts have identical acceptance. Pair a zero with zero at cost zero.
    by_shift = []
    for shift in range(1, order // 2 + 1):
        shifted = weights[shift:] + weights[:shift]
        overlap = sum(a*b/(a+b) for a, b in zip(weights, shifted) if a+b)
        by_shift.append(overlap / total)
    loss = min(by_shift)
    return {"acceptance_by_shift": list(map(str, by_shift)), "one_arm_loss_lower": str(loss),
            "one_arm_retention_upper": str(1 - loss)}


def plaquette_exchange_terms(log_weights):
    """Walsh coefficients of a four-link paired log weight, using global flip symmetry."""
    if len(log_weights) != 8:
        raise ValueError("四边面的对数权须含末位固定为正时的全部八个取向")
    weights = tuple(map(Fraction, log_weights))
    return {mask: sum((-w if (mask & state).bit_count() % 2 else w)
                      for state, w in enumerate(weights)) / 8
            for mask in range(16) if mask.bit_count() % 2 == 0}


def exchange_basis(signed_rows):
    """An echelon basis of parity equations. A negative row fixes an odd parity."""
    basis = {}
    for signed in signed_rows:
        if not isinstance(signed, int) or isinstance(signed, bool) or signed == 0:
            raise ValueError("每条约束须为非零整数，绝对值为位掩码，正负号指定偶或奇")
        row, rhs = abs(signed), int(signed < 0)
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = row, rhs
                break
            previous, value = basis[pivot]
            row ^= previous
            rhs ^= value
        if row == 0 and rhs:
            raise ValueError("所给奇偶约束互相矛盾")
    return basis


def exchange_character(basis, source, *, witness=False):
    """Average a sign under uniform affine labels, optionally certifying cancellation."""
    if not isinstance(source, int) or isinstance(source, bool) or source < 0:
        raise ValueError("插入源须为非负整数位掩码")
    residual, parity = source, 0
    while residual:
        pivot = residual.bit_length() - 1
        if pivot not in basis:
            if not witness:
                return 0, None
            # Toggle this free label and solve for the pivot labels in increasing order.
            flip = 1 << pivot
            for lead, (row, _) in sorted(basis.items()):
                if (row & flip).bit_count() % 2:
                    flip |= 1 << lead
            return 0, flip
        row, rhs = basis[pivot]
        residual ^= row
        parity ^= rhs
    return (-1 if parity else 1), None


def wilson_face_moments(beta, strengths, alignment, digits=10):
    """Outward rational bounds on the conditional first two moments of a fundamental SU(2) face."""
    beta, alignment = Fraction(beta), Fraction(alignment)
    strengths = tuple(map(Fraction, strengths))
    if beta < 0 or abs(alignment) > 1 or len(strengths) != 4 or not all(0 <= h <= 5*beta for h in strengths):
        raise ValueError("四维普通 Wilson 基本面要求 β≥0、四个场强均在 [0,5β]、合成方向的半迹在 [-1,1]")
    if digits < 1:
        raise ValueError("证书的小数位数须为正")
    grid = 10**digits
    precision = 10**5 * grid * 16**ceil(beta)

    def times_trace(coeff):
        result = [Fraction(0)]*(len(coeff)+1)
        for j, value in enumerate(coeff):
            result[j+1] += value/2
            if j:
                result[j-1] += value/2
        return result

    # Positive series for 2 I_(n+1)(h)/h, including the continuous value at h=0.
    def bessel(n, h):
        term = (h/2)**n / factorial(n+1)
        total, k = Fraction(0), 0
        while True:
            total += term
            ratio = h*h/(4*(k+1)*(k+n+2))
            term *= ratio
            if ratio < 1 and term*precision <= total*(1-ratio):
                return total, total + term/(1-ratio)
            k += 1

    coeff, power, term = [], [Fraction(1)], Fraction(1)
    while True:
        coeff.append(Fraction(0))
        for j, value in enumerate(power):
            coeff[j] += term*value
        degree = len(coeff)-1
        term *= beta/(degree+1)
        ratio = beta/(degree+2)
        if ratio < 1 and term*precision <= 1-ratio:
            tail = term/(1-ratio)
            break
        power = times_trace(power)
    first = times_trace(coeff)
    polynomials = (coeff, first, times_trace(first))
    intervals = [[-tail, tail] for _ in polynomials]
    normal = {h: bessel(0, h) for h in strengths}
    prev, current = Fraction(0), Fraction(1)
    for n in range(len(polynomials[2])):
        ratios = {}
        for h, (zlo, zhi) in normal.items():
            lo, hi = bessel(n, h)
            ratios[h] = (Fraction(floor(precision*lo/zhi), precision),
                         Fraction(ceil(precision*hi/zlo), precision)) if n else (1, 1)
        lo = prod(ratios[h][0] for h in strengths)
        hi = prod(ratios[h][1] for h in strengths)
        for polynomial, interval in zip(polynomials, intervals):
            if n < len(polynomial):
                c = polynomial[n]*current
                interval[0] += min(c*lo, c*hi)
                interval[1] += max(c*lo, c*hi)
        prev, current = current, 2*alignment*current-prev
    denominator, *numerators = intervals
    denominator[0] = max(denominator[0], Fraction(1, 4**ceil(beta)))
    result = {}
    for name, bounds, minimum in zip(("mean", "second_moment"), numerators, (-1, 0)):
        corners = [x/y for x in bounds for y in denominator]
        result[name] = [str(max(Fraction(minimum), Fraction(floor(grid*min(corners)), grid))),
                        str(min(Fraction(1), Fraction(ceil(grid*max(corners)), grid)))]
    return result


def phase_coverage(mean_lower, same_phase_second_upper):
    """Lower-bound the probability of phases with a positive-energy window."""
    mean_lower, second_upper = Fraction(mean_lower), Fraction(same_phase_second_upper)
    positive_mean = max(Fraction(0), mean_lower)
    if second_upper < positive_mean**2:
        raise ValueError("同相二阶矩上界与给定均值下界不相容。")
    lower = positive_mean**2 / second_upper if second_upper else Fraction(0)
    return {"phase_probability_lower": str(lower)}


def thermal_geometry(q, period_over_h, start_over_h):
    """Test whether time reflection permits a positive three-time thermal score."""
    q, period, start = map(Fraction, (q, period_over_h, start_over_h))
    if not 0 < q < 1 or start < 0 or start + 2 >= period:
        raise ValueError("需要 0 < q < 1，t ≥ 0，且三个时距都严格小于 T。")
    remaining = period - 2*start - 3
    ceiling = remaining / (remaining + 2) if remaining > 0 else Fraction(0)
    min_period = 2*start + 1 + 2 / (1 - q)
    return {"q_ceiling_exclusive": str(ceiling), "minimum_period_over_h_exclusive": str(min_period),
            "positive_score_possible": q < ceiling}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)
    for name in ("show", "route", "find", "note"):
        sub.add_parser(name).add_argument("key")
    for name in ("list", "status", "follow", "stop", "_watch", "lean"):
        sub.add_parser(name)
    sub.add_parser("stage").add_argument("number", nargs="?")
    sub.add_parser("refresh").add_argument("--feeds", action="store_true")
    sub.add_parser("feeds", help="read or refresh public candidates using the normal cooldown")
    card_range = sub.add_parser("cards", help="render checked-format cards for a numbered stage range")
    card_range.add_argument("first")
    card_range.add_argument("last", nargs="?")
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
    paired = sub.add_parser("paired-block", help="在固定重抽次数下夹住双臂的单段留存比")
    paired.add_argument("path", nargs="?", default="-", help="端点对 JSON 文件，默认标准输入")
    mode = paired.add_mutually_exclusive_group(required=True)
    mode.add_argument("--exact-draws", type=int, help="有限端点律下每臂预定的提议数")
    mode.add_argument("--iid-risk", type=fraction_arg, help="独立端点对样本的总失败概率")
    tilt = sub.add_parser("tilt-blocks", help="由各正倾斜整圆的均值下界累计字符扇区的热衰减")
    tilt.add_argument("--blocks", required=True, type=int, help="整圆物理段数 J")
    tilt.add_argument("path", nargs="?", default="-", help="倾斜层 JSON 文件，默认标准输入")
    offcenter = sub.add_parser("offcenter-block", help="用非中心两端签偏差的平方差修正末块公式")
    offcenter.add_argument("--signed-upper", required=True, type=fraction_arg)
    goal = offcenter.add_mutually_exclusive_group(required=True)
    goal.add_argument("--drift-upper", type=fraction_arg)
    goal.add_argument("--target-mismatch", type=fraction_arg)
    shell = sub.add_parser("shell-affinity", help="由独立高斯角模的平方相关夹住整面交换亲和度的平方")
    shell.add_argument("path", nargs="?", default="-", help="各组模式的 JSON，默认标准输入")
    shell.add_argument("--tail-sum-upper", type=fraction_arg, help="所有遗漏实模的平方相关总和上界")
    window = sub.add_parser("spectral-window", help="用同扇区热纯度修正三时距低能窗")
    window.add_argument("--q", required=True, type=fraction_arg, help="精确阈值参数 exp(-mh)")
    window.add_argument("--purity-lower", required=True, type=fraction_arg)
    window.add_argument("--midpoint", action="store_true",
                        help="使用对称热核，三个输入须位于 T/2-2h、T/2-h、T/2")
    window_inputs = window.add_mutually_exclusive_group(required=True)
    window_inputs.add_argument("--combination-lower", type=fraction_arg, help="热三时距线性组合 B 的下界")
    window_inputs.add_argument("--correlator-bounds", type=fraction_arg, nargs=3,
                               metavar=("EARLY_UPPER", "MIDDLE_LOWER", "LATE_UPPER"))
    geometry = sub.add_parser("thermal-geometry", help="给定热周期和时距后，反射对称性是否允许正的谱窗读数")
    geometry.add_argument("--q", required=True, type=fraction_arg)
    geometry.add_argument("--period-over-h", required=True, type=fraction_arg, help="热周期 T 除以时距步长 h")
    geometry.add_argument("--start-over-h", required=True, type=fraction_arg, help="首个时距 t 除以步长 h")
    band = sub.add_parser("spectral-band-upper", help="用同圆热关联的二阶差分上控真空谱带权重")
    band.add_argument("--transfer-band", nargs=2, required=True, type=fraction_arg,
                      metavar=("X_MIN", "X_MAX"), help="闭区间变量 x=exp(−hE)")
    band.add_argument("--start-step", type=int, required=True, help="首个时距 t/h")
    band.add_argument("--period-steps", type=int, required=True, help="热周期 T/h")
    band.add_argument("--curvature-upper", required=True, type=fraction_arg,
                      help="对整体差分 C(t)−2C(t+h)+C(t+2h) 的上界")
    band.add_argument("--vacuum-prob-lower", type=fraction_arg, help="可由同扇区 Gibbs 纯度提供")
    band.add_argument("--sharp", action="store_true", help="使用闭带两个端点给出的精确核下确界")
    local = sub.add_parser("local-block-contraction", help="上控在历史重加权后局部块的最大相关平方")
    influence = local.add_mutually_exclusive_group(required=True)
    influence.add_argument("--beta", type=fraction_arg, help="普通四维各向同性 SU(2) Wilson 裸耦合，取 q=9β")
    influence.add_argument("--row-sum-upper", type=fraction_arg, help="由调用者验证的单点总变差影响矩阵行和上界")
    local.add_argument("--distance", required=True, type=int, help="过去到输出的相互作用图距离下界")
    local.add_argument("--links", required=True, type=int, help="输出及其局部筛选使用的链接总数")
    local.add_argument("--next-acceptance-lower", type=fraction_arg, default=Fraction(1),
                       help="逐个保留输入的输出筛选条件接受率下界，无输出筛选时取 1")
    orbit = sub.add_parser("orbit-merge", help="用一个短桥的全部循环移位条件权计算轨道平均单臂留存上端")
    orbit.add_argument("weights", nargs="+", type=fraction_arg, help="两端固定时按循环顺序的完整短桥权")
    face = sub.add_parser("exchange-plaquette", help="将一个双副本 Wilson 面的八个对数权分解为奇偶耦合")
    face.add_argument("log_weights", nargs=8, type=fraction_arg, help="第四位固定为正，其余三位按掩码 0 至 7 排列")
    parity = sub.add_parser("exchange-parity", help="检验活动奇偶方程是否固定插入的符号，返回条件均值和抵消见证")
    parity.add_argument("--source", required=True, type=int, help="插入的链接位掩码")
    parity.add_argument("--rows", nargs="*", type=int, default=[], help="带号活动行，负数表示奇校验")
    wilson_face = sub.add_parser("wilson-face-moments", help="给定原格四边的外部场，认证 SU(2) 面迹的条件一、二阶矩")
    wilson_face.add_argument("--beta", type=fraction_arg, required=True)
    wilson_face.add_argument("--strengths", type=fraction_arg, nargs=4, required=True, help="删去中心面后四个 staple 场强，已含 β")
    wilson_face.add_argument("--alignment", type=fraction_arg, required=True, help="四个外场单位方向按方环相乘的实半迹")
    wilson_face.add_argument("--digits", type=int, default=10)
    casimir = sub.add_parser("casimir-coercivity", help="认证 32 项 Casimir 读数相对纯时间范数损失的最佳倍率区间")
    casimir.add_argument("--uniform-margin", type=fraction_arg, help="另外已证的稠密空间共同余量")
    hardy = sub.add_parser("transfer-hardy", help="由真空时间矩计算离散 Hardy 检验及有限窗口")
    hardy.add_argument("moments", nargs="+", type=fraction_arg, help="同一去零能源从零阶开始的精确矩")
    hardy.add_argument("--growth", type=fraction_arg, default=Fraction(2))
    hardy.add_argument("--all-windows-upper", type=fraction_arg, help="外部证明的全层窗口预算上端")
    hardy.add_argument("--block-length", type=int, default=1, help="连续枢轴乘积的固定窗口长度 K")
    hardy.add_argument("--all-factor-bounds", nargs=3, type=fraction_arg, metavar=("B", "L", "Q"),
                       help="另已证明对所有阶成立的枢轴下界、单步和 K 步乘积上界")
    strip = sub.add_parser("transfer-strip", help="用联合时间矩区间证明有限子空间收缩或提取低能试词")
    strip.add_argument("path", help="从零阶开始的有理区间对 JSON，或 - 表示标准输入")
    strip.add_argument("--threshold", type=fraction_arg, required=True)
    strip.add_argument("--probe", nargs="+", type=fraction_arg, help="反向试词，按幂升序列系数")
    strip.add_argument("--vertex-budget", type=int, default=256, help="回退核对联合矩盒的最多顶点数")
    cheb = sub.add_parser("transfer-chebyshev", help="用同一正反射平方测试候选谱边，并计入截断源尾")
    cheb.add_argument("degree", type=int)
    cheb.add_argument("--edge", type=fraction_arg, required=True)
    cheb.add_argument("--compare", type=fraction_arg)
    measurement = cheb.add_mutually_exclusive_group()
    measurement.add_argument("--moments", help="零至 2n 阶矩包围区间的 JSON 文件，或 - 表示标准输入")
    measurement.add_argument("--square", nargs=2, type=fraction_arg, metavar=("LO","HI"))
    cheb.add_argument("--source-mass", nargs=2, type=fraction_arg, metavar=("LO","HI"))
    cheb.add_argument("--missing-mass", type=fraction_arg, default=0)
    energy = sub.add_parser("energy-square-depth", help="用 Ward 壳权比较认证时间差能量密度在固定物理步长的平方符号")
    energy.add_argument("depth", type=int, help="施于同一空间点能量密度的时间差次数")
    energy.add_argument("degree", type=int, help="最大 Chebyshev 阶数")
    energy.add_argument("--edge", type=fraction_arg, default=Fraction(3,4))
    growing = sub.add_parser("energy-depth-rate", help="为线性增长的时间差校准原能量密度无隙时必须达到的增长率")
    growing.add_argument("--edge", type=fraction_arg, default=Fraction(3,4))
    growing.add_argument("--slope", type=fraction_arg, required=True)
    growing.add_argument("--radius", type=fraction_arg, required=True, help="候选谱点的 Chebyshev 参数 r>1")
    growing.add_argument("--rate-upper", type=fraction_arg, required=True, help="另需在无界阶子列证明的增长率上界")
    sub.add_parser("energy-range-trial", help="认证点能量密度的物理试解及无隙对照的最佳残差下界")
    range_test = sub.add_parser("energy-range-test", help="由同一真空源的联合时间矩区间核验有界试解的对偶矩阵")
    range_test.add_argument("path", help="零阶至 2r+2 阶联合区间 JSON，或 - 表示标准输入")
    range_test.add_argument("--budget", type=fraction_arg, default=Fraction(533,500))
    range_test.add_argument("--penalty", type=fraction_arg, default=Fraction(0))
    range_test.add_argument("--probe", type=fraction_arg, nargs="+", help="优先核对的线性见证多项式")
    range_test.add_argument("--vertex-budget", type=int, default=64)
    trace_test = sub.add_parser("energy-range-trace", help="由两个真实点迹相关读数下控能量密度方程的残差")
    trace_test.add_argument("--energy-norm-upper", type=fraction_arg, required=True)
    trdata = trace_test.add_mutually_exclusive_group(required=True)
    trdata.add_argument("--trace-readings", nargs=2, type=fraction_arg, metavar=("AT_16H_UPPER","AT_32H_LOWER"))
    trdata.add_argument("--contrast-lower", type=fraction_arg, help="同相 CΘ(32h)−CΘ(16h)/2048 的联合下界")
    dyadic = sub.add_parser("energy-dyadic", help="由原场的倍距配对、锚点和可选的无界曲率假设给出谱边")
    dyadic.add_argument("path", help="联合区间的 JSON 文件，或 - 读标准输入")
    dyadic.add_argument("--first-time", type=fraction_arg, default=1)
    dyadic.add_argument("--tail", type=fraction_arg, nargs=2, metavar=("K","L"),
                        help="假设从指定层起所有未来曲率比分别至多 K·L^i")
    dyadic.add_argument("--tail-start", type=int, default=0)
    dyadic.add_argument("--thermal", action="store_true", help="仅给同一热圆内的有限诊断")
    objective = sub.add_parser("energy-dyadic-objective", help="生成三份独立同相副本的 Wilson 传播目标与锚点")
    objective.add_argument("--step", type=int, required=True)
    objective.add_argument("--buffer", type=int, default=1, help="正时间缓冲总长和一次时间差的固定步长")
    objective.add_argument("--cap", type=fraction_arg, required=True)
    objective.add_argument("--growth", type=fraction_arg, default=1)
    objective.add_argument("--period", type=int)
    readers = objective.add_mutually_exclusive_group()
    readers.add_argument("--loop-table", help="可选的逐时距单迹展开 JSON，或 - 读标准输入")
    readers.add_argument("--plaquette", action="store_true", help="将原空间 xy 基本面直接展开成 SU(2) 单迹环")
    propagation = sub.add_parser("energy-casimir-propagation", help="用局域不变质量平方配对控制实际倍距的谱传播")
    propagation.add_argument("--time", type=fraction_arg, required=True)
    propagation.add_argument("--buffer", type=fraction_arg, required=True)
    propagation.add_argument("--center", type=fraction_arg, required=True, help="质量平方试中心 λ")
    propagation.add_argument("--gamma", type=fraction_arg, required=True)
    propagation.add_argument("--growth", type=fraction_arg, default=1, help="第 j 个倍距区间允许额外 j·log(L) 的方差")
    propagation.add_argument("--source", choices=("t00","diagonal"), default="t00",
                             help="固定的点能量密度或无迹时间对角分量 Y")
    propagation.add_argument("--grams", type=fraction_arg, nargs=6, metavar=("C0","C1","B0","B1","D0","D1"))
    propagation.add_argument("--residual-upper", type=fraction_arg, help="(S−λ) 两端直接反射配对的联合上界")
    propagation.add_argument("--ratio-lower", type=fraction_arg, help="同源真空 C(t)/C(2t) 的下界")
    slab = sub.add_parser("energy-casimir-slab", help="生成两个同相双副本目标，以三个时距控制整段质量壳方差")
    slab.add_argument("--left", type=fraction_arg, required=True)
    slab.add_argument("--right", type=fraction_arg, required=True)
    slab.add_argument("--gamma", type=fraction_arg, required=True)
    trial = slab.add_mutually_exclusive_group(required=True)
    trial.add_argument("--center", type=fraction_arg, help="固定在整段上的质量平方中心")
    trial.add_argument("--fit", type=fraction_arg, nargs=9,
                       metavar=("CU_HI","BU_LO","BU_HI","DU_HI","BMID_LO","CV_HI","BV_LO","BV_HI","DV_HI"),
                       help="用同一源两端的矩界自动选取试中心")
    slab.add_argument("--readings", type=fraction_arg, nargs=5,
                      metavar=("BU_HI","BMID_LO","BV_HI","RU_HI","RV_HI"))
    slab.add_argument("--spacing", type=fraction_arg, help="原场四轴中心差分的物理步长")
    slab.add_argument("--buffer", type=fraction_arg, help="给原场 W 配对展开使用的同一固定缓冲")
    slab.add_argument("--rulers", type=fraction_arg, nargs=2, metavar=("Z1","Z2"),
                      help="两条单副本线性原场目标的正尺规；有读数时可自动生成")
    search = sub.add_parser("energy-anchor-search", help="固定缓冲，以成对原读数锁定严格的动力学锚点所在区间")
    search.add_argument("path", help="倍距读数区间的 JSON 或 -；未测的内部时距写 null")
    search.add_argument("--first-time", type=fraction_arg, required=True)
    search.add_argument("--buffer", type=fraction_arg, required=True)
    search.add_argument("--target", type=fraction_arg, required=True)
    infrared = sub.add_parser("ward-ir-rows", help="从 Ward 逆矩产生有限有理 Wilson 重叠行及临界曲率行")
    infrared.add_argument("--levels", type=int, nargs="+", required=True)
    infrared.add_argument("--first-step", type=fraction_arg, default=1)
    infrared.add_argument("--origin", type=fraction_arg, default=0)
    infrared.add_argument("--buffer", type=fraction_arg, default=1)
    infrared.add_argument("--differences", type=int, default=1)
    infrared.add_argument("--prefactor", type=fraction_arg, default=1)
    infrared.add_argument("--cycle", type=fraction_arg, nargs="+", default=[1])
    infrared.add_argument("--harmonic", action="store_true", help="额外允许一个调和数的增长")
    infrared.add_argument("--rulers", type=fraction_arg, nargs="+", default=[])
    infrared.add_argument("--readings", help="依物理时距索引的同源配对区间 JSON，或 - 读标准输入")
    infrared.add_argument("--thermal-period", type=fraction_arg, help="有限热圆只核验对应的热读数")
    infrared.add_argument("--inverse-power", type=int, help="一般源需另有该阶负矩可积的证明")
    windows = sub.add_parser("ward-window-rows", help="跨过选定的倍距层，用同一源编译三个物理时刻的单侧比较")
    windows.add_argument("--levels", type=int, nargs="+", required=True)
    windows.add_argument("--ruler", type=fraction_arg, required=True)
    windows.add_argument("--scale", type=fraction_arg, default=64)
    windows.add_argument("--first-step", type=fraction_arg, default=1)
    windows.add_argument("--origin", type=fraction_arg, default=1)
    windows.add_argument("--buffer", type=fraction_arg, default=1)
    windows.add_argument("--differences", type=int, default=1)
    cut = sub.add_parser("positive-row-bound", help="将一条已证非负的原场行加入盒上界，并精确优化其非负乘数")
    cut.add_argument("path", help="含 objective, positive_row 和 radii 三张系数表的 JSON；- 表示标准输入")
    response = sub.add_parser("wilson-electric-response", help="认证原 Wilson 磁作用沿纯电轴的长时 Taylor 系数")
    response.add_argument("--beta", type=fraction_arg, required=True, help="固定时间面耦合")
    response.add_argument("--channel", choices=("mixed","shear","scalar","plaquette"), default="mixed")
    response.add_argument("--lag", type=int, help="给定格步，缺省时计算所有步数的二阶上确界")
    response.add_argument("--buffer-steps", type=int, default=1)
    response.add_argument("--origin-steps", type=int, default=1)
    response.add_argument("--differences", type=int, default=1)
    action = sub.add_parser("ir-action-budget", help="沿磁耦合各段组合重叠响应上界并核对远距临界幂")
    action.add_argument("path", help="每段 [宽度,常数系数,距离幂系数,对数幂系数] 的 JSON，或 -")
    action.add_argument("--base", type=fraction_arg, nargs=3, default=[0,0,0])
    action.add_argument("--inverse-power", type=int, required=True)
    channels = sub.add_parser("ir-channel-envelope", help="将各对称性通道的重叠预算合成为混合观测量的界")
    channels.add_argument("--weights", type=fraction_arg, nargs="+", required=True)
    channels.add_argument("--caps", type=fraction_arg, nargs="+", required=True)
    channels.add_argument("--posterior", type=fraction_arg, nargs="+")
    anchor = sub.add_parser("wilson-dyadic-anchor", help="用原 SU(2) 热浴和周期热谱同时约束倍距方环配对差")
    anchor.add_argument("--beta", type=fraction_arg, required=True)
    anchor.add_argument("--period", type=int, default=12)
    anchor.add_argument("--lag", type=int, default=1)
    coverage = sub.add_parser("phase-coverage", help="用同相四点矩给出低能相所占概率下界")
    coverage.add_argument("--mean-lower", required=True, type=fraction_arg)
    coverage.add_argument("--same-phase-second-upper", required=True, type=fraction_arg)
    a = p.parse_args()
    if a.cmd in {"paired-block", "tilt-blocks", "shell-affinity"}:
        data = sys.stdin.read() if a.path == "-" else Path(a.path).read_text()
        rows = json.loads(data, parse_float=Fraction)
        if a.cmd == "paired-block":
            report(paired_block(rows, draws=a.exact_draws, risk=a.iid_risk))
        elif a.cmd == "shell-affinity":
            report(shell_affinity(rows, a.tail_sum_upper))
        else:
            report(tilt_blocks(rows, a.blocks))
    elif a.cmd == "spectral-window":
        report(spectral_window(a.q, a.purity_lower, a.combination_lower, a.correlator_bounds,
                               midpoint=a.midpoint))
    elif a.cmd == "thermal-geometry":
        report(thermal_geometry(a.q, a.period_over_h, a.start_over_h))
    elif a.cmd == "spectral-band-upper":
        report(spectral_band_upper(a.transfer_band, a.start_step, a.period_steps, a.curvature_upper,
                                   a.vacuum_prob_lower, sharp=a.sharp))
    elif a.cmd == "local-block-contraction":
        row_sum = 9 * a.beta if a.beta is not None else a.row_sum_upper
        report(local_block_contraction(row_sum, a.distance, a.links, a.next_acceptance_lower))
    elif a.cmd == "orbit-merge":
        report(orbit_merge(a.weights))
    elif a.cmd == "exchange-plaquette":
        report({str(mask): str(coeff) for mask, coeff in plaquette_exchange_terms(a.log_weights).items()})
    elif a.cmd == "exchange-parity":
        basis = exchange_basis(a.rows)
        mean, flip = exchange_character(basis, a.source, witness=True)
        report({"rank": len(basis), "conditional_sign_mean": mean, "cancelling_flip": flip})
    elif a.cmd == "wilson-face-moments":
        report(wilson_face_moments(a.beta, a.strengths, a.alignment, a.digits))
    elif a.cmd == "casimir-coercivity":
        report(casimir_coercivity(a.uniform_margin))
    elif a.cmd == "transfer-hardy":
        report(transfer_hardy(a.moments, a.growth, a.all_windows_upper, a.block_length, a.all_factor_bounds))
    elif a.cmd == "transfer-strip":
        data = sys.stdin.read() if a.path == "-" else Path(a.path).read_text()
        report(transfer_strip(json.loads(data, parse_float=Fraction), a.threshold, a.probe, a.vertex_budget))
    elif a.cmd == "transfer-chebyshev":
        moments = None
        if a.moments is not None:
            data = sys.stdin.read() if a.moments == "-" else Path(a.moments).read_text()
            moments = json.loads(data, parse_float=Fraction)
        report(transfer_chebyshev(a.degree, a.edge, a.compare, moments=moments, square=a.square,
                                  source_mass=a.source_mass, missing_mass=a.missing_mass))
    elif a.cmd == "energy-square-depth":
        report(energy_square_depth(a.depth, a.degree, a.edge))
    elif a.cmd == "energy-depth-rate":
        report(energy_depth_rate(a.edge,a.slope,a.radius,a.rate_upper))
    elif a.cmd == "energy-range-trial":
        report(energy_range_trial())
    elif a.cmd == "energy-range-test":
        data = sys.stdin.read() if a.path=="-" else Path(a.path).read_text()
        report(energy_range_test(json.loads(data,parse_float=Fraction),a.budget,a.penalty,a.probe,a.vertex_budget))
    elif a.cmd == "energy-range-trace":
        report(energy_range_trace(a.energy_norm_upper,a.contrast_lower,a.trace_readings))
    elif a.cmd == "energy-dyadic":
        data = sys.stdin.read() if a.path == "-" else Path(a.path).read_text()
        report(energy_dyadic(json.loads(data,parse_float=Fraction),a.first_time,a.tail,a.tail_start,a.thermal))
    elif a.cmd == "energy-dyadic-objective":
        table = None
        if a.loop_table is not None:
            data = sys.stdin.read() if a.loop_table == "-" else Path(a.loop_table).read_text()
            table = json.loads(data,parse_float=Fraction)
        report(energy_dyadic_objective(a.step,a.buffer,a.cap,a.growth,a.period,table,a.plaquette))
    elif a.cmd == "wilson-dyadic-anchor":
        report(wilson_dyadic_anchor(a.beta,a.period,a.lag))
    elif a.cmd == "energy-casimir-propagation":
        report(energy_casimir_propagation(a.time,a.buffer,a.center,a.gamma,a.grams,a.residual_upper,
                                          a.ratio_lower,a.growth,a.source))
    elif a.cmd == "energy-casimir-slab":
        report(energy_casimir_slab(a.left,a.right,a.gamma,a.center,a.readings,a.fit,a.spacing,a.buffer,a.rulers))
    elif a.cmd == "energy-anchor-search":
        data = sys.stdin.read() if a.path == "-" else Path(a.path).read_text()
        report(energy_anchor_search(a.first_time,a.buffer,a.target,json.loads(data,parse_float=Fraction)))
    elif a.cmd == "ward-ir-rows":
        values = None
        if a.readings is not None:
            data = sys.stdin.read() if a.readings == "-" else Path(a.readings).read_text()
            values = json.loads(data,parse_float=Fraction)
        report(ward_ir_rows(a.levels,a.first_step,a.origin,a.buffer,a.differences,a.prefactor,a.cycle,
                            values,a.rulers,a.thermal_period,a.inverse_power,a.harmonic))
    elif a.cmd == "ward-window-rows":
        report(ward_window_rows(a.levels,a.ruler,a.scale,a.first_step,a.origin,a.buffer,a.differences))
    elif a.cmd == "positive-row-bound":
        data = sys.stdin.read() if a.path == "-" else Path(a.path).read_text()
        row = json.loads(data,parse_float=Fraction)
        y,old,new = positive_row_correction(row["objective"],row["positive_row"],row["radii"])
        report({"optimal_nonnegative_multiplier":str(y),"initial_box_upper":str(old),"new_box_upper":str(new)})
    elif a.cmd == "ir-action-budget":
        data = sys.stdin.read() if a.path == "-" else Path(a.path).read_text()
        report(ir_action_budget(a.inverse_power,a.base,json.loads(data,parse_float=Fraction)))
    elif a.cmd == "wilson-electric-response":
        report(electric_overlap_response(a.beta,a.channel,a.lag,a.buffer_steps,a.origin_steps,a.differences))
    elif a.cmd == "ir-channel-envelope":
        report(ir_channel_envelope(a.weights,a.caps,a.posterior))
    elif a.cmd == "phase-coverage":
        report(phase_coverage(a.mean_lower, a.same_phase_second_upper))
    elif a.cmd == "offcenter-block":
        report(offcenter_block(a.signed_upper, a.drift_upper, a.target_mismatch))
    elif a.cmd == "bound":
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
    elif a.cmd == "cards":
        print(render_stage_cards(*inventory(), a.first, a.last), end="")
    elif a.cmd == "feeds":
        report(feeds.update())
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
        report({"pid": follow(), "local_seconds": PERIOD, "public_hours": feeds.PUBLIC_HOURS})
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
