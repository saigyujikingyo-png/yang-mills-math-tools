"""Two surviving Wilson arms. Recompute enclosures from the archived matched inputs."""
import argparse
import hashlib
import json
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path

from scalar.mixed_paired_character_cost import old_box, packed_ratio


HERE = Path(__file__).resolve().parent
DATA = HERE / "mixed_paired_matched_data"
OUTPUT = HERE / "paired_survival_matched_bounds.json"
B1, B2 = F(1), F(5, 3)  # cut times in units of the calibration circle n
MIN_PERIOD = 2 * B2
SPLIT = F(12)
QUARTER = F(1, 4)
GAMMA = F(27, 8)


def power_upper(base, exponent):
    """An upper rational endpoint of a positive real power, by integer comparison."""
    base, exponent = F(base), F(exponent)
    if base <= 0:
        raise ValueError("positive base required")
    if exponent < 0:
        base, exponent = 1 / base, -exponent
    target = base ** exponent.numerator
    degree = exponent.denominator
    if degree == 1:
        return target
    # Scale before taking the integer root. All returned endpoints lie within
    # 10^-23 of the exact power, including when the power is larger than one.
    scale = 10 ** 23
    scaled_numerator = target.numerator * scale ** degree
    lo, hi = 0, 1
    while hi ** degree * target.denominator < scaled_numerator:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** degree * target.denominator < scaled_numerator:
            lo = mid
        else:
            hi = mid
    assert (hi - 1) ** degree * target.denominator < scaled_numerator
    assert hi ** degree * target.denominator >= scaled_numerator
    return F(hi, scale)


def decimal(value, up):
    scale = 10 ** 12
    units = (ceil if up else floor)(value * scale)
    return f"{units // scale}.{units % scale:012d}"


def interval(lo, hi):
    assert 0 <= lo <= hi <= 1
    return [decimal(lo, False), decimal(hi, True)]


def finite_cap(cap, purity, period):
    """Normalize by the full positive-filter trace at length period*n."""
    assert period >= MIN_PERIOD and 4 * cap <= (period - 2) * purity / (period - 1)
    assert cap < F(1, 16) and 0 < purity - 8 * cap ** 2 < (1 - 8 * cap) ** 2
    return (cap * power_upper(1 - 8 * cap, 1 - 2 / period)
            * power_upper(purity - 8 * cap ** 2, 1 / period - 1))


def orbit_factor(nonzero, period, cut):
    assert 0 < nonzero < 1 and period >= 2 * cut
    return power_upper((8 + power_upper(nonzero, period - 2 * cut)) / 9, F(1, 2))


def slope_at_cut(cap, cut):
    return power_upper(GAMMA, F(1, 2)) * power_upper(cap, cut)


def make_bounds(first, second, cross=None):
    """cross bounds h1 E(q^2). second bounds sqrt(h1 E(q^2 q'^2))."""
    first_max = (1 + first) ** 2 / 4
    # sqrt(A) <= (sqrt(D)+second)/2. The bound on A/D is decreasing
    # and the lower bound on D-A is increasing for D >= 1/4 here.
    assert first < 1 and second < F(1, 2)
    conditional_max = (1 + 2 * second) ** 2 / 4
    second_max = ((1 + first) / 2 + second) ** 2 / 4
    if cross is not None:
        residual = (2 * cross + second ** 2) / 4
        conditional_max = min(conditional_max, QUARTER + residual / QUARTER)
        second_max = min(second_max, first_max / 4 + residual)
    return {
        "first_survival_D": interval(QUARTER, first_max),
        "both_steps_survival_A": interval(QUARTER ** 2, second_max),
        "second_conditional_survival_A_over_D": interval(QUARTER, conditional_max),
        "second_conditional_loss": interval(1 - conditional_max, 1 - QUARTER),
        "second_loss_original_weight_D_minus_A": interval(
            QUARTER * (1 - conditional_max), (1 - QUARTER) * first_max),
        "first_root_amplitude_upper": decimal(first, True),
        "second_root_amplitude_upper": decimal(second, True),
        "second_cross_original_weight_upper": None if cross is None else decimal(cross, True),
    }


def row(size):
    path = DATA / f"l{size}.json"
    raw = json.loads(path.read_text(), parse_float=F)
    assert raw["L"] == raw["T"] == size and raw["joint_nominal_failure"] == F(1, 20)
    axial = raw["axis_seam_lower_995"]
    axis_file = "calibrated-t3.json" if size == 3 else "refine-t6.json"
    assert axial == old_box(axis_file)[0][0]
    cap, purity = (1 - axial) / 12, raw["lower_purity_98"]
    eta_lo, eta = packed_ratio(cap, purity)
    assert eta - eta_lo <= F(1, 2 ** 85)
    nonzero = 4 * cap / purity
    short_cap = finite_cap(cap, purity, SPLIT)
    uniform = []
    for cut in (B1, B2):
        short = slope_at_cut(short_cap, cut)
        long = slope_at_cut(eta, cut) * orbit_factor(nonzero, SPLIT, cut)
        uniform.append(max(short, long))
    # A plaquette trial vector and the one-variable Wilson kernel ratio yield
    # strict lower endpoints. These are deliberately weaker decimal powers
    # so their tiny offsets can be recorded exactly without underflow.
    assert 2 < raw["beta"] and raw["beta"] ** 2 < 8
    strict_exponents = []
    for j, cut in enumerate((B1, B2)):
        b = int(cut * size)
        assert F(27, 128) * purity / 2 ** j > F(1, 1000)
        strict_exponents.append(3 + 8 * b + ceil((36 + 12 * b) * raw["beta"] * size ** 3 / 2))
    result = {
        "side": size, "beta": str(float(raw["beta"])),
        "ordinary_purity_lower": str(float(purity)), "axis_seam_lower": str(float(axial)),
        "alpha": str(cap), "packed_group_ratio_upper": decimal(eta, True),
        "any_even_time_circle_at_least": int(MIN_PERIOD * size),
        "strict_survival_floor_one_quarter_plus_ten_to_negative": strict_exponents,
        "uniform": make_bounds(*uniform),
        "specific_circles": [],
    }
    # These choices leave zero, half a block, or a full block on each arm
    # beyond the second cut. They reuse the same four statistical inputs.
    for period in (MIN_PERIOD, F(4), F(14, 3)):
        bound = min(eta, finite_cap(cap, purity, period))
        raw_first = slope_at_cut(bound, B1)
        raw_second = slope_at_cut(bound, B2)
        first = raw_first * orbit_factor(nonzero, period, B1)
        second = raw_second * orbit_factor(nonzero, period, B2)
        if period == MIN_PERIOD:
            # At the midpoint <d^2/C,C> is exactly ||d||^2.
            cross = raw_second ** 2
        else:
            # X is the k-step normalized transfer. K is X or X^2.
            # Bound X(K-cI) in operator norm, retaining the cI overlap.
            center, radius = ((F(5, 6), F(25, 144)) if period == 4
                              else (F(3, 4), F(1, 4)))
            positive_first = power_upper(purity, 1 / period - F(1, 2))
            predecessor = (positive_first + raw_first) / 2
            cross = center * raw_second ** 2 + raw_second * radius * predecessor
        result["specific_circles"].append({
            "period_steps": int(period * size),
            "first_cut_steps": size, "second_cut_steps": int(B2 * size),
            "middle_steps_after_second_cut": int((period - 2 * B2) * size),
            "finite_character_ratio_upper": decimal(bound, True),
            **make_bounds(first, second, cross),
        })
    return result


def analysis():
    archive = json.loads((HERE / "mixed_paired_matched.json").read_text())
    digest = hashlib.sha256()
    for size in (3, 6):
        for chain in range(16):
            path = DATA / f"l{size}" / f"ladder{chain:02d}.txt.gz"
            digest.update(path.relative_to(DATA).as_posix().encode() + b"\0")
            digest.update(hashlib.sha256(path.read_bytes()).digest())
    assert digest.hexdigest() == archive["saved_raw_ladders_sha256"]
    return {
        "input_event_nominal_failure": "0.05",
        "original_ladders_sha256": digest.hexdigest(),
        "interval_endpoints": "decimal strings, rounded outward to twelve places",
        "joint_envelope": "sqrt(A) <= (sqrt(D) + second_root_amplitude_upper)/2",
        "rows": [row(size) for size in (3, 6)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="refresh the saved calculation")
    args = parser.parse_args()
    report = json.dumps(analysis(), indent=2, ensure_ascii=False) + "\n"
    if args.write:
        OUTPUT.write_text(report)
    elif OUTPUT.read_text() != report:
        raise SystemExit("Saved enclosures differ from this recomputation.")
    print(report, end="")
