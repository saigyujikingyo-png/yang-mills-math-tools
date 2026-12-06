"""Exact infinite-rank controls for sector thermal trace enclosures.

No Wilson Monte Carlo, spin cutoff spectrum, or continuum assertion.
All acceptance comparisons below use fractions.Fraction, including
outward dyadic roots in the Schatten upper bound.
"""
from fractions import Fraction as F
from itertools import product
import json


S = F(1, 4)
R = F(1, 2)
W = F(1, 4)  # sqrt(S)*R
SECTORS = {"plus": (F(1), F(1)), "minus": (F(1, 4), F(1, 2))}
CHECKS = 0


def check(condition):
    global CHECKS
    assert condition
    CHECKS += 1


def mul(a, b):
    n = len(a)
    return [[sum((a[i][k] * b[k][j] for k in range(n)), F(0))
             for j in range(n)] for i in range(n)]


def trace_power(a, n):
    d = len(a)
    out = [[F(i == j) for j in range(d)] for i in range(d)]
    for _ in range(n):
        out = mul(out, a)
    return sum((out[i][i] for i in range(d)), F(0))


def infinite_moment(n, q, a):
    """Exact cyclic rank-one word expansion of q(D+a ww*) to power n."""
    total = 1 / (1 - S**n)
    for bits in product((0, 1), repeat=n):
        positions = [i for i, b in enumerate(bits) if b]
        if not positions:
            continue
        word = a ** len(positions)
        for j, pos in enumerate(positions):
            nxt = positions[(j + 1) % len(positions)]
            run = (nxt - pos - 1) % n
            word /= 1 - R**2 * S ** (run + 1)
        total += word
    return q**n * total


def finite_core(cutoff, q, a, eta):
    """C=P K^(1/2)(G-eta I)K^(1/2)P, known positive since eta<1."""
    check(F(0) <= eta < 1)
    return [[q * (F(i == j) * (1 - eta) * S**i + a * W**(i + j))
             for j in range(cutoff + 1)] for i in range(cutoff + 1)]


def root_upper(x, n, bits=60):
    """Return an exact dyadic upper bound for the nonnegative n-th root."""
    if not x:
        return F(0)
    den = 1 << bits
    target = x.numerator * den**n
    base = x.denominator
    lo, hi = 0, den
    while hi**n * base < target:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**n * base >= target:
            hi = mid
        else:
            lo = mid
    out = F(hi, den)
    check(out**n >= x)
    check(F(max(0, hi - 1), den)**n <= x)
    return out


def enclose(cutoff, n, q, a, eta):
    core = finite_core(cutoff, q, a, eta)
    c = trace_power(core, n)
    b = max(sum(abs(v) for v in row) for row in core)  # exact row-sum norm bound
    g = 1 + a / (1 - R**2)
    k_tail = q * S**(cutoff + 1)
    t_tail = k_tail / (1 - S)
    t_tail_n = q**n * S**(n * (cutoff + 1)) / (1 - S**n)
    d = eta * q
    h = eta * q * (1 - S**(cutoff + 1)) / (1 - S)
    delta = g * k_tail
    tau = g * t_tail
    mag_err = n * (b + d)**(n - 1) * h
    rayleigh_lower = max(F(0), core[0][0] - eta * q)
    lower = max(F(0), c - mag_err, rayleigh_lower**n)
    upper_linear = c + n * (b + d + delta)**(n - 1) * (h + tau)
    upper_schatten = (root_upper(c + mag_err, n)
                      + g * root_upper(t_tail_n, n))**n
    upper = min(upper_linear, upper_schatten)
    truth = infinite_moment(n, q, a)
    check(lower <= truth <= upper)
    check(truth <= upper_linear)
    check(truth <= upper_schatten)
    if not eta:
        check(c <= truth)
    return {
        "lower": lower, "upper": upper, "true": truth,
        "linear_upper": upper_linear, "schatten_upper": upper_schatten,
        "eta": eta, "electric_trace_tail": t_tail,
        "core_moment": c, "rayleigh_lower": rayleigh_lower,
    }


def enc(x):
    if isinstance(x, F):
        return {"fraction": str(x), "decimal_diagnostic": float(x)}
    if isinstance(x, dict):
        return {k: enc(v) for k, v in x.items()}
    if isinstance(x, list):
        return [enc(v) for v in x]
    return x


def main():
    # Independently check the first moment against the direct diagonal sum.
    for q, a in SECTORS.values():
        check(infinite_moment(1, q, a)
              == q * (1 / (1 - S) + a / (1 - R**2 * S)))
    checks = []
    # Additional heat powers ensure this is not only a single-ratio comparison.
    for n in (1, 2, 3, 4, 8):
        for cutoff in (0, 2, 6):
            for q, a in SECTORS.values():
                enclose(cutoff, n, q, a, F(1, 2**(2 * cutoff + 8)))
    for cutoff in (0, 1, 2, 4, 8, 12):
        for approximate in (False, True):
            eta = F(1, 2**(2 * cutoff + 8)) if approximate else F(0)
            vals = {name: enclose(cutoff, 6, q, a, eta)
                    for name, (q, a) in SECTORS.items()}
            ratio = vals["minus"]["true"] / vals["plus"]["true"]
            ratio_upper = vals["minus"]["upper"] / vals["plus"]["lower"]
            check(ratio <= ratio_upper)
            p_lower = 1 / (1 + ratio_upper)
            p_true = 1 / (1 + ratio)
            check(p_lower <= p_true)
            plus12 = enclose(cutoff, 12, *SECTORS["plus"], eta)
            u_lower = plus12["lower"] / vals["plus"]["upper"]**2
            u_true = plus12["true"] / vals["plus"]["true"]**2
            check(F(0) <= u_lower <= u_true <= 1)
            full_u_lower = u_lower / (1 + ratio_upper)**2
            full_u_true = (plus12["true"] + infinite_moment(12, *SECTORS["minus"])) / (
                vals["plus"]["true"] + vals["minus"]["true"])**2
            check(full_u_lower <= full_u_true <= 1)
            # e^epsilon >= 1+epsilon: u>=1/(1+epsilon) implies -log u<=epsilon.
            purity_accept = full_u_lower >= F(4097, 4098)
            checks.append({
                "cutoff": cutoff, "magnetic_core_perturbed": approximate,
                "ratio_exact": ratio, "ratio_upper": ratio_upper,
                "passes_ratio_1e_minus_4": ratio_upper < F(1, 10000),
                "neutral_weight_lower": p_lower,
                "neutral_purity_lower": u_lower,
                "neutral_purity_exact": u_true,
                "full_purity_lower": full_u_lower,
                "full_purity_exact": full_u_true,
                "passes_full_purity_1_over_4097": purity_accept,
                "sectors": vals,
            })
    # Shortest omitted return: compression to index 0 misses W_01 W_10=1.
    chain = [[F(0), F(1), F(0)],
             [F(1), F(0), F(1)],
             [F(0), F(1), F(0)]]
    check(mul(chain, chain)[0][0] == 1)
    check(mul([[F(0)]], [[F(0)]])[0][0] == 0)
    # Fixed graph certificate contracts to the independently known answer.
    exact_core = [c for c in checks if not c["magnetic_core_perturbed"]]
    check(exact_core[-1]["ratio_upper"] - exact_core[-1]["ratio_exact"] < F(1, 10**10))
    check(exact_core[-1]["passes_ratio_1e_minus_4"])
    check(exact_core[-1]["passes_full_purity_1_over_4097"])
    print(json.dumps(enc({
        "status": "passed", "exact_assertions": CHECKS,
        "scope": "Exact infinite-rank positive two-sector control; not a Wilson model",
        "parameters": {"s": S, "r": R,
                       "plus_q_a": list(SECTORS["plus"]),
                       "minus_q_a": list(SECTORS["minus"])},
        "magnetic_return_control": {"true_second_moment": 1,
                                    "naively_compressed_second_moment": 0},
        "heat_circumference": 6, "certificate_rows": checks,
    }), indent=2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so exact acceptance assertions remain active")
    main()
