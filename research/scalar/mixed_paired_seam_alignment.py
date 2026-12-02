"""Summarize the frozen Wilson terminal maps in log space. Standard library only."""
import csv
import math
import statistics
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path


BETA = 2.299188
VOLUME = 12**3
LN10 = math.log(10)
METHODS = ("raw", "tree", "upper4", "upper16", "upper64", "pair64")


def logmeanexp(values):
    top = max(values)
    return top + math.log(sum(math.exp(x - top) for x in values) / len(values))


def log_flip(difference):
    return -max(0.0, difference) - math.log1p(math.exp(-abs(difference)))


def read(path):
    data = defaultdict(dict)
    with path.open() as f:
        for row in csv.DictReader(f):
            key = tuple(int(row[k]) for k in ("chain1", "chain2", "draw", "time"))
            method = row["method"]
            assert key not in data[method]
            native = [float(row["native_" + x]) for x in ("full", "even", "odd")]
            cross = [float(row["crossed_" + x]) for x in ("full", "even", "odd")]
            logp = [log_flip(a - b) for a, b in zip(native, cross)]
            data[method][key] = {
                "full": logp[0], "marginal": logmeanexp(logp[1:]),
                "native": native[0] / (BETA * 6 * VOLUME),
                "cross": cross[0] / (BETA * 6 * VOLUME),
                "alignment": float(row["alignment"]),
            }
    assert set(data) == set(METHODS)
    keys = {(i, i + 1, d, t) for i in range(0, 8, 2)
            for d in (16, 48) for t in range(6)}
    for method in METHODS:
        assert set(data[method]) == keys
        for key in keys:
            assert abs(data[method][key]["native"] - data["raw"][key]["native"]) < 1e-11
    for key in keys:
        objectives = [data[method][key]["alignment"] for method in METHODS[1:5]]
        assert all(a <= b + 1e-12 for a, b in zip(objectives, objectives[1:]))
    return data


def report(data):
    rows = lambda method: list(data[method].values())
    print("method   electric_native electric_cross match    "
          "full log10(meanP) meanLog10P [min,max]  "
          "marginal log10(meanP) meanLog10P [min,max]")
    for method in METHODS:
        r = rows(method)
        out = [f"{statistics.mean(a[name] for a in r):.6f}"
               for name in ("native", "cross", "alignment")]
        for name in ("full", "marginal"):
            p = [a[name] for a in r]
            out += [f"{logmeanexp(p) / LN10:.3f}", f"{statistics.mean(p) / LN10:.3f}",
                    f"[{min(p) / LN10:.3f},{max(p) / LN10:.3f}]"]
        print(f"{method:<8}", *out)
    print("chain pair; raw max/mean log10 P; upper64 marginal max/mean log10 P;"
          " pair64 marginal max/mean log10 P; native; upper64 cross")
    pair_means = []
    for chain in (0, 2, 4, 6):
        keys = sorted(k for k in data["raw"] if k[0] == chain)
        cols = []
        for method, name in (("raw", "full"), ("upper64", "marginal"),
                             ("pair64", "marginal")):
            p = [data[method][k][name] / LN10 for k in keys]
            cols += [f"{max(p):.3f}", f"{statistics.mean(p):.3f}"]
            if method == "upper64":
                pair_means.append(statistics.mean(p))
        cols += [f"{statistics.mean(data['upper64'][k][name] for k in keys):.6f}"
                 for name in ("native", "cross")]
        print(chain, chain + 1, *cols)
    print("primary mean of log10 P, SE from four chain pairs",
          statistics.mean(pair_means), statistics.stdev(pair_means) / 2)
    for draw in (16, 48):
        p = [v["marginal"] / LN10 for key, v in data["upper64"].items() if key[2] == draw]
        print("draw", draw, "primary mean, maximum log10 P", statistics.mean(p), max(p))
    for method, name in (("upper64", "full"), ("upper64", "marginal"),
                         ("pair64", "marginal")):
        dif = [(v[name] - data["raw"][key]["full"]) / LN10
               for key, v in data[method].items()]
        print("paired log10 gain", method, name,
              min(dif), statistics.mean(dif), max(dif))
    for chain, target in zip((0, 2, 4, 6), (-6063.43, -6193.97, -6111.81, -6169.58)):
        best = max(v["full"] / LN10 for k, v in data["raw"].items() if k[0] == chain)
        assert abs(best - target) < 0.0051, (chain, best, target)


def report_costs(data, path):
    """Compare the signed link decomposition with the independent full-action gate."""
    sums = defaultdict(list)
    seen = set()
    with path.open() as f:
        for row in csv.DictReader(f):
            key = tuple(int(row[k]) for k in ("chain1", "chain2", "draw", "time"))
            method = row["method"]
            assert (method, key) not in seen
            seen.add((method, key))
            pos, neg, squares, count, deficit, floor = (float(row[k]) for k in
                ("positive_sum", "negative_sum", "local_squares", "positive_count",
                 "alignment_deficit", "plaquette_floor"))
            d = pos + neg
            assert abs(log_flip(d) - data[method][key]["full"]) < 1e-7
            assert abs(1 - deficit - data[method][key]["alignment"]) < 1e-10
            assert 0 <= floor <= deficit + 1e-10
            sums[method].append((pos, neg, squares, count, deficit, floor))
    assert len(seen) == 96 and set(sums) == {"raw", "upper64"}
    print("method; mean local D, positive and negative parts, site-wise SD;"
          " fraction positive; alignment deficit, invariant floor")
    for method in ("raw", "upper64"):
        cols = [statistics.mean(col) for col in zip(*sums[method])]
        pos, neg, squares, count = [x / (3 * VOLUME) for x in cols[:4]]
        mean = pos + neg
        print(method, mean, pos, neg, math.sqrt(squares - mean * mean), count, *cols[4:])
    field = 6 * BETA
    term = 1.
    normalizer = 1.
    for k in range(1, 80):
        term *= field**2 / (4 * k * (k + 1))
        normalizer += term
    print("all-field uniform log10 floor on one-colour acceptance",
          log_flip(VOLUME * math.log(normalizer)) / LN10)


def endpoint_swap_tail(data):
    # Verify both moment identities on a positive, unnormalised finite bridge.
    f = [Fraction(x) for x in (1, 7, 13)]
    g = [Fraction(x) for x in (11, 3, 2)]
    a, b = sum(f), sum(g)
    d = (a - b) / (a + b)
    r = [(x - y) / (x + y) for x, y in zip(f, g)]
    blend = [(x + y) / (a + b) for x, y in zip(f, g)]
    even = sum(w * t**2 for w, t in zip(blend, r))
    odd = sum(w * t**3 for w, t in zip(blend, r))
    moment1 = sum((a * x - b * y) * t / 2 for x, y, t in zip(f, g, r))
    moment2 = sum((a * x + b * y) * t**2 / 2 for x, y, t in zip(f, g, r))
    assert moment1 == (a + b)**2 * (even + d**2) / 4
    assert moment2 == (a + b)**2 * (even + d * odd) / 4

    # Use all twelve dependent readings within each independent pair.
    # The cap 1e-12 on the observed probability returns a conservative
    # value on the representable side of one, even when exp(log p) underflows.
    groups = []
    for chain in (0, 2, 4, 6):
        logp = [value["marginal"] for k, value in data["upper64"].items() if k[0] == chain]
        assert max(logp) < math.log(1e-12)
        groups.append((1 - 2e-12)**2)
    geom_lower = math.prod(groups)**.25
    const = (1 + math.sqrt(2)) / 2
    target = .47318
    prob = (const * (1 - 2 * target) / geom_lower)**4
    print("equilibrium-sample reference; seed mean-flip threshold", target,
          "product-test probability upper", prob)
    for alpha in (.05, .01):
        upper = (1 - alpha**.25 * geom_lower / const) / 2
        print("equilibrium-sample one-sided level", 1 - alpha, "mean-flip upper", upper)
    print("max per-pair upward bias in second moment at 95% before losing seed test",
          .05**.25 * geom_lower - const * (1 - 2 * target))
    # Exact rational enclosure of the maximizer of the sharp third-moment bound.
    lo, hi = (Fraction(k, 10**7) for k in (6125391, 6125392))
    rt_lo, rt_hi = (Fraction(k, 10**15)
                    for k in (1414213562373095, 1414213562373096))
    assert rt_lo**2 < 2 < rt_hi**2 and hi**2 < Fraction(1, 2)
    def polynomial(y, root_two):
        return 1 - 2*y**2 - y**4 + root_two*y*(1 - 3*y**2)
    assert polynomial(lo, rt_hi) > 0 and polynomial(hi, rt_lo) < 0
    sharp_upper = 1 + hi**2*(1-hi**2)/(1 + lo**2 + 2*rt_lo*lo)
    assert sharp_upper < Fraction(1075434, 1000000)
    safe = 1.075434
    print("sharp-moment conservative 95% reference upper, threshold probability",
          (1 - .05**.25 * geom_lower / safe) / 2,
          (safe * (1 - 2 * target) / geom_lower)**4)


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_suffix(".csv")
    data = read(path)
    report(data)
    costs = path.with_stem(path.stem + "_costs")
    if costs.exists():
        report_costs(data, costs)
    endpoint_swap_tail(data)
