"""Complete two-endpoint variance from purity and a delayed fourth moment."""

import argparse
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import json


C = Q("0.09017")
HALF = Q(1, 2)
CASES = {4: (8, Q(".583473007"), Q("3.41"), Q("14.34")),
         6: (6, Q(".675653956"), Q("17.08"), Q("100.07"))}


@lru_cache(maxsize=None)
def power_bounds(q, n):
    if n == 8:
        return q, q
    if n != 6 or not 0 <= q <= 1:
        raise ValueError("the six-layer conversion requires a probability")
    # Enclose q^(8/6) by cubing rationals. No floating-point root is used.
    low, high = 0, 2**44
    target = (q**4 * 2**132)
    while high-low > 1:
        mid = (low+high)//2
        if mid**3 <= target:
            low = mid
        else:
            high = mid
    return Q(low, 2**44), Q(high, 2**44)


def prove_caps(n, purity, delayed, ordinary):
    """One doublet and a residual trace, with their joint purity constraint."""
    assert HALF < purity <= 1 and delayed >= 1 and ordinary >= 1

    def excluded(x, r):
        return purity*(1+2*x+r)**2 > 1+2*x*x+r*r

    # Total nonvacuum weight <1 by purity, and <=1/2 by the stronger scalar bound.
    assert purity*(1+HALF)**2 > 1+HALF**2

    @lru_cache(maxsize=None)
    def residual_upper(x):
        a, b = Q(0), HALF
        assert not excluded(x, a) and excluded(x, b)
        for _ in range(38):
            mid = (a+b)/2
            if excluded(x, mid):
                b = mid
            else:
                a = mid
        return b

    stack = [(Q(0), Q(1, 4), 0)]
    leaves = depth = 0
    margins = []
    while stack:
        lo, hi, level = stack.pop()
        depth = max(depth, level)
        if excluded(lo, 0):
            leaves += 1
            continue
        r = residual_upper(lo)
        t_min = power_bounds(lo, n)[0]
        t = power_bounds(hi, n)[1]
        other = power_bounds(r, n)[1]
        trace = 2*t + other
        assert 2*t*(1+C*trace) < 1
        worst = max(delayed, 1+max(t, other)*(ordinary-1))
        gap = (HALF-t)**2 - C*trace*(worst-t_min**2)
        if gap > 0:
            margins.append(gap)
            leaves += 1
            continue
        if level >= 36:
            raise ArithmeticError("threshold failed at " + str((lo, hi)))
        mid = (lo+hi)/2
        stack.extend(((lo, mid, level+1), (mid, hi, level+1)))
    return {"period": n, "purity_lower": str(purity), "delayed_cap": str(delayed),
            "ordinary_cap": str(ordinary), "intervals": leaves, "depth": depth,
            "minimum_squared_slack": str(min(margins))}


def general_caps(side):
    """Use only the vacuum and the total trace. Includes the oriented r1 wave."""
    n, purity, _, _ = CASES[side]
    if side == 4:
        upper, delayed, ordinary = Q(".41986"), Q(2), Q("3.4")
        goal, root = Q(".1"), Q(".31623")
    else:
        upper, delayed, ordinary = Q(".162313"), Q("7.81"), Q(43)
        goal, root = Q(".25"), HALF
    assert root**2 >= goal
    lo, hi = Q(0), Q(1)
    for _ in range(40):
        mid = (lo+hi)/2
        if purity*(1+mid)**2 > 1+mid**2:
            hi = mid
        else:
            lo = mid
    assert power_bounds(hi, n)[1] < upper
    assert upper*(1+C*upper) < 1-root
    worst = max(delayed, 1+upper*(ordinary-1))
    margin = (1-upper-root)**2-C*upper*(worst-upper**2)
    assert margin > 0
    return {"trace_upper": str(upper), "target": str(goal), "delayed_cap": str(delayed),
            "ordinary_cap": str(ordinary), "squared_slack": str(margin)}


def rectangle_example(side):
    """A legal center-valued SU(2) slice with only x links at z=0 negative."""
    def edge(x, mu):
        return -1 if mu == 0 and x[2] == 0 else 1

    def shift(x, mu, steps=1):
        return tuple((t + (steps if k == mu else 0)) % side for k, t in enumerate(x))

    def loop(x, short, long):
        y = shift(x, short)
        return (edge(x, short)*edge(y, long)*edge(shift(y, long), long)
                *edge(shift(x, long, 2), short)*edge(shift(x, long), long)*edge(x, long))

    values = []
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        total = sum(loop(x, i, k)-loop(x, j, k) for x in product(range(side), repeat=3))
        values.append(Q(total, side**3))
    assert sum(values) == -Q(4, side)
    return list(map(str, values))


def row(trace, scale, target=Q(1, 4), multiplier=HALF):
    """Affine lower row for V(r1)-target*W, with only two ordinary time pairs."""
    if trace < 0 or scale <= 0 or not 0 <= target <= 1 or multiplier <= 0:
        raise ValueError("invalid trace, scale, target or multiplier")
    base = 4*multiplier
    return {"<g,P8 v>": base, "<g,P4 J>": -base, "<g,P16 v>": -base,
            "<g,P12 J>": base, "<g,P8 g>": 2*multiplier,
            "<g^2,P8 g^2>": -multiplier/scale, "1": -multiplier*scale*(1+trace),
            "||r1||^2": -(target+multiplier**2)}


def exact_chain(pi, p, f, g):
    """Check the actual posterior, the two quartic bounds and the signed trial."""
    n = len(pi)
    assert all(sum(v) == 1 and min(v) > 0 for v in p)
    assert all(pi[i]*p[i][j] == pi[j]*p[j][i] for i, j in product(range(n), repeat=2))

    def average(v):
        return sum(a*b for a, b in zip(pi, v))

    def advance(v):
        return [sum(a*b for a, b in zip(r, v)) for r in p]

    f = [a-average(f) for a in f]
    W = average([a*a for a in f])
    assert W > 0
    V = Q(0)
    for a, b in product(range(n), repeat=2):
        post = [pi[x]*p[x][a]*p[x][b] for x in range(n)]
        pred = sum(x*y for x, y in zip(f, post))/sum(post)
        V += sum(m*(y-pred)**2 for m, y in zip(post, f))
    S = sum(p[i][j]*p[j][i] for i, j in product(range(n), repeat=2))-1
    u = advance(f)
    t = average([x*x for x in u])/W
    delayed = average([x*x for x in advance([a*a for a in f])])/W**2
    assert V/W >= (1-t)**4 / ((1+S)*(delayed-t*t))
    # sqrt(V/W)+sqrt(C*S*(delayed-t^2)) >= 1-t, using rational signs.
    x, y = V/W, C*S*(delayed-t*t)
    gap = (1-t)**2-x-y
    assert gap <= 0 or gap*gap <= 4*x*y
    b = advance(g)
    response = average([a*c-z*d for a, c, z, d in zip(f, g, u, b)])
    norm = average([a*a for a in b])
    cost = average([a*a for a in advance([q*q for q in g])])
    for z in (Q(1, 4), Q(1), Q(5, 2)):
        lower = 2*response+norm-((1+S)*z+cost/z)/2
        assert lower <= 0 or lower**2 <= W*V
    return [str(z) for z in (S, t, delayed, V/W)]


def controls():
    assert (2*C+11)**2 > 125
    thresholds = {str(side): prove_caps(*case) for side, case in CASES.items()}
    cases = 0
    for a in (Q(1, 2), Q(1, 4), Q(1, 100)):
        pi = [a, 1-a]
        for j in range(1, 16):
            r = Q(j, 16)
            p = [[(1-r)*pi[y]+r*(x == y) for y in range(2)] for x in range(2)]
            exact_chain(pi, p, [Q(1), Q(-1)], [Q(2), Q(-1)])
            cases += 1
    rare = {}
    for den in (10, 100, 1000):
        u = Q(1, den)
        theta, omega = u**4, u**3
        lam = (HALF-omega)/(1-2*omega)
        r = (lam+(1-lam)*theta-u)/(1-u)
        pi = [r*theta, (1-r)*theta/u]
        pi.append(1-sum(pi))
        f = [Q(1), u, Q(0)]
        p = []
        for i, a in enumerate(f):
            kernel = [pi[j]*(a*b/theta+(1-a)*(1-b)/(1-theta)) for j, b in enumerate(f)]
            p.append([(1-2*omega)*k+omega*pi[j]+omega*(i == j) for j, k in enumerate(kernel)])
        S, t, K, ratio = exact_chain(pi, p, f, f)
        assert Q(t) == Q(1, 4)
        rare[str(den)] = {"trace": S, "mode": t, "delayed": K, "bridge_fraction": ratio}
    return {"doublet_thresholds": thresholds,
            "all_centered": {str(s): general_caps(s) for s in CASES},
            "cyclic_R_before_root_volume": {str(s): rectangle_example(s) for s in CASES},
            "binary_chains": cases, "rare_chains": rare,
            "row_example": {k: str(v) for k, v in row(Q(".43"), Q(1, 3)).items()}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="mode", required=True)
    commands.add_parser("controls")
    cmd = commands.add_parser("row")
    cmd.add_argument("trace", type=Q)
    cmd.add_argument("scale", type=Q)
    cmd.add_argument("--target", type=Q, default=Q(1, 4))
    cmd.add_argument("--multiplier", type=Q, default=HALF)
    args = cli.parse_args()
    if args.mode == "row":
        weights = row(args.trace, args.scale, args.target, args.multiplier)
        answer = {k: str(v) for k, v in weights.items()}
    else:
        answer = controls()
    print(json.dumps(answer, indent=2))
