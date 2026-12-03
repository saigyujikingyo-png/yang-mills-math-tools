"""Rational compression and high-purity feasibility for the cyclic-transfer fixtures."""
from fractions import Fraction as Q
from pathlib import Path
from math import prod, lcm
import json

HERE = Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-03/cyclic-transfer"
P0 = Q("0.583473007")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def solve(H, rhs):
    """Positive definite rational solve. The fixtures have no redundant words."""
    m = [list(map(Q, row)) + [Q(v)] for row, v in zip(H, rhs)]
    n = len(m)
    for i in range(n):
        assert m[i][i] > 0
        m[i] = [x/m[i][i] for x in m[i]]
        for j in range(n):
            if j != i:
                m[j] = [x-m[j][i]*y for x, y in zip(m[j], m[i])]
    return [r[-1] for r in m]


def squared(A):
    cols = list(zip(*A))
    return [[dot(row, col) for col in cols] for row in A]


def tr(A):
    return sum(row[i] for i, row in enumerate(A))


def gap_pencil(H, M, rho):
    return [[rho*h-m for h, m in zip(r, t)] for r, t in zip(H, M)]


def interval(H, M, rho):
    # The only variable entry is M[-1][-1].
    def project(A):
        return dot(A[-1][:-1], solve([r[:-1] for r in A[:-1]], A[-1][:-1]))
    low = project(M)
    high = rho*H[-1][-1]-project(gap_pencil(H, M, rho))
    assert 0 < low < high
    return low, high


def heat_function(H, M, angular):
    # In nonorthonormal coordinates the operator is H^-1 M(u).
    D = list(map(list, zip(*(solve(H, col) for col in zip(*M)))))
    change = solve(H, [0]*(len(H)-1)+[1])
    def heat(u):
        A = [row[:-1] + [row[-1]+u*x] for row, x in zip(D, change)]
        den = lcm(*(y.denominator for row in A for y in row))
        N = [[y.numerator*(den//y.denominator) for y in row] for row in A]
        N8 = squared(squared(squared(N)))
        z8 = 1 + Q(2*tr(N8), den**8)+angular**8
        z16 = 1 + Q(2*sum(row[j]*N8[j][i] for i,row in enumerate(N8)
                         for j in range(len(row))), den**16)+angular**16
        return z8, z16
    return heat


def retained(sign, start):
    # start=2 keeps z=P^2v. start=1 adds Pv. start=0 adds both Pv and v.
    data = json.loads((HERE/"pair.json").read_text())
    nodes = list(map(Q, data["nodes"]))
    grams = [list(map(Q, row)) for row in data["base_gram"]]
    angular, mass = Q(data["angular_node"]), Q(data["angular_mass"])
    I = data["perturbation_nodes"]
    for i in I:
        grams[i][5] += sign*Q(data["perturbation_fourth_moment"])/prod(
            nodes[i]-nodes[j] for j in I if j != i)
    # The 99-state interpolation changes only the equal-time spatial Gram here.
    eq = [Q(".16765"), Q(".17963"), Q(".38960")-mass]
    def moment(i, j, t):
        key = ((0, 1, 3), (1, 2, 4), (3, 4, 5))[i][j]
        if key <= 2 and t == 0:
            return eq[key]
        return sum(x**t*row[key] for x, row in zip(nodes, grams))
    basis = [(i, t) for t in (0, 1) for i in (0, 1)]+[(2, t) for t in range(start, 3)]
    def gram(step):
        return [[moment(i, j, t+s+step) for j, s in basis] for i, t in basis]
    H, M = gram(0), gram(1)
    W5 = M[-1][-1]
    M[-1][-1] = Q(0)
    for j, (name, time) in enumerate(basis):
        if (name, time+1) in basis:
            assert M[j] == H[basis.index((name, time+1))]
    return H, M, W5, angular


def floor(x, scale=10**18):
    return int((x*scale).__floor__())


def wilson():
    v = json.loads((HERE.parent/"spatial-tail/validation.json").read_text())
    vol = json.loads((HERE.parents[1]/"2026-12-02/joint515-volume/volume.json").read_text())
    rec = vol["purity"][0]
    assert (rec["side"], rec["thermal_steps"]) == (4, 8)
    pair = rec["endpoints"]["0.015"]
    rho = Q(pair["source_upper"])
    assert Q(pair["purity_lower"]) == P0
    assert (1+2*rho**16) < P0*(1+2*rho**8)**2
    ell = Q(v["benchmark"]["normalized_old_moments"][0][0])
    nlo, nhi = map(Q, v["norm_bounds"])
    D = Q(next(i["paid_endpoint"] for i in v["rows"] if i["name"] == "quadratic_2"))
    a, b = Q(v["benchmark"]["tangent"]), Q(4, 5)
    cost, alpha = b*b/(2*a), Q(15, 16)
    R = lambda x: ((x-a)*(x-b))**2
    f = lambda x: x**4*(alpha-x)
    def certificate(t, mult):
        # f(x) - mult*R(x) - m*x + mult*R(0) = x*(x-t)^2 * q(x)
        C = alpha-mult-2*t
        E = 2*(alpha-mult)*t-3*t*t+2*mult*(a+b)
        q = lambda x: -x*x+C*x+E
        m = (f(t)-mult*(R(t)-R(0)))/t
        assert min(q(0), q(rho), m, m*ell-mult*R(0)) > 0
        for x in (Q(0), a, b, t, rho, Q(1)):
            assert f(x)-mult*(R(x)-R(0))-m*x == x*(x-t)**2*q(x)
        return m*ell-mult*R(0), m
    # Solve the two-atom lower-envelope contact to rational precision at nlo.
    def dual(t):
        return t*t*(3*alpha-4*t)/(3*t*t-4*(a+b)*t+a*a+4*a*b+b*b)
    def required(t):
        return nlo*(R(0)+ell*(R(t)-R(0))/t)
    l, r = ell, Q(3, 100)
    assert required(l) < cost*D < required(r)
    for _ in range(45):
        t = (l+r)/2
        if required(t) < cost*D:
            l = t
        else:
            r = t
    t = Q(floor(l, 10**12), 10**12)
    mult = dual(t)
    assert mult > 0
    base, slope = certificate(t, mult)
    value = nlo*base+mult*cost*D
    # The old supporting tangent has intercept f(ell)-ell*f'(ell).
    slope0 = ell**3*(4*alpha-5*ell)
    q0 = lambda x: -x**3+(alpha-2*ell)*x*x+(2*alpha*ell-3*ell**2)*x+3*alpha*ell**2-4*ell**3
    assert alpha-2*ell > rho and 2*alpha > 3*ell and 3*alpha > 4*ell
    for x in (Q(0), a, b, ell, rho, Q(1)):
        assert f(x)-f(ell)-slope0*(x-ell) == (x-ell)**2*q0(x)
    old = nlo*f(ell)
    assert old < value < nlo*ell*f(r)/r
    assert nlo*ell*f(r)/r-value < Q(1,10**20)
    # Verify that the two-atom upper witness respects the original moment box.
    for j, ends in enumerate(v["benchmark"]["normalized_old_moments"], 1):
        assert Q(ends[0]) <= ell*r**(j-1) <= Q(ends[1])
    # A single size-biased mean works at every order. Pay the upper norm here.
    t0 = Q(26535215009, 10**12)
    H = lambda x: (R(x)-R(0))/x
    Hp = 3*t0*t0-4*(a+b)*t0+a*a+4*a*b+b*b
    assert H(t0) < 0 < Hp and rho+2*t0 < 2*(a+b)
    assert R(0)+ell*H(t0) < cost*D/nhi
    for x in (a, b, t0, rho):
        assert H(x)-H(t0)-Hp*(x-t0) == (x-t0)**2*(x+2*t0-2*(a+b))
    assert alpha-rho > 2*(alpha-t0)*t0/rho and 2*t0 < rho
    assert nlo*ell*t0**3*(alpha-t0) < value
    return {"W0_min": str(nlo), "W0_max": str(nhi), "m1_min": str(ell),
            "rho": str(rho), "D_min": str(D), "contact": str(t),
            "all_ratios_from_W2_over_W1_lower": str(t0),
            "all_orders_at_4_lower": floor(nlo*ell*t0**3*(alpha-t0)),
            "q_multiplier": str(mult), "slope": str(slope),
            "target_plain_lower": floor(old), "target_with_D_lower": floor(value),
            "target_relaxed_upper": -floor(-nlo*ell*f(r)/r),
            "gain_ratio_floor_1e6": floor(value/old, 10**6),
            "working_coverage": str(v["working_joint_with_old"])}


def check(sign, start):
    H, M, real, angular = retained(sign, start)
    w = H[-1][-1]
    low, high = interval(H, M, Q(1))
    heat = heat_function(H, M, angular)
    def good(u):
        z8, z16 = heat(u)
        return z8 < 2 and z16 >= P0*z8*z8
    assert low < real < high and good(low) and good(real) and not good(high)
    # Exact bisection, never approximate eigenvalues.
    a, b = low, high
    for _ in range(44):
        mid = (a+b)/2
        if good(mid):
            a = mid
        else:
            b = mid
    assert good(a) and not good(b) and b-a < Q(1, 10**18)
    # Scalar spectral cap at the same purity. Compare against its lower endpoint.
    def allowed(y):
        return 1+2*y**16 >= P0*(1+2*y**8)**2
    l, r = Q(0), Q(1)
    for _ in range(64):
        m = (l+r)/2
        if allowed(m):
            l = m
        else:
            r = m
    _, scalar_low = interval(H, M, l)
    _, scalar_high = interval(H, M, r)
    assert b < scalar_low <= scalar_high < high
    assert real <= a and 15*w/16 > high
    return {"columns": 23 + 4*(2-start), "W4": str(w), "true_W5": str(real),
            "W5_min_floor": floor(low), "W5_plain_max_ceil": -floor(-high),
            "W5_scalar_max_ceil": -floor(-scalar_high),
            "W5_purity_max_interval": [floor(a), -floor(-b)],
            "target_plain_lower": floor(15*w/16-high),
            "target_scalar_lower": floor(15*w/16-scalar_high),
            "target_purity_lower": floor(15*w/16-b),
            "gain_vs_scalar_lower": floor(scalar_low-b)}


def main():
    assert Q(211, 2401) > Q(13, 160)
    table = {}
    for label, sign in (("negative", 1), ("positive", -1)):
        rows = [check(sign, j) for j in (2, 1, 0)]
        for a, b in zip(rows, rows[1:]):
            assert a["W5_min_floor"] <= b["W5_min_floor"]
            assert a["W5_purity_max_interval"][0] > b["W5_purity_max_interval"][1]
        left, mid, right = [r["W5_purity_max_interval"] for r in rows]
        assert 100*(left[0]-mid[1]) > 97*(left[1]-right[0])
        table[label] = rows
    return {"scale_for_integer_bounds": "1e-18", "p8_lower": str(P0),
            "models": table, "wilson": wilson()}


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
