#!/usr/bin/env python3
"""ETD11 defect locality: exact rational finite checks, Python stdlib only.

This checks identities/incidences and finite acceptance cases. It does not
numerically prove compactness, asymptotic probability bounds or a mass gap.
"""
from fractions import Fraction as F
from itertools import combinations, product
import hashlib
import json
from pathlib import Path
import random

SEED = 2026120611
RNG = random.Random(SEED)
ZERO = F(0)
ONE = F(1)
I = (ONE, ZERO, ZERO, ZERO)
BASIS = tuple(tuple(F(int(i == j)) for i in range(4)) for j in range(4))


def qmul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (a0*b0-a1*b1-a2*b2-a3*b3,
            a0*b1+a1*b0+a2*b3-a3*b2,
            a0*b2-a1*b3+a2*b0+a3*b1,
            a0*b3+a1*b2-a2*b1+a3*b0)


def qinv(a):
    return (a[0], -a[1], -a[2], -a[3])


def dot(a, b):
    return sum((x*y for x, y in zip(a, b)), ZERO)


def matvec(A, x):
    return tuple(dot(row, x) for row in A)


def shift(x, direction, n, amount=1):
    out = list(x)
    out[direction] = (out[direction]+amount) % n
    return tuple(out)


def pedges(p, n):
    x, mu, nu = p
    return (((x, mu), 1), ((shift(x, mu, n), nu), 1),
            ((shift(x, nu, n), mu), -1), ((x, nu), -1))


def trace(p, cfg, n):
    ans = I
    for edge, sg in pedges(p, n):
        q = cfg.get(edge, I)
        ans = qmul(ans, q if sg == 1 else qinv(q))
    return ans[0]


def plaquettes(n):
    return [(x, mu, nu) for x in product(range(n), repeat=4)
            for mu, nu in combinations(range(4), 2)]


def cfaces(x, dirs, n):
    ans = []
    for mu, nu in combinations(dirs, 2):
        other = next(d for d in dirs if d not in (mu, nu))
        ans.extend([(x, mu, nu), (shift(x, other, n), mu, nu)])
    return ans


def prod(xs):
    ans = ONE
    for x in xs:
        ans *= x
    return ans


def rational_quaternion():
    # Stereographic parametrization with exact rational coordinates.
    t = tuple(F(RNG.randrange(-4, 5), 5) for _ in range(3))
    r2 = dot(t, t)
    ans = ((1-r2)/(1+r2),) + tuple(2*x/(1+r2) for x in t)
    assert dot(ans, ans) == 1
    return ans


def incidence_checks():
    out = []
    base = (0, 0, 0, 0)
    for n in (3, 4, 5):
        ps = plaquettes(n)
        e, f = (base, 0), (shift(base, 1, n), 0)
        pe = {p for p in ps if e in dict(pedges(p, n))}
        pf = {p for p in ps if f in dict(pedges(p, n))}
        cf = set(cfaces(base, (0, 1, 2), n))
        assert (len(pe), len(pf), len(pe & pf), len(pe | pf)) == (6, 6, 1, 11)
        assert len(cf & (pe | pf)) == 3
        g0, g1 = ((0, 0, 1, 0), 1), ((1, 0, 1, 0), 1)
        for p in pe | pf:
            assert g0 not in dict(pedges(p, n))
            assert g1 not in dict(pedges(p, n))
        assert len(set(edge for p in cf for edge, _ in pedges(p, n))) == 12
        out.append({"period": n, "each_link_plaquettes": 6,
                    "shared": 1, "union": 11, "varying_cube_faces": 3,
                    "DL2_modified_edges_touch_selected_action": False})
    return out


def pair_factorization_checks():
    n = 3
    base = (0, 0, 0, 0)
    e, f = (base, 0), (shift(base, 1, n), 0)
    ps = plaquettes(n)
    pe = {p for p in ps if e in dict(pedges(p, n))}
    pf = {p for p in ps if f in dict(pedges(p, n))}
    shared = next(iter(pe & pf))
    cf = set(cfaces(base, (0, 1, 2), n))
    e_cube = next(iter((pe - pf) & cf))
    f_cube = next(iter((pf - pe) & cf))
    relevant = set(edge for p in pe | pf | cf for edge, _ in pedges(p, n))
    samples = 0
    for _ in range(18):
        cfg = {edge: rational_quaternion() for edge in sorted(relevant)
               if edge not in (e, f)}
        R = []
        h, k, b, c = [], [], [], []
        for i in range(4):
            cfg[e], cfg[f] = BASIS[i], I
            h.append(sum((trace(p, cfg, n) for p in pe-pf), ZERO))
            b.append(trace(e_cube, cfg, n))
            row = []
            for j in range(4):
                cfg[f] = BASIS[j]
                row.append(trace(shared, cfg, n))
            R.append(tuple(row))
            cfg[e], cfg[f] = I, BASIS[i]
            k.append(sum((trace(p, cfg, n) for p in pf-pe), ZERO))
            c.append(trace(f_cube, cfg, n))
        R = tuple(R)
        for i, j in product(range(4), repeat=2):
            assert dot(R[i], R[j]) == int(i == j)
        assert dot(h, h) <= 25 and dot(k, k) <= 25
        assert dot(b, b) == 1 and dot(c, c) == 1
        knew, cnew = matvec(R, k), matvec(R, c)
        for _ in range(10):
            u, fraw = rational_quaternion(), rational_quaternion()
            v = matvec(R, fraw)
            cfg[e], cfg[f] = u, fraw
            score = sum((trace(p, cfg, n) for p in pe | pf), ZERO)
            assert score == dot(h, u)+dot(knew, v)+dot(u, v)
            assert trace(shared, cfg, n) == dot(u, v)
            assert trace(e_cube, cfg, n) == dot(b, u)
            assert trace(f_cube, cfg, n) == dot(cnew, v)
            samples += 1
    return {"rational_exteriors": 18, "pair_evaluations": samples,
            "all_score_and_trace_identities": True,
            "Haar_coordinate_matrix_exactly_orthogonal": True,
            "field_norm_squared_le_25": True}


def boundary_complement_checks():
    q = (F(-3, 5), F(4, 5), ZERO, ZERO)
    assert dot(q, q) == 1
    reports = []
    for n in (3, 4, 5):
        base = (0, 0, 0, 0)
        e, f = (base, 0), (shift(base, 1, n), 0)
        ps = plaquettes(n)
        aff = [p for p in ps if e in dict(pedges(p, n)) or f in dict(pedges(p, n))]
        cf = cfaces(base, (0, 1, 2), n)
        fix = [p for p in cf if p not in aff]
        E0 = {}
        E1 = {((0, 0, 1, 0), 1): qinv(q), ((1, 0, 1, 0), 1): q}
        assert sorted(trace(p, E1, n) for p in fix) == [F(-3,5), F(-3,5), F(-7,25)]
        strict = 0
        for _ in range(80):
            u, v = rational_quaternion(), rational_quaternion()
            E0[e], E0[f] = u, v
            E1[e], E1[f] = u, v
            ts0, ts1 = [trace(p, E0, n) for p in aff], [trace(p, E1, n) for p in aff]
            assert ts0 == ts1
            assert sum(ts0, ZERO) == 5*u[0]+5*v[0]+dot(u, v)
            p0, p1 = prod(trace(p,E0,n) for p in cf), prod(trace(p,E1,n) for p in cf)
            assert p1 == p0 * F(-63,625)
            if p0:
                assert (p0 < 0) != (p1 < 0)
                strict += 1
        reports.append({"period": n, "pairs": 80, "strict_complement_pairs": strict,
                        "fixed_traces": ["-3/5", "-3/5", "-7/25"],
                        "cube_product_ratio": "-63/625"})
    return reports


def barrier_algebra_checks():
    # Rational trigonometric parametrization of t, retaining exact stationarity.
    trials = 0
    for j in range(-40, 41):
        r = F(j, 100)  # |tan(t/2)|<=.4 < sqrt(2)-1, so |t|<pi/4.
        ct, st = (1-r*r)/(1+r*r), 2*r/(1+r*r)
        c2, s2 = ct*ct-st*st, 2*ct*st
        assert ct*ct+st*st == 1 and c2 >= 0 and 2*ct*ct >= 1
        for L in range(-10, 11):
            # cos alpha=sin 2t, sin alpha=cos 2t and D=2 sin alpha.
            loss_original = F(L)+s2-(F(L)*ct+2*c2*st)
            loss_reduced = F(L)*(1-ct)+2*st*(ct-c2)
            assert loss_original == loss_reduced
            term = 2*st*(ct-c2)
            assert term <= (0 if st <= 0 else 1)
            # loss <= 11-5sqrt(2) iff 11-loss>=5sqrt(2).
            left = 11-loss_original
            assert left >= 0 and left*left >= 50
            trials += 1
    assert F(49,25) < 2  # sqrt(2)>7/5 => C*<4.
    assert F(187,108) < 2  # B(C*+1/4)<2 using pi>3.
    assert 50 > 36  # 5sqrt(2)>6 for the other flat charge-sign branch.
    assert F(27,80) == F(3,20)+F(75,400)  # ETD10 MON prefactor correction.
    return {"exact_stationary_path_evaluations": trials,
            "Cstar": "11-5*sqrt(2)", "Cstar_lt_4": True,
            "surface_exponent_upper": "187/108 < 2",
            "MON_constant_reduction": "3/20 + 75/400 = 27/80"}


def syndrome_checks():
    # Exact weighted boundary implication for every repair pattern on two
    # disjoint six-face cube boundaries. No probability model is assumed.
    weights = tuple(F(i+2,20) for i in range(12))
    floor = min(weights)
    checked = 0
    for mask in range(1 << 12):
        bits = tuple((mask >> i) & 1 for i in range(12))
        charges = tuple(sum(bits[6*j:6*j+6]) % 2 for j in range(2))
        cost = sum((w*b for w,b in zip(weights,bits)), ZERO)
        assert cost >= floor*sum(charges)
        checked += 1
    # Whole finite torus: repairs differing by an exact cochain and a genuine
    # cohomology representative retain the syndrome, including across wrap.
    n = 3
    ps = plaquettes(n)
    es = [(x,d) for x in product(range(n),repeat=4) for d in range(4)]
    cs = [(x,ds) for x in product(range(n),repeat=4)
          for ds in combinations(range(4),3)]
    nchecks = 0
    for _ in range(12):
        z = {p:RNG.randrange(2) for p in ps}
        s = {e:RNG.randrange(2) for e in es}
        eta = {}
        for p in ps:
            x,mu,nu = p
            exact = sum(s[e] for e,_ in pedges(p,n)) % 2
            twist = int((mu,nu)==(0,1) and x[0]==0 and x[1]==0)
            eta[p] = z[p] ^ exact ^ twist
        for x,dirs in cs:
            fs = cfaces(x,dirs,n)
            m = sum(z[p] for p in fs) % 2
            assert sum(eta[p] for p in fs) % 2 == m
            assert sum(eta[p] for p in fs) >= m
            nchecks += 1
    # Coefficient bookkeeping in small-ball pressure bound: 4V links,
    # cap >= r^3/24, 6V faces, deficit <= 8r^2.
    assert 4*F(3,2) == 6
    assert 6*8 == 48
    assert 3*2 == 6
    return {"weighted_two_cube_patterns": checked,
            "full_torus_syndrome_equalities": nchecks,
            "small_ball_coefficients": {"log_beta":6,"log_24":4,"energy":48},
            "repair_includes_exact_and_nontrivial_closed_shift": True}


def sequential_exposure_checks():
    # Adaptive dependent charge process with probabilities bounded below by p.
    # This is a finite algebra check of the conditioning tower, not Wilson MC.
    p, r, m = F(1,7), F(1,2), 8
    states = {(): ONE}
    for step in range(m):
        nxt = {}
        for hist,w in states.items():
            q = p if (sum(hist)+step)%3 else F(4,7)
            nxt[hist+(0,)] = w*(1-q)
            nxt[hist+(1,)] = w*q
        states = nxt
    assert sum(states.values(), ZERO) == 1
    mgf = sum((w*r**sum(h) for h,w in states.items()), ZERO)
    assert mgf <= (1-p*(1-r))**m
    assert states[(0,)*m] <= (1-p)**m
    return {"adaptive_paths": len(states), "mgf": str(mgf),
            "mgf_upper": str((1-p*(1-r))**m),
            "void_tower_bound": True, "independence_assumed": False}


def main():
    result = {"status":"PASS", "seed":SEED,
              "arithmetic":"fractions.Fraction; no floating acceptance",
              "incidence":incidence_checks(),
              "pair_factorization":pair_factorization_checks(),
              "boundary_complement":boundary_complement_checks(),
              "barrier_algebra":barrier_algebra_checks(),
              "weighted_repair":syndrome_checks(),
              "conditional_tower":sequential_exposure_checks(),
              "limits":["Finite checks do not prove continuum mass gap",
                        "Compact-cover constants c_epsilon/delta_epsilon are analytic existence claims",
                        "No production Monte Carlo or numerical probability claim"]}
    here = Path(__file__).resolve().parent
    result["checker_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    output = json.dumps(result, indent=2, sort_keys=True)+"\n"
    (here/"DL-CHECKS.json").write_text(output)
    (here/"DL-CHECKS-STDOUT.txt").write_text(output)
    print(output, end="")


if __name__ == "__main__":
    main()
