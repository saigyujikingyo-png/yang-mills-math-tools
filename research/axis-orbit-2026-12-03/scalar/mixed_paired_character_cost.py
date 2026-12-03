"""Cubic character weights on the ordinary, unshifted Wilson heat trace."""
import argparse
import json
from fractions import Fraction as F
from itertools import combinations
from math import cos, exp, floor, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.stats import t as student


ROOT = Path(__file__).resolve().parent
ONE = (F(1),)*4
AXIS = (F(1), F(1, 2), F(0), F(-1, 2))
FACE = (F(1), F(0), F(-1, 4), F(1, 4))
BODY = (F(1), F(-1, 2), F(1, 4), F(-1, 8))
BASIS = tuple(tuple(F(i == k) for i in range(4)) for k in range(4))
MULT = (1, 6, 12, 8)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def minus(a, c, b):
    return tuple(x-c*y for x, y in zip(a, b))


def intersection(active):
    matrix = [list(ONE)+[F(1)]] + [list(row)+[F(0)] for row in active]
    for i in range(4):
        pivot = next((j for j in range(i, 4) if matrix[j][i]), None)
        if pivot is None:
            return None
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        scale = matrix[i][i]
        matrix[i] = [x/scale for x in matrix[i]]
        for j in range(4):
            if j != i:
                matrix[j] = list(minus(matrix[j], matrix[j][i], matrix[i]))
    return tuple(row[-1] for row in matrix)


def polytope(box):
    (xl, xh), (dl, dh) = box
    constraints = [*BASIS, AXIS, FACE, BODY, minus(AXIS, xl, ONE), minus(tuple(xh*v for v in ONE), 1, AXIS),
                   minus(FACE, dl, AXIS), minus(tuple(dh*v for v in AXIS), 1, FACE)]
    points = set()
    for active in combinations(constraints, 3):
        p = intersection(active)
        if p and all(dot(row, p) >= 0 for row in constraints):
            points.add(p)
    assert points
    return sorted(points)


def weights(p):
    x, y = dot(AXIS, p), dot(FACE, p)
    two = ((1+4*x+4*y)/9, (1+x-2*y)/9, (1-2*x+y)/9)
    three = tuple(t/d for t, d in zip(p, MULT))
    assert two[0]+4*two[1]+4*two[2] == 1
    assert two[2] == three[2]+2*three[3]
    assert three[2]+three[3] <= (1-x)/12
    return two+three


def trace_power(p, exponent):
    two, three = p[2]/12, p[3]/8
    return 4*two**exponent + 8*three**exponent


def old_box(name):
    data = json.loads((ROOT/"mixed_wilson_measure_data"/name).read_text())
    box = []
    for path in data["paths"]:
        err = max(path["se_working"], *path["se_by_block_sweeps"].values())
        half_width = student.isf(.005, len(path["per_chain"])-1)*err
        center = path["log_ratio"]
        # Outward decimal rounding of the two published floating-point Student limits.
        lo = floor(exp(center-half_width)*1e12)
        hi = -floor(-exp(center+half_width)*1e12)
        box.append((F(lo, 10**12), F(hi, 10**12)))
    return box


def purity_extreme(cap):
    count = floor(1/cap)
    return count*cap**2 + (1-count*cap)**2


def vacuum_floor(purity):
    count = floor(1/purity)
    return (1+sqrt(max(0., ((count+1)*purity-1)/count)))/(count+1)


def spectral_ratio(cap, purity, degeneracy):
    """Thermal n-step eigenvalue divided by the n-step vacuum eigenvalue."""
    cap = float(cap)
    lower = vacuum_floor(purity)
    if lower <= cap:
        return 1.
    answer = cap/lower
    if purity > cap and 2*degeneracy*cap < 1:
        sharpened = cap*(1-degeneracy*cap)/(purity-degeneracy*cap**2)
        answer = min(answer, sharpened)
    return answer


def packed_purity_at_ratio(cap, ratio):
    """Purity upper with eight disjoint groups of equal total weight z<=cap and z/v>=ratio."""
    assert 0 < ratio <= 1 and 0 < cap < F(1, 8)
    d = 8
    v = cap/ratio
    remainder = 1-d*cap
    k = floor(remainder/v)
    end = d*cap**2+k*v**2+(remainder-k*v)**2
    ell = -floor(-remainder/v)
    corner = (ell+d*ratio**2)/(ell+d*ratio)**2
    return max(end, corner)


def packed_ratio(cap, purity):
    if purity == 1:
        return F(0), F(0)
    if packed_purity_at_ratio(cap, F(1)) >= purity:
        return F(1), F(1)
    lo, hi = F(0), F(1)
    for _ in range(85):
        mid = (lo+hi)/2
        if packed_purity_at_ratio(cap, mid) >= purity:
            lo = mid
        else:
            hi = mid
    return lo, hi


def energy_from_ratio(value, period):
    return -log(float(value))/period if value else float("inf")


def thirteen_states(cap, purity, box):
    _, r = packed_ratio(cap, purity)
    a = float(cap)
    v = a/float(r)
    last = 1-8*a-4*v
    assert 0 < last < v and abs(float(purity)-(8*a**2+4*v**2+last**2)) < 2e-14
    e, h = a**.1, v**.1
    t = np.full((13,13), 1e-12)
    for k in range(4):
        indices = slice(3*k,3*k+3)
        t[indices,indices] += np.eye(3)*e+(h-e)/3
    t[12,12] += last**.1
    assert np.min(t) > 0
    p = np.linalg.matrix_power(t,10)
    measured = np.trace(p@p)/np.trace(p)**2
    energy = log(np.linalg.eigvalsh(t)[-1]/e)
    assert abs(measured-float(purity)) < 1e-9
    assert abs(energy+log(float(r))/10) < 1e-9
    # Choose neutral K-fold weights of size K**(-1/8), so only n=8 retains
    # a finite shift in its ordinary trace among n=8,10,20. At n=6 they dominate.
    z8 = 8*a**.8+4*v**.8+last**.8+1
    w3 = 8*a**.8/z8
    x, y = 1-1.5*w3, 1-.75*w3
    assert float(box[0][0]) < x < float(box[0][1])
    assert float(box[1][0]) < y/x < float(box[1][1])
    return energy, measured, x, y/x


def near_degeneracy(cap, boxes):
    """A strictly positive cubic transfer attaining the integer purity threshold in the limit."""
    alpha = float(cap)
    count = floor(1/alpha)
    assert count == 66
    leftover = 1/alpha-count
    diagonals = [(1, a, b) for a in (-1, 1) for b in (-1, 1)]
    size = count+1
    base = np.eye(size)
    base[-1,-1] = leftover**.1
    eps = 1e-9
    t = base + eps
    def spatial(vector):
        perm = np.arange(size)
        for block, diag in enumerate(diagonals):
            amt = np.dot(diag, vector)
            for slot in range(3):
                perm[3*block+slot] = 3*block+(slot+amt)%3
        assert np.array_equal(t[np.ix_(perm,perm)], t)
        return perm
    ax, fc = spatial((1,0,0)), spatial((1,1,0))
    t10 = np.linalg.matrix_power(t,10)
    p10 = np.trace(t10@t10)/np.trace(t10)**2
    x, y = np.trace(t10[:,ax])/np.trace(t10), np.trace(t10[:,fc])/np.trace(t10)
    def feasible(x, y, box):
        return float(box[0][0])-1e-12 <= x <= float(box[0][1])+1e-12 and \
               float(box[1][0])-1e-12 <= y/x <= float(box[1][1])+1e-12
    assert feasible(x, y, boxes[10])
    assert abs(p10-float(purity_extreme(cap))) < 1e-8
    gap = log(np.linalg.eigvalsh(t)[-1])  # all eight mixed eigenvalues remain one
    assert 0 < gap < 1e-6
    # Add many neutral high-energy states that affect n=6 and are negligible at n>=8.
    # In the actual transfer the positive rank-one connection can use eps=M**(-3).
    gamma = 7/48
    for n in (6,8,10):
        normal = count + leftover**(n/10) + 10**(60*(1-n*gamma))
        assert feasible(1-12/normal, 1-6/normal, boxes[n])
    return float(p10), float(gap), float(x), float(y/x)


def five_site():
    """Use the four already archived 5-site intervals, independently summing true momenta."""
    raw = json.loads((ROOT/"mixed_odd_cross_witness.json").read_text())
    orbits = [tuple(o) for o in raw["orbit_order"]]
    momenta = np.indices((5, 5, 5)).reshape(3, -1).T
    abscoords = np.sort(np.minimum(momenta, 5-momenta), axis=1)
    subsets = [momenta[(abscoords == o).all(axis=1)] for o in orbits]
    def seam(displacement):
        return np.array([np.cos(2*pi*(s @ displacement)/5).mean() for s in subsets])
    x, x2, y, xy2 = [seam(d) for d in ((1,0,0), (2,0,0), (1,1,0), (1,2,0))]
    a, b, c = [exp(raw["calibration_log_limits"][k]) for k in ("A_lower", "B_upper", "C_lower")]
    dl, dh = map(exp, raw["new_calibration"]["primary"]["D_interval"])
    rows = [-seam(d) for d in orbits]
    rows.extend([a-x, y-b*x, c-x2, dl*x-xy2, xy2-dh*x])
    cs = np.array(rows)
    def maximize(linear):
        fit = linprog(-linear, A_ub=cs, b_ub=np.zeros(len(rows)), A_eq=[np.ones(len(orbits))],
                      b_eq=[1.], bounds=(0,None), method="highs")
        assert fit.success and np.all(cs@fit.x <= 3e-12)
        # Check the inequality dual; all orbit masses sum to one.
        coeff = np.maximum(0., -fit.ineqlin.marginals)
        dual_upper = max(linear-coeff@cs)
        assert abs(-fit.fun-dual_upper) < 2e-11
        return float(dual_upper)
    select = [i for i, o in enumerate(orbits) if o[1] > 0]
    basis = np.eye(len(orbits))
    full = {orbits[i]:maximize(basis[i]/len(subsets[i])) for i in select}
    two = {k:maximize(np.array([np.count_nonzero((s[:,0]==k[0]) & (s[:,1]==k[1]))/len(s)
                                for s in subsets])) for k in ((1,1), (1,2), (2,2))}
    assert max(full.values()) <= (1-c)/(8*(1-cos(4*pi/5)))+2e-12
    return full, two


def main(purity):
    root = json.loads((ROOT/"mixed_odd_deeper_slice_data/joint-bounds.json").read_text(),
                      parse_float=F)
    circles = {n:root["by_period"][str(n)]["partition"]["box"] for n in (8,10)}
    circles[6] = old_box("refine-t6.json")
    circles[3] = old_box("calibrated-t3.json")
    for n in (3,6,8,10):
        points = polytope(circles[n])
        lo = [min(x) for x in zip(*(weights(q) for q in points))]
        hi = [max(x) for x in zip(*(weights(q) for q in points))]
        print(f"n={n}, interval entries 00 10 11 || 000 100 110 111",
              [(round(float(a),9), round(float(b),9)) for a,b in zip(lo,hi)])
        a, b = hi[-2:]
        print("full-mixed fraction", float(4*hi[2]), "short cap", float(max(a,b)),
              "purity threshold with integer spectral packing", float(purity_extreme(max(a,b))))
        if n in (8,10):
            archive = root["by_period"][str(n)]["calibrated"]["momentum_vertices"]
            assert len(points) == len(archive)
            assert all(any(max(abs(u-v) for u,v in zip(w,q)) < F(1,10**13) for q in points) for w in archive)
            assert all((q[2]/12 <= b and q[3]/8 <= b) or (q[2]/12 == a and q[3] == 0)
                       for q in points)
            assert any(q[2] == 0 and q[3]/8 == b for q in points)
            assert any(q[3] == 0 and q[2]/12 == a for q in points)
            assert all(4*q[2]/12+8*q[3]/8 <= 8*b for q in points)
            for power in (1, 2, 3, 6, 7, 40):
                assert max(trace_power(q, power) for q in points) == max(4*a**power,8*b**power)
        if n == 8:
            print("n=8, orbital crossover at s/n", log(2)/log(float(a/b)))
        if n == 10:
            assert a == b == (1-circles[n][0][0])/12
            den = root["by_period"]["10"]["partition"]
            alt = exp(float(den["means"][0])-student.isf(.025,7)*float(den["se"][0]))
            print("alternative single .025 tail", alt, (1-alt)/12)
            if purity is not None:
                v = vacuum_floor(purity)
                ratio = max(spectral_ratio(a, purity, 12), spectral_ratio(b, purity, 8))
                _, packed = packed_ratio(a, F(str(purity)))
                print("new supplied ordinary purity lower", purity, "vacuum probability lower", v,
                      "simple n-step mixed-energy ratio upper", ratio, "packed n-step ratio upper",
                      float(packed), "lattice-energy lower", energy_from_ratio(packed, n))
    stronger6 = json.loads((ROOT/"mixed_wilson_measure_data/refine-sector-bound.json").read_text())
    print("n=6, previous single 1/60 lower axis tail", (1-stronger6["low_axis"])/12)
    cap = (1-circles[10][0][0])/12
    print("strictly positive 67-state short example: purity, gap, x, y/x",
          near_degeneracy(cap, circles))
    for lot in ("combined", "a", "b"):
        src = ROOT/"mixed_paired_sewn_data"/(lot+".json")
        if not src.is_file():
            continue
        result = json.loads(src.read_text(), parse_float=F)
        assert (result["L"],result["T"],result["projected"]) == (6,10,False)
        lower = result["physical_purity_interval"][0]
        lo, hi = packed_ratio(cap, lower)
        print("ordinary sewing", lot, "P", float(lower), "ratio upper", float(hi),
              "lattice-energy lower", energy_from_ratio(hi, 10))
        assert hi-lo <= F(1,2**85)
        if lot == "combined":
            assert not any(result["validation_flags"].values())
            print("positive 13-state comparison, energy, purity, supplemented eight-step seams",
                  thirteen_states(cap, lower, circles[8]))
            delta = sqrt(27/64*8*float(hi))
            print("all centers, b0=2, k=3: mixture trace at n=10, delta, geometric ratio, conflict floor",
                  8*float(hi), delta, 2*float(hi)**.3, (1-delta)/2)
    print("n=5, four existing path event, full and two-axis", five_site())
    for p in (.004,.01495,.07,.15,.4,.7,1.):
        assert abs(float(purity_extreme(vacuum_floor(p)))-p) < 3e-14


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--purity-lower", type=float, help="a separate lower endpoint for Z(20)/Z(10)^2")
    args = parser.parse_args()
    if args.purity_lower is not None and not 0 < args.purity_lower <= 1:
        parser.error("the supplied probability must be in (0,1]")
    main(args.purity_lower)
