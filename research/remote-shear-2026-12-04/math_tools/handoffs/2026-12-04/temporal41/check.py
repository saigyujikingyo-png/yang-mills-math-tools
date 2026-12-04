"""Finite-circle far-wall certificate. Default checks the compact inputs offline."""
import argparse
import hashlib
import json
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product
from math import comb, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
DAY = HERE.parent
BETA = Q(2299188, 1000000)
HALF = 144
DISTANCE = HALF - 3
PAD = Q(1, 10**15)
FIELD_PAD = Q(1, 10**9)
CRITICAL = Q(4152891702, 10**9)
STAR = (Q(1, 256), -Q(11, 64), Q(1))
FAR_VERTICES = ((0, 0, 1), (0, Q(1, 2), 1), (1, 1, 1))
FROZEN = {4: (13, -842, 4096), 6: (17, -659, 4096)}
REFERENCES = {
    "stratified-measure/report.json": "6e6b3b090fdba882b9648af0915224227425e568d36a49dae2c983aa6d053adf",
    "stratified-measure/frames.npz": "8b499f886398b3c23585f9fce65f36a4d840aa9b87ce27fb3037c8366948c5bb",
    "physical39-measure/frames.npz": "137b2bf888473fbf24d605bd0b5e671d320b6d29c0ae2063f4d285360237dd37",
    "rest-pair/final.npz": "b172f2328f3b006465d6610cb9392bc1041fa975a7d9e1589c08d59c52c24654",
}
PRIMARY_KEYS = [f"C_{g}_{j}" for g in ("M", "B") for j in ("1", "2", "p")]
PRIMARY_KEYS += ["W_MM", "W_BB", "D_lag2", "D_lag4", "D_lag6"]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(x, y):
    return (x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2], x[0]*y[1]-x[1]*y[0])


def root_up(x, digits=29):
    grid = 10**digits
    s = isqrt(x.numerator * grid**2 // x.denominator)
    return Q(s + int(Q(s, grid)**2 < x), grid)


def floor_sci(x, significant=7):
    assert x > 0
    with localcontext() as ctx:
        ctx.prec = 50
        exponent = (Decimal(x.numerator)/Decimal(x.denominator)).adjusted()
    unit = Q(10)**(exponent-significant+1)
    n = x//unit
    assert 10**(significant-1) <= n < 10**significant and n*unit <= x < (n+1)*unit
    return f"{n//10**(significant-1)}.{n%10**(significant-1):0{significant-1}d}e{exponent:+d}"


def haar_bounds(x):
    term = total = Q(1)
    for k in range(1, 73):
        term *= x*x / (4*k*(k+1))
        total += term
    ratio = x*x / (4*73*74)
    assert 0 < ratio < 1
    grid = 10**24
    return (Q(total*grid//1, grid), Q(-(-(total+term*ratio/(1-ratio))*grid//1), grid))


def area_floor(side):
    rows = {4: ["1000", "1010", "1110", "0011"],
            6: ["110001", "010100", "001101", "010111", "110001", "011100"]}[side]
    sites = [(i, j) for i in range(side) for j in range(side)]
    edges = [(s, ((s[0]+di)%side, (s[1]+dj)%side))
             for s in sites for di, dj in ((0, 1), (1, 0))]
    for color in "01":
        block = {s for s in sites if rows[s[0]][s[1]] == color}
        inside = [(s, t) for s, t in edges if s in block and t in block]
        reached = {min(block)}
        for _ in range(len(block)):
            reached |= {v for edge in inside if reached.intersection(edge) for v in edge}
        assert reached == block and len(inside) == len(block)-1
    v = side**2
    p = Q(v-1, 2*v)
    low = haar_bounds(4*BETA)[0]
    high = haar_bounds(4*BETA/p)[1]
    return low**(2*(v-2)) / high**(2*(v-1))


def near_corners(side, intervals, frozen_column):
    base = tuple(Q(v, 4096) for v in FROZEN[side])
    dets, fractions, cone_sum, cone_mid, pivots = [], [], [], [], []
    for values in product(*intervals):
        rows = [list(values[:3]), list(values[3:])]
        if frozen_column:
            for r in rows:
                r[2] -= dot(base[:2], r[:2])
        kernel = cross(*rows)
        pivot = kernel[2]
        assert pivot > 0
        pivots.append(pivot)
        a, b = (x/pivot for x in kernel[:2])
        cone_sum.append(1+a+b)
        cone_mid.append(1+b/2)
        for vertex in FAR_VERTICES:
            determinant = dot(kernel, vertex)
            assert determinant > 0
            dets.append(determinant)
            fractions.append(determinant/pivot)
    assert len(dets) == 192
    return min(dets), {
        "near_pivot_lower": floor_sci(min(pivots)), "cone_at_one": floor_sci(min(cone_sum)),
        "cone_at_half": floor_sci(min(cone_mid)), "cone_response_factor": floor_sci(min(fractions)),
        "rescaled_determinant_lower": floor_sci(min(dets)), "signed_vertices_checked": len(dets)}


def thermal_floor(intervals):
    # Interpolation with two consecutive short moments in their native common units.
    floors = [lo*(lo/intervals[i-1][1])**(DISTANCE-i-1)
              for i, (lo, _) in enumerate(intervals) if i and lo > 0]
    return max(floors)


def deterministic(side, epsilon):
    r = Q(1, 81*152)
    mass = 2/(81*BETA**2)
    w = mass*r**DISTANCE
    far = w/root_up(Q(side))
    response = min(dot(STAR, h) for h in FAR_VERTICES)
    assert response == Q(213, 256)
    reader_square = 4*side**2
    source_square = 4*side**3*sum(map(abs, STAR))**2
    variation = 2*epsilon*(response*far)**2 / (3*reader_square)
    pairs = {}
    for i, j in ((1,2),(1,3),(2,3)):
        loss_factor = Q(2*HALF-2*i-1,2*(2*HALF-2))
        pivot = loss_factor*mass**2*r**(HALF+i-j)/side
        share = 2*epsilon*pivot**2 / (3*(4*side**2)**2*(4*side**3)**2)
        pairs[f"{i},{j}"] = floor_sci(share)
    return {"opposite_plane_lag_141_lower": floor_sci(far),
            "star_response_lower": floor_sci(response*far),
            "star_increment_lower": floor_sci(variation),
            "star_relative_increment_lower": floor_sci(variation/source_square),
            "all_complex_two_column_relative_increment_lowers": pairs}


def primary(side, epsilon, source):
    assert source["frozen_numerators"] == list(FROZEN[side])
    bands = {k: (Q(v[0])-PAD, Q(v[1])+PAD) for k, v in source["primary_intervals"].items()}
    assert set(bands) == set(PRIMARY_KEYS)
    det, result = near_corners(side, [bands[k] for k in PRIMARY_KEYS[:6]], True)
    far = thermal_floor([bands["C_M_1"], bands["C_M_2"]])
    w = bands["W_MM"][1]**2 * bands["W_BB"][1]
    d = bands["D_lag2"][1] * bands["D_lag4"][1] * bands["D_lag6"][1]
    assert w > 0 and d > 0
    share = 2*epsilon*(det*far)**2 / (3*w*d)
    result.update(opposite_plane_lag_141_lower=floor_sci(far), relative_increment_lower=floor_sci(share))
    return result


def positive_definite(matrix):
    a = [list(row) for row in matrix]
    n = len(a)
    assert all(a[i][j] == a[j][i] for i in range(n) for j in range(i))
    for k in range(n):
        assert a[k][k] > 0
        for i in range(k+1, n):
            for j in range(k+1, n):
                a[i][j] -= a[i][k]*a[k][j]/a[k][k]


def historical(side, epsilon, source):
    mom = source["historical_volume"]
    std = [[Q(y) for y in row] for row in mom["covariance_of_mean"]]
    positive_definite(std)
    means = list(map(Q, mom["mean"]))
    intervals = []
    for i, mean in enumerate(means):
        pad = FIELD_PAD*(1 if i<3 else Q(33, 16))
        width = 5*root_up(std[i][i])+pad
        intervals.append((mean-width, mean+width))
    det, result = near_corners(side, intervals, False)
    far = thermal_floor(intervals[:3])
    # Trial rows here are sqrt(L) times the two near and one far plane fields.
    w = (4*side**3)**2 * (64*side**3)
    d = intervals[1][1]**3  # W2 W4 W6 <= W2^3.
    share = 2*epsilon*(det*far)**2 / (3*w*d)
    result.update(opposite_volume_lag_141_lower=floor_sci(far), relative_increment_lower=floor_sci(share))
    return result


def thermal_controls():
    # A positive two-state transfer per coordinate, ordinary multiplication by the spin.
    # Rates below, between and above the two positive time roots of STAR.
    rates = (Q(1, 64), Q(1, 16), Q(1, 4))
    def mode(rate, lag, half):
        return (rate**lag + rate**(2*half-lag))/(1+rate**(2*half))
    near = [tuple(mode(s,j,HALF) for j in (1,2,3)) for s in rates]
    far = [tuple(mode(s,HALF-j,HALF) for j in (1,2,3)) for s in rates]
    responses = [dot(STAR, row) for row in near]
    p, q, r = responses
    assert p>0>q and r>0
    # Two positive mixtures both vanish on the same c*, hence give near M and B.
    # Use M with squared spin coefficients w to realize the first mixture.
    weights = (-q, p+r, -q)
    second = (-2*q, 2*p+r, -q)
    def mix(w, table):
        return tuple(sum(a*r[j] for a, r in zip(w,table)) for j in range(3))
    first_row = mix(weights,near)
    second_row = mix(second,near)
    last = mix(weights,far)
    normal = cross(first_row,second_row)
    assert dot(first_row,STAR) == dot(second_row,STAR) == 0 and normal[2] != 0
    assert all(x == normal[2]*s for x,s in zip(normal,STAR))
    assert dot(last,STAR) >= Q(213,256)*last[2] > 0
    # With no cone constraint, use a near observable B' that duplicates the far row.
    # Independent positive modes give three independent near rows.
    grain = dot(near[0], cross(near[1],near[2]))
    assert grain != 0
    coeff = [dot(last, cross(near[1],near[2]))/grain,
             dot(near[0], cross(last,near[2]))/grain,
             dot(near[0], cross(near[1],last))/grain]
    assert mix(coeff,near) == last
    assert any(cross(first_row,last)) and dot(cross(first_row,last),last) == 0
    # Reflection D contains the positive Vandermonde part from the three upward transitions.
    vandermonde = [tuple(x**j for j in (1,2,3)) for x in rates]
    assert dot(vandermonde[0],cross(*vandermonde[1:])) != 0
    # A positive mass at every fixed rate, even as the opposite reader vanishes.
    later = [tuple(mode(s,2*HALF-j,2*HALF) for j in (1,2,3)) for s in rates]
    assert 0 < dot(STAR,mix(weights,later)) < dot(STAR,last)/10**80
    return {"near_exactly_blind_at_star": True, "far_sees_star": True,
            "alternative_near_reader_repeats_far_row_at_full_source_rank": True,
            "opposite_response_reduction_on_doubling_period_exceeds": "1e80"}


def pinned(path, relative):
    if hashlib.sha256(path.read_bytes()).hexdigest() != REFERENCES[relative]:
        raise ValueError(f"changed original source: {relative}")


def native_moments(frames):
    chain = []
    for history in frames:
        groups = history[:,48:57].reshape(len(history),3,3)
        def mean(lag, field):
            return sum(map(Q.from_float, groups[:,lag,field]))/len(history)
        m = [mean(j,0) for j in range(3)]
        b = [mean(j,1)-Q(17,16)*m[j] for j in range(3)]
        chain.append(m+b)
    n = len(chain)
    assert n == 48
    mu = [sum(t)/n for t in zip(*chain)]
    cov = [[sum((row[i]-mu[i])*(row[j]-mu[j]) for row in chain)/(n*(n-1))
            for j in range(6)] for i in range(6)]
    return {"mean":list(map(str,mu)), "covariance_of_mean":[list(map(str,r)) for r in cov]}


def extract():
    import numpy as np
    name = "stratified-measure/report.json"
    pinned(DAY/name, name)
    report = json.loads((DAY/name).read_bytes(),parse_float=str)
    assert Q(report["critical"]) == CRITICAL and report["boxwise_family_size"] == 65
    name = "rest-pair/final.npz"
    pinned(DAY/name, name)
    with np.load(DAY/name,allow_pickle=False) as z:
        historical_frames = z["frames"]
    assert historical_frames.shape == (2,48,48,69)
    boxes = {}
    for i,s in enumerate((4,6)):
        box = report["boxes"][str(s)]
        rows = box["statistics"]
        boxes[str(s)] = {
            "frozen_numerators":box["c_numerators"],
            "primary_intervals":{k:[rows[k]["lo"],rows[k]["hi"]] for k in PRIMARY_KEYS},
            "historical_volume":native_moments(historical_frames[i])}
    return {"upstream_sha256":REFERENCES, "boxes":boxes}


def validate_primary_frames(inputs):
    import numpy as np
    paths = ("physical39-measure/frames.npz", "stratified-measure/frames.npz")
    arrays = []
    for name in paths:
        pinned(DAY/name, name)
        with np.load(DAY/name,allow_pickle=False) as z:
            arrays.append(z["frames"])
    old, costs = arrays
    assert np.array_equal(old[...,58:60],costs[...,-2:])
    for i, side in enumerate((4,6)):
        # Only the paired 24-chain archives store the two 32-bit halves of the field ID.
        mine = {tuple(v) for v in old[i,...,58:60].reshape(-1,2)}
        assert len(mine) == 576
        primary_seeds = {681924130527841+1000000007*side+1000003*j for j in range(24)}
        historical_seeds = {198175460220791+1000000007*side+1000003*j for j in range(48)}
        assert primary_seeds.isdisjoint(historical_seeds)
        c = np.array(FROZEN[side],dtype=float)/4096
        prim = old[i,...,:9].reshape(24,24,3,3)/np.sqrt(side)
        rows = {}
        for g, pos in (("M",0),("B",1)):
            for j in (1,2):
                rows[f"C_{g}_{j}"] = (prim[:,:,j-1,pos],1)
            rows[f"C_{g}_p"] = (prim[:,:,:,pos]@c, np.abs(c).sum())
        rows["W_MM"],rows["W_BB"] = (costs[i,...,21],1),(costs[i,...,18],1)
        for j in (2,4,6):
            rows[f"D_lag{j}"] = (old[i,...,3*(j-1)],1)
        for key,(field,norm) in rows.items():
            chain = field.mean(axis=1)
            mid = chain.mean()
            radius = float(CRITICAL)*chain.std(ddof=1)/np.sqrt(24) + norm*1e-9
            lo,hi = map(float,inputs["boxes"][str(side)]["primary_intervals"][key])
            assert max(abs(mid-radius-lo), abs(mid+radius-hi)) < float(PAD)


def compute(inputs):
    assert inputs["upstream_sha256"] == REFERENCES
    # At Hotelling radius 5 in dimension 6 and n=48, the upper tail is I_{47/72}(21,3).
    x = Q(47,72)
    risk = 2*sum(comb(23,j)*x**j*(1-x)**(23-j) for j in range(21,24))
    assert risk < Q(932,100000)
    out = {"historical_two_box_working_failure_upper":"0.00932","boxes":{}}
    for side in (4,6):
        area = area_floor(side)
        data = inputs["boxes"][str(side)]
        out["boxes"][str(side)] = {"area_minorant":floor_sci(area),
                                   "without_sampling":deterministic(side,area),
                                   "previous_joint_event":primary(side,area,data),
                                   "independent_historical48":historical(side,area,data)}
    out["controls"] = thermal_controls()
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw",action="store_true",help="independently rebuild from the original archives")
    ap.add_argument("--record",action="store_true",help="write compact inputs and results in this directory")
    args = ap.parse_args()
    ip, op = HERE/"inputs.json", HERE/"report.json"
    if args.record or args.raw:
        inputs = extract()
        validate_primary_frames(inputs)
    else:
        inputs = json.loads(ip.read_bytes())
    result = compute(inputs)
    if args.record:
        ip.write_text(json.dumps(inputs,indent=2)+"\n")
        op.write_text(json.dumps(result,indent=2)+"\n")
    else:
        assert inputs == json.loads(ip.read_bytes()) and result == json.loads(op.read_bytes())
    print(json.dumps(result,indent=2))
