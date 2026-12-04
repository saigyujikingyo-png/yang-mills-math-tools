"""Recheck finite Wilson area prices, archived responses and a two-depth control."""
import argparse
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import ceil, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
REPORT = HERE.parent / "physical39-measure" / "report.json"
REPORT_DIGEST = "a9d52c163f8e618571c66c4e57f89c57e57bbc9d5b0d21d761bd6d4741720421"
INPUTS = HERE / "inputs.json"
INPUTS_DIGEST = "818c405fac52300f8f46b059da9199ba9a580fafe82a5e52684dfdf6c059fbc9"
BETA = Q(2299188, 1000000)
COLORINGS = {
    4: ("1000", "1010", "1110", "0011"),
    6: ("110001", "010100", "001101", "010111", "110001", "011100"),
}


def tree_masks(side):
    colors = "".join(COLORINGS[side])
    n = side * side
    edges = [(x + side*y, (x+1) % side + side*y)
             for y in range(side) for x in range(side)]
    edges += [(x + side*y, x + side * ((y+1) % side))
              for y in range(side) for x in range(side)]
    assert len({frozenset(e) for e in edges}) == 2*n
    for color in "01":
        sites = {i for i in range(n) if colors[i] == color}
        internal = [(i, j) for i, j in edges if i in sites and j in sites]
        seen = {min(sites)}
        for _ in sites:
            for i, j in internal:
                if i in seen or j in seen:
                    seen.update((i, j))
        assert seen == sites and len(internal) == len(sites)-1
    return (n-2, n-1, 2*n)


def haar_mgf(x):
    """Bracket Z(x) on a rational grid using its positive power series."""
    term = total = Q(1)
    for j in range(1, 91):
        term *= x*x / (4*j*(j+1))
        total += term
    ratio = x*x / (4*91*92)
    assert ratio < 1
    upper = total + term*ratio/(1-ratio)
    grid = 10**25
    return Q(total*grid // 1, grid), Q(-(-upper*grid // 1), grid)


def area_minorant(side):
    induced, spanning, edges = tree_masks(side)
    p = Q(spanning, edges)
    z_lo = haar_mgf(4*BETA)[0]
    z_hi = haar_mgf(4*BETA/p)[1]
    return z_lo**(2*induced) / z_hi**(2*spanning)


def decimal(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def scientific_floor(x, digits=5):
    assert x > 0
    with localcontext() as context:
        context.prec = 40
        power = decimal(x).adjusted() - digits + 1
    unit = Q(10)**power
    k = x//unit
    assert 10**(digits-1) <= k < 10**digits
    return f"{k}e{power:+d}"


def original_rows():
    payload = INPUTS.read_bytes()
    assert sha256(payload).hexdigest() == INPUTS_DIGEST
    extracted = json.loads(payload)
    assert extracted["source_report_sha256"] == REPORT_DIGEST
    if REPORT.exists():
        data = REPORT.read_bytes()
        assert sha256(data).hexdigest() == REPORT_DIGEST
        archive = json.loads(data, parse_float=Q)
        for filename, digest in extracted["source_raw_paths"].items():
            assert archive["input_sha256"][filename] == digest
        for side, data in extracted["boxes"].items():
            old = archive["boxes"][side]["historic_holdout"]
            assert (data["n"],data["simultaneous_edges_per_box"]) == (
                old["n"],old["simultaneous_edges_per_box"])
            assert Q(data["M0_square_upper"]) == old["source_costs"]["M0_square"]["interval"][1]
            for target, rows in data["targets"].items():
                for name, ends in rows.items():
                    original = old["targets"][target]["rows"]["shift_"+name]["interval"]
                    assert list(map(Q,ends)) == original
    return extracted["boxes"]


def directions(side):
    return {"p": (Q(13 if side == 4 else 17,4096),
                  Q(-842 if side == 4 else -659,4096), Q(1)),
            "u": (Q(0), Q(-1,20), Q(1))}


def verify_raw(path):
    import numpy as np
    from scipy.stats import t as student

    snapshot = json.loads(INPUTS.read_text())
    assert sha256(path.read_bytes()).hexdigest() == snapshot["source_raw_paths"]["rest-pair/final.npz"]
    with np.load(path, allow_pickle=False) as payload:
        frames = payload["frames"]
    assert frames.shape[:2] == (2,48)
    n = 48
    k = Q(ceil(student.ppf(1-.05/(2*26),n-1)*10**9),10**9)
    grid = 10**26

    def endpoints(values, abs_weight):
        mu = sum(values)/n
        se2 = sum((v-mu)**2 for v in values)/(n*(n-1))
        se_upper = Q(isqrt(se2.numerator*grid**2//se2.denominator)+1,grid)
        radius = k*se_upper + abs_weight/Q(10**9)
        return (mu-radius, mu+radius)

    for side, box in zip((4,6), frames):
        # Start at frame slot 45. The three fields at each lag are MM, MR', R'R'.
        # Select only lags 0,1,2,3. Integrate time per chain before pooling chains.
        chains = []
        for frame in box:
            data = frame[:,45:57].reshape(-1,4,3)
            chain = [[sum(Q.from_float(x) for x in data[:,lag,col])/len(data)
                      for col in (0,1)] for lag in range(4)]
            chains.append(chain)
        orig = snapshot["boxes"][str(side)]
        upper = endpoints([h[0][0] for h in chains],Q(1))[1]
        assert abs(upper-Q(orig["M0_square_upper"])) < Q(1,10**16)
        for name,c in directions(side).items():
            for g in ("M","B"):
                beta_m = Q(1) if g == "M" else Q(-17,16)
                beta_r = Q(0) if g == "M" else Q(1)
                y = [sum(w*(beta_m*magnetic+beta_r*rectangle)
                         for w,(magnetic,rectangle) in zip(c,chain[1:])) for chain in chains]
                ci = endpoints(y,(abs(beta_m)+abs(beta_r))*sum(map(abs,c)))
                expected = list(map(Q,orig["targets"][name][g]))
                assert max(abs(a-b) for a,b in zip(ci,expected)) < Q(1,10**16)


def wilson():
    boxes = original_rows()
    outputs = {}
    for side in (4, 6):
        a = area_minorant(side)
        old = boxes[str(side)]
        assert old["n"] == 48 and old["simultaneous_edges_per_box"] == 13
        w0 = Q(old["M0_square_upper"]) + Q(1, 10**16)
        rows = {}
        for target,c in directions(side).items():
            values = {}
            for reader, word_bound in (("M", 2*side), ("B", 8*side)):
                lo, hi = map(Q,old["targets"][target][reader])
                response = max(Q(0), lo-Q(1,10**16), -hi-Q(1,10**16))
                share = (2*a*response**2 /
                         (3*side*word_bound**2 * sum(map(abs,c))**2 * w0))
                values[reader] = share
            best = max(values, key=values.get)
            expected = {("p",4):"M", ("u",4):"M", ("u",6):"B"}
            if (target,side) in expected:
                assert best == expected[target,side]
                rows[target] = (best, scientific_floor(values[best]))
            else:
                assert max(values.values()) == 0
                rows[target] = None
        outputs[side] = {"area_minorant": scientific_floor(a), "shares": rows}
    return outputs


def inner(function):
    return sum(function(state) for state in product((-1,1), repeat=3)) / Q(8)


def control():
    # A is the old fair spin s. The time arm is a product reversible chain.
    rates = (Q(1,4), Q(1,2), Q(3,4), Q(7,8))
    c = (Q(1,8), Q(-3,4), Q(1))
    time_filter = lambda z: sum(a*z**j for j,a in enumerate(c,1))
    assert tuple(map(time_filter,rates)) == (0,0,Q(3,32),Q(105,512))
    b, a = time_filter(rates[2]), time_filter(rates[3])
    ret = (Q(1,3), Q(1,2), Q(2,3))
    spin = list(product((-1,1), repeat=3))

    def transition(x,y,k):
        mass = Q(1)
        for i in range(3):
            mass *= (1 + x[i]*y[i]*ret[i]**k)/2
        return mass

    def gram(g, f, s, depths):
        dk, dl = depths
        def at_parent(x):
            return sum(transition(x,y,dk)*transition(x,z,dl)*g(s,y)*f(s,z)
                       for y in spin for z in spin)
        return inner(at_parent)

    g = lambda s,x: x[0] + s*x[2] + s
    m = lambda s,x: a*s + b*x[2]
    for s in (-1,1):
        raw = inner(lambda x:g(s,x)*m(s,x))
        hgg = gram(g,g,s,(1,1))
        hgf = gram(g,m,s,(1,2))
        hff = gram(m,m,s,(2,2))
        mid = raw-(hgf+a)/2
        radius2 = (hgg-1)*(hff-a*a)/4
        assert raw == a+s*b and raw > 0
        assert mid == s*b*Q(23,27) and radius2 == b*b*Q(20,729)
        assert (s*b-mid)**2 <= radius2 < mid*mid
        # A common additional sweep at these unequal initial depths.
        hgg2 = gram(g,g,s,(2,2))
        hgf2 = gram(g,m,s,(2,3))
        hff2 = gram(m,m,s,(3,3))
        rho2 = Q(4,9)
        tail_lower = lambda v,w: (w-rho2*v)/(1-rho2)
        assert tail_lower(hgg,hgg2) == Q(14,15)
        assert tail_lower(hgf,hgf2) == a
        assert tail_lower(hff,hff2) == a*a
    return {"signed_covariances": [str(-b),str(b)], "true_share": str(b*b/(a*a+b*b))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, help="independently rebuild the 18 archived endpoints")
    options = parser.parse_args()
    if options.raw:
        verify_raw(options.raw)
    print(json.dumps({"report_sha256": REPORT_DIGEST,
                      "rebuilt_18_raw_endpoints": bool(options.raw),
                      "wilson": wilson(), "control": control()}, indent=2))
