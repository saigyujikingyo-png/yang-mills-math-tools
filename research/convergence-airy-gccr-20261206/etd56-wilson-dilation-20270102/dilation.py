"""DL finite certificate. Exact fractions. No sampling or continuum extrapolation."""
import json
import re
import sys
from fractions import Fraction as Q
from itertools import product

B = Q(23, 1000)


def reject(x):
    raise ValueError("expected integer or quoted decimal/fraction")


def frac(x):
    if type(x) is int:
        return Q(x)
    if type(x) is not str or not re.fullmatch(
            r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+|[0-9]+/[0-9]+)", x):
        reject(x)
    try:
        return Q(x)
    except ZeroDivisionError as exc:
        raise ValueError("zero denominator") from exc


def interval(pair):
    if type(pair) is not list or len(pair) != 2:
        raise ValueError("need an array with two endpoints")
    return tuple(map(frac, pair))


def unique(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate JSON key")
    return result


def parse(raw):
    return decision(json.loads(raw, object_pairs_hook=unique,
                               parse_float=reject, parse_constant=reject))


def exp_minus(x, n=18):
    """Alternating Taylor bounds for exp(-x), 0<=x<=1."""
    if not (0 <= x <= 1 and n % 2 == 0):
        raise ValueError("invalid exponent")
    term = s = Q(1)
    for i in range(1, n+1):
        term *= -x/i
        s += term
    return s-term*x/(n+1), s


def step(u):
    """Given u=exp(-x), return exp(-Phi(x)), exp(-Psi(x)), exp(-h_3)."""
    if not 0 < u <= 1:
        raise ValueError("bad probability")
    v = u
    for _ in range(3):
        v = (v*v + 2*v - 1)/2
    if v < Q(1, 2):
        raise ValueError("outside the DL1 domain")
    phi = 1 - (1/v - 1)**2/2
    # h4=16 x + Psi(x)
    psi = (v*v + 2*v - 1)/(2*u**16)
    return phi, psi, v


def threshold():
    a, c = Q("0.02322923"), Q("0.02322925")
    for x in (B, a, c):
        lo, hi = exp_minus(x)
        p, s, v = step(lo)
        assert s > exp_minus(Q(1, 20))[1] and v > exp_minus(Q(1, 4))[1]
        if x == c:
            assert step(hi)[0] < lo
        else:
            assert p > hi
    return a, c


def decision(data):
    """Applies only to a single cutoff, assumes valid simultaneous bounds."""
    if type(data) is not dict or set(data) != {
            "quantity", "bounds", "common_action_id", "joint_enclosure", "j", "space"}:
        raise ValueError("need exactly six DL fields")
    if data.get("joint_enclosure") is not True:
        raise ValueError("simultaneous bound required")
    identity = data.get("common_action_id")
    if not isinstance(identity, str) or not identity.strip():
        raise ValueError("missing action id")
    j = data["j"]
    if type(j) is not int or j < 4:
        raise ValueError("bad period")
    if data.get("space") != [2*j]*3 or not all(type(i) is int for i in data["space"]):
        raise ValueError("need (2j)^3 space")
    tag = data["quantity"]
    if tag == "purity":
        lo, hi = interval(data["bounds"])
        if not 0 <= lo <= hi <= 1 or hi == 0:
            raise ValueError("purity must lie in [0,1]")
        if lo == 0:
            return {"status": "inconclusive"}
        # -log lo = sum z^k/k, z = 1-lo. Majorize the geometric tail.
        z = 1-lo
        bound = sum(z**k/k for k in range(1, 17)) + z**17/(17*lo)
    elif tag == "logZ":
        if type(data["bounds"]) is not dict or set(data["bounds"]) != {str(j), str(2*j)}:
            raise ValueError("need exactly times j and 2j")
        (l1, u1), (l2, u2) = [interval(data["bounds"][str(t)])
                              for t in (j, 2*j)]
        if l1 > u1 or l2 > u2 or 2*u1 < l2:
            raise ValueError("inconsistent interval")
        bound = 2*u1-l2
    elif tag == "A":
        lo, bound = interval(data["bounds"])
        if lo < 0 or bound < lo:
            raise ValueError("bad entropy interval")
    else:
        raise ValueError("unknown quantity")
    if bound >= B:
        return {"status": "inconclusive", "A_upper": str(bound)}
    # log(B/bound) >= 2(B-bound)/(B+bound), also safe for bound zero.
    eta = 2*(B-bound)/(B+bound)
    return {"status": "conditional_finite_pass", "common_action_id": identity,
            "A_upper": str(bound), "eta_lower": str(eta),
            "E1_lattice_lower": str(eta/j), "cubic_edge_min": 2*j}


def tests():
    threshold()
    count = 0
    for weights in product(range(1, 6), repeat=4):
        one = sum(weights)
        p = Q(sum(w*w for w in weights), one**2)
        p2 = Q(sum(w**4 for w in weights), one**4)/p**2
        assert p2 >= 1-(1/p-1)**2/2
        count += 1
    for n in range(1, 101):
        r = Q(n, 100)
        p = (1+r*r)/(1+r)**2
        assert (1+r**4)/(1+r*r)**2 == 1-(1/p-1)**2/2
    # Raw pressure identities without choosing a vacuum subtraction.
    for j in range(4, 20):
        v = (2*j)**3
        def pressure(shape):
            return Q(-7, 3)+sum(Q(1, x*x) for x in shape)
        l = [2*j]*3
        p = pressure([j]+l)
        h = 2*j*v*(p-pressure([2*j]+l))
        total = 0
        for k in range(4):
            y = 4*j*v*(pressure([2*j]+l)-pressure([4*j]+l))
            total += 2**(3-k)*y
            assert 2*j*v*(pressure([j]+l)-pressure([2*j]+l)) <= h
            if k < 3:
                l[k] *= 2
                v *= 2
                h = 2*h+y
                assert h == 2*j*v*(p-pressure([2*j]+l))
        assert total == (4*j)**4*(pressure([2*j]*4)-pressure([4*j]*4))
    args = dict(common_action_id="synthetic", joint_enclosure=True, j=4, space=[8]*3)
    def run(**kw):
        return decision({**args, **kw})
    assert run(quantity="purity", bounds=[".978",1])["status"] == "conditional_finite_pass"
    assert run(quantity="purity", bounds=[".977",1])["status"] == "inconclusive"
    assert run(quantity="A", bounds=[0,".023"])["status"] == "inconclusive"
    for c in (0, 400, -400):
        out = run(quantity="logZ", bounds={"4":[c,c],"8":[str(2*c-Q(1,50)),2*c]})
        assert out["E1_lattice_lower"] == "3/86"
    for change in (dict(j=2), dict(space=[4]*3), dict(joint_enclosure=False),
                   dict(bounds=[0.3, 1]), dict(bounds=["1.01", 2]),
                   dict(common_action_id="")):
        try:
            run(**{"quantity": "purity", "bounds": [0,1], **change})
        except ValueError:
            continue
        raise AssertionError("invalid data accepted")
    prefix = json.dumps(args)[:-1]
    bad = [prefix+', "quantity":"A", "bounds":'+b+'}' for b in (
        '"00"', '{"0":"x",".01":"y"}', '[0,1],"bounds":[0,0]',
        '[0,"1/0"]', '[0,0],"extra":1', '[0,NaN]', '[1,0]', '[0]', '[0,"0_0"]')]
    bad += [prefix+', "quantity":"logZ", "bounds":'+b+'}' for b in (
        '{"4":"00","8":"00"}', '{"4":[0,1],"4":[0,0],"8":[0,0]}',
        '{"4":[1,0],"8":[0,0]}', '{"4":[0,1],"8":[3,4]}')]
    bad.extend(['[]', prefix+', "quantity":"purity", "bounds":[0,0]}'])
    for raw in bad:
        try:
            parse(raw)
        except ValueError:
            continue
        raise AssertionError("bad JSON input accepted")
    print(f"DL: rational threshold .023, nonzero root in (.02322923,.02322925), {count} spectra, 100 sharp pairs, 16 pressure grids, {6+len(bad)} input rejections")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        if not __debug__:
            raise SystemExit("run tests without -O")
        tests()
    elif len(sys.argv) == 2:
        try:
            with open(sys.argv[1], encoding="utf-8") as f:
                print(json.dumps(parse(f.read()), indent=2))
        except (OSError, ValueError) as exc:
            raise SystemExit(str(exc)) from exc
    else:
        raise SystemExit("usage: python3 dilation.py [data.json]")
