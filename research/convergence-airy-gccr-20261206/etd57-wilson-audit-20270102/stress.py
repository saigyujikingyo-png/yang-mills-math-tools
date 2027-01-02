"""Independent rational checks for DL/RF, or a strict single-cutoff DL input."""
from fractions import Fraction as Q
import json
from math import prod
import re
import sys

B = Q(23, 1000)


def neglog(p, n=8):
    """Enclose -log(p) by twice the atanh series and its geometric tail."""
    if not 0 < p <= 1:
        raise ValueError("expected 0 < p <= 1")
    z = (1-p)/(1+p)
    lo = 2*sum(z**k/k for k in range(1, 2*n, 2))
    return lo, lo + 2*z**(2*n+1)/((2*n+1)*(1-z*z))


def cosh_box(x):
    term = s = Q(1)
    for i in range(1, 19):
        term *= x*x/((2*i-1)*(2*i))
        s += term
    ratio = x*x/(37*38)
    assert 0 <= ratio < 1
    return s, s+term*ratio/(1-ratio)


def constants():
    # Direct polynomial residual in p = exp(-b), no approximation of exp(-b).
    def v(p):
        return (1+p)**8/128-1

    def residual(p):
        return (1-v(p))**2 - 2*(1-p)*v(p)**2

    a, c = Q(".9770384829693708792"), Q(".9770384829693708793")
    assert Q(1, 2) < v(a) < v(c) < 1 and residual(a) > 0 > residual(c)
    assert Q(".02322923880067510") < neglog(c)[0] < neglog(a)[1] < Q(".02322923880067511")
    assert neglog(v(a))[1] < Q(1, 4)
    assert neglog(((1+a)**16/32768-1)/c**16)[1] < Q(1, 20)
    # s*q(h3*(s/4)^3) > K iff v*(1+1/cosh(K/s))^((4/s)^3) > 1.
    for s in (2, 4):
        upper = cosh_box(Q("8.79865")/s)[1]
        assert v(a)*(1+1/upper)**((4//s)**3) > 1
    lower = cosh_box(Q("8.798651")/2)[0]
    assert v(c)*(1+1/lower)**8 < 1


def chain():
    # Four independent species of periodic two-state chains, one per direction.
    q = Q(1, 16)
    shape = (4, 5, 6, 7)
    volume = prod(shape)

    def z(torus):
        return prod((1+q**x)**(prod(torus)//x) for x in torus)

    for i, t in enumerate(shape):
        double = list(shape)
        double[i] *= 2
        assert z(double)/z(shape)**2 == ((1+q**(2*t))/(1+q**t)**2)**(volume//t)
    p = (1+q**8)/(1+q**4)**2
    # -log p <= (1-p)/p, and the powers are integers after clearing V/16^3.
    assert 8**3*(1-p)/p < B
    assert p**(16**3) >= (1+p**(8**3))**8/128-1


def reject(_):
    raise ValueError("use integers or quoted decimals/fractions")


def unique(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError("duplicate JSON key")
        out[key] = value
    return out


def value(x):
    if type(x) is int:
        return Q(x)
    if type(x) is str and re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+|[0-9]+/[0-9]+)", x):
        try:
            return Q(x)
        except ZeroDivisionError as exc:
            raise ValueError("zero denominator") from exc
    reject(x)


def interval(pair):
    if type(pair) is not list or len(pair) != 2:
        raise ValueError("two-element JSON array required")
    lo, hi = map(value, pair)
    if lo > hi:
        raise ValueError("reversed interval")
    return lo, hi


def check(raw):
    d = json.loads(raw, object_pairs_hook=unique, parse_float=reject, parse_constant=reject)
    if type(d) is not dict or set(d) != {
            "common_action_id", "joint_enclosure", "j", "space", "quantity", "bounds"}:
        raise ValueError("expected exactly six DL fields")
    identity, j, space = d["common_action_id"], d["j"], d["space"]
    if d["joint_enclosure"] is not True or type(identity) is not str or not identity.strip():
        raise ValueError("simultaneous enclosure and action id required")
    if type(j) is not int or j < 4 or space != [2*j]*3 or any(type(i) is not int for i in space):
        raise ValueError("invalid DL geometry")
    tag, data = d["quantity"], d["bounds"]
    if tag == "purity":
        lo, hi = interval(data)
        if not (0 <= lo <= hi <= 1 and hi > 0):
            raise ValueError("purity must be positive and at most one")
        if lo == 0:
            return {"status": "inconclusive"}
        bound = neglog(lo)[1]
    elif tag == "A":
        lo, bound = interval(data)
        if lo < 0:
            raise ValueError("negative entropy")
    elif tag == "logZ":
        if type(data) is not dict or set(data) != {str(j), str(2*j)}:
            raise ValueError("expected exactly the two periods")
        bound = 2*interval(data[str(j)])[1]-interval(data[str(2*j)])[0]
        if bound < 0:
            raise ValueError("incompatible intervals")
    else:
        raise ValueError("unknown quantity")
    if bound >= B:
        return {"status": "inconclusive", "A_upper": str(bound)}
    eta = 2*(B-bound)/(B+bound)
    return {"status": "conditional_finite_pass", "common_action_id": identity,
            "A_upper": str(bound), "eta_lower": str(eta),
            "E1_lattice_lower": str(eta/j), "cubic_edge_min": 2*j}


def inputs():
    base = dict(common_action_id="mock", joint_enclosure=True, j=4, space=[8]*3, quantity="A")
    start = json.dumps(base)[:-1]+', "bounds":'
    assert check(start+'[0,".023"]}')["status"] == "inconclusive"
    assert check(start+'[0,"1/50"]}')["E1_lattice_lower"] == "3/86"
    p = dict(base, quantity="purity")
    assert check(json.dumps(dict(p, bounds=[".978", 1])))["status"] == "conditional_finite_pass"
    assert check(json.dumps(dict(p, bounds=[".977", 1])))["status"] == "inconclusive"
    lg = json.dumps(dict(base, quantity="logZ"))[:-1]+', "bounds":'
    assert check(lg+'{"4":[-4,-4],"8":["-8.02",-8]}}')["E1_lattice_lower"] == "3/86"
    bad = [start+x+'}' for x in ('"00"', '{"0":"x",".01":"y"}', '[0,1],"bounds":[0,0]',
                                  '[0,0.01]', '[0,false]', '[0,NaN]', '[0,"1/0"]',
                                  '[0,0],"extra":1', '[1,0]', '[0]')]
    bad += [lg+'{"4":"00","8":"00"}}', lg+'{"4":[0,1],"4":[0,0],"8":[0,0]}}',
            json.dumps(dict(p, bounds=[0, 0]))]
    for raw in bad:
        try:
            check(raw)
        except ValueError:
            continue
        raise AssertionError("malformed input accepted")
    return len(bad)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        if not __debug__:
            raise SystemExit("run tests without -O")
        constants()
        chain()
        print(f"ST: rational root and endpoints, Yg <= 8.79865, four chain axes, {inputs()} rejections")
    elif len(sys.argv) == 2:
        try:
            with open(sys.argv[1], encoding="utf-8") as f:
                print(json.dumps(check(f.read()), indent=2))
        except ValueError as err:
            raise SystemExit(str(err)) from err
    else:
        raise SystemExit("usage: python3 -I -B stress.py [data.json]")
