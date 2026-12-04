"""Exact finite-circle denominator and two positive Gaussian controls for each box."""
import json
from pathlib import Path

from sympy import Matrix, Rational as Q, diag, eye

HERE = Path(__file__).resolve().parent
N = 288
PAIRS = [(i, j) for i in range(3) for j in range(i, 3)]


def positive_definite(a):
    return all(a[:j, :j].det() > 0 for j in range(1, a.rows + 1))


def compare_scaled(n, r, side):
    """Sign of n - r sqrt(side), including either sign or an exact zero."""
    def sign(x):
        return 1 if x > 0 else -1 if x < 0 else 0
    if sign(n) != sign(r):
        return sign(sign(n) - sign(r))
    return sign(n) * sign(n**2 - side * r**2)


def check_inside(values, rows):
    assert set(values) == set(rows) and len(values) == 33
    for name, (n, side) in values.items():
        lo, hi = (Q(*rows[name][key].as_integer_ratio()) for key in ("lo", "hi"))
        assert compare_scaled(n, lo, side) > 0 and compare_scaled(n, hi, side) < 0, name


def reverse_arc(side, source, rows):
    a, b, _ = source
    s, y = (Q(1, 25), Q(3, 16)) if side == 4 else (Q(9, 250), Q(1, 8))
    w1 = Q(5188, 10**6) if side == 4 else Q(2114, 10**6) * Q(49, 20)
    w2 = Q(235 if side == 4 else 199, 10**6)
    assert compare_scaled(w1, Q(*rows["CM1"]["hi"].as_integer_ratio()), side) >= 0
    assert w2 <= Q(*rows["MM2"]["lo"].as_integer_ratio())
    poly = lambda x: a + b * x + x*x
    assert poly(s) < 0 and poly(y) < 0 and -1 < b < 0 and a > 0
    factor = min(poly(s)**2, poly(y)**2, y**(N-8)*(1+b)**2) / 2
    result = factor * (w2 - s * (1+s**(N-4)) * w1)
    claimed = Q(239, 10**211) if side == 4 else Q(602, 10**261)
    assert result > claimed > 0
    return str(result.evalf(10))


def gaussian(side, design, rows, lift):
    c = Matrix(design["source_numerators"]) / 4096
    g = Matrix(design["reader_numerators"]) / 1024
    nodes = [Q(1, 64), Q(1, 16), Q(1, 4)]
    def kernel(x, j):
        return (x**j + x**(N-j)) / (1 + x**N)
    kernel3 = Matrix([[kernel(x, j) for j in (1, 2, 3)] for x in nodes])
    w1, w2 = Q(498, 100000), Q(262 if side == 4 else 232, 10**6)
    w3 = -c[0]*w1 - c[1]*w2
    mass = kernel3.T.inv() * Matrix([w1, w2, w3])
    assert min(mass) > 0
    moment = lambda j: sum(mu * kernel(x, j) for mu, x in zip(mass, nodes))
    d = Matrix(3, 3, lambda i, j: moment(i+j+2))
    dc = (c.T*d*c)[0]
    assert positive_definite(d) and dc > 0
    first = ((880, 78), (1840, 174)) if side == 4 else ((760, 50), (1800, 152))
    ct = Matrix(first) / 10**6
    ct = ct.col_join(Matrix([[w1, w2]]))
    ct = ct.row_join(-ct*c[:2, :])
    ct[0, 2] += Q(lift, 10**6)
    # ct is sqrt(L) times the physical layer response. It is rational throughout.
    modes = ct * kernel3.inv()
    assert modes[2, :] == mass.T
    h = eye(3) / 10**6
    w = Matrix([[220, -100, 12], [-100, 310, 2], [12, 2, 170]]) / 1000
    free = side * (w-h) - modes*diag(*(1/mu for mu in mass))*modes.T
    assert positive_definite(free)
    response = ct*c
    assert response == Matrix([Q(lift, 10**6), 0, 0])
    values = {}
    for i, word in enumerate("PBM"):
        for j in range(3):
            values[f"C{word}{j+1}"] = (ct[i, j], side)
        values[f"C{word}c"] = (response[i], side)
    for j in range(2, 7):
        values[f"MM{j}"] = (moment(j), 1)
    for label, mat in (("H", h), ("W", w)):
        for i, j in PAIRS:
            values[label + "PBM"[i] + "PBM"[j]] = (mat[i, j], 1)
    values.update(Dc=(dc, 1), Cgc=((g.T*response)[0], side),
                  Hg=((g.T*h*g)[0], 1), Wg=((g.T*w*g)[0], 1))
    check_inside(values, rows)
    gate = response[0]**2 / side - dc*h[0, 0]
    assert ct.rank() == 2 + lift
    assert gate > 0 if lift else gate < 0
    summary = dict(rank=int(ct.rank()), denominator=float(dc), gate=float(gate),
                   response_layer=float(response[0]) / side**.5)
    return values, summary


def check(report):
    results = {}
    for side in (4, 6):
        design = report["training"][str(side)]
        rows = report["confirmation"][str(side)]["rows"]
        c = Matrix(design["source_numerators"]) / 4096
        bound = reverse_arc(side, c, rows)
        v0, s0 = gaussian(side, design, rows, 0)
        v1, s1 = gaussian(side, design, rows, 1)
        assert {n for n in v0 if v0[n] != v1[n]} == {"CP3", "CPc", "Cgc"}
        results[str(side)] = dict(reverse_arc=bound, controls=[s0, s1])
    return results


if __name__ == "__main__":
    print(json.dumps(check(json.loads((HERE / "report.json").read_text())), indent=2))
