"""Exact finite certificates for the cold-scale crossing argument (Python 3.10+)."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as rep
from math import comb, exp, log, sqrt
from pathlib import Path
from re import findall
from runpy import run_path

LAM, RATIO = F(129, 25), F(4001, 1000)
COST_C, COST_R = F(491, 1000), F(1049, 1000)
SMALL, LARGE = F(1, 100000), 1000
SCALE, TWO = 10**40, 2**48


def source_rows():
    source = Path(__file__).resolve().parents[1] / "physical-affine102" / "check.py"
    a = run_path(str(source))
    rates, Q, coeffs = a["primary"]()
    a["complete"](rates, Q)
    total = sum(v for v in rates.values() if v > 0)
    assert total == F(3103, 315)
    assert total - sum(coeffs) == 4
    threshold = (1 + total*COST_C + COST_R) / LAM
    assert threshold == F(271126, 203175) > F(4, 3)
    print("positive multiplier sum", total, "threshold", threshold, float(threshold))

    # Cover every vertex of the 41 time triples by the same three closure steps.
    shift = a["shift"]
    relative = {a["rate"](k) for k in rates}
    good = {k for k in rep(range(11), 4) if k[-1] - k[0] <= 2}
    needed = {shift(key, 2) for code in rates for key in a["row"]("C"+code)}
    needed |= {shift(key, 2) for key in Q}
    missing = [len(needed-good)]
    for _ in range(3):
        more = set()
        for t in relative:
            for j in range(9):
                s = shift(t, j)
                if s[0] < 0 or s[-1] > 10:
                    continue
                triple = {tuple(sorted(s+(j+i,))) for i in range(3)}
                if len(triple-good) == 1:
                    more |= triple
        good |= more
        missing.append(len(needed-good))
    assert missing[-1] == 0
    print("union of required vertices", len(needed), "missing by step", missing)
    return coeffs


def exp_bounds(y):
    """Integer bounds for SCALE * exp(-y), using only rational operations."""
    assert y >= 0
    if y >= 64:
        return 0, SCALE // 2**64 + 1
    p, q = y.numerator, y.denominator*TWO
    # (1-y/TWO)^TWO <= exp(-y) <= (1+y/TWO)^(-TWO).
    lo = SCALE*(q-p)//q
    hi = SCALE*q//(q+p) + 1
    for _ in range(48):
        lo = lo*lo//SCALE
        hi = hi*hi//SCALE + 1
    return lo, hi


def polynomial_bounds(p, w):
    lo, hi = exp_bounds(w/2)
    left, right = 0, 0
    for j, c in p.items():
        den = SCALE**(j-1)
        a, b = lo**j//den, hi**j//den + 1
        left += c*(a if c >= 0 else b)
        right += c*(b if c >= 0 else a)
    return left/SCALE, right/SCALE


def certify(name, p, cost):
    # p(exp(-w/2)) is positive and has just one maximum at w>0.
    assert sum(p.values()) == sum(i*x for i, x in p.items()) == 0
    assert sum(i*i*x for i, x in p.items()) > 0
    assert sum(map(abs, p.values())) < 18
    d = max(p)-1
    deriv = {j-1: j*x for j, x in p.items()}
    trans = [sum(c*comb(d-j, k-j) for j, c in deriv.items() if j <= k)
             for k in range(d+1)]
    signs = [x > 0 for x in trans if x]
    assert signs[0] and not signs[-1] and signs == sorted(signs, reverse=True)
    # At w=4 both polynomial derivatives are positive, so the peak precedes 4.
    assert polynomial_bounds(deriv, SMALL)[1] < 0
    assert polynomial_bounds(deriv, F(4))[0] > 0

    # All ten sampled arguments are inside (SMALL, LARGE).
    assert RATIO**(-6) > SMALL and RATIO**4 < LARGE
    grid = [F(1)+F(i, 300) for i in range(901)] + [RATIO]
    assert max(b-a for a,b in zip(grid, grid[1:])) <= F(1, 300)
    assert grid[0] == 1 and grid[-1] == RATIO
    steps = [RATIO**j for j in range(-6, 4)]
    minimum = min(sum(polynomial_bounds(p, v*h)[0] for h in steps) for v in grid)
    lower = minimum - F(180, 8*300**2)
    assert lower > cost
    print(name, "one peak, mesh", len(grid), "lower", f"{float(lower):.8f}",
          "certified", cost)


def costs(a):
    curv = {2:F(2), 4:F(-3), 8:F(1)}
    rem = {2:LAM/2, 33:-LAM, 64:LAM/2}
    for j, v in enumerate(a):
        for m, c in curv.items():
            h = (2**j)*m
            rem[h] = rem.get(h, 0) - v*c
    assert rem == {2:F(1141,450), 4:F(-251,105), 8:F(-64,315),
                   16:F(-16,21), 32:F(91,15), 33:-LAM, 64:F(-13,150)}
    certify("C", curv, COST_C)
    certify("R", rem, COST_R)


def empty_windows():
    # Keep one ground state in (11), then exclude two adjacent ranges.
    s = F(7, 100)
    assert (s + s*s/2)**2 > F(2, 400)
    for hi, exponent in ((1, F(24, 100)), (5, F(15))):
        em = F(exp_bounds(F(hi))[0], SCALE)
        term = F(exp_bounds(exponent)[1], SCALE)
        assert em*(1-term)**2/2 > F(1, 400)
    volumes = [F(2*8*32, 2*4*16), F(8*4*32, 2*4*16), F(8*16*16, 2*4*16)]
    assert volumes == [4,8,16]
    # g is multiplied by u_n, while a_{n-1} uses u_{n-1} = u_n/2.
    loss = sum(2*c/3**(2-j) for j, c in enumerate(volumes))
    edge = F(10, 27) - 2*loss*2*s/31
    assert edge == F(526, 20925) > F(1, 50)

    # P has one maximum because d(log P)/dw = -1 + 31/(exp(31*w/2)-1).
    v = F(587, 5000)
    p = {2:F(1, 2), 33:F(-1), 64:F(1, 2)}
    lower = min(polynomial_bounds(p, t)[0] for t in (v, v*RATIO))
    assert lower > F(312, 1000)
    print("empty-window bounds", edge, "and", f"{float(lower):.8f}")


def opposite():
    # Finite rational example with heat weights 1, 1/4, 1/4.
    k = lambda t: 1 + 2*F(1, 4)**t
    # A = W^(1/2)/sqrt(Tr W).  Its even powers and top norm squared are rational.
    tr = lambda m: k(m)/k(1)**m
    norm2 = 1/k(1)
    assert norm2**31/tr(32) == k(1)/k(32)
    for m in (32, 64, 127):
        assert tr(m)**31/tr(32)**m == (k(1)/k(32))**m * k(m)**31
    print("short-circle moment identities pass")


def geometry():
    # (12) and the thermal transfer with k=2 already leave a strict margin.
    zeta = sum(F(1, x*x) for x in (4, 8, 32))
    assert 1-zeta == F(943, 1024)
    assert 1-F(3, 2**2) == F(1, 4)
    gamma = F(1, 10**5)
    q = (2-gamma)/(1-gamma)
    assert q**3 < 2*RATIO
    text = Path(__file__).with_name("README.md").read_text(encoding="utf-8")
    for a, b in ((r"\(",r"\)"), (r"\[",r"\]"), ("{","}")):
        assert text.count(a) == text.count(b)
    assert list(map(int, findall(r"\\tag\{(\d+)\}", text))) == list(range(1, 16))
    print("geometric margins", 1-zeta, F(1, 4), "and 15 display tags")


def sparse_roots():
    # Numerical regression only. Omitted tails in this display are not certificates.
    def fee(w):
        return .5*exp(-w)*(1-exp(-15.5*w))**2
    extra = [1000*sqrt(i)/1024**(1/3) for i in range(1,65)]
    orbit = sum(fee(4.**j) for j in range(-30,6)) + sum(map(fee, extra))
    assert .770 < orbit < .774
    print("single-section countercheck (floating point), orbit", f"{orbit:.9f}")
    for n in (64, 512, 4096):
        def trace(t):
            return (1 + sum(exp(-t*4.**j) for j in range(1-n, 6))
                    + sum(exp(-t*w) for w in extra))
        s, m, l = map(lambda t: log(trace(t)), (1, 16.5, 32))
        j = .5*(s+l)-m
        assert abs(n*j-orbit) < 4/n and 0 < s-l < 4/n
        print("n", n, "n*J", f"{n*j:.9f}", "K*J", f"{trace(1)*j:.9f}")
    assert 99 < 1000/1024**(1/3) < 100


if __name__ == "__main__":
    costs(source_rows())
    empty_windows()
    opposite()
    geometry()
    sparse_roots()
