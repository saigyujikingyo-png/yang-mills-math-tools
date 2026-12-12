"""Certified thermal thresholds and independent finite-spectrum checks."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from fractions import Fraction
from itertools import product
from math import comb, log, exp, floor

from mpmath import iv
import numpy as np

iv.dps = 70
D = iv.mpf


SOURCE = {
    "YM/Lattice/Scale.lean":
        "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1",
    "YM/Wilson/Law.lean":
        "8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c",
    "YM/Gauge/MatrixGroup.lean":
        "6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8",
}
ROOT = Path(__file__).resolve().parent


def check_text(standalone):
    numbers = []
    targets = set()
    for name in sorted(ROOT.glob("*.md")):
        text = name.read_text()
        numbers += [int(s) for s in re.findall(r"\\tag\{([0-9]+)\}", text)]
        for lhs, rhs in ((r"\(", r"\)"), (r"\[", r"\]"), ("{", "}"),
                         (r"\begin{split}", r"\end{split}")):
            assert text.count(lhs) == text.count(rhs), (name, lhs, rhs)
        for ref in re.findall(r"\[[^\]\n]+\]\(([^()\n]+)\)", text):
            if ref.startswith(("https://", "http://")):
                continue
            if standalone and ref.startswith("../"):
                continue
            target = ROOT / ref.split("#")[0]
            assert target.is_file(), (name, target)
            targets.add(target)
    assert sorted(numbers) == list(range(1636, 1712)), sorted(numbers)
    print("equations", len(numbers), "local links", len(targets))




def U(q, r, K=1):
    return q*iv.log(1+r/K)-iv.log(1+r**q/K)


def slope(q, r, K=1):
    return q*K*r*(1-r**(q-1))/((K+r)*(K+r**q))


def cost(q, r, K=1):
    return (q*(iv.log(1+r/K)-r**q*iv.log(r)/(K+r**q))
            / slope(q, r, K))


def odds(p, K=1):
    return K*(1-p)/(p+iv.sqrt((K+1)*p-K))


def threshold():
    q = D(7)/4
    for K, low, high, p in [(1, '3.88865', '3.88866', '.93765'),
                            (4, '3.86415', '3.86416', '.98350'),
                            (9, '3.85944', '3.85946', '.99259'),
                            (16, '3.85778', '3.85780', '.99582')]:
        for x, sign in [(D(low), -1), (D(high), 1)]:
            assert sign*(x-3*cost(q, iv.exp(-x), K)) > 0
        z = -2*iv.log(odds(D(p), K))/q
        assert z > D(high)
        assert iv.exp(-z) < D(1)/16
    print('change of moment: four sufficient thresholds certified')


def side():
    q = D(7)/4
    a, b = D('3.8629'), D('3.889')
    v = a
    for i in range(31, -1, -1):
        t = D(128+3*(i+1))/(128+3*i)
        w = (v+(t-1)*3*cost(q, iv.exp(-v)))/t
        assert w > v
        v = w
    assert v < D('3.87794')
    assert -2*iv.log(odds(D('.93710')))/q > D('3.87801')
    r = iv.exp(-a)
    A1, A = D('.03908117052'), D('.07608012080')
    assert U(q*q, r) < U(q, A1)
    assert U(q*q, A1) < U(q, A)
    t = D(4)/5
    L = iv.exp((iv.log(1+iv.exp(-t*b))-t*iv.log(1+iv.exp(-b)))/q)-1
    power = (q*q-1)/(q*t-1)
    assert abs(power-D(165)/32) < D('1e-64')
    B = A*(L/A)**power
    H = iv.log(1+B)-B*iv.log(B)/(1+B)
    assert L > D('.01576') and B > D('.00002274') and H > D('.0002658')
    c = 3*cost(q, r)-3*q*H/slope(q, r)
    assert c < D('3.8620')
    assert 50*a-49*D('3.8623') > b
    assert 3*cost(q, iv.exp(-b)) < D('3.8885')
    assert (b-D('3.8886'))/100 > D('3.999999999e-6')
    print('strict side correction: 0.93710, prehistory and infinite tail certified')


def denominator(p, alpha, b, first_only):
    s, c = -iv.log(p), D(0)
    for j in range(1, 4):
        assert s > 0 and s < iv.log(2)
        c1 = iv.log(alpha**(b**j)+(1-alpha)**(b**j))
        if first_only and j > 1:
            c1 = c*b
        s = U(2*b, odds(iv.exp(-s)))+2*(c1-b*c)
        c = c1
    assert s > 0 and s < iv.log(2)
    return iv.exp(-U(D(2), odds(iv.exp(-s))**b))


def signed():
    for p, alpha, b, low, first_low, first_high in [
            ('.920', '.9865', 6, '.9416', '.930', '.932'),
            ('.900', '.9700', 7, '.9506', '.933', '.934')]:
        args = D(p), D(alpha), D(b)/5
        assert denominator(*args, False) > D(low)
        assert D(first_low) < denominator(*args, True) < D(first_high)
    n = 15
    r = Fraction(1, 300*n*n)
    p = ((1+r*r)/(1+r)**2)**(12*n*n)
    alpha = (1+((1-r)/(1+r))**(4*n*n))/2
    assert p > Fraction(923, 1000) and alpha < Fraction(9869, 10000)
    assert denominator(D('.923'), D('.9869'), D(6)/5, False) > D('.93765')
    for p, j in [('.93710', '.03082'), ('.98350', '.00821'),
                 ('.99259', '.00369'), ('.99582', '.00208')]:
        p = D(p)
        excess = iv.exp(D(j))-1
        assert excess < (1-p)*(2*p-1)/(2*p*p)
        assert excess < 1/iv.sqrt(5)-D(2)/5
    print('three denominators, independent layers and affine thresholds certified')


def shape_ratio():
    # s,w are the two upper-comparison variables of (1705).
    tests = [
        (1, '.700', '.003', 144, '.93793'),
        (1, '.750', '.024', 140, '.93797'),
        (1, '.800', '.038', 134, '.93897'),
        (1, '.850', '.049', 129, '.93808'),
        (1, '.900', '.057', 121, '.93774'),
        (4, '.920', '.004', 142, '.98520'),
        (4, '.940', '.009', 136, '.98463'),
        (4, '.950', '.011', 132, '.98432'),
        (9, '.960', '.001', 143, '.99332'),
        (9, '.970', '.003', 138, '.99395'),
    ]
    for K, p, d, b0, target in tests:
        b = D(b0)/100
        s = -iv.log(D(p))
        w = s-D(d)
        for _ in range(3):
            assert s > 0 and s < iv.log(D(K+1)/K)
            assert w > 0 and w < iv.log(D(K+1)/K)
            old = s-w
            r = odds(iv.exp(-s), K)
            price = 2*U(b, odds(iv.exp(-w), K), K)
            w = b*w-price
            s = U(2*b, r, K)-price
            assert abs(s-w-b*old-U(b, r**2, K)) < D('1e-60')
        assert s > 0 and s < iv.log(D(K+1)/K)
        out = iv.exp(-U(2, odds(iv.exp(-s), K)**b, K))
        assert out > D(target)
    assert iv.exp(D('.046'))-1 < 1/iv.sqrt(5)-D(2)/5
    print('same-volume comparisons: ten certified input pairs')


def extremum(q, s, K):
    m = max(K, floor(K*exp(s/(q-1))))
    lo, hi = 0., 1.
    for _ in range(58):
        r = (lo+hi)/2
        z = q*log((m+r)/K)-log((m+r**q)/K)
        if z < s:
            lo = r
        else:
            hi = r
    return m, (lo+hi)/2


def envelope():
    rng = np.random.default_rng(83)
    switches = 0
    for K in [1, 4, 9]:
        for case in range(180):
            w = rng.random((5, 86))**(1+case % 35)
            w[0, :K] = 1
            w[:, K:] *= rng.random((5, 1))
            t = 1+rng.random()
            q = rng.choice([1.4, 1.75, 2., 3., 4.5])
            b = 1+rng.random()*6

            def F(d):
                return log(np.max(np.sum(w**(d*t), axis=1))/K)

            def ent(d):
                return q*F(d)-F(q*d)

            s = ent(1)
            m, r = extremum(q, s, K)
            switches += int(np.argmax((w**t).sum(axis=1)) !=
                            np.argmax((w**(q*t)).sum(axis=1)))
            for d in [.8, (1+q)/2, q+1.1, b*q]:
                bound = d*log((m+r)/K)-log((m+r**d)/K)
                gap = d*F(1)-F(d)-bound
                assert (gap if 1 < d < q else -gap) > -1e-9
            upper = q*log((m+r**b)/K)-log((m+r**(b*q))/K)
            assert ent(b) <= upper+1e-9
    assert switches > 10
    print('finite-spectrum envelope checks; changes of maximizing branch', switches)


def group_checks():
    # In crossed-pair coordinates x=(e,m), the bilinear form pairs e with m'.
    P = np.array([[(-1)**(((x//2)*(y % 2)+(x % 2)*(y//2)) % 2)
                   for y in range(4)] for x in range(4)], dtype=int)
    count, orbits = 0, set()
    for masks in product([1, 2, 3], repeat=3):
        vectors = [np.array([int(x in (0, y)) for x in range(4)], dtype=int)
                   for y in masks]
        assert all(np.array_equal(P @ v, 2*v) for v in vectors)
        orbits.add(tuple(sorted(masks)))
        count += 1
    assert count == 27 and len(orbits) == 10
    # Check all subsets with four elements in a plane, including the origin.
    from itertools import combinations
    valid = []
    for rest in combinations(range(1, 16), 3):
        f = np.zeros((4, 4), dtype=int)
        f.flat[[0, *rest]] = 1
        h = P @ f @ P.T
        if np.min(h) < 0 or np.max(h % 4) > 0:
            continue
        support = set([0, *rest])
        assert all(u ^ v in support for u in support for v in support)
        valid.append(f)
    assert len(valid) == 35
    # Four-axis, crossed transform and exact cube rule for cyclic centers.
    for k in (2, 3, 4, 5):
        a = np.arange(k)
        B = np.exp(2j*np.pi*np.outer(a, a)/k)
        # z(e,m) is a sum of two line indicators and a self-dual pair.
        z = np.zeros((k, k))
        z[0, :] += 11
        z[:, 0] += 13
        z[0, 0] += 1
        z += 1/k
        y = (B.conj() @ z.T @ B)/k
        assert np.allclose(y, z, atol=3e-12)
        # z_cube=product z has the magnetic plane (m_i=0) rule (1689).
        left = z[1:, 0].sum()*z.sum()**2/(k*k)
        right = z[1:, 0].sum()*z[0, 0]**2
        assert abs(left-right) < 5e-10
    print('integer sectors: 27 choices, 10 orbits, 35 plane subgroups, cube rule')


def graph_checks():
    # Dyck enumeration without constructing the large finite Cayley group.
    for R in range(4, 10):
        for degree in (3, 13, 100003):
            v = {0: 1}
            for _ in range(2*R):
                nxt = {}
                for h, count in v.items():
                    nxt[h+1] = nxt.get(h+1, 0)+count*(degree-int(h > 0))
                    if h:
                        nxt[h-1] = nxt.get(h-1, 0)+count
                v = nxt
            catalan = comb(2*R, R)//(R+1)
            assert (degree-1)**R*catalan <= v[0] <= degree**R*catalan
            assert Fraction(degree*(degree-1)**(R-1), v[0]) >= Fraction(1, (2**(R-1))*catalan)
    print('Dyck walk counts and common first-branch event certified')
def main():
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("--source-root", type=Path)
    parser.add_argument("--standalone", action="store_true")
    args = parser.parse_args()
    check_text(args.standalone)
    if args.source_root:
        for name,expected in SOURCE.items():
            actual = sha256((args.source_root/name).read_bytes()).hexdigest()
            assert actual==expected, (name,actual)
        print("checked OpenAI-YM source files",len(SOURCE))

    threshold()
    side()
    signed()
    shape_ratio()
    envelope()
    group_checks()
    graph_checks()


if __name__ == "__main__":
    main()
