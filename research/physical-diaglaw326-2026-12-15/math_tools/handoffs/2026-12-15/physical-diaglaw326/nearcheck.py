"""Finite identities used in Near, Lift and Joint. Run python3 -IB nearcheck.py."""
from cmath import exp
from collections import Counter
from fractions import Fraction as F
from math import comb, factorial, gcd, isqrt, lcm, pi, prod
from pathlib import Path
from random import Random
import re

checks = Counter()
rng = Random(471)


def phase(t):
    return exp(2j * pi * (t % 1))


def centered(n, p):
    return (n + p // 2) % p - p // 2


def interp(xs, x):
    return [prod(F(x - v, u - v) for v in xs if u != v) for u in xs]


def near_product(x, hd, mod, residue):
    target = F(x, hd)
    f = lambda y: isqrt(y.numerator // y.denominator)
    b0, c0 = 1, residue * pow(hd, -1, mod) % mod
    s = f(4 * target)
    s += s * s < 4 * target
    s += (b0 + c0 - s) % mod
    assert s * s >= 4 * target and (s - mod) ** 2 < 4 * target
    b = (s + f(s * s - 4 * target)) // 2
    b += b * (s - b) > target
    b += (b0 - b) % mod
    c = s - b
    assert 0 < c <= b and b * c <= target
    assert b - mod < F(s, 2) or (b - mod) * (c + mod) > target
    n = hd * b * c
    assert n % mod == residue % mod and n <= x
    checks['factored_orders'] += 1
    return n, b, c


def geometry():
    # Y is a perfect 64th power to make the exponents 11/32, 3/8, 33/64 exact.
    for root in (10**9, 10**12):
        Y, step, K = root**64, root**24, root**33
        B = 10
        P1 = factorial(B) + 1
        P2 = P1 + factorial(B)
        H = P1 * P2
        assert gcd(P1, P2) == 1
        for q in range(2, B + 1):
            D = root**8 + (1 - root**8) % q
            assert gcd(D * H, q) == 1
            for p in range(1, q):
                if gcd(p, q) != 1:
                    continue
                for x, z in ((F(Y-1, Y), F(0)), (F(1), F(3, 11)),
                             (F(Y+2, Y), F(11, 5))):
                    start = Y / (q * (x + z))
                    arr = []
                    for i in range(4):
                        j, b, c = near_product(start - i*step, H*D, q, -pow(p, -1, q))
                        assert 0 <= start - i*step - j < step // 3
                        assert 2*K < j // H
                        assert lcm(j // P1, j // P2) == j
                        ll = (p*j+1) // q
                        assert q*ll-p*j == 1 and gcd(q, j) == 1
                        U, V, P = F(Y, j), 2*j*x, x*Y
                        assert U*V == 2*P and U >= q*(x+z)
                        zj = F(Y, q*j) - x
                        theta = F(p, q) + zj/Y
                        arr.append(zj)
                        assert theta == F(ll, j) - x/Y
                        beta = U/V - F(q, j)
                        assert (q*(x+Y*theta) - p*Y, q*(Y*theta-x) - p*Y) == (U, V*beta)
                        assert (-j*(x+Y*theta) + ll*Y, -j*(Y*theta-x) + ll*Y) == (0, V)
                        M0 = F(j, q)
                        assert U/V-1/M0 == beta
                        assert (U-j*x/M0)/(M0*U) == q*q*zj/Y
                        assert (j*x/M0, M0*U) == (q*x, F(Y, q))
                        checks['J8'] += 1
                        w = []
                        for l in range(1, 5):
                            M, bp, cp = near_product(M0 + l*step, H*D, q, 1)
                            assert 0 <= M0 + l*step - M < step // 3
                            middle = H*D*b*cp
                            assert gcd(j, middle) >= H*D*b > 2*K
                            assert gcd(M, middle) >= H*D*cp > 2*K
                            assert 2*K < min(j, middle, M) // H
                            X, S = j*x/M, M*U
                            BM, angle = U/V - F(1, M), (U-X)/S
                            assert X*S == P and X > F(3, 2)
                            assert ((U-V*BM)/2, (U+V*BM)/2) == (X, U-X)
                            assert (-V/2+M*X, V/2+M*(U-X)) == (0, S)
                            assert S*angle + X == U
                            for xi in (F(3, M), F(M-1, M)):
                                assert (M*xi).denominator == 1
                            w.append(M)
                            checks['J9_and_bridge'] += 1
                        if p == 1 and i == 0:
                            for vals, t in ((w, M0),):
                                alpha = interp(vals, t)
                                assert sum(map(abs, alpha)) <= 100
                                for power in range(len(vals)):
                                    assert sum(a*v**power for a,v in zip(alpha, vals)) == t**power
                                    checks['M_polynomial'] += 1
                    if p == 1:
                        alpha = interp(arr, z)
                        assert sum(map(abs, alpha)) <= 100
                        for power in range(len(arr)):
                            assert sum(a*v**power for a,v in zip(alpha, arr)) == z**power
                            checks['z_polynomial'] += 1


def moment_and_projection():
    for s in range(1, 13):
        coeff = [(-1 if r%2 else 1)*comb(2*s, s+r) for r in range(-s,s+1)]
        assert sum(coeff) == 0
        for power in range(2*s):
            assert sum(c*r**power for c,r in zip(coeff, range(-s,s+1))) == 0
            checks['difference_polynomial'] += 1
        for e in range(-5, 6):
            # Evaluate (1-X)^s (1-X^-1)^s in positive rational X.
            X = F(2)**e
            assert sum(c*X**r for c,r in zip(coeff, range(-s,s+1))) == (1-X)**s*(1-1/X)**s
            checks['Laurent_identity'] += 1
    for u in (F(199, 100), F(2), F(17, 5), F(71, 6)):
        for m in (11, 17, 257):
            for l in (1,2,5,11,14):
                v = l*m*u
                for r in range(-5, 6):
                    assert (-v/2+l*m*u/2, v/2+l*m*u/2, l*m*F(r,m)) == (0,v,l*r)
                    assert F(u, 2*v) == F(1, 2*l*m)
                    checks['J5'] += 1
    # Fractional-power interpolation with square rational nodes, including collisions.
    for count in range(1, 9):
        for trial in range(12):
            nodes = [F(1 + idx, 10**(trial%5 + 1)) for idx in range(count)]
            nodes.append(nodes[-1])
            weights = [rng.randrange(-20, 21) for _ in nodes]
            pow_idx = 2*(count+4)+1
            xs = sorted(set(t*t for t in nodes))
            series = [F(0)] * len(xs)
            for i, a in enumerate(xs):
                path = [F(1)]
                for b in xs:
                    if a == b:
                        continue
                    path = [(v-b*w)/(a-b) for v,w in zip([F(0)]+path, path+[F(0)])]
                y = next(t for t in nodes if t*t == a)**(pow_idx-2)
                series = [c+y*v for c,v in zip(series,path)]
            exact = sum(w*v**pow_idx for v,w in zip(nodes, weights))
            samples = [sum(w*v**(2*j) for v,w in zip(nodes,weights)) for j in range(1,len(xs)+1)]
            assert exact == sum(x*y for x,y in zip(series,samples))
            checks['J4_to_J5'] += 1
    for n in (7*5*13, 11*13*17, 5*23*29):
        p1,p2,m = ((7,5,13) if n==455 else (11,13,17) if n==2431 else (5,23,29))
        K = (m-1)//2
        for a in range(n):
            l1, l2 = centered(a, n//p1), centered(a, n//p2)
            if max(abs(l1), abs(l2)) <= K:
                assert l1 == l2 == centered(a, n)
            checks['J3_CRT'] += 1
    for n1, bridge, n2 in ((5*7*11, 5*7*17, 5*13*17), (5*13*31, 5*13*11, 5*7*11)):
        K = min(gcd(n1,bridge), gcd(n2,bridge))//2 - 1
        for t in range(lcm(n1,bridge,n2)):
            marks = [centered(t, n) for n in (n1,bridge,n2)]
            if max(map(abs, marks)) <= K:
                assert len(set(marks)) == 1
            checks['J7_restriction'] += 1


def group_checks():
    # Sample real conjugate pairs. Character zero absorbs an arbitrary formal platform.
    for d in range(2, 8):
        j = 3*d
        K = (j-1)//2
        groups = [(a,b) for a in range(j) for b in range(j)]
        modes = [(rng.randrange(j), rng.randrange(j), rng.randrange(1,50), rng.randrange(1,20))
                 for _ in range(25)]
        beta, bp = F(1,13), F(1,13) + F(1,j*j)
        def coefs(t):
            out = dict.fromkeys(groups, 0j)
            for a,b,k,w in modes:
                for sign in (1,-1):
                    out[(sign*a%j,sign*b%j)] += w*phase(sign*k*t)
            return out
        c1, c2 = coefs(beta), coefs(bp)
        loss = sum(2*w*(1-phase(k*(beta-bp)).real) for _,_,k,w in modes)
        mass = sum(2*w for a,b,k,w in modes if (a,b)!=(0,0))
        delta = sum(abs(c1[g]-c2[g]) for g in groups if g!=(0,0))
        assert delta <= (2*mass*loss)**0.5+1e-8
        avg = sum(2*w for _,_,_,w in modes) - c2[(0,0)].real
        assert avg >= mass-1e-8
        checks['N5'] += 1
        coeff = {}
        for i in range(j//d):
            for h in range(j//d):
                sec = {(a,b):0j for a in range(d) for b in range(d)}
                for a,b in groups:
                    sec[(a%d,b%d)] += c2[(a,b)]*phase(F(a*i+b*h,j))
                coeff[(i,h)] = sec
        val = 0
        for a,b in groups:
            x = sum(tab[a%d,b%d]*phase(-F(a*i+b*h,j)) for (i,h),tab in coeff.items())/len(coeff)
            assert abs(x-c2[(a,b)]) <= 1e-8
            if max(abs(centered(a,j)),abs(centered(b,j)))<=K:
                val += abs(x)
            checks['N10_two_axes'] += 1
        assert val <= (1+2*K/d)**2*sum(sum(map(abs, tab.values())) for tab in coeff.values())/len(coeff)+1e-8


def links():
    folder = Path(__file__).resolve().parent
    for name in ('Joint.md','Near.md','Lift.md'):
        data = (folder/name).read_text(encoding='utf8')
        for target in re.findall(r'\]\(([^)]+\.md)\)', data):
            assert (folder/target).is_file(), target
            checks['local_sources'] += 1
        for a,b in (('\\[','\\]'),('\\(','\\)'),('\\begin{','\\end{')):
            assert data.count(a) == data.count(b), (name,a,b)

if __name__ == '__main__':
    geometry()
    moment_and_projection()
    group_checks()
    links()
    for title, rows in checks.items():
        print(f'{title} {rows}')
    print('passed', sum(checks.values()))
