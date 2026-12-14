"""第 108 轮复核。只用标准库及整数、有理数，不写入文件。"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, gcd, lcm
from pathlib import Path
import re


def matrix_product(left, right):
    return tuple(tuple(sum(a*b for a, b in zip(row, col)) for col in zip(*right))
                 for row in left)


def geometry():
    """从原周期乘整矩阵，核对负分子、合数及两条旁观缝。"""
    changes = incorrect = 0
    t, x, y, z = F(5, 3), F(7, 2), F(8, 5), F(13, 4)
    for q in range(2, 24):
        for a in range(-q+1, q):
            if gcd(a, q) != 1:
                continue
            inv = pow(a, -1, q)
            k = (a*inv-1)//q
            assert q*k-a*inv == -1
            for b, c in [(0, 1), (1, 0), (2-q, -1), (3, 5)]:
                old = ((t, 0, 0, 0), (a*x/q, x, 0, 0),
                       (b*y/q, 0, y, 0), (c*z/q, 0, 0, z))
                basis = ((inv, q, 0, 0), (-k, -a, 0, 0),
                         (0, -b, 1, 0), (0, -c, 0, 1))
                new = matrix_product(old, basis)
                assert new == ((inv*t, q*t, 0, 0), (x/q, 0, 0, 0),
                               (inv*b*y/q, 0, y, 0), (inv*c*z/q, 0, 0, z))
                for h in [1, q//2, -1, -q-2]:
                    g = a*h % q
                    assert (inv*g-h) % q == 0
                    assert (inv*b*g-b*h) % q == 0
                    incorrect += (b*g-b*h) % q != 0
                changes += 1
            if all(q % d for d in range(2, q)):
                for h in (1, -1, q-1):
                    assert len({u*h % q for u in range(1, q)}) == q-1
    # If q is composite the disjointness need not survive a nonprimitive h.
    assert (1*3) % 6 == (5*3) % 6 and 1 != 5
    assert incorrect > 0
    return changes, incorrect


def matched():
    """两种符号的全频率公式，以及原稿的全部素数分子。"""
    signed = original = 0
    for b, q0, sign in product(range(2, 42), [7, 18, 113], [-1, 1]):
        q = b*q0-sign
        L = F(5*q, 13)
        xi = sign*L/q
        assert gcd(q0, q) == 1 and (q0*sign*b) % q == 1
        assert F(q0, q) == F(1, b)+F(sign, b*q)
        assert abs(F(sign*b, q)-F(sign, q0)) == F(1, q*q0)
        assert abs(b*L/q-L/q0) == L/(q*q0)
        for h, m in product([-2, -1, 3], [-213, -1, 0, 1, 59]):
            d = abs(h)
            assert (q0*b*h-sign*h) % q == 0
            assert F(m*q0, q)-F(m % (b*d), b)-xi*m/(b*L) == d*(m//(b*d))
            assert F(b*d, 1)/(b*L) == d/L
            assert (d/L)/(b*d) == 1/(b*L)
            signed += 1
    for p in (2, 3, 5, 7, 11, 13, 17, 19):
        for k, q0 in product(range(1, p), (3, 11, 2003)):
            q = p*q0+(-pow(k, -1, p)) % p
            a = (k*q+1)//p
            assert pow(a, -1, q) == p
            assert F(a, q) == F(k, p)+F(1, p*q)
            assert abs(F(p, q)-F(1, q0)) < F(p, q*q0)
            original += 1
    return signed, original


def trim(poly):
    while len(poly) > 1 and not poly[-1]:
        poly.pop()
    return poly


def divide(poly, monic):
    """系数按次数从低到高。"""
    assert monic[-1] == 1 and len(monic) > 1
    rest = trim(list(poly))
    quotient = [0]*max(1, len(rest)-len(monic)+1)
    while len(rest) >= len(monic):
        start = len(rest)-len(monic)
        coeff = rest[-1]
        quotient[start] = coeff
        for j, value in enumerate(monic):
            rest[start+j] -= coeff*value
        trim(rest)
    return trim(quotient), rest


@lru_cache(None)
def cyclotomic(n):
    poly = [-1]+[0]*(n-1)+[1]
    for j in range(1, n):
        if n % j == 0:
            poly, rest = divide(poly, cyclotomic(j))
            assert rest == [0]
    return tuple(poly)


@lru_cache(None)
def sigma(n):
    return sum(F(1, j) for j in range(1, n+1) if n % j == 0)


def multiplicities():
    """在 Q[z]/Phi_b 直接核验 (11)。仅在 z^b=1 中比较会误判。"""
    valid = wrong_scale = composite = 0
    for b, d in product(range(2, 33), range(1, 26)):
        base = sum(sigma(gcd(r, d)) for r in range(d))
        coeff = [sum(sigma(gcd(j+b*r, b*d)) for r in range(d))
                 for j in range(b)]
        _, rest = divide(coeff, cyclotomic(b))
        assert rest == [base/b]
        wrong_scale += rest != [base]
        valid += 1
        composite += any(b % j == 0 for j in range(2, b))
        if b & (b-1) == 0:
            assert coeff[0]-coeff[b//2] == base/b
            assert all(coeff[j] == coeff[j+b//2] for j in range(1, b//2))
        if all(b % j for j in range(2, b)):
            assert b*coeff[0]-sum(coeff) == (b-1)*base/b
    assert wrong_scale == valid and composite > 0
    for n in range(1, 1001):
        b = 1 << n.bit_length()
        assert F(n, b).denominator > 1
    return valid, wrong_scale, composite


def aliases():
    """核对节点至多计一次、尾部截断和弱收敛反例。"""
    cases = 0
    for L, d, hsgn in product([5, 13], [1, 2, 3], [-1, 1]):
        h = d*hsgn
        D, R = 2, 9
        q = next(q for q in range(R*L+1, 2*R*L)
                 if all(q % x for x in range(2, q)))
        for r in range(d):
            nodes = [m for m in range(-D*L-d, D*L+1)
                     if m % d == r and m < D*L and m+d > -D*L]
            assert len({m % q for m in nodes}) == len(nodes)
            extra = set()
            for m, a, b in product(nodes, range(-2, 3), range(-2, 3)):
                if a == b == 0:
                    continue
                k, g = m+a*q, h+b*q
                assert 2*max(abs(k), abs(g)) >= R*L
                assert (k, g) not in extra
                extra.add((k, g))
                cases += 1
    for N in [2, 16, 80, 1000]:
        values = [F(k % 2) for k in range(N)]
        assert sum(values)/N == F(1, 2)
        assert sum(abs(x-F(1, 2)) for x in values)/N == F(1, 2)
    return cases


def delta(f, x, step, degree):
    return sum((-1)**(degree-j)*comb(degree, j)*f(x+j*step)
               for j in range(degree+1))


def diagonal():
    chirps = nodes = differences = 0
    for q in range(3, 61):
        L = F(7*q, 11)
        T = L/q
        for w in (F(0), F(1, 24), F(1, 8), F(1, 4)):
            time, shift = T*(1+w), -T*w
            u, v = time+shift, shift-time
            V = L-q*v
            assert u == T and L-q*u == 0
            assert V == 2*L*(1+w) and 2*time*L == T*V
            assert v/V == 1/(2*q*(1+w))-F(1, q)
            assert 1/(1+w)**3 >= F(64, 125)
            chirps += 1
        for v, ell in product((F(1), F(13, 9), F(2)), (-1, 0, 1)):
            t = v*L/(q+ell)
            s = v*(1-F(ell, q))
            x = s*L
            shift = -x*ell/(q*q-ell*ell)
            u = t+shift
            h = shift-t
            assert x-(q+ell)*u == 0
            assert x-(q+ell)*h == 2*v*L
            assert h/(2*v*L) == -F(1, 2*q)
            assert t*x == u*v*L
            assert t == s*T/(1-F(ell*ell, q*q))
            assert u/(v*T) == F(q-ell, q+ell)
            nodes += 1
    for y in [F(1, 2), F(1), F(2), F(11, 3)]:
        assert 2*y-3*y*y+y**4 == y*(y-1)**2*(y+2)
        if y >= 2:
            assert y*(y-1)**2*(y+2) >= y**4/4
    for Q in range(8, 100):
        def f(x):
            return F(1, x*x-1)
        def second(x):
            return F(2*(3*x*x+1), (x*x-1)**3)
        for H in [1, Q//8, Q//4]:
            assert second(Q+2*H)*H**2 <= delta(f, Q, H, 2) <= second(Q)*H**2
            assert delta(f, Q, H, 4) >= F(120*H**4, (Q+4*H)**6)
            differences += 1
    for Q in [8, 16, 32, 64]:
        fake = lcm(*(q*q-1 for q in range(Q, 2*Q+1)))
        assert fake > Q**5 and all(fake % (q*q-1) == 0 for q in range(Q, 2*Q+1))
    assert 3+F(9, 32) < 4 and 7-F(64, 16) == 3
    return chirps, nodes, differences


def pressures():
    """(P2) 的三角矩阵同时满足连续倍率复合律。"""
    def transfer(r):
        c = 1/r**2
        return ((r*r, 0, 0), (2*(r*r-1), 1, 0),
                (3*r*r*(1-c)**2, 3*(1-c), c))
    scales = [F(1), F(5, 4), F(3, 2), F(2), F(7, 2), F(16), F(64)]
    for r, s in product(scales, repeat=2):
        assert matrix_product(transfer(r), transfer(s)) == transfer(r*s)
        c = 1/r**2
        for k in range(1, 4):
            via_p3 = []
            for j in range(1, 4):
                coeff = sum(c**sum(mask)*(1-c)**(k-sum(mask))
                            for mask in product((0, 1), repeat=k) if sum(mask) == j)
                via_p3.append(r**4*coeff)
            assert tuple(via_p3) == transfer(r)[k-1]
    # p=0, q=b=1: the q coefficient cannot be divided by r^2 in this calculation.
    assert matrix_product(transfer(F(2)), ((0,), (1,), (1,)))[1] == (1,)
    return len(scales)**2


def contraction():
    for a in [F(x, 64) for x in range(4*64, 16*64+1)]:
        n = 2*a*a+a-3
        assert 41*(a-3)-n == 2*((a-4)*(16-a)+4) > 0
        assert F(5, 16)-(a*a+a)/a**3 == (5*a+4)*(a-4)/(16*a*a) >= 0
        assert (2*a*a+(a*a+a)/a**3)/n+F(1, 200) <= F(99, 100)
        assert 6/(a**3*n)+1/(200*a**3) <= F(99, 20000)
    assert (512+F(272, 256))/525+F(1, 100) <= F(99, 100)
    assert F(6, 256*525)+F(1, 25600) <= F(99, 10000)
    return 12*64+1


def cube():
    tau = F(1, 16)
    first = (F(11, 10)-tau)/(1-tau)
    second = (F(11, 5)-tau)/(1-tau)
    assert first == F(83, 75) and second == F(57, 25)
    assert first**3 < F(3, 2) and second*first**2 < 3
    assert F(1, 3)*F(1, 2)+F(2, 3)*F(1, 4) == F(1, 3)
    assert F(3, 2)**2*4/F(1, 2)**3 == 72
    assert 2*3**3 == 54 and 2*3**2 == 18
    cases = 0
    for a, b, c in product(range(1, 7), repeat=3):
        roots = [F(1), F(a, 7), F(b, 7), F(c, 7)]
        p1, p2, p3 = [sum(z**power for z in roots) for power in (2, 4, 6)]
        k = p1/p2
        heat = [z*z/p1 for z in roots]
        r, s = sum(x*x for x in heat), sum(x**3 for x in heat)
        X, Q = 1/r, (s-r*r)/r**3
        y = [x/r for x in heat]
        assert sum(y) == sum(x*x for x in y) == X
        assert sum(x*(1-x)**2 for x in y) == Q == X*(p1*p3/p2**2-1)
        assert k*(k-1)**2 <= Q <= X*(k-1)
        assert max(heat)/r == k
        assert X*(k-1)**2 == (max(heat)-r)**2/r**3
        # Earlier layer, with B = exp((a - 8c)/4).
        B = F(a+b, c+1)
        K = [sum(z**power for z in roots) for power in (2, 3, 4)]
        Z = [val*B**j for j, val in enumerate(K, 2)]
        assert K[0]-2*B*K[1]+B**2*K[2] == (Z[0]-2*Z[1]+Z[2])/B**2
        # H_t' from an exact logarithmic derivative of z_i.
        velocities = [F(-1), F(3), F(-2), F(4)]
        def slope(power):
            weights = [z**power for z in roots]
            return power*sum(v*w for v, w in zip(velocities, weights))/sum(weights)
        for t in [F(3, 2), F(2)]:
            ct = slope(int(2*t))/t-slope(2)
            assert (t*slope(2)-slope(int(2*t)))/(t-1) == -t*ct/(t-1)
        for m in (2, 3, 7):
            u, v = F(a, b), F(c, b)
            assert (1+m*u*v*v)**3 <= (1+m**3*u**3)*(1+v**3)**2
        cases += 1
    for m in [1, 3, 8, 1024, 10**8]:
        A, B, C = m+F(1, 2), m+F(1, 4), m+F(1, 8)
        X, k = A*A/B, A/B
        Q = X*(A*C/B**2-1)
        assert k-1 == F(1, 4*m+1) and X == F((2*m+1)**2, 4*m+1)
        assert F(1, 8) <= Q <= F(1, 8)+F(1, 8*m)
        assert X*(k-1)**2 <= F(1, 8*m)
    return cases


def action():
    """四次平滑、同圆平方误差和稍长时长估计，不抽样连续谱。"""
    clipped = profiles = signed = 0
    for j in range(129):
        root = F(j, 16)
        y = root**2
        if y <= 1:
            value = 6*y**2-8*y**3+3*y**4
            derivative = 12*y-24*y**2+12*y**3
            assert derivative == 12*y*(1-y)**2
            assert value-2*y+y*y == y*(1-y)**2*(3*y-2)
            assert derivative*y <= 48*y*(1-root)**2
        else:
            value = F(1)
            assert value-2*y+y*y == (1-y)**2
        assert 0 <= value <= 3*y
        assert abs(value-2*y+y*y) <= 8*y*(1-root)**2
        clipped += 1
    # Counts make sum(y) = sum(y^2). Fourth powers keep every time rational.
    for a, b, n in product((F(6, 5), F(3, 2), F(3), F(7)),
                           (F(1, 2), F(3, 4), F(9, 10)), (0, 5, 10**12)):
        p, q = a**4, b**4
        m, k = q*(1-q), p*(p-1)
        multiple = lcm(m.denominator, k.denominator)
        counts = [int(m*multiple), int(k*multiple), n]
        roots = [a, b, F(1)]

        def power(exponent):
            return sum(c*root**exponent for c, root in zip(counts, roots))

        X = power(4)
        assert X == power(8)
        delta1 = 1-power(6)**2/X**2
        U = X*delta1
        assert 0 <= delta1 <= power(12)/X-1
        assert power(16)/X**2 <= 16/X+64*delta1**2
        for j in (4, 6, 8):
            s1, s2, s3 = power(j), power(2*j), power(3*j//2)
            xs, ds = s1*s1/s2, 1-s3*s3/(s1*s2)
            assert xs <= X and 0 <= ds < 1
            x_twice = s2*s2/power(4*j)
            assert x_twice <= xs and x_twice <= X*X/power(16)
            assert 1/x_twice <= 16/xs+64*ds**2
            assert ds/xs == (s1*s2-s3**2)/s1**3
            assert ds/xs <= (s1-2*s3+s2)/s1**2
            if delta1 < F(1, 32):
                assert s1 >= 3*X/16
                assert s2 <= 64*(X+max(U, U*U))
            profiles += 1

        probs = [m0*y**4/X for m0, y in zip(counts, roots)]
        mean = sum(x*y for x, y in zip(probs, roots))
        psi = [y-mean for y in roots]
        assert sum(x*y for x, y in zip(probs, psi)) == 0
        eta, v = F(2, 5), F(7, 4)
        for j, scale in ((6, F(3, 2)), (8, F(1))):
            ratio = [root**(j-4)*X/power(j)-1 for root in roots]
            norm = sum(mu*e**2 for mu, e in zip(probs, ratio))
            assert norm == X*power(2*j-4)/power(j)**2-1
            if j == 6:
                assert norm == delta1/(1-delta1)
            cross = sum(mu*e*g for mu, e, g in zip(probs, ratio, psi))
            sq = sum(mu*g**2 for mu, g in zip(probs, psi))
            residual = sum(mu*(e-scale*g/v)**2 for mu, e, g in zip(probs, ratio, psi))
            assert v*(residual-eta*norm) == v*(1-eta)*norm-2*scale*cross+scale**2*sq/v
            signed += 1
    for m in [2, 4, 16, 1024, 10**6]:
        def heat(twice_s):
            return 1+F(m)**(5-twice_s)
        xs = [heat(2*s)**2/heat(4*s) for s in (1, 2, 3)]
        ds = 1-heat(3)**2/(heat(2)*heat(4))
        assert ds == F(m*(m-1)**2, (1+m**3)*(1+m))
        assert 1/xs[1] <= 16/xs[0]+64*ds**2
        assert 1/xs[1] >= F(1, 4*m*m)
        if m >= 1024:
            assert 1/xs[2] > 16/xs[0]+64*ds**2
    return clipped, profiles, signed


def summation():
    """(I3) 的有限分部求和，含不单调权与反向符号对照。"""
    count = negative_only_fails = 0
    for steps in product((-3, 1, 2), repeat=4):
        cumulative = [0]
        for d in steps:
            cumulative.append(cumulative[-1]+d)
        rise = [max(cumulative[i:])-v for i, v in enumerate(cumulative)]
        for weight in product((1, 2, 4), repeat=4):
            lhs = sum(a*b for a, b in zip(steps, weight))
            diff = [weight[j]-weight[j-1] for j in range(1, 4)]
            initial = weight[0]*rise[0]
            positive = sum(max(v, 0)*r for v, r in zip(diff, rise[1:]))
            negative = sum(max(-v, 0)*r for v, r in zip(diff, rise[1:]))
            assert lhs <= initial+positive
            negative_only_fails += lhs > initial+negative
            count += 1
    assert negative_only_fails > 0
    return count, negative_only_fails


def finite_powers():
    """(S5) 直接按各根读数，再从全部偶次迹独立重建。"""
    cases = 0
    low, poly = [1], [-1, 2]  # T_0(2y-1), T_1(2y-1)
    for n in range(1, 13):
        shifted = poly.copy()
        shifted[0] -= 1
        coeffs = [0]*(len(shifted)*2-1)
        for j, a in enumerate(shifted):
            for k, b in enumerate(shifted):
                coeffs[j+k] += a*b
        assert len(coeffs) == 2*n+1 and sum(coeffs) == 0
        for raw in [[1], [2, 2], [3, 2, 1], [19, 7, 4, 1], [3]*31+[1]]:
            probs = [F(m, sum(raw)) for m in raw]
            r = sum(p*p for p in probs)
            even = [sum(p**j for p in probs) for j in range(1, 2*n+2)]
            from_traces = sum(c*even[j]/r**j for j, c in enumerate(coeffs))
            direct = 0
            for p in probs:
                x = 2*p/r-1
                prev, curr = F(1), x
                for _ in range(1, n):
                    prev, curr = curr, 2*x*curr-prev
                if p <= r:
                    assert -1 <= curr <= 1
                else:
                    assert curr >= x > 1
                direct += p*(curr-1)**2
            assert from_traces == direct >= 0
            assert (direct == 0) == (len(set(raw)) == 1)
            cases += 1
        nxt = [0]*(len(poly)+1)
        for j, c in enumerate(poly):
            nxt[j] -= 2*c
            nxt[j+1] += 4*c
        for j, c in enumerate(low):
            nxt[j] -= c
        low, poly = poly, nxt
    return cases


def documents():
    base = Path(__file__).resolve().parent
    links = 0
    formulae = set()
    for filename in ["README.md", "CUSP.md", "DIAGONAL.md", "PRESSURE.md",
                     "CUBE.md", "ACTION.md", "INTERVAL.md"]:
        source = (base/filename).read_text(encoding="utf-8")
        for left, right in [(r"\[", r"\]"), (r"\(", r"\)")]:
            assert source.count(left) == source.count(right), filename
        for link in re.findall(r"\]\(([^)]+\.(?:md|py))\)", source):
            assert (base/link).is_file(), link
            links += 1
        for tag in re.findall(r"\\tag\{([^}]+)\}", source):
            assert tag not in formulae, tag
            formulae.add(tag)
    return len(formulae), links


if __name__ == "__main__":
    assert __debug__, "复算不能以 -O 关闭断言"
    print("integer basis / incorrect spectator", *geometry())
    print("signed / original matches", *matched())
    print("cyclotomic / wrong scale / composite", *multiplicities())
    print("aliases", aliases())
    print("chirps / cuts / differences", *diagonal())
    print("pressure compositions", pressures())
    print("contraction parameters", contraction())
    print("cube spectra", cube())
    print("clipped / profiles / signed squares", *action())
    print("summation / reversed failures", *summation())
    print("finite power reconstructions", finite_powers())
    print("formulae / local links", *documents())
    print("all exact checks passed")
