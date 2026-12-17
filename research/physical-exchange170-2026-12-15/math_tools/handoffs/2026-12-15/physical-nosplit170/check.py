"""Offline finite checks for NS1–97. Standard library only. No Wilson data."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
from math import comb, cos, exp, fsum, isclose, log, pi, prod, sin, sqrt
import os
import subprocess
import sys


def hinge(x, t):
    return max(0, x-t)


def gaussian_bridge():
    # Differentiate the conditional Gaussian path, independent of heat PDE.
    beta = 1.4
    xs, ys = (-1., -.23, .83), (-.52, .37, 1.23)
    a, b, mark = (2, 7, 5), (6, 2, 3), (0, 0, 1)
    paths = [(x, y, a[i]*b[j]*exp(-beta*(x-y)**2/2), j)
             for i, x in enumerate(xs) for j, y in enumerate(ys)]
    norm = fsum(w for _, _, w, _ in paths)
    step = .025
    nodes = [(k*step, exp(-(k*step)**2/2)*step/sqrt(2*pi))
             for k in range(-440, 441)]
    weights = ((1, 1, 1), (0, .28, 1), (.7, 0, .4))
    err = 0.
    for t in (.21, .52, .84):
        scale = sqrt(t*(1-t)/beta)
        slope = (1-2*t)/(2*beta*scale)
        J = [[0., 0.] for _ in ys]
        for x, y, w, j in paths:
            for noise, d in nodes:
                z = (1-t)*x + t*y + noise*scale
                dz = y-x+noise*slope
                m = [a[i]*exp(-beta*(z-u)**2/(2*t)) for i, u in enumerate(xs)]
                ux = sum(m)
                p = sum(r*s for r, s in zip(m, mark))/ux
                v = grad = 0.
                for r, u, s in zip(m, xs, mark):
                    c = beta*r*(s-p)/ux
                    v += c*((z-u)**2/(2*t*t)-(z-u)*dz/t)
                    grad += c*u/t
                J[j][0] += w*d/norm*(-2*beta)*(p+p**3/3)*v
                J[j][1] += w*d/norm*(1+p*p)*grad*grad
        for ext in weights:
            lhs, rhs = [sum(y*line[c] for y, line in zip(ext, J)) for c in (0, 1)]
            assert rhs > 0 and abs(lhs-rhs) < 4.e-11
            err = max(err, abs(lhs-rhs))
    print(f"NS1  path derivatives, nine weighted Gaussian checks, max error {err:.3g}")


def external_hinges():
    # Non-reversible finite layer chain. Outer weights need not be normalized.
    w = ((6, 1, 1), (2, 5, 1), (1, 4, 3))
    paths = [(z, (3, 1, 7)[z[0]] *
              prod(w[u][v] for u, v in zip(z, z[1:])))
             for z in product(range(3), repeat=5)]
    P = [[Q(sum(t for z, t in paths if z[k] == i and z[0] == 0),
            sum(t for z, t in paths if z[k] == i)) for i in range(3)]
         for k in range(5)]
    knots = sorted(set(t for row in P for t in row))
    count = 0
    for e in product(range(3), repeat=3):
        for k in (0, 1, 2):
            # Condition on the two outer layers to form a true joint weight.
            data = [(P[k][z[k]], P[3][z[3]], t*(e[z[4]]+z[3]*e[0]), z[0] == 0)
                    for z, t in paths]
            m = sum(x for _, _, x, _ in data)
            hit = sum(x*i for _, _, x, i in data)
            assert sum(x*a for a, _, x, _ in data) == hit
            assert sum(x*b for _, b, x, _ in data) == hit
            for s in knots:
                cost = sum((hinge(a, s)-hinge(b, s))*x for a, b, x, _ in data)
                assert 0 <= cost <= min(hit*(1-s), (m-hit)*s)
                count += 1
    # Wrong side: replacing the exterior by 1-I and retaining P is invalid.
    wrong = sum(t*(z[0] != 0)*(hinge(P[0][z[0]], Q(1, 20)) -
                 hinge(P[3][z[3]], Q(1, 20))) for z, t in paths)
    assert wrong < 0
    print(f"NS1  {count} exact hinge bounds, inner-weight substitution rejected")


def matmul(A, B):
    cols = list(zip(*B))
    return [[sum(a*b for a, b in zip(row, col)) for col in cols] for row in A]


def trace(A):
    return sum(row[i] for i, row in enumerate(A))


def powers(T, n):
    P = [[[int(i == j) for j in range(len(T))] for i in range(len(T))]]
    for _ in range(n):
        P.append(matmul(P[-1], T))
    return P


def label(x, y, N):
    return x if (y-x) % N <= (N-1)//2 else y


def word_traces():
    N, m = 3, 4
    W = [[1+9*(i == j) for j in range(N)] for i in range(N)]
    P = powers(W, 2*m)
    norm = trace(P[-1])
    mark = [[label(i, j, N) == 0 for j in range(N)] for i in range(N)]
    counts = {b: 0 for b in product((0, 1), repeat=m)}
    for x in product(range(N), repeat=2*m):
        y = x[1:]+x[:1]
        word = tuple(mark[i][j] for i, j in zip(x[::2], y[::2]))
        counts[word] += prod(W[i][j] for i, j in zip(x, y))
    assert sum(counts.values()) == norm
    K = [[[W[i][j]*(mark[i][j] == c) for j in range(N)] for i in range(N)]
         for c in (0, 1)]
    for word, num in counts.items():
        B = P[0]
        for c in word:
            B = matmul(matmul(B, K[c]), W)
        assert trace(B) == num
    for z in (-2, 0, 1, 3):
        Kz = [[a+z*b for a, b in zip(u, v)] for u, v in zip(*K)]
        lhs = trace(powers(matmul(Kz, W), m)[-1])
        assert lhs == sum(z**sum(word)*num for word, num in counts.items())
    assert any(counts[a] != counts[b] for a in counts for b in counts if sum(a) == sum(b))
    # NS2 with a common scale, not normalized separately at each time.
    for n in (1, 2, 3):
        for i, j in product(range(N), repeat=2):
            w, v = Q(P[n][i][j], 9**n), Q(P[8-n][i][j], 9**(8-n))
            B = [Q((i+2*j+n)%7, 7), Q(1, 7)]
            assert sum(B) <= 1
            assert sum((w*b)**2 for b in B) <= 2*w*v*sum(B)+(w-v)**2
    print(f"NS2,7  {N**(2*m)} closed walks, 16 ordered words, four generating functions")


def binomial_network():
    # A permutation-invariant law, with exact radial network solution.
    m, r = 9, 3
    ks = range(r+1, m-r+1)
    mass = [Q((s*s+3) % 11 + 1, 17**s) for s in range(m+1)]
    W = {k: sum(s*comb(m, s)*mass[s] for s in range(1, m+1)
                if abs(s-k) < r) for k in ks}
    B = 1/sum(1/W[k] for k in ks)
    inc = {k: B/W[k] for k in ks}
    assert sum(inc.values()) == 1 and B <= min(W.values())
    robust = sum(s*comb(m, s)*mass[s]*max([Q(0)]+[inc[k]**2 for k in ks
                 if abs(k-s) < r]) for s in range(1, m+1))
    assert robust <= B
    # Each edge receives all word weights in a Hamming ball (NS18).
    balls = sum(comb(m-1, v) for v in range(r))
    gamma = {}
    for s in ks:
        center = (1 << (s-1))-1
        gamma[s] = sum(mass[1+c.bit_count()] for c in range(1 << (m-1))
                       if (c ^ center).bit_count() < r)
    E = 1/sum(1/(s*comb(m, s)*gamma[s]) for s in ks)
    threshold = min(gamma.values())
    exact = sum(s*comb(m, s)*gamma[s]*inc[s]**2 for s in ks)
    assert robust <= exact <= balls*robust
    assert threshold/2**m <= E <= m*2**(m-1)*threshold
    assert E <= exact
    print("NS5,6,18  nine-bit robust cost and exact harmonic network checked")


def bernoulli_errors():
    m, r = 7, 3
    # 0/1 data on the two prescribed Hamming balls, including their boundaries.
    f = [Q(int(b.bit_count() >= m-r)) for b in range(1 << m)]
    x = [Q(z, 11) for z in (1, 2, 7, 0, 11, 5, 9)]
    def weight(b, skip=-1):
        return prod(p if (b >> i)&1 else 1-p for i, p in enumerate(x) if i != skip)
    value = sum(weight(b)*f[b] for b in range(1 << m))
    count = 0
    for h in range(m):
        off = [b for b in range(1 << m) if not (b >> h)&1]
        edge = {b: f[b | (1 << h)]-f[b] for b in off}
        d = sum(weight(b, h)*edge[b] for b in off)
        base = sum(weight(b, h)*f[b] for b in off)
        assert value == base+x[h]*d
        for b in off:
            sq = [(x[i]-((b >> i)&1))**2 for i in range(m) if i != h]
            tail = sum(prod(a) for a in combinations(sq, r))
            radius = max(abs(edge[c]) for c in off if (b ^ c).bit_count() < r)
            assert d*d <= 2*radius**2 + 2*comb(m-1, r)*tail
            count += 1
    for c in (0, 1):
        sq = [(t-c)**2 for t in x]
        assert (value-c)**2 <= comb(m, r)*sum(prod(a) for a in combinations(sq, r))
    print(f"NS15,16  {count} exterior words, repeated mismatch and both plateaus checked")


def finite_model():
    # m=7, r=3, q=5/4. Use rational exp(kappa/L)=1+1/L.
    m, L = 7, 280
    a, i, o = L//(10*m), L//(5*m), 3*L//(10*m)+1
    g = L//m-2*o
    assert 0 < a < i < o and g > 0
    @lru_cache(maxsize=None)
    def u(d):
        return Q((L+1)**d, L**d)-1
    tests = 0
    ratios = []
    layer_cases = early_cases = 0
    for N in (3, 5, 9, 101, 10001, 1000000001):
        F = [N+u(k*L) for k in (1, 2, 3)]
        X = F[0]**2/F[1]
        b = 1+u(L)
        assert F[0]*F[2]-F[1]**2 == (N-1)*b*(b-1)**2
        assert 0 < X*(F[0]*F[2]/F[1]**2-1) < 10
        # NS21: exact Gaussian weight for unequal states after scalar normalization.
        assert (1+u(1)/N)*u(1)/(N+u(1)) == u(1)/N

        @lru_cache(maxsize=None)
        def T(d, x, y):
            return int(x == y)+u(d)/N

        def H(x, y):
            return T(2*a, x, y)*int(label(x, y, N) == 0)

        def row(x):
            if x == 0:
                return 1+Q(N+1, 2*N)*u(2*a)
            return H(x, 0)

        @lru_cache(maxsize=None)
        def P(d, x, y):
            v = u(d-a)/N
            return (H(x, y)+v*(row(x)+row(y))+v*v*(1+u(2*a)))/T(2*d, x, y)

        if N < 10:
            H0 = [[H(x, y) for y in range(N)] for x in range(N)]
            assert all(sum(r) == row(x) for x, r in enumerate(H0))
            assert sum(map(sum, H0)) == 1+u(2*a)
            for d in range(i, o+1):
                M = [[T(d-a, x, y) for y in range(N)] for x in range(N)]
                J = matmul(matmul(M, H0), M)
                assert all(J[x][y] == P(d, x, y)*T(2*d, x, y)
                           for x, y in product(range(N), repeat=2))
        p = P(i, 0, 0)
        alpha = u(o-i)/u(2*o)
        assert p >= 1/T(2*i, 0, 0)
        assert P(i, 1, 1) <= 1-1/T(2*i, 0, 0)
        assert 0 < u(2*o)*u(g)/(N**2*F[0])
        # Representatives of each type: j, loses to j, wins against j.
        inds = sorted({0, 1, (N-1)//2, (N+1)//2, N-1})
        for d in range(i, o):
            assert P(d, 0, 0) >= Q(12, 13)
            for x,y in product(inds,repeat=2):
                if x or y:
                    assert P(d,x,y) <= Q(4, 5)
                early_cases += 1
        runner = max(P(i, x, y) for x, y in product(inds, repeat=2) if x or y)
        assert runner < p and runner <= 1-u(i-a)/u(2*i)
        p_min = P(i, N-1, N-1)
        assert min(P(i, x, y) for x, y in product(inds, repeat=2)) == p_min
        for d in range(i+1, o+1):
            lower = min(P(d, x, y) for x, y in product(inds, repeat=2))
            assert lower >= p_min+(p-p_min)*(u(d-i)/N)**2/T(2*d, 0, 0)
            upper = max(P(d, x, y) for x, y in product(inds, repeat=2))
            miss = (N-1)*(u(d-i)/N)**2/T(2*d, 0, 0)
            assert upper == P(d, 0, 0)
            assert upper <= p-(p-runner)*miss
        if N < 10:
            for k in range(1, N):
                law = {(x, y): T(o-i, 0, x)*T(2*i, x, y)*T(o-i, y, k)/T(2*o, 0, k)
                       for x, y in product(range(N), repeat=2)}
                assert sum(law.values()) == 1
                assert law[0, 0] >= alpha and law[k, k] >= alpha
                avg = sum(w*P(i, x, y) for (x, y), w in law.items())
                assert avg == P(o, 0, k)
                knots = {Q(1, 2), (p+Q(1, 2))/2, p, P(i+1, 0, 0), avg}
                knots.update(P(i, x, y) for x, y in law)
                for t in knots:
                    pos = sum(w*hinge(P(i, x, y), t) for (x, y), w in law.items())
                    neg = sum(w*hinge(t, P(i, x, y)) for (x, y), w in law.items())
                    assert pos-hinge(avg, t) == min(pos, neg)
                    if label(k, 0, N) == k:
                        assert P(i, k, k) == p_min
                        assert pos-hinge(avg, t) >= alpha*min(p-t, t-p_min)
                    if Q(1, 2) <= t <= p:
                        assert pos-hinge(avg, t) >= alpha*min(p-t, t-P(i, k, k))
                    tests += 1
        if N <= 5:
            k = N-1  # k beats label 0.
            def conditional(d):
                return [(P(d, x, y), T(o-d, 0, x)*T(2*d, x, y)*
                         T(o-d, y, k)/T(2*o, 0, k))
                        for x, y in product(range(N), repeat=2)]
            def conditional_hinge(law, t):
                return sum(w*hinge(p, t) for p, w in law)
            for d in range(i, o):
                hi, lo, mid = P(d, 0, 0), P(d, k, k), P(d, 0, k)
                assert lo < mid < hi
                front, back = conditional(d), conditional(d+1)
                assert sum(w for _, w in front) == sum(w for _, w in back) == 1
                assert sum(w*p for p, w in front) == sum(w*p for p, w in back) == P(o, 0, k)
                identical = T(o-1-d, 0, 0)*T(2*d+2, 0, 0)*T(o-1-d, 0, k)/T(2*o, 0, k)
                opposite = T(o-1-d, 0, 0)**2*T(2*d+2, 0, k)/T(2*o, 0, k)
                keep = T(1, 0, 0)**2*T(2*d, 0, 0)/T(2*d+2, 0, 0)
                mixed = T(1, 0, 0)*T(2*d, 0, k)*T(1, k, 0)/T(2*d+2, 0, 0)
                assert mixed >= u(1)*u(2*d)/(N*N*T(2*d+2, 0, 0))
                knots = {p for p, w in front+back}
                knots.update((lo+(hi-lo)/10000000, hi-(hi-lo)/10000000))
                for t in knots:
                    assert lo <= t <= hi
                    loss = conditional_hinge(front, t)-conditional_hinge(back, t)
                    unlike = opposite*u(1)/u(2*d+2)*min(hi-t, t-lo)
                    alike = identical*(min(keep*(hi-t), mixed*hinge(t, mid))+
                                       min(keep*(t-lo), mixed*hinge(mid, t)))
                    assert loss >= unlike+alike
                    layer_cases += 1
        # Take the difference as a rational before converting to binary64.
        s = P((i+o)//2, 0, 0)
        ratios.append(log(float((p-Q(1, 2))/(p-s)))/log(N))
    assert 1 < ratios[-1] < 1.4
    print(f"NS20–25  {tests} exact posterior knots; log-resistance ratios",
          ", ".join(f"{r:.4f}" for r in ratios))
    print(f"NS35–39  {layer_cases} layer knots; identical and unequal outer walls")


    print(f"NS91  {early_cases} exact posterior pairs outside the transition slope")


def circulating_paths():
    # NS26–30: the same off-diagonal switch moving past every possible start.
    count = 0
    for m in (3, 4, 7, 16, 43):
        index = range(m)
        sites = [set() for _ in index]
        a = [Q((5*h+8) % 17, 1000*m) for h in index]
        b = [Q(1) - Q((3*h+6) % 19, 1000*m) for h in index]
        # Use tiny differences on some arms. Other arms must pay for them.
        for h in range(4, m, 5):
            b[h] = a[h]+Q(1, 16*m)
        def f(v):
            # Non-symmetric multilinear combination, including a reverse term.
            return (sum(v)+v[0]*v[1]+1-v[-1])/(len(v)+2)
        gap = f(b)-f(a)
        assert gap > Q(1, 3)
        cost = 0
        for start in index:
            pos = a[:]
            switch = 0
            circuit = 0
            for r in index:
                h = (start+r) % m
                assert not switch & (1 << h)
                assert switch not in sites[h]
                sites[h].add(switch)
                x = pos[:]
                x[h] = Q(0)
                before = f(x)
                x[h] = Q(1)
                d = f(x)-before
                assert abs(d) <= 1
                z = (b[h]-a[h])*d
                old = f(pos)
                pos[h] = b[h]
                assert f(pos)-old == z
                if abs(b[h]-a[h]) >= Q(1, 8*m):
                    circuit += z
                    cost += z*z
                switch |= 1 << h
                count += 1
            assert pos == b and circuit >= gap-Q(1, 8)
        assert cost >= (gap-Q(1, 8))**2
        assert all(len(row) == m for row in sites)
    print(f"NS26–30  {count} exact cyclic switches; lower and upper endpoint margins")


def two_endpoints():
    # NS31–34: independent code slopes but a common physical posterior table.
    n = 0
    for x, y in product(range(8), repeat=2):
        U0, U1, reserve = Q(x, 9), Q(y, 11), Q(1, 32)
        masses = [Q(j, 32) for j in range(2, 31)]
        A = [min(t*U0, (1-t)*U1) + min(t, 1-t)*reserve for t in masses]
        inverse = Q(1)/sum(Q(1)/z for z in A)
        slope = [inverse/z for z in A]
        assert sum(slope) == 1
        assert sum(v*v*w for v, w in zip(slope, A)) == inverse
        length = sum(Q(1)/t for t in masses if t < Q(1, 2))
        both = 1/(1/(U0+reserve)+1/(U1+reserve))
        assert inverse*length <= both
        n += 1
    print(f"NS31–34  {n} exact two-sided slope bounds")


def uplift(a, reserve):
    # Piecewise-linear solution of sum(max(tau-A,0)) = reserve.
    b = sorted(a)
    total = reserve
    for i, cost in enumerate(b, 1):
        total += cost
        tau = total/i
        if i == len(b) or tau <= b[i]:
            break
    assert sum(max(tau-x, 0) for x in b) == reserve
    return [max(x, tau) for x in a]


def layer_profile():
    rows = list(product((Q(0), Q(1, 8), Q(3, 4), Q(1)), repeat=4))
    checks = 0
    for eps in (Q(1, 10**10), Q(1, 16), Q(3)):
        for a in rows:
            B = uplift(a, eps)
            inv = 1/sum(1/x for x in B)
            x = [inv/w for w in B]
            assert sum(x) == 1
            def energy(y):
                return sum(t*u*u for t, u in zip(a, y))+eps*max(y)**2
            assert energy(x) == inv
            assert inv*len(x)**2 <= sum(a)+eps
            for v in (Q(0), Q(1, 8), Q(3, 4)):
                low = [i for i, y in enumerate(a) if y <= v]
                if not low:
                    continue
                w = [Q(int(i in low), len(low)) for i in range(4)]
                assert inv <= energy(w) <= v/len(low)+eps/len(low)**2
                checks += 1
    # The reserve is shared over all layers at a fixed threshold.
    A = [(Q(1, 8), Q(1, 2)), (Q(1, 2), Q(1, 8))]
    eps = Q(1, 8)
    B = [uplift(a, eps) for a in A]
    total = sum(1/w for row in B for w in row)
    slopes = [[1/(v*total) for v in row] for row in B]
    cost = sum(sum(x*t*t for x, t in zip(a, y))+eps*max(y)**2
               for a, y in zip(A, slopes))
    assert sum(map(sum, slopes)) == 1 and cost == 1/total
    wrong_cost = sum(sum((x+eps)*t*t for x, t in zip(a, y))
                     for a, y in zip(A, slopes))
    assert wrong_cost > cost
    print(f"NS40–47  {checks} exact threshold allocations, duplicate reserve rejected")


def endpoint_caps():
    low, high = Q(1, 256), Q(1, 4)
    length = log(float(high/low))

    def H(z):
        if z <= low:
            return float(z/low-z/high)/length
        if z < high:
            return (log(float(z/low))+1-float(z/high))/length
        return 1.

    # Simpson rule in log(s), split at the only kink.
    def integrate(z):
        if not z:
            return 0.
        lo, hi = log(float(low)), log(float(high))
        t0 = min(hi, max(lo, log(float(z))))
        step = (hi-t0)/480
        terms = [float(z)*exp(-(t0+i*step))*(1 if i in (0, 480)
                 else 4 if i%2 else 2) for i in range(481)]
        return (t0-lo+fsum(terms)*step/3)/length

    points = [Q(i, 512) for i in range(513)]
    for z in points:
        val = H(z)
        cap = log(float(max(low, min(high, z))/low))/length
        assert -1.e-14 <= val-cap <= 1/length+1.e-14
        assert abs(val-integrate(z)) < 1.e-10
    count = 0
    for x, y in product(points[::8], repeat=2):
        for z in (Q(1, 7), Q(4, 5)):
            avg = z*x+(1-z)*y
            assert H(avg)+1.e-13 >= z*H(x)+(1-float(z))*H(y)
            s = Q(1, 32)
            assert hinge(x, 1-s)-hinge(y, 1-s) == min(1-y, s)-min(1-x, s)
            if H(y)-H(x) >= .6:
                ratio = exp(.3*length)
                assert float(x)*ratio <= float(y)+1.e-14
                assert float(x)*ratio <= float(high)+1.e-14
                assert float(y)+1.e-14 >= float(low)*ratio
            count += 1
    print(f"NS48–53  {count} clipped endpoint comparisons; 513 separate integral checks")


def interface_checks():
    checked = 0
    for coords in product(range(10), repeat=4):
        if sum(coords) > 9:
            continue
        x = [s/9 for s in coords]
        def angle(v):
            return (pi/2)*min(1., max(0., 12*(v-2/3)))
        s = [cos(angle(max(x)))]+[sin(angle(v)) for v in x]
        assert sum(v > 1.e-12 for v in s) <= 2
        assert abs(sum(v*v for v in s)-1) < 1.e-14
        if sum(coords) == 0:
            assert s[0] == 1
        for j in range(4):
            if coords[j] >= 7:
                assert abs(s[j+1]-1) < 1.e-14
        checked += 1
    for n in (9, 81, 729):
        X = Q(n)
        mass = [Q(1, n)]*n
        # Finite distribution with a rare, faster group.
        fee = [Q(1, n) for _ in range(n)]
        for d in (1, 3, 9):
            threshold = Q(d, n)
            hot = [j for j, f in enumerate(fee) if f >= threshold]
            assert len(hot)*threshold <= sum(fee)
        for step in (0, 1, 2, 10, 100):
            for d in (Q(1, 16), Q(2, 7), Q(1, 2)):
                assert float((1-d)**step) >= exp(-2*float(d)*step)-1.e-15
                assert 1-(1-d)**step <= step*d
        assert sum(mass) == 1 and X*mass[0] == 1
    print(f"NS54–59  {checked} unit-vector platforms and finite spectral scalar bounds")


def controls():
    # Free Dirichlet covariance, two-frequency slope, and different limits.
    for L in (8, 16, 32, 256):
        Green = sum(Q(t*(n-t), 2) for n in (L//4, 3*L//4) for t in range(1, n))
        assert Green/L**3 == Q(7, 192)-Q(1, 12*L*L)
    for power in (10, 16, 24):
        L = 2**power
        assert 4*sin(pi/L)**2*log(L) < .001
    for t in (0., .1, 1.):
        x, y = .3*exp(-2*t), .7*exp(-4*t)
        a = x+y
        da, dda = -2*x-4*y, 4*x+16*y
        assert isclose(-.5*(dda/a-(da/a)**2), -2*x*y/a**2, abs_tol=2.e-15)
        assert x*y > 0
    assert (Q(2**2, 3))**3 == Q(64, 27)
    assert (1+Q(1, 2))*(1+Q(1, 8)) > (1+Q(1, 4))**2
    print("Controls  Gaussian covariance, bare-beta contrast, flux ratio, strict Cauchy")


def endpoint_circle():
    # NS60: exact lower contribution of two constant subevents at each
    # outer pair. No large floating matrix: rank-one heat kernels suffice.
    m, L, N = 21, 840, 10**40+1
    a, i, o = L//(10*m), L//(5*m), 3*L//(10*m)+1
    gap = L//m-2*o
    @lru_cache(maxsize=None)
    def u(d):
        return Q((L+1)**d, L**d)-1
    X = (N+u(L))**2/(N+u(2*L))
    assert 50**20 < X < 30000**10
    # Consequently s1<1/50 and s0>1/30000 in NS51.
    minimum = Q(1)
    count = 0
    for v in range(i, o):
        assert u(2*v)*30000/N < Q(1, 10**30)
        for w in range(v+1, o+1):
            margin = u(w-a)/u(2*w)
            assert margin > Q(1, 50)
            outside = u(2*w)*u(gap)/(N*N*(N+u(L)))
            prob = u(w-v)/u(2*w)
            # One endpoint deficit is at most 10^-30; use 1/2 for the drop.
            lower = N*X*(N-1)*outside*prob/2
            assert lower > Q(1, 10**7)
            minimum = min(minimum, lower)
            count += 2
    print(f"NS60  {count} two-sign wall checks, N-scaled lower bound {float(minimum):.6g}")



def local_box():
    m = 21
    eta, c = Q(1, 8*m), Q(43, 44)
    assert 22*c == m+Q(1, 2) and m*(1+2*eta) == m+Q(1, 4)
    for n in (32, 42, 50, 60):
        for offset in range(0, 8*m, 8):
            L = 2**n + offset
            a, w = L//(10*m), 1
            while 64*w <= L//(4096*m):
                w *= 64
            o = a+12+w
            centers = [(2*h*L+m)//(2*m) for h in range(m)]
            centers += [L+t for t in centers]
            assert L < 64*4096*m*w
            for h in range(m):
                assert centers[h+3]-centers[h] > 2*(L//16+o+128)
                assert centers[h+1]-centers[h] > 2*(2*(w//4096)+o)
    cases = 0
    for old in range(m+1):
        for touched in range(4):
            for touched_ones in range(touched+1):
                if not 0 <= old-touched_ones <= m-touched:
                    continue
                for new_ones in range(touched+1):
                    now = old-touched_ones+new_ones
                    if (old >= 11) != (now >= 11):
                        assert 7 <= old <= 15 or 7 <= now <= 15
                    for extra in range(-4, 5):
                        if not 4 <= old <= 17:
                            assert (now+extra >= 11) == (old >= 11)
                        if not touched and not 7 <= old <= 15:
                            assert (now+extra >= 11) == (old >= 11)
                        cases += 1
    for n in range(21):
        if any(n+extra == 10 for extra in range(-4, 5)):
            assert 7 <= n+1 <= 15
    for z in [0., 1.] + [exp(x/20) for x in range(-500, 501)]:
        phi = z*z*2*log(z)-z*z+1 if z else 1.
        assert phi <= 8*(1+log(max(1., z)))*(z-1)**2+1e-13
    print(f"NS61–71  84 circular grids, {cases} changes of votes, 1003 entropy checks")


def posterior_loss():
    # NS73–78. These posterior pairs are exact finite distributions.
    # Hinge integrations here are analytic, evaluated in binary64.
    eps, b = 1/64, 1/4
    l = log((eps+b)/eps)-b/(eps+b)
    assert l > 1
    def a(p):
        z = 1-p
        if z >= b:
            return 0.
        return (log((eps+b)/(eps+z))-(b-z)/(eps+b))/l
    def da(p):
        return max(0., 1/(eps+1-p)-1/(eps+b))/l
    def truncated(p, s0):
        z = 1-p
        if z <= s0:
            return z/s0-z/b
        if z >= b:
            return log(b/s0)
        return log(z/s0)+1-z/b
    grid = [i/64 for i in range(65)]
    assert abs(a(1)-1)<1e-13
    assert all(-1e-14 <= a(x) <= x+1e-14 for x in grid)
    breg = tails = 0
    for x, y in product(grid, repeat=2):
        div = a(x)-a(y)-da(y)*(x-y)
        assert (a(x)-a(y))**2 <= 6*div+1e-12
        breg += 1
    for x, y in combinations(grid[::2], 2):
        for p in (.125, .5, .875):
            mean = p*x+(1-p)*y
            loss = p*a(x)+(1-p)*a(y)-a(mean)
            sq = p*a(x)**2+(1-p)*a(y)**2-a(mean)**2
            assert -1e-12 <= sq <= 8*loss+1e-12
            for s0 in (1/1024, 1/128, 1/32):
                raw = truncated(mean,s0)-p*truncated(x,s0)-(1-p)*truncated(y,s0)
                assert -1e-12 <= l*loss <= raw+(s0/eps)**2/2+1e-12
                tails += 1
    # NS80. Cubical mesh including ties, flat zero and multiple peaks.
    def winner(v):
        def zeta(x):
            return min(1., max(0., 2*x-.5))
        return tuple(zeta(x-max(v[:i]+v[i+1:])) for i,x in enumerate(v))
    mesh = list(product([0., .25, .5, .75, 1.], repeat=3))
    outputs = {x:winner(x) for x in mesh}
    winners = 0
    for x, y in combinations(mesh, 2):
        assert sum(outputs[x]) <= 1 and sum(outputs[y]) <= 1
        norm = max(abs(xi-yi) for xi,yi in zip(x,y))
        assert sum((xi-yi)**2 for xi,yi in zip(outputs[x], outputs[y])) <= 32*norm**2
        winners += 1
    print(f"NS72–81  {breg} Bregman, {tails} posterior losses, {winners} winner pairs")



def clock_segments():
    widths = [(Q(1, 2), Q(1, 2)), (Q(1, 1024), Q(1023,1024)),
              (Q(1, 8), Q(1, 4), Q(5, 8))]
    def solve(s, masses, reserve):
        order = sorted(zip(s, masses), key=lambda pair:pair[1]/pair[0])
        num, den = reserve, Q(0)
        for width, mass in order:
            if den and num/den <= mass/width:
                break
            num += mass
            den += width
        tau = num/den
        b = [max(tau*w,a) for w,a in zip(s,masses)]
        assert sum(b)-sum(masses) == reserve
        opt = 1/sum(w*w/z for w,z in zip(s,b))
        v = [opt*w/z for w,z in zip(s,b)]
        assert sum(w*x for w,x in zip(s,v)) == 1
        assert sum(a*x*x for a,x in zip(masses,v))+reserve*max(v)**2 == opt
        return opt
    count = 0
    for s0 in widths:
        s = s0*2
        for dens in product((Q(0), Q(1,8), Q(1)),repeat=len(s)):
            masses = [w*v for w,v in zip(s,dens)]
            reserve = Q(1, 256)
            opt = solve(s,masses,reserve)
            k = len(s0)
            coarse = solve([Q(1),Q(1)], [sum(masses[:k]),sum(masses[k:])], reserve)
            refined = solve([w/2 for w in s for _ in (0,1)],
                            [a/2 for a in masses for _ in (0,1)],reserve)
            assert refined == opt <= coarse
            count += 1
    theta = Q(1, 1024)
    assert 1-2*theta-Q(2,8) >= Q(1,2)
    assert Q(4,5)+Q(1,100)<Q(17,20)<Q(9,10)<Q(12,13)-Q(1,100)
    assert 1/(128*theta) == 8 and 1/(2*theta) == 512
    grids = 0
    for m,N in product((3,21,1000,1000000), (3, 9, 101, 10**9+1)):
        L = 10*m**3
        tail = 4*N*Q(2,N*L)**8
        assert 4*m*N**3*Q(2,N*L)**512 < Q(1,100)
        assert tail < Q(1, 100) and N*(m*tail)**2 < Q(1,N)
        grids += 1
    print(f"NS82–94  {count} width-weighted optima and refinements, {grids} exact tail bounds")



def transfer_clock():
    # Exact rational exponential step, kappa = L*q*log(1+1/(L*q)).
    N, m, L, q = 5, 3, 60, 4
    a, i, o = L//(10*m)*q, L//(5*m)*q, (3*L//(10*m)+1)*q
    @lru_cache(None)
    def u(s):
        return Q(L*q+1, L*q)**s-1
    @lru_cache(None)
    def tr(s,x,y):
        return int(x == y)+u(s)/N
    def posterior(s,x,y):
        return sum(tr(s-a,x,p)*tr(2*a,p,z)*tr(s-a,z,y)
                   for p,z in product(range(N),repeat=2)
                   if label(p,z,N)==0)/tr(2*s,x,y)
    P = {(s,x,y):posterior(s,x,y) for s,x,y in product(range(i,o+1),range(N),range(N))}
    checks = 0
    for k in range(1,N):
        def mass(s,x,y):
            return tr(o-s,0,x)*tr(2*s,x,y)*tr(o-s,y,k)/tr(2*o,0,k)
        for s in range(i,o+1):
            assert sum(mass(s,x,y) for x,y in product(range(N),repeat=2)) == 1
        for t in [Q(w,10) for w in range(1,10)]:
            H = {s:sum(mass(s,x,y)*hinge(P[s,x,y],t)
                       for x,y in product(range(N),repeat=2)) for s in range(i,o+1)}
            for d in range(i,o,q):
                losses = [H[s]-H[s+1] for s in range(d,d+q)]
                assert sum(losses)==H[d]-H[d+q]
                assert min(losses)>=u(1)*min(t,1-t)/(2*u(2*o))
                checks += q
    print(f"NS95–97  {checks} exact fractional transfers, common endpoints, loss lower bounds")


def lean():
    here = Path(__file__).resolve().parent
    root = here.parents[3]/"VerifiedCore"
    version = (root/"lean-toolchain").read_text().strip()
    libs = sorted((root/".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs or version != "leanprover/lean4:v4.32.0":
        raise RuntimeError("Lean 4.32 and the existing Mathlib cache are required.")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    cmd = ["elan", "run", version, "lean", "-j2", "-DwarningAsError=true",
           str(here/"Audit.lean")]
    p = subprocess.run(cmd, env=env, text=True, stdout=subprocess.PIPE)
    print(p.stdout, end="")
    p.check_returncode()
    assert "sorryAx" not in p.stdout and p.stdout.count("depends on axioms:") == 22


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    gaussian_bridge()
    external_hinges()
    word_traces()
    binomial_network()
    bernoulli_errors()
    finite_model()
    circulating_paths()
    two_endpoints()
    layer_profile()
    endpoint_caps()
    interface_checks()
    controls()
    endpoint_circle()
    local_box()
    posterior_loss()
    clock_segments()
    transfer_clock()
    if "--lean" in sys.argv:
        lean()
