"""Exact checks for the physical shear handoff.  Run with python3 -B.

The default checks use only the standard library.  Add --numeric to compare
independent real quadratures using SciPy and mpmath.  No extraction data are read.
"""

import argparse
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial, prod


def mul(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def add(*mats):
    return [[sum(vals) for vals in zip(*rows)] for rows in zip(*mats)]


def scaled(a, matrix):
    return [[a * x for x in row] for row in matrix]


def diag(*d):
    return [[v if i == j else F(0) for i in range(len(d))] for j, v in enumerate(d)]


def tr(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def atanh_log2_bounds(n):
    lo = sum(F(2, (2 * k + 1) * 3 ** (2 * k + 1)) for k in range(n))
    return lo, lo + F(2, (2 * n + 1) * 3 ** (2 * n + 1)) * F(9, 8)


def atan_bounds(d, n=22):
    terms = [F((-1) ** k, (2 * k + 1) * d ** (2 * k + 1)) for k in range(n + 1)]
    return sorted([sum(terms), sum(terms[:-1])])


def pi_bounds():
    xlo, xhi = atan_bounds(5)
    ylo, yhi = atan_bounds(239)
    return 16 * xlo - 4 * yhi, 16 * xhi - 4 * ylo


def angular_and_lift():
    # 3D rotational moments, A=diag(1,-1,0).
    eaa = F(2, 3)
    ea2 = 2 * F(1, 5) - 2 * F(1, 15)
    assert ea2 == F(4, 15)
    # 2 tr(A R A R) - (2/3) tr(A R)^2 for R=I+q nn^T.
    assert [4, 4 * eaa, F(4, 3) * ea2] == [4, F(8, 3), F(16, 45)]
    assert ea2 / 9 == F(4, 135)
    assert ea2 * factorial(5) / 4 == 8
    # D = 2x d/dx in basis x^k (1-x)^(5/2-k), through two derivatives.
    D = [[0, 0, 0], [-5, 2, 0], [0, -3, 4]]
    I = diag(1, 1, 1)
    P = add(I, scaled(-3, D), scaled(F(3, 4), mul(D, D)))
    BPt = scaled(F(3, 4), mul(D, add(D, scaled(-2, I))))
    h = [[1], [0], [0]]
    assert scaled(F(16, 45), mul(P, h)) == [[F(16, 45)], [F(8, 3)], [4]]
    assert scaled(F(16, 45), mul(BPt, h)) == [[0], [0], [4]]
    assert scaled(F(4, 135), mul(BPt, h)) == [[0], [0], [F(1, 3)]]
    # Elementary symmetric polynomials in lambda_minus, lambda_plus.
    s, p = F(4), F(4, 3)
    assert s / p == 3 and 1 / p == F(3, 4)
    assert (2 - F(0)) ** 2 - 4 * F(2, 3) == p
    a_plus_b, ab = s / 2, p / 4
    assert ab / (3 * (1 + a_plus_b + ab)) == F(1, 30)
    for z in map(F, range(1, 15)):
        q = (p + s * z / 2) / (z * z + s * z + p)
        assert q / (1 - q) == F(2, 3) / z + F(4, 3) / (z + 2)
        assert (1 - q) * (1 + 3 * z + F(3, 4) * z**2) == F(3, 4) * z * (z + 2)
        if z == 2:
            assert 1 - q == F(3, 5)
    beta = F(2, 3) - F(2, 5)
    assert beta == F(4, 15)
    assert F(factorial(5), 4) * beta / 2 == 4
    assert factorial(5) * beta == 32
    assert F(8 + 88 + 76, 45) < 4
    t = F(1, 10)
    assert -32 * t * t + 68 * t**4 < 0
    assert sum(F(5**j, factorial(j)) for j in range(6)) > 64
    print("lift: UV 3/5, trace density 1/30, Mellin witness negative at 1/10 and positive at 5")


def permutation_characters():
    # Independent multiplicity calculation by characters over all 384 signed permutations.
    labels = list(combinations(range(4), 2))
    faces = list(combinations_with_replacement(range(6), 2))
    assert len(faces) == 21
    mult = low = count = 0
    for p in permutations(range(4)):
        chi_u = sum(i == p[i] for i in range(4)) - 1
        for signs in product((-1, 1), repeat=4):
            action = []
            for i, j in labels:
                pair = p[i], p[j]
                sign = signs[i] * signs[j] * (1 if p[i] < p[j] else -1)
                action.append((labels.index(tuple(sorted(pair))), sign))
            chi = 1
            for i, j in faces:
                a, c = action[i]
                b, d = action[j]
                if sorted([a, b]) == [i, j]:
                    chi += c * d
            count += 1
            mult += chi * chi_u
            low += chi_u
    assert (count, low, mult) == (384, 0, 384)
    print("signed-coordinate action: orders <4 multiplicity 0, order 4 multiplicity 1")


def tensor_flux():
    # Independent differentiation of the two monomials in TRACE (20).
    axis = range(4)
    P = [[F(3 + i * j - 2 * (i + j), 7) for i in axis] for j in axis]
    Q = [[F(1 + i * j + (i - j) ** 2, 5) for i in axis] for j in axis]
    z = [F(k, 5) for k in (-3, 1, 4, 2)]
    def mv(matrix, v):
        return [sum(a * b for a, b in zip(row, v)) for row in matrix]
    pz, qz = mv(P, z), mv(Q, z)
    qpz, pqz = mv(Q, pz), mv(P, qz)
    zqz = sum(a * b for a, b in zip(z, qz))
    for i, l in product(axis, repeat=2):
        divx = sum(P[a][b] * Q[l][k] *
                   ((a == i) * z[b] * z[k] + z[i] * (a == b) * z[k]
                    + z[i] * z[b] * (a == k))
                   for a, b, k in product(axis, repeat=3))
        divy = sum(P[a][l] * Q[j][k] *
                   ((a == i) * z[j] * z[k] + z[i] * (a == j) * z[k]
                    + z[i] * z[j] * (a == k))
                   for a, j, k in product(axis, repeat=3))
        assert divx == pz[i] * qz[l] + z[i] * tr(P) * qz[l] + z[i] * qpz[l]
        assert divy == P[i][l] * zqz + 2 * z[i] * pqz[l]
        angle = sum((i == j) * Q[j][l] - Q[i][l] + (i == l) * Q[j][j] -
                    (j == l) * Q[j][i] for j in axis)
        assert angle == -4 * Q[i][l] + (i == l) * tr(Q)
        flux = sum((z[i] * pz[j] - z[j] * pz[i]) * Q[j][l] for j in axis)
        assert flux == z[i] * qpz[l] - pz[i] * qz[l]
    # Canonical massless scalar.  Degree-4 quadrature via the 24-cell.
    A, I = diag(0, 1, -1, 0), diag(1, 1, 1, 1)
    Jd = scaled(-1, A)
    far = diag(-3, 1, 1, 1)
    C = 2 * tr(mul(mul(Jd, far), mul(Jd, far)))
    moments = []
    for i, j in combinations(axis, 2):
        for s, t in product((-1, 1), repeat=2):
            n = [0] * 4
            n[i], n[j] = s, t
            moments.append([[F(a * b, 2) for a in n] for b in n])
    assert len(moments) == 24
    for i, j, k, l in product(axis, repeat=4):
        expected = F((i == j) * (k == l) + (i == k) * (j == l) + (i == l) * (j == k), 24)
        assert sum(N[i][j] * N[k][l] for N in moments) / 24 == expected
    R = B = F(0)
    for N in moments:
        near = add(I, scaled(-4, N))
        Pnn = add(scaled(F(1, 2), I), scaled(-1, N))
        Qbn = scaled(F(1, 2), add(scaled(tr(mul(A, N)), I),
                                    scaled(-1, mul(A, N)), scaled(-1, mul(N, A))))
        def wick(left, middle):
            return 8 * tr(mul(mul(left, near), mul(mul(middle, far), mul(Jd, far))))
        R += wick(Pnn, Jd) / 24
        B += wick(I, Qbn) / 24
    assert (C, R, B) == (4, 12, -4)
    assert R == 4 * C + B
    print(f"angular flux: R/C={R/C}, B/C={B/C}, canonical trace integral/C={-2*B/C}")


def mass_kernel():
    # Integral equality (36), coefficient of z^(j+3/2), forty exact terms.
    beta = F(2, 3)
    b = F(3, 16)
    lhs = F(1, 8)
    for j in range(40):
        assert b * beta == lhs
        beta *= F(2 * j + 2, 2 * j + 5)
        b *= -F((2 * j + 3) * (2 * j + 5), 4 * (j + 1) * (j + 3))
        lhs *= -F(2 * j + 3, 2 * j + 6)
    # M(6)/pi by the half-integer gamma recursion.
    coeff = F(2) * F(3, 4) * F(15, 8) / (factorial(1) * factorial(2))
    assert coeff == F(45, 32)
    derivative_c = (F(8, 3) + F(46, 15) - 1 - F(3, 2)) / 2
    assert derivative_c == F(97, 60)
    pi_l, pi_h = pi_bounds()
    log_l, log_h = atanh_log2_bounds(24)
    v_lo, v_hi = 24 - (coeff * pi_h)**2, 24 - (coeff * pi_l)**2
    d_lo = 10 - 2 * (coeff * pi_h)**2 * (derivative_c - 2 * log_l)
    d_hi = 10 - 2 * (coeff * pi_l)**2 * (derivative_c - 2 * log_h)
    assert F("4.48247176542") < v_lo <= v_hi < F("4.48247176543") < F(9, 2)
    assert F("1.00740404405") < d_lo <= d_hi < F("1.00740404406")
    assert F(2 * 6 - 3, (6 - 1) * (6 - 2)) == F(9, 20) < F(1, 2)
    assert v_hi - F(15, 4) < F(3, 4)
    ell_lo, ell_hi = (v_lo-4)/4, (v_hi-4)/4
    assert 0 < ell_lo <= ell_hi < F(1,8)
    assert F("0.8923") < 1/(1+ell_hi) <= 1/(1+ell_lo) < F("0.8925")
    for beta in (F(1,12),F(2,25),F(4,49)):
        g = 9*beta-beta**2
        d6 = F(3,4)-g-beta**2
        d2 = F(3,4)-F(1,4)-F(1,4)
        assert (d2-d6+(F(1,2)+beta)*(F(1,2)-beta))/4 == (g-F(1,4))/4
    for p in (F(6),F(7),F(100)):
        cost = (p-1)+F(3,4)+(p-1)/8+F(2,5)*(2*p-8)
        assert 2*p-4-cost == F(1,40)+F(3,40)*(p-6)
    assert F(319,40) < 8
    print(f"mass: V(6)={float(v_lo):.12f}, V'(6)={float(d_lo):.12f}, g6(0)={float(v_lo-F(15,4)):.12f}")
    print(f"cumulative: negative credit={float(4/v_lo):.12f}, endpoint cost 319/40 < 8")


def chords_and_rows():
    def curve(t):
        return t**-8 + t**-6
    for j in range(60):
        t = F(2**j)
        assert curve(t)**2 * curve(4*t) > 64 * curve(2*t)**3
    assert F(3, 4)**3 == F(27, 64)
    # Dyadic second differences of a test decay lacking a positive exponent.
    d = [F(j + 2, j + 1) for j in range(60)]
    a = [2*d[j] - d[j+1] for j in range(59)]
    for j in range(59):
        assert d[j] == sum(a[k] / 2**(k-j+1) for k in range(j, 59)) + d[59]/2**(59-j)
    for n in range(1, 13):
        t = [F(n+i, n) for i in range(1, n+1)]
        rows = []
        for j, end in enumerate(t):
            r = []
            for i in range(j+1):
                numerator = prod((-t[i] - t[k]) for k in range(j))
                denominator = prod((t[k] - t[i]) for k in range(j+1) if i != k)
                r.append(F(numerator, denominator))
                if j == n-1:
                    k = i + 1
                    assert r[-1] == (-1)**(n-k) * F(factorial(3*n+k-1),
                                          factorial(2*n+k)*factorial(k-1)*factorial(n-k))
            assert sum(r) == 1
            for e in t[:j]:
                assert sum(b/(e+x) for b, x in zip(r, t)) == 0
            assert sum(b/(end+x) for b, x in zip(r, t)) * r[-1] == 1/(2*end)
            rows.append(r + [0]*(n-j-1))
        gram = [[1/(x+y) for x in t] for y in t]
        ortho = mul(mul(rows, gram), list(zip(*rows)))
        assert ortho == diag(*(1/(2*x) for x in t))
        assert sum(2*x*sum(row)**2 for x, row in zip(t, rows)) == 2*sum(t)
        for k in range(2*n+1):
            assert sum(r*x**k for r, x in zip(rows[-1], t)) > 0
    print("chords: 60 dyadic strict countertests, 12 independent exact Muntz systems")


def norm_and_comparison():
    for theta in (F(0), F(1, 3), F(2, 3), F(99, 100)):
        for D, d in product(range(12), (0, 4, 8, 12)):
            N = 2*D + 1
            target = (D+1)*(1-theta)-d
            cost = (N+1)*(1-theta)-d
            assert cost-d == 2*target
            for j in range(N+1):
                assert cost-theta*j+j-d >= 2*target
                if j > D:
                    assert j-d-theta*j >= target
            if D == 5 and d == 8:
                assert target + 4 == 2 - 6*theta <= 2 - 4*theta
    for j in range(200):
        left = F((2*j+3)*(2*j+1), 4*(j+1)*(j+3))
        right = F(4*j+1, 4*(j+1))
        assert right-left == F(5*j, 4*(j+1)*(j+3))
    h, loss = F(9, 2), F(3, 4)
    root_sum, root_prod = F(11, 2), F(121-61, 16)
    assert root_sum == 1+h and root_prod == h-loss
    assert 7**2 < 61 < 8**2 and F(11-8,4) == F(3,4)
    assert 1/(h-1)+loss/h == F(19,42) < (1+loss)/(h-F(3,4))
    for z in map(F, range(30)):
        kernel = (z+h)/(z*z+root_sum*z+root_prod)
        assert kernel == 1/(z+1)+loss*kernel/((z+1)*(z+h))
        if not z:
            assert kernel == F(6,5)
        if z:
            inv = 1+F(2,3)/z+F(4,3)/(z+2)
            assert 1/inv == z*(z+2)/(z*z+4*z+F(4,3))
    print("norm and comparison: mirror costs, Abel bound, resolvent mass 6/5, renewal inverse")


def charges():
    # Evaluate the spatial spin-two projector in a general moving frame.
    count = 0
    for p in product(range(-2, 3), repeat=3):
        for i, j in permutations(range(3), 2):
            v = [p[j]*(k == i)-p[i]*(k == j) for k in range(3)]
            vv = sum(x*x for x in v)
            assert sum(x*y for x,y in zip(v,p)) == 0
            for s in (F(1,13), F(3)):
                vrv = sum(v[k]*v[l]*((k==l)+p[k]*p[l]/s)
                          for k,l in product(range(3), repeat=2))
                assert 2*vrv**2-F(2,3)*vrv**2 == F(4,3)*vv**2
                count += 1
            # Half the derivative on the platform x_j^2 isolates B_ii.
            second = lambda k, l: 2*(k==j)*(l==j)
            assert (second(j,j), second(i,i), second(i,j)) == (2,0,0)
    for delta in (F(1,1000), F(1,100), F(1), F(10)):
        a = min(delta,1)/40
        assert 1 + 4*a - a > 1+2*a
        assert 2+10*a - (1+5*a) - a > 1+3*a
        assert 2+10*a < 2+delta
        eps = b = min(delta,1)/32
        assert (6+2*eps)*(F(1,2)+b) < 3+delta
        assert (12+2*eps)*(F(1,2)+b) < 6+delta
    assert 2*5-4-2 == 4 and -4-2 == -6
    for alpha in (F(401,100), F(5), F(17)):
        b = F(0)
        for step in range(1,31):
            prev = b
            b = (alpha+b-4)/2
            assert b == (alpha-4)*(1-F(1,2**step)) and prev < b < alpha-4
            for k in (2,7,101):
                rhs = 12 + F(6,k) - 2*prev*(1-F(1,k)) - 4 - 2*alpha
                assert rhs/2 == 4-alpha-prev+(3+prev)/k
    print(f"charges: {count} boosted contractions, two spacelike margins, inverse-moment iteration")


def solve_positive(gram, rhs):
    # Exact elimination for positive definite matrices. Leading pivots are positive.
    A = [list(map(F, row)) + [F(x)] for row, x in zip(gram, rhs)]
    for j in range(len(A)):
        assert A[j][j] > 0
        A[j] = [x/A[j][j] for x in A[j]]
        for i in range(len(A)):
            if i != j:
                A[i] = [x - A[i][j]*y for x, y in zip(A[i], A[j])]
    return [row[-1] for row in A]


def gram_hard_edge():
    # Independent confluent-node check. In these units the monomials carry
    # e^{-x/2} and their Gram weight is x^5 dx / 120.
    for n in range(1, 13):
        gram = [[F(factorial(5+i+j),120) for j in range(n)] for i in range(n)]
        first = solve_positive(gram, [1]+[0]*(n-1))[0]
        assert first == comb(n+5, 6)
    assert F(6*factorial(5)**2,120) == 720
    assert F(720*8,64) == 90
    assert F(720*8,1) == 5760
    # Trial in (80). Average the residues over the exact polynomial beta weight.
    N, j = 8, 4
    pairs = []
    for n in (2,4,6,8,10):
        moments = [F(1)]
        for k in range(n+6):
            moments.append(moments[-1]*F(N+k+1,N+j+k+2))
        ts = [F(n+i,n) for i in range(1,n+1)]
        r = [t/(2*sum(ts)) for t in ts]
        c = []
        for a in r:
            coeff = [0,2*a**6]
            for b in r:
                if a != b:
                    coeff = [x-2*b*y/(b-a) for x,y in zip(coeff+[0],[0]+coeff)]
            c.append(sum(x*y for x,y in zip(coeff,moments)))
        assert sum(c) > 0
        # Coefficient of z^{-6} in the product, via subset expansion.
        expected = F(0)
        for k in range(1,min(n,6)+1):
            for subset in combinations(r,k):
                h = [F(1)] + [F(0)]*(6-k)
                for b in subset:
                    for m in range(1,len(h)):
                        h[m] += b*h[m-1]
                expected += 2**k*prod(subset)*moments[k]*h[-1]
        assert sum(c) == expected
        gram = [[(a+b)**-6 for a in r] for b in r]
        opt = 1/sum(solve_positive(gram, [1]*n))
        trial = sum(x*y*g for x,row in zip(c,gram) for y,g in zip(c,row))/sum(c)**2
        assert trial >= opt > 0
        pairs.append((float(opt),float(trial)))
    print("Gram: 12 confluent checks, 5 exact distinct-node trials, limiting constant 720")
    print("Gram n=10 scaled optimum and trial:", *(f"{z:.6g}" for z in pairs[-1]))


def all_words_and_fourth():
    ch, sh = F(5,4), F(3,4)
    assert ch + sh == 2 and ch**2-sh**2 == 1
    assert sh-(-sh) == F(3,2)
    assert 4-F(2,5) > 1+F(2,5) and 30-10 > 10+1
    assert 3*F(1,40) < F(1,5)
    for N, k in product((10,16,99), (2,3,13,1000)):
        m = N+11
        gamma = (1-F(1,k))/2
        assert m*(1-gamma) > max(3,F(N,2)-3)
        assert 1/(1-gamma) == F(2*k,k+1)
        assert (N-6)*F(k,k+1) < N
        for a in (F(1,10), F(1), F(10)):
            for offset in range(-8,9):
                ratio_squared = F(2)**(6*offset)*((1+a)/(1+F(2)**offset*a))**N
                assert ratio_squared <= F(2)**(max(6,N-6)*abs(offset))
    # Compare the transverse D polarization against the boosted tensor.
    A = diag(0,1,-1)
    for p in product(range(-2,3),repeat=3):
        p1,p2,p3 = p
        s = F(7,11)
        P = [[s*(i==j)+p[i]*p[j] for j in range(3)] for i in range(3)]
        AP = mul(A,P)
        spin = 2*tr(mul(AP,AP))-F(2,3)*tr(AP)**2
        assert spin == 4*s*s + 4*s*(p2**2+p3**2) + F(4,3)*(p2**2-p3**2)**2
        assert tr(AP)**2/9 == F((p2**2-p3**2)**2,9)
    # R powers and exponential losses in the fourth moment comparison.
    assert 2*(7+2)-2*6 == 6 and 6-4+6 == 8
    assert 4*3 == 12 and 2*12 == 24
    print("all words: two boosts, bilateral band envelopes, 125 transverse polarizations")


def flat_polynomial(n):
    coeff = [F(1),F(-1)]
    for j in range(1,n+1):
        for _ in range(2):
            coeff = [a - b/2**j for a,b in zip(coeff+[F(0)],[F(0)]+coeff)]
    return coeff


def spectral_cancellation():
    for n in (1,3,6,9,12,16):
        coeff = flat_polynomial(n)
        assert sum(coeff) == 0
        assert all((-1)**k*a > 0 for k,a in enumerate(coeff))
        assert sum(map(abs,coeff)) < 18
        den = sum(a/2**k for k,a in enumerate(coeff))
        assert den >= F(1,32)
        # Build the actual piecewise constant density at delta=1, then
        # integrate it directly. Keep the coefficient of log(2) separate.
        rows = []
        for j in range(len(coeff)):
            left, right = (2**(j-1) if j else 0), 2**j
            density = sum(a/2**k for k,a in enumerate(coeff) if k>=j)/den
            assert abs(density) < 576
            if j == 0:
                assert density == 1
            rows.append((left,right,j,density))
        for m in range(n+1):
            p = m+1
            moment = sum(d*F(b**p-a**p,p) for a,b,j,d in rows)
            log_coeff = sum(d*F(j*b**p-(j-1)*a**p,p) for a,b,j,d in rows)
            assert moment == 0
            if m:
                assert log_coeff == 0
        assert sum(a*2**((n+1)*k) for k,a in enumerate(coeff)) != 0
    # Sparse-shell obstruction in (98). For R=1/s_j and N=34 the three
    # shell ranges give R^{-17}, R^{-20}, R^{-34} before dividing by R^2.
    assert min(F(34,2), 2*10, 34) + 2 - 9 > 6
    print("flat pair: 6 dyadic products, power and logarithmic moments through degree 16")


def fixed_rows(nodes, n):
    def derivative(i):
        x = nodes[i]
        return prod(x-y for y in nodes if y != x)/prod(x+y-1 for y in nodes)
    deriv = [derivative(i) for i in range(len(nodes))]
    damp = [(n*n/(n*n+x))**n for x in nodes]
    C = [[(1/(1+x)+1/(1+y))/(x+y) for y in nodes] for x in nodes]
    rows = []
    for i, x in enumerate(nodes):
        a = [prod(1-h-y for y in nodes if y != x)/
             (deriv[i]*prod(y-h for y in nodes if y != h)) for h in nodes]
        for z in nodes+[F(7,8),F(11,5)]:
            val = prod(z-y for y in nodes if y!=x)/(deriv[i]*prod(z+y-1 for y in nodes))
            assert sum(c/(z+h-1) for c,h in zip(a,nodes)) == val
            if z in nodes:
                assert val == (z==x)
        rows.append([damp[i]*c for c in a])
    M = mul(mul(rows,C),list(zip(*rows)))
    assert M == list(map(list,zip(*M)))
    solve_positive(M,[1]*len(nodes))
    return deriv, damp, M


def four_point_rows():
    from rows import RationalRow
    for n in (1,2,3):
        N = n**3
        for offset in (0,1):
            xs = [1+F(i+offset,N) for i in range(N)]
            deriv, damp, matrix = fixed_rows(xs,n)
            if offset == 1:
                fast = RationalRow(n)
                assert fast.N == N and fast.nodes[1:] == xs
                assert all(fast.entry(i+1,l+1) == matrix[i][l]
                           for i in range(N) for l in range(N))
                assert sum(1 for _ in fast.upper()) == N*(N+1)//2
            assert all(1/abs(d)<18**N for d in deriv)
            assert sum(abs(z) for row in matrix for z in row) <= N*N*18**(2*N)
            assert F(324,2**15)<F(1,100)
            for x in xs:
                for tau in (F(0),F(1,5),F(5),F(3*n)):
                    assert ((1-x)**2+tau**2)/(x**2+tau**2) <= 1-1/(4+tau**2)
            for power in (1,2,7):
                G = [[(x+y)**(-power) for y in xs] for x in xs]
                assert tr(mul(G,matrix)) > 0
    print("four-point rows: 6 exact rational Gram tests through N=27, 794 fast coefficients")


def rectangle_spin():
    P = [[F(3+i*j+(i-j)**2,11) for i in range(3)] for j in range(3)]
    Q = [[F(-1-3*(i+j)+i*j,13) for i in range(3)] for j in range(3)]
    def spin(matrix, i, j):
        L = diag(0,0,0)
        L[i][j], L[j][i] = -1,1
        return add(mul(matrix,L),scaled(-1,mul(L,matrix)))
    def pair(A, B):
        return tr(mul(A,B))
    v = 2*(P[0][1]*(Q[0][0]-Q[1][1]) - (P[0][0]-P[1][1])*Q[0][1]
            + P[1][2]*Q[0][2] - P[0][2]*Q[1][2])
    assert pair(spin(P,0,1),Q) == v and v != 0
    refl = diag(-1,1,1)
    assert pair(spin(mul(mul(refl,P),refl),0,1),mul(mul(refl,Q),refl)) == -v
    total = 0
    for i,j in combinations(range(3),2):
        assert pair(spin(spin(P,i,j),i,j),Q) == -pair(spin(P,i,j),spin(Q,i,j))
        # Covariance = I/2 in the space of real symmetric matrices gives C=1.
        unit = F(0)
        for a,b in combinations_with_replacement(range(3),2):
            X = diag(0,0,0)
            X[a][b] = X[b][a] = 1
            unit += pair(spin(spin(X,i,j),i,j),X)*F(1,2 if a==b else 4)
        assert unit == -5
        total += unit
    assert total == -15
    assert F(8,15)**2 * 3**5 > 4**2
    # Ellipse of the symmetric two-interval estimate in (134).
    for k in range(33,401):
        delta,b = F(1,k),F(1,16)
        w = (b+delta)/(b-delta)
        assert (w+1/w)/2 == (b*b+delta*delta)/(b*b-delta*delta)
        assert w <= 1+4*delta/b
    print("rectangular spin: reflected sign, flux coefficient -15, 368 ellipse identities")


def square_test():
    delta=F(3,8)
    assert (1+delta)/(1-delta)==F(11,5)
    y=F(189,100)
    assert F(11,5)**4 < y**5 and y<2
    assert (y+1/y)/2 < F(121,100)
    assert 5-4*F(121,100)==(F(7,5)-1)**2
    assert 2+F(3,5)/(F(8,5)-1)==3
    assert 2/delta*(3-delta/2)==15
    assert 16*(F(1,4)+F(1,16))==5
    # Exact Wick four-point contractions for the free scalar derivative model.
    # Suppress (2*pi^2)^(-1) per propagator, which cancels in all ratios.
    def stress(i,j):
        X=diag(0,0,0)
        X[i][j]=X[j][i]=F(-1,2)
        return X
    matrices=(diag(-1,1,0),stress(0,1),stress(0,2),stress(1,2))
    terms=((1,0,2),(0,1,-2),(3,2,2),(2,3,-2))
    C=2*sum(matrices[0][i][i]**2 for i in range(3))
    assert C==4
    for a in (1,2,3):
        assert 2*tr(mul(matrices[a],matrices[a]))==F(C,4)
    prev=None
    for r in (F(1,3),F(1),F(2),F(3)):
        points=((-1,F(0)),(1,F(0)),(-1,r),(1,r))
        edges={}
        for i,j in permutations(range(4),2):
            t=points[i][0]-points[j][0]
            x=points[i][1]-points[j][1]
            s=t*t+x*x
            B=scaled(1/s**2,diag(1-4*x*x/s,1,1))
            for a,A in enumerate(matrices):
                edges[i,j,a]=mul(A,B)
        def wick(a,b,c,d):
            colors=(a,b,c,d)
            def cycle(*indices):
                T=diag(1,1,1)
                for i,j in zip(indices,indices[1:]+indices[:1]):
                    T=mul(T,edges[i,j,colors[i]])
                return tr(T)
            return sum(4*cycle(0,i)*cycle(j,k)+16*cycle(0,j,i,k)
                       for i,j,k in ((1,2,3),(2,1,3),(3,1,2)))
        P1,P2=-wick(1,0,1,0),-wick(3,2,3,2)
        G=-sum(u*v*wick(a,b,c,d) for a,b,u in terms for c,d,v in terms)
        assert G>0 and P1>0 and P2>0
        assert G<=5*(4*P1+16*P2)
        if prev is not None:
            assert all(z<w for z,w in zip((G,P1,P2),prev))
        prev=G,P1,P2
        for d,o in product((-7,-2,1,3,5),repeat=2):
            val=P1*d*d*o*o/(d*d*C*o*o*F(C,4))+P2*o**4/(o**4*F(C,4)**2)
            assert val==(4*P1+16*P2)/C**2
    print("square: rate constant 15, 4 exact Wick rectangles, 100 separate calibrations")


def numeric():
    from math import cos, exp, expm1, log, pi, sin, sqrt
    from scipy.integrate import quad
    from scipy.special import hyp2f1, kv, kve
    def B(u):
        return 3/8 * hyp2f1(1.5, .5, 3, 1-1/u**2)
    def integrate(f, lo, hi=float("inf")):
        return quad(f, lo, hi, epsabs=1e-11, epsrel=1e-11, limit=300)[0]
    err = []
    for x in (.01, .1, .5, 1, 2, 4, 10, 100):
        ref = 2 + x*kve(0, x)/kve(1, x)-x-1.5
        val = integrate(lambda u: B(u)*exp(-x*(u-1))*kve(1,x*u)/(u*kve(1,x)), 1)
        err.append(abs(ref-val))
    assert max(err) < 1e-10
    v0 = 24 - (45*pi/32)**2
    d0 = 10 - 2*(45*pi/32)**2 * (97/60 - 2*log(2))
    assert abs(integrate(lambda u:B(u)/u**6, 1) - (4.5-45*pi/32)) < 1e-10
    def h(x):
        return max(0, 1-x)**2.5
    def h2(x):
        return sqrt(max(0,1-x)) * (16 + 88*x + 76*x**2) / 45
    a, b = 1-sqrt(2/3), 1+sqrt(2/3)
    for x in (.0001, .01, .1, .5, .9):
        hi = -log(x)
        avg = sum(integrate(lambda z: d*exp(-d*z)*h2(x*exp(z)), 0, hi) for d in (a,b))/2
        assert abs(h2(x)-avg-4*x*x*sqrt(1-x)) < 1e-10
        two = integrate(lambda z:a*b/(b-a)*(exp(-a*z)-exp(-b*z))*h2(x*exp(z)), 0, hi)
        assert abs(h(x)*4/135-two/12) < 1e-10
    print(f"quadrature: maximum shell error {max(err):.3g}")
    kappa = 1.1
    for T in (50, 500, 5000):
        def moment(j):
            return integrate(lambda x:x**(4+j)*kv(1,x)*(1-2*log(x)/(1+2*T))**(-kappa), 0, 120)
        a0, a1, a2 = map(moment, range(3))
        var = a2/a0-(a1/a0)**2
        value = (var-v0)*T
        print(f"log t={T:4d}  log t * (V - V(6))={value:.9f}  target={kappa*d0:.9f}")
    assert abs(value - kappa*d0) < .001
    # Compare the spacelike contour derivative with independent derivatives
    # of the massive rapidity integral K_0 at a nonzero transverse momentum.
    from mpmath import mp
    errs = []
    with mp.workdps(40):
        for s, transverse, tau, ell in ((0,.4,.1,3), (.25,.2,1,3), (4,1,.2,2)):
            b = sqrt(s + transverse**2)
            def integrand(u):
                E = sqrt(b*b+u*u)
                return (s+u*u)**2 * u*(exp(-ell*E+tau*u)-exp(-ell*E-tau*u))/(2*E)
            val = integrate(integrand,0)
            def rapidity(t):
                return mp.besselk(0,mp.mpf(b)*mp.sqrt(ell**2-t**2))
            ref = sum(c*mp.diff(rapidity,mp.mpf(tau),j)
                      for c,j in ((s*s,1),(2*s,3),(1,5)))
            assert ref > 0 and val > 0
            errs.append(abs(val/float(ref)-1))
    assert max(errs) < 1e-10
    print(f"spacelike derivative: maximum relative error {max(errs):.3g}")
    # A compact spatial spline tests the quarter-boost identity with 2J
    # derivatives. This is a one-shell model, not a Wilson observation.
    errors = []
    for mass, J in ((.5,1), (1,1), (.5,2)):
        M, a, distance = 5, .3, 4.6
        def original(p):
            E = sqrt(p*p+mass*mass)
            sinc = sin(a*p)/(a*p) if p else 1
            return 2*(-1)**J*p**(2*J+1)/E*sinc**(2*M)
        def rotated(p):
            E = sqrt(p*p+mass*mass)
            scaled_sinhc = -expm1(-2*a*E)/(2*a*E)
            return 2*E**(2*J)*exp(-(distance-2*M*a)*E)*scaled_sinhc**(2*M)
        val = quad(original,0,float("inf"),weight="sin",wvar=distance,
                   epsabs=1e-11,limit=500,limlst=500)[0]
        ref = integrate(rotated,0)
        errors.append(abs(val/ref-1))
        assert val > 0 and ref > 0
    assert max(errors) < 1e-8
    print(f"boosted band derivative: maximum relative error {max(errors):.3g}")
    xs = [F(1), F(3,2), F(2)]
    deriv, damp, matrix = fixed_rows(xs,2)
    def cardinal(i, tau):
        z = 1+1j*tau
        return float(damp[i]/deriv[i])*prod(z-float(x) for j,x in enumerate(xs) if j!=i)/prod(
            z+float(x)-1 for x in xs)
    errs = []
    for i,j in product(range(len(xs)),repeat=2):
        val = integrate(lambda tau:2*(cardinal(i,tau).conjugate()*cardinal(j,tau)).real/
                        (pi*(1+tau*tau)),0)
        errs.append(abs(val-float(matrix[i][j]))/max(1,abs(val)))
    assert max(errs)<1e-10
    print(f"rational four-point row: maximum scaled quadrature error {max(errs):.3g}")
    # Canonical massless scalar Ward (131) at R=1, conventional J=-T.
    def stress(a,b):
        assert a!=b
        M = diag(0.,0.,0.,0.)
        M[a][b]=M[b][a]=-.5
        return M
    J02, J12, J13, J23 = (stress(*ab) for ab in ((0,2),(1,2),(1,3),(2,3)))
    D = diag(0.,-1.,1.,0.)
    def cov(x,y):
        v = [x,y,0.,0.]
        h=x*x+y*y
        return [[((a==b)-4*v[a]*v[b]/h)/(2*pi*pi*h*h)
                 for b in range(4)] for a in range(4)]
    far=cov(2.,0.)
    C2=2*tr(mul(mul(D,far),mul(D,far)))
    def angular(theta):
        u,s=cos(theta),sin(theta)
        J=add(scaled(u,J02),scaled(s,J12))
        left=mul(J,cov(u,s))
        right=cov(2-u,-s)
        def wick(M,N):
            return 8*tr(mul(mul(left,M),mul(far,mul(N,right))))
        return 2*s**3*(wick(J12,D)-wick(D,J12)+wick(J23,J13)-wick(J13,J23))
    flux=8*pi*integrate(angular,0,pi)/C2
    assert abs(flux+15)<1.e-9
    print(f"rectangular Ward: free scalar flux / C(2) = {flux:.10f}")
    coeff = flat_polynomial(16)
    with mp.workdps(90):
        terms = [mp.mpf(a.numerator)/(a.denominator*2**k) for k,a in enumerate(coeff)]
        def scalar_diff(t):
            value = mp.mpf(0)
            for k,b in enumerate(terms):
                x = t*mp.sqrt(2**k)
                if x > 250:
                    continue
                value -= b*x*x*mp.besselk(2,x)
            return (2*sum(terms)+value)/(2*mp.pi**2*t**4*sum(terms))
        values = [abs(scalar_diff(mp.mpf(t))) for t in ("1",".1",".01")]
        assert values[0] > values[1] > values[2] and values[2] < mp.mpf("1e-20")
        print("flat finite-product |I_0| at t=1,0.1,0.01:", *(mp.nstr(x,6) for x in values))
    for n in (12,24,48,96):
        with mp.workdps(4*n+50):
            t = [1+mp.mpf(i)/n for i in range(1,n+1)]
            L = 2*sum(t)
            gram = mp.matrix([[(L/(x+y))**6 for x in t] for y in t])
            rhs = mp.matrix([1]*n)
            coeff = mp.lu_solve(gram, rhs)
            optimum = 1/sum(coeff)
            assert mp.norm(gram*coeff-rhs) < mp.mpf('1e-20')
            assert 0 < optimum < 720
            print(f"Gram n={n:2d}   D_n C(2l)/C(L_n)={float(optimum):.8f}  target=720")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--numeric", action="store_true", help="also compare SciPy and mpmath values")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled for the exact checks")
    angular_and_lift()
    permutation_characters()
    tensor_flux()
    mass_kernel()
    chords_and_rows()
    norm_and_comparison()
    charges()
    gram_hard_edge()
    all_words_and_fourth()
    spectral_cancellation()
    four_point_rows()
    rectangle_spin()
    square_test()
    if args.numeric:
        numeric()
    print("PASS")

