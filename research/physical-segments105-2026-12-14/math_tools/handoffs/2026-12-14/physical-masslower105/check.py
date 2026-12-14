"""Read-only rational checks for physical-masslower105. Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import isqrt, prod


def cube():
    r = F(6, 5)
    rho = (r + 1) / 2
    d = rho - 1 / rho
    s = [r**i / 2 for i in range(4)]
    q = [(rho - t) / (1 - t) for t in s[:3]]
    assert q == [r, F(5, 4), F(19, 14)]
    for j in range(4):
        assert s[j] < 1 and (r ** (2*j) - 1) / 2 < 1
        cost = sum((r - 1 / r) * r**k / r**(j-1-k) for k in range(j))
        assert cost == r**j - r**(-j)
    assert prod(q) / d**3 < 294
    assert 294 * (2 + F(6, 32)) < 644
    assert F(1, 1 + 6 / F(1797, 1000)) == F(1797, 7797)
    # Real weights for checking the moment identities, with integer multiplicities.
    for den in range(2, 15):
        for a, b, c in product(range(1, den+1), repeat=3):
            w = [F(1), F(a, den), F(b, den), F(c, den)]
            A, B, C = [sum(v**k for v in w) for k in range(1, 4)]
            X = A*A/B
            y = [u*A/B for u in w]
            eps2 = X*(A*C/B**2 - 1)
            assert sum(y) == sum(u*u for u in y) == X
            assert sum(u*(u-1)**2 for u in y) == eps2
            assert (A/B - 1)**2 <= eps2
            assert sum(u > F(1, 2) for u in y) <= X + 2*eps2
            assert sum(p for p, v in zip(w, y) if v <= F(1, 2)) <= 4*eps2
    print("CUBE  d^-3 product(q) =", prod(q) / d**3)


def grid():
    """All numerical smallness tests used for moving intervals."""
    eta = F(1, 2**44)
    assert (2+2*eta)**2 * 4 < 36
    assert (2*(1+2*eta)**2 + 2*(1+2*eta)+1) * 4 + 4 < 64
    assert (1+5*eta)**7 < 2 and 1/(1-5*eta)**7 < 2
    assert 7*64 + (7**2)*36 + 4 < 2**12
    assert 644 * 4 * 2**6 < 2**18
    assert 4*(1+F(1, 100))**2/(1-F(1, 100))**3 < 16
    assert 4*32**3*2**18 == 2**35
    assert (F(39, 35))**3 < F(3, 2)
    assert F(83, 35)*F(39, 35)**2 < 3
    assert (6*2**35 + 2*F(11, 5)*F(11, 10)**2*(2**18+2**19))*eta < F(1, 2)
    # For time powers p^q, q>=2.  2 R sqrt(E)<=1/2 is equivalent
    # to 16 R^2 E<=1, hence max(p^q) used in the scalar remainder <=e^.5.
    E = 2**12 * eta**2
    for _ in range(3):
        R = F(17, 5)
        assert 16*R**2 * E * F(129, 128) < 1
        assert 5*R**2 * F(129, 128) < 60
        E *= 60
    for R in [60, 140, 620]:
        assert 16*R**2 * E < 1
        E *= 5*R**2
    assert E < F(1, 100)
    assert 4*(1+E)/(1-E)**2 < 8 and 8*E < F(13, 100)
    # log(2) >= 2/3 from its positive odd power series at 1/3.
    assert 144*F(3, 2) < 2**8
    print("GRID  2^-88 yields  E* <", F(97, 10000), "certified", E)
    assert E < F(97, 10000)

    def extrapolate(e, c, ratios):
        err = c*e
        for r in ratios:
            assert 16*r**2 * err < 1
            err *= 5*r*r
        return err

    ratios = [F(a, 5) for a in [12, 34, 78, 342]]
    e = F(1, 2**63)
    assert 8*144*F(16, 15)+104 < 1340
    assert (1+104*e)/(1-104*e) <= 1+209*e
    assert 21*(1 + F(1, 1000))**5 < 22
    assert 3168*e < F(1, 10**6)
    assert (1+209*e)**4*(1+(104+22*3168)*e) < 1+71000*e
    assert 16*(1340+71000) < 2**21
    err1 = extrapolate(F(1, 2**66), 2**21, ratios)
    err2 = extrapolate(e, 2**21, [6, 14, 62])
    assert err1 < F(54, 10000) and err2 < F(8, 10000)
    print("ENDPOINT  local residual and pointwise bounds give E* < .0054, .0008")
    assert 1764**2 * 8*F(256,255) < 5200**2
    assert (48*5200*1024)**2 * e < 1
    # e^(7/16) < 8/5 by summing a geometric tail after the linear term.
    z = F(7, 16)
    assert 1+z+z*z/2/(1-z/3) < F(8, 5)
    assert F(8, 5)*F(1, 16)+F(1, 1024) < F(1, 5)
    assert F(5, 8)*4-F(1, 1024) > 2
    assert (1536 + 4*32*F(16, 15)) < 1700
    assert 1700/(1-1700*e) < 1800
    assert (1+1800*e)/(1-176*e) < 1+2000*e
    assert (1+2000*e)**4*(1+(176+22*22)*e) < 1+9000*e
    assert 16*(1800+9000) < 2**18
    assert extrapolate(e, 2**18, ratios) == err1
    print("AVERAGE  moving integral 2^-63 gives E* < .0054")


def blocks():
    e = F(1, 2**132)
    z = e * 2**18
    for _ in range(4):
        assert 16*16**2*z < 1
        z *= 5*16**2
    E = F(1, 2**72)
    assert z < E
    z = E
    for _ in range(3):
        assert 16*F(14, 3)**2*z < 1
        assert 5*F(14, 3)**2 < 109
        z *= 109
    assert z < 2**21 * E
    assert (2**22 + 4) < 2**23
    assert 2**24 + 2**23 + 2**21 + 1 < 2**25
    assert 2**25 + 2**24 + 2**21 < 2**26
    assert 2**26*E < 1 and 2**23 * E < F(1, 100)
    assert (F(9, 10)-F(7, 8)-2**48*E)**2 > 6**3*E
    assert F(9, 10)-F(7, 8)-2**48*E > 0
    # 2/3 < log 2 < 1 and log(10/9) > 1/10
    assert (4096-3300)*F(2, 3) > 6
    assert (4*1764)**2 * F(1, 2**71) < F(1, 2**44)
    assert 2**47*F(1, 2**52) == F(1, 32)
    assert 3*4096 < 2**14 and 2**15 * F(1, 2**149) < e
    for p in [F(i, 128) for i in range(257)]:
        assert p-1 == F(3, 4)*(p**2-1) - F(1, 8)*(p**4-1) + (p-1)**3*(p+3)/8
        if p <= F(1, 4):
            assert 0 <= p-F(3, 4)*p**2+F(1, 8)*p**4 <= p
    print("BLOCKS  initial width, interval errors, 7/8 contraction and linear test exact")


def record():
    tau = F(4, 5)
    ratio = (1 - tau/2) / (tau/2)
    assert ratio**3 == F(27, 8)
    e1 = ratio**3/(1-tau)
    dlogk = 5*e1 + 6 + 2*(7*F(1, 2)+6)
    assert dlogk == F(875, 8) and dlogk + 5*F(31, 2) + 6 < 193
    assert ratio**3 + tau/2 - 15*(1-tau) == F(31, 40)
    assert F(1, 3) - F(1, 10) == F(7, 30)
    # log(10) < 12/5 by a positive Taylor partial sum for exp.
    t = E = F(1)
    for k in range(1, 11):
        t *= F(12, 5*k)
        E += t
    assert E > 10 and F(7, 5790)/F(12, 5) > F(1, 2000)
    # Explicit differences on the two polynomial pieces in (61).
    for y in [F(i, 64) for i in range(257)]:
        f = y-y*y+y**3/3 if y < 1 else F(1, 3)
        assert f - (2*y-y*y)/3 == (y-1)**2*min(y, 1)/3
        assert f <= y
    print("RECORD  growth coefficient 7/(5790 log 10) > 1/2000")


def triangle():
    # log(30)<24/7, with the Taylor series for exp(24/7).
    e = t = F(1)
    for i in range(1, 16):
        t *= F(24, 7*i)
        e += t
    assert e > 30
    assert (F(1, 6)-F(1, 30))/386 == F(1, 2895)
    assert F(1, 2895)/F(24, 7) > F(1, 10000)
    assert 2**15 * F(1, 2**151) == F(1, 2**136)
    assert 8*F(1, 2**135) == F(1, 2**132)
    assert 8*F(1, 2**66) == F(1, 2**63)
    for v in [F(i, 64) for i in range(257)]:
        y = v*v
        f = y-4*v*y/3+y*y/2 if y < 1 else F(1, 6)
        diff = 2*y*(1-v)**2/3 if y < 1 else (1-y)**2/6
        assert f - (2*y-y*y)/6 == diff and f <= y
    # Square roots of heat weights are rational.  The common factor
    # sqrt(k) cancels in Q, U and the pairwise variance formulas.
    cases = 0
    for den in range(2, 11):
        for a, b, c in product(range(1, den+1), repeat=3):
            v = [F(1), F(a, den), F(b, den), F(c, den)]
            A, C, B, E = [sum(z**j for z in v) for j in [2, 3, 4, 6]]
            k, X, Q = A/B, A*A/B, C*C/(A*B)
            U = X*(1-Q)
            g = X*(A*E/B**2-1)
            assert 0 < Q <= 1 and U >= 0
            assert sum(k*k*z*z*(z-C/A)**2 for z in v) == U
            # var_p(y) <= 4k var_p(sqrt(y)) by the Lipschitz bound.
            assert 0 <= g <= 4*k*U
            assert k*(k+Q-2*k*C/A) <= U
            assert (k-1)**2 <= 4*U
            assert 8*U > 1 or g <= 8*U
            head = [z for z in v if k*z*z > F(1, 2)]
            assert sum((z**4-1/k**2)**2 for z in head) <= 64*U
            if Q < 1:
                p = [z*z/A for z in v]
                p2 = [z**4/B for z in v]
                p3 = [z**3/C for z in v]
                v0 = [u*(1-z*C/B)**2/(1-Q) for u,z in zip(p,v)]
                v1 = [u*k*(z-C/A)**2/(1-Q) for u,z in zip(p,v)]
                assert sum(v0) == sum(v1) == 1
                assert all(a-b == u-w for a,b,u,w in zip(v0,v1,p,p2))
                # Independent ordered energy velocities, tested coordinate by coordinate.
                for g0,g1,u,b2,b3 in zip(v0,v1,p,p2,p3):
                    C2, C3 = u-b2, u-b3
                    curvature(Q, C2, C3, g0-u, g1-u)
            cases += 1
    print("TRIANGLE  1/(2895 log 30) > 1/10000,", cases, "spectra exact")
    print("CURVATURE  normalized density operators and velocity identities exact")
    assert F(27,32)*F(2,3)**4 == F(1,6)
    assert 4*(1+2*7) == 60 and 2*159-2 == 316
    assert 9*F(7,5)**6 * 644**2 * F(9,2) < 2**27
    assert 2*(F(7,5)-1)/(F(7,5)+1) == F(1,3)
    print("SUM  quartic bound and one-scale coefficient 2^-159 exact")


def curvature(Q, C2, C3, eta0, eta1):
    d = 1-Q
    Xdot = -2*C2  # logarithmic
    Qdot = Q*(3*C3-2*C2)
    assert d*eta0 == Q*(2*C3-C2)
    assert d*eta1 == 2*Q*C3-C2
    assert eta0-eta1 == C2
    assert 2*Qdot == (3-4*Q)*eta0 + Q*eta1
    assert Qdot-Q*Xdot/4 == F(3, 2)*d*eta0
    assert 4*Qdot-(4*Q-3)*Xdot == 6*d*eta1
    assert Xdot-4*Qdot/Q == -6*d*eta0/Q
    assert Q**4 + 3 - 4*Q == d*d*(Q*Q+2*Q+3)
    assert Q*Q+2*Q+3 >= 6*Q**4


def multiply(A, B):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*B)] for row in A]


def add(A, B):
    return [[x+y for x, y in zip(a, b)] for a, b in zip(A, B)]


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def s3():
    # 1+1 dimensional S3 Wilson plaquette example, dim(rho)=2.
    # Temporal gauge integral over all 6^3 temporal links per layer.
    # beta = 2 log 2.  The derivative is in the direction -d/dbeta.
    group = list(permutations(range(3)))
    size = len(group)
    p = [[group.index(tuple(g[x] for x in h)) for h in group] for g in group]
    inv = [row.index(0) for row in p]
    reps = [0, 1, 3]
    csize = [1, 3, 2]
    char = [sum(i == x for i, x in enumerate(g)) - 1 for g in group]
    assert [char[a] for a in reps] == [2, 0, -1]
    price = [1 - F(c, 2) for c in char]
    weight = [F(1, 2**int(2*s)) for s in price]
    L, n = 3, 12
    T, J, V = ([[F(0)]*3 for _ in reps] for _ in range(3))
    for i, j in product(range(3), repeat=2):
        a = [reps[i], 0, 0]
        b = [reps[j], 0, 0]
        for g in product(range(size), repeat=L):
            plaquettes = [p[p[p[g[k]][b[k]]][inv[g[(k+1) % L]]]][inv[a[k]]]
                           for k in range(L)]
            z = prod(weight[v] for v in plaquettes) * F(csize[j], size**(L+1))
            T[i][j] += z
            J[i][j] += z * price[plaquettes[0]]
            V[i][j] += z * sum(price[v] for v in plaquettes)
        assert V[i][j] == L*J[i][j]
    Id = [[F(i == j) for j in range(3)] for i in range(3)]
    zero = [[F(0)]*3 for _ in reps]
    U, dU = [Id], [zero]
    for _ in range(5*n):
        dU.append(add(multiply(dU[-1], T), multiply(U[-1], V)))
        U.append(multiply(U[-1], T))
    Z = [trace(A) for A in U]
    for m in range(1, 5*n+1):
        assert Z[m] == sum(v**(m*L) for v in [F(1, 3), F(1, 12), F(7, 48)])
    h = n//2
    insert = multiply(multiply(U[n//4], J), U[h - n//4 - 1])
    mean = trace(multiply(insert, U[h])) / Z[n]
    def law(m):
        return [U[h][i][j]*U[m-h][j][i]/Z[m] for i, j in product(range(3), repeat=2)]
    base = law(n)
    psi = [n*L*(insert[i][j]/U[h][i][j] - mean)
           for i, j in product(range(3), repeat=2)]
    def dot(g, f):
        return sum(u*v*w for u, v, w in zip(base, g, f))
    assert dot(psi, [1]*9) == 0
    assert dot(psi, psi) == (n*L)**2 * (trace(multiply(insert, insert))/Z[n] - mean**2)
    R = {}
    for m in [15, 18, 21, 24, 36]:
        R[m] = [u/v-1 for u, v in zip(law(m), base)]
        dH = (m*trace(dU[n])/Z[n] - n*trace(dU[m])/Z[m]) / (m-n)
        assert dot(R[m], psi) == -F(m-n, m)*dH
    for m, k in product(R, repeat=2):
        assert dot(R[m], R[k]) == Z[n]*Z[m+k-n]/Z[m]/Z[k] - 1
    D = dot(R[2*n], R[2*n])
    assert D > 0 and dot(psi, psi) > 0
    for w in [F(1, 3), F(1), F(7)]:
        e = [r - v/w for r, v in zip(R[2*n], psi)]
        assert w*dot(e, e) == w*D + dot(psi, psi)/w - 2*dot(R[2*n], psi)
    m = 3*n//2
    Q = Z[m]**2/(Z[n]*Z[2*n])
    X = Z[n]**2/Z[2*n]
    assert X/Q == Z[n]**3/Z[m]**2 and 0 < Q < 1
    assert Q*dot(R[m], R[m]) == 1-Q
    C = dot(R[m], psi)
    assert -3*C == 3*trace(dU[n])/Z[n] - 2*trace(dU[m])/Z[m]
    means = {k: trace(dU[k])/Z[k]/k/L for k in (n,m,2*n)}
    l0 = (means[n]-2*Q*means[m]+Q*means[2*n])/(1-Q)
    l1 = (means[2*n]-2*Q*means[m]+Q*means[n])/(1-Q)
    curvature(Q, dot(R[2*n], psi), C, n*L*(means[n]-l0), n*L*(means[n]-l1))
    for theta in [F(1, 2), F(1), F(10000)]:
        e = [theta*Q*r - 3*v/2 for r, v in zip(R[m], psi)]
        assert dot(e, e)/(theta*Q) == theta*(1-Q) - 3*C + 9*dot(psi, psi)/(4*theta*Q)
    print("LOCAL  S3 Wilson   all 25 Gram entries and all 5 responses exact")
    print("TRIANGLE  S3 Wilson   t=3/2 angle, sign and 3 squares exact")


def quaternion():
    # Conditional fundamental SU(2). The six staples sum to r e_0.
    # E_0(z^(2k)) is the k-th Catalan number divided by 4^k.
    # 3 E_t z = t E_t(1-z^2), t=beta r. Check unnormalized series.
    m = F(1)
    for k in range(100):
        nxt = m*F(2*k+1, 2*k+4)
        assert 3*nxt == (2*k+1)*(m-nxt)
        m = nxt
    print("LOCAL  SU(2) one-link Ward recurrence 100 terms exact")


# Dyadic-style fixed precision, here units of 10^-32.  Only nonnegative
# quantities are multiplied or divided as intervals in the next section.
P = 10**32


def ceildiv(n, d):
    return (n+d-1)//d


def sqrtbounds(n, d=1):
    s = isqrt(n*P*P//d)
    return s, s+1


def mul(a, b):
    assert min(*a, *b) >= 0
    return a[0]*b[0]//P, ceildiv(a[1]*b[1], P)


def div(a, b):
    assert a[0] >= 0 and b[0] > 0
    return a[0]*P//b[1], ceildiv(a[1]*P, b[0])


def arctan_inv(n, N=40):
    def term(k):
        return F((-1)**k, (2*k+1)*n**(2*k+1))
    f = sum(term(i) for i in range(N))
    return f, f+term(N)


def pi():
    a, b = arctan_inv(5), arctan_inv(239)
    v = (16*a[0]-4*b[1])*P, (16*a[1]-4*b[0])*P
    return int(v[0]), int(v[1])+1


def expminus(a):
    # Compute exp(x/1024) with the 32nd term retained, then invert
    # and square ten times.  For x/1024 <= 1 the tail is < 2/33!.
    assert 0 <= a[0] <= a[1] <= 1024*P
    y = (a[0]//1024, ceildiv(a[1], 1024))
    lo, hi = term = P, P
    for j in range(1, 33):
        b, c = mul(term, y)
        term = (b//j, ceildiv(c, j))
        lo += term[0]
        hi += term[1]
    assert prod(range(1, 34)) > 2*P
    z = div((P, P), (lo, hi+1))
    for _ in range(10):
        z = mul(z, z)
    return z


def ipow(v, n):
    acc = (P, P)
    while n:
        if n % 2:
            acc = mul(acc, v)
        v = mul(v, v)
        n //= 2
    return acc


def uv():
    # Gamma(9/2,1) plus 6 oscillators at each nonzero lattice vector.
    # L(t-1) = t^(-9/2) product ((1-r)/(1-r^t))^6.
    ts = [17, 18, 20, 22, 24, 28, 32, 40, 48]  # sixteenths
    chosen = [F(i, 10**7) for i in
              [14982731, -16881106, 25382078, -41005387, 36325637,
               -20883444, 10650307, -2298659, 405437]]
    radius = 18
    n2 = Counter(x*x+y*y+z*z for x,y,z in
                 product(range(-radius, radius+1), repeat=3))
    del n2[0]
    PI = pi()
    assert 3*P < PI[0] < PI[1] < F(22, 7)*P
    # exp(3) > 20 by its positive Taylor sum, so r <= 20^-q
    # outside ||k||_inf = q.  The shell has 24 q^2 + 2 points.
    e, t = F(1), F(1)
    for i in range(1, 13):
        t *= F(3, i)
        e += t
    assert e > 20
    q = radius+1
    assert F((q+1)**2, q**2*20) < F(1, 2)
    # 1 - product(1-r)^6 <= 6 sum r.  Bound by a geometric tail.
    loss = ceildiv(12*P*(24*q*q+2), 20**q)
    L = {}
    for m in set(ts) | {u+v-16 for u, v in product(ts, repeat=2)}:
        L[m] = sqrtbounds(16**9, m**9)
    for k, count in n2.items():
        y = mul(PI, sqrtbounds(k))
        t = expminus((y[0]//16, ceildiv(y[1], 16)))
        b = ipow(t, 16)
        for m in L:
            b2 = ipow(t, m)
            r = div((P-b[1], P-b[0]), (P-b2[1], P-b2[0]))
            L[m] = mul(L[m], ipow(r, 6*count))
    for m in L:
        L[m] = mul(L[m], (P-loss, P))
    q = div(mul(L[24], L[24]), L[32])
    assert F(68240320,10**9)*P < q[0] <= q[1] < F(68240321,10**9)*P
    assert F(8, 9)**9 < F(3, 4)**2
    print("CURVATURE  d=3 q interval / 10^9 =", q[0]//10**23, ceildiv(q[1],10**23))
    g = [F(3*(m-16), 2*m) for m in ts]
    v = 2*sum(a*b for a, b in zip(chosen, g))
    for i, j in product(range(len(ts)), repeat=2):
        m, k = ts[i], ts[j]
        lo, hi = div(L[m+k-16], mul(L[m], L[k]))
        if m == k == 32:
            assert F(5903044, 100000) < F(lo, P)-1 <= F(hi, P)-1 < F(5903045, 100000)
        c = chosen[i]*chosen[j]
        v -= c*(F(hi if c > 0 else lo, P)-1)
    # By 2 v.g - v.G.v <= g.G^(-1).g this is a rigorous lower bound.
    assert v > F(4103, 100000)
    print("PROJECTION  J_3 > 0.04103   59.03044 < D_inf < 59.03045")
    print("PROJECTION  certified objective lower bound (rounded down)", int(v*10**9), "/ 10^9")


if __name__ == "__main__":
    cube()
    grid()
    blocks()
    record()
    triangle()
    s3()
    quaternion()
    uv()
