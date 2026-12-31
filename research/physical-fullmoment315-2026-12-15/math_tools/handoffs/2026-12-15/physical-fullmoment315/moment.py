"""Finite checks for Frequency398, Python standard library. No file writes."""
from fractions import Fraction as F
from math import ceil, exp, factorial, fsum, isqrt, log, pi, sin, sqrt, cos, comb
from random import Random


def geometry():
    count = 0
    for source in [F(13, 7), F(81, 4), F(1000), F(9911, 11)]:
        for t in [F(7, 4), F(1), F(5, 3), F(11, 5)]:
            q = ceil(source / t)
            u = source / q
            assert 0 <= t-u < t*t/source
            L, v, Q = source, u, q
            for j in range(1, 9):
                for kappa in [F(1), F(1, 2)]:
                    S, time = 2*kappa*L, kappa*v
                    bF, bG = (1, F(1, 2)) if kappa == 1 else (F(1, 2), 1)
                    assert bF*L*v == bG*S*time
                    assert S/time == 2*Q
                    L, v, Q = S, time, 2*Q
                R = 2**j
                assert (L, v, Q) == (source*R, u/R, q*R*R)
                for r in range(1, 20):
                    theta = F(r, 20)
                    lam = (1-theta)/(R-theta)
                    assert (1-lam)*theta + lam*R == 1
                    # Coefficients of L(T,theta*x), L(T,x), L(RT,x)
                    lhs = ((1-lam)/lam, -1/lam, 1)
                    rhs = ((R-1)/(1-theta), -(R-1)*theta/(1-theta)-R, 1)
                    assert lhs == rhs
                    assert 6*(1-lam) + lam*(6+4*j) == 6+4*j*lam
                    assert 2*(1-lam)+(2+2*j)*lam == 2+2*j*lam
                    count += 1
    print("F1_F2_rational", count)


def peak():
    count = 0
    for X in [F(3, 2), F(2), F(3), F(7)]:
        for a in [F(1, 1024), F(1, 9), F(2, 3)]:
            C0 = 8*(2*X-1)/a
            for i in range(1, 101):
                x = 1+(X-1)*F(i, 100)
                lam = (x-1)/(2*x-1)
                assert (1-lam) + lam*2*x == x
                assert lam >= (x-1)/(2*X-1)
                assert lam*a*C0/(2*(x-1)) >= 4
                count += 1
    print("F0_uniform", count)


def holder():
    rng = Random(398)
    count = 0
    for R in (2, 4, 8, 16):
        j = R.bit_length()-1
        for i in range(1, 16):
            theta = i/16
            lam = (1-theta)/(R-theta)
            for _ in range(25):
                pairs = [(rng.randint(1, 10**6), rng.uniform(-10, 3))
                         for _ in range(40)]
                K = 500000
                H = lambda p, t: fsum(k**p*exp(t*mu) for k, mu in pairs if k >= K)
                assert H(2, 1) <= ((H(2, theta)**(1-lam)*H(2+2*j, R)**lam)
                                   * K**(-2*j*lam))*(1+1e-13)
                count += 1
    print("F8_holder", count)


def norm_moment(n):
    if n % 2:
        return 0
    return factorial(n)//(2**(n//2)*factorial(n//2))


def signed():
    # Expand H first, then integrate each power of Y over a standard Gaussian.
    count = 0
    for n in range(13):
        for m in range(15):
            c = sum(F((-1)**i * norm_moment(2*n + 2*i),
                      (2*m+1)*factorial(2*i)*2**(m-i)*factorial(m-i)*factorial(2*n))
                    for i in range(m+1))
            target = F((-1)**m, factorial(2*m+1)*2**(n-m)*factorial(n-m)) if n >= m else 0
            assert c == target
            count += 1
    # Integrate the two real variables, independently of the coefficient check.
    ny, nb = 400, 80
    def grid(n, lo, hi):
        h = (hi-lo)/n
        return [(lo+i*h, h*(1 if i in (0, n) else 4 if i % 2 else 2)/3)
                for i in range(n+1)]
    maxerr = 0.0
    for z in [0.0, -0.4, 0.75, 1.0]:
        Y = [(y, w*exp(-y*y/2)/sqrt(2*pi)*fsum(
            v*exp((z*b)**2/2)*cos(z*b*y) for b, v in grid(nb, 0, 1)))
             for y, w in grid(ny, -12, 12)]
        for r in [0, 0.25, -0.5, 1.0]:
            val = fsum(w*exp(r*y) for y, w in Y)
            exact = exp(r*r/2)*(sin(r*z)/(r*z) if r*z else 1.0)
            maxerr = max(maxerr, abs(val-exact))
    assert maxerr < 1e-9
    print("S2_rational", count, "quadrature", 16, "maxerr", f"{maxerr:.3g}")


def transfer_kernel():
    # A compact polynomial density is enough for these finite computations.
    # Its first and last N derivatives vanish.  The proof uses a smooth bump.
    moments = 0
    for N in (4, 6, 8, 10, 12):
        # kth moment of the Nth derivative of (1-r^2)^(N+1) on [-1,1].
        for k in range(N+1):
            val = sum(F((-1)**j*comb(N+1, j)*factorial(2*j)*2,
                        factorial(2*j-N)*(2*j-N+k+1))
                      for j in range(N//2, N+2) if (2*j-N+k) % 2 == 0)
            if k < N:
                assert val == 0
            else:
                assert val > 0
            moments += 1
    count, worst = 0, F(0)
    for N in (6, 8, 12):
        for p in range(2, N-2):
            for a, b in ((p-1, N-1), (p, N)):
                bound = F(1, 1-F(1, 2**a))+F(1, 1-F(1, 2**(b-a)))
                for z in range(67):
                    B = F(z+1, 7)
                    value = sum(min(K**a, K**a*(B/K)**b)
                                for K in (F(2)**j for j in range(-12, 21)))
                    assert value <= bound*B**a
                    worst = max(worst, value/(bound*B**a))
                    count += 1
    print("G6_kernel_moments", moments, "G7_dyadic", count,
          "max_bound_ratio", f"{float(worst):.6g}")


def partitions(n):
    values = [0]*(n+1)
    values[0] = 1
    for i in range(1, n+1):
        r = 1
        total = 0
        while (a := r*(3*r-1)//2) <= i:
            b = a+r
            total += (1 if r % 2 else -1)*(values[i-a]+(values[i-b] if b <= i else 0))
            r += 1
        values[i] = total
    # Independent finite-product check.
    aux = [1]+[0]*300
    for r in range(1, 301):
        for i in range(r, 301):
            aux[i] += aux[i-r]
    assert aux == values[:301]
    return values


def fixtures():
    nmax = 24000
    P = partitions(nmax//2)
    C, M, A, v1, v2 = [], [], [], [], []
    for n in range(nmax+1):
        c = sum((1 if m == 0 else 2)*P[(n-m*m)//2]
                for m in range(n % 2, isqrt(n)+1, 2))
        m = 2**(isqrt(n)//5)
        a = n**3*c//(2**24*(m+1)**4)
        assert 0 <= a*(m+1)**2 <= c
        C.append(c)
        M.append(m)
        A.append(a)
        v1.append(a*m*(m+1)*(m+2)//3)
        v2.append(a*m*(m+1)**2*(m+2)//6)
    for m in range(1, 301):
        assert 2*sum(k*(m+1-k) for k in range(m+1)) == m*(m+1)*(m+2)//3
        assert 2*sum(k*k*(m+1-k) for k in range(m+1)) == m*(m+1)**2*(m+2)//6
    count = 0
    for n in range(4000, 12001):
        for N in [16*n//9, 49*n//25]:
            assert A[n] > 0
            assert 12*N-1 <= 2*(12*n-1)
            assert M[N] >= 8*M[n]
            # Worst l, B on this shell under B<=M[n] and |l|<=4B.
            assert A[N]*(M[N]+1-4*M[n]) >= M[n]**2*A[n]*(M[n]+1)**2
            count += 1
    print("M1_nonnegative", nmax+1, "triangle", 600, "M2_exact", count)
    print("T relative_inversion_error Eabs E2/T^6 normalized_to_limit")
    for T in [40, 60, 80, 100, 120, 160, 200, 240]:
        vals = [exp(-pi/T*(n-1/12)) for n in range(nmax+1)]
        Z = fsum(c*w for c, w in zip(C, vals))
        Zinv = fsum(c*exp(-pi*T*(n-1/12)) for n, c in enumerate(C[:6]))
        err = abs(Z/Zinv-1)
        assert err < 2e-13
        avg1 = fsum(v*w for v,w in zip(v1, vals))/Z
        ratio = fsum(v*w for v,w in zip(v2, vals))/(Z*T**6)
        scaled = ratio*(6*2**24*12**3)
        assert .8 <= scaled <= 2
        print(T, f"{err:.3g}", f"{avg1:.6g}", f"{ratio:.6g}", f"{scaled:.7f}")


if __name__ == "__main__":
    geometry()
    peak()
    holder()
    signed()
    transfer_kernel()
    fixtures()
