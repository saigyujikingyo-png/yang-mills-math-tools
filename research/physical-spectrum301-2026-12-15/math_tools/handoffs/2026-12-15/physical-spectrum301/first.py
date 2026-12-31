"""Finite checks for SP4 and SP7-SP15. Standard library only."""
from fractions import Fraction as F
from itertools import product
from math import acosh, cosh, exp, factorial, isqrt, log, pi, sqrt, tanh
import cmath


def transpose(M):
    return list(map(list, zip(*M)))


def matmul(M, N):
    return [[sum(a*b for a, b in zip(row, col)) for col in zip(*N)] for row in M]


def trace(M):
    return sum(row[i] for i, row in enumerate(M))


def inverse(M):
    n = len(M)
    B = [list(row) + [F(i == j) for j in range(n)] for i, row in enumerate(M)]
    for j in range(n):
        k = next(k for k in range(j, n) if B[k][j])
        B[j], B[k] = B[k], B[j]
        B[j] = [x/B[j][j] for x in B[j]]
        for i in range(n):
            if i != j:
                B[i] = [x - B[i][j]*y for x, y in zip(B[i], B[j])]
    return [row[n:] for row in B]


def polynomial_product(P, Q, n):
    return [sum(P[i]*Q[k-i] for i in range(k+1)) for k in range(n+1)]


def analytic_branch(A, d, j):
    """Compute the eigenpair of D+uA recursively in gauge v_j=1."""
    n = len(d)
    vec = [[F(i == j) for i in range(n)]]
    eta = [d[j]]
    for k in range(1, n+1):
        g = [sum(x*y for x, y in zip(row, vec[-1])) for row in A]
        eta.append(g[j])
        vec.append([(g[i] - sum(eta[l]*vec[k-l][i] for l in range(1, k+1)))
                    / (d[j]-d[i]) if i != j else F(0) for i in range(n)])
    # h_j / exp(A_jj), using b' = (log b)' b.
    h = [F(1)]
    for k in range(1, n):
        h.append(sum(l*eta[l+1]*h[k-l] for l in range(1, k+1))/k)
    return h


def recover_trace_powers(A, d):
    n = len(d)
    powers = [F(0)]*(n+1)
    for j in range(n):
        h = analytic_branch(A, d, j)
        eta = [d[j], A[j][j]]
        for k in range(1, n):
            eta.append(h[k] - sum((l*eta[l+1]*h[k-l] for l in range(1, k)), F(0))/k)
        current = [F(1)] + [F(0)]*n
        for k in range(1, n+1):
            current = polynomial_product(current, eta, n)
            powers[k] += current[k]
    current = A
    for k in range(1, n+1):
        assert powers[k] == trace(current)
        current = matmul(current, A)


def check_formal():
    count = 0
    for n in range(1, 7):
        d = [F(i+1, n) for i in range(n)]
        for seed in range(9):
            # Unnormalized additive scalar, retained to keep rational arithmetic.
            A = [[F((i+j+seed+1)*(i*j+1) % 11, 7) if i != j
                  else -F(2*i+seed+4, 5) for j in range(n)] for i in range(n)]
            recover_trace_powers(A, d)
            count += n
    print("SP12 exact trace powers", count)


def check_windows():
    count = 0
    for n in range(1, 7):
        d = [F(i+1, n) for i in range(n)]
        W = [[x**k for x in d] for k in range(n)]
        for seed in range(1, 8):
            # K0=I+vv* has a symmetric logarithm with nonnegative off-diagonal.
            v = [F(i+1, seed) for i in range(n)]
            K0 = [[F(i == j)+v[i]*v[j] for j in range(n)] for i in range(n)]
            Z = trace(matmul(K0, K0))
            J = [[x*x/Z for x in row] for row in K0]
            pi0 = list(map(sum, J))
            assert sum(pi0) == 1
            m = [sum(p*x**k for p, x in zip(pi0, d)) for k in range(2*n+1)]
            moment = [[m[i+j] for j in range(n)] for i in range(n)]
            c = [row[0] for row in matmul(inverse(moment), [[-m[n+i]] for i in range(n)])]
            c.append(F(1))
            assert all(sum(a*x**i for i, a in enumerate(c)) == 0 for x in d)
            assert sum(a*m[i+n] for i, a in enumerate(c)) == 0
            B = matmul(matmul(W, J), transpose(W))
            U = inverse(W)
            J2 = matmul(matmul(U, B), transpose(U))
            assert J2 == J
            for i, j in product(range(n), repeat=2):
                y = Z*J2[i][j]
                x = F(isqrt(y.numerator), isqrt(y.denominator))
                assert x*x == y and x == K0[i][j]
                count += 1
    print("SP14-SP15 exact recovered entries", count)


def check_three():
    # Off-diagonal (12,13,23)=(x,y,x).  Use x^2,y^2,x^2*y in Q.
    pairs = [(F(1), F(32, 5), F(4)), (F(4), F(2, 5), F(4))]
    def det_values(lam, z):
        a, b, c = [lam-z*F(j, 3) for j in range(1, 4)]
        # The remaining term -2*x^2*y is a common multiple of sqrt(2/5).
        return [(a*b*c-(a+c)*xx-b*yy, -2*prod) for xx, yy, prod in pairs]
    for xx, yy, prod in pairs:
        assert xx**2*yy == prod**2*F(2, 5)
    for lam, z in product(range(-5, 6), repeat=2):
        p, q = det_values(lam, z)
        assert p == q
    # Independent antipodal recovery on the odd vector (1,0,-1).
    angles = []
    for xx, yy, _ in pairs:
        y = sqrt(yy)
        plus, minus = ((y+a*sqrt(yy+8*xx))/2 for a in (1, -1))
        Z = exp(plus)+exp(minus)+exp(-y)
        angles.append((Z, exp(-y/2)/sqrt(Z)))
    assert abs(angles[0][0]-angles[1][0]) < 1e-12
    assert abs(angles[0][1]-angles[1][1]) > 0.03
    print("three-state exact pencil checks", 121,
          "odd K eigenvalues", *(f"{a[1]:.8f}" for a in angles))


def check_two():
    maxerr = 0.
    inequalities = 0
    for b in (0.125, 0.5, 1., 2., 4., 8., 16., 32.):
        tau = exp(-2*b)/(1+exp(-2*b))
        atom = 1/(2*cosh(b))
        assert abs(acosh(1/(2*atom))-b) < 1e-12
        # Closed paths with 2k jumps. Conditional moments are beta(k,k).
        masses = [b**(2*k)/factorial(2*k)/cosh(b) for k in range(72)]
        assert abs(masses[0]-2*atom) < 1e-13
        assert abs(sum(masses)-1) < 1e-13
        moments = [1.] + [masses[0]/2]*32
        for k, p in enumerate(masses[1:], 1):
            v = p
            for l in range(1, 33):
                v *= (k+l-1)/(2*k+l-1)
                moments[l] += v
        assert abs(moments[2]-0.25-tanh(b)/(4*b)) < 1e-13
        for z in (-1.5, -0.5, 0.125, 0.5, 1., 1.5):
            G = exp(z/2)*cosh(sqrt(b*b+z*z/4))/cosh(b)
            G_series = sum(m*z**l/factorial(l) for l, m in enumerate(moments))
            maxerr = max(maxerr, abs(G-G_series))
            cutoff = (1-tau)*exp(z/2)
            bound = (1+abs(z))*tau+z*z*exp(abs(z))*(1-tau)/log(1/tau)
            assert abs(G-cutoff) <= bound+1e-13
            inequalities += 1
    assert maxerr < 1e-12
    print("SP4 two-state bounds", inequalities,
          "SP6-SP9 path vs trace max error", f"{maxerr:.2e}")


def check_demodulate():
    a, c, b = -0.2, 0.3, 0.7
    d = (1/3, 1.)
    norm = (a+c)/2+log(2*cosh(sqrt((a-c)**2/4+b*b)))
    a, c = a-norm, c-norm
    atoms = (exp(a), exp(c))
    def characteristic(t):
        u = 1j*t
        v = cmath.sqrt(((a-c+u*(d[0]-d[1]))/2)**2+b*b)
        return 2*cmath.exp((a+c+u*sum(d))/2)*cmath.cosh(v)
    errors = []
    for cycles in (8, 32, 128, 512):
        length = 3*pi*cycles
        points = cycles*24
        coeff = [0j, 0j]
        for p in range(points):
            t = length*(1+(p+0.5)/points)
            phase = [cmath.exp(1j*t*x) for x in d]
            residual = 1j*t*(characteristic(t)-sum(w*u for w, u in zip(atoms, phase)))
            for j in range(2):
                coeff[j] += residual*phase[j].conjugate()/points
        recovered = a*a+c*c+2*sum(x*v/w for x, v, w in zip(d, coeff, atoms))
        errors.append(abs(recovered-(a*a+c*c+2*b*b)))
    assert errors[-1] < 0.001 and all(x > y for x, y in zip(errors, errors[1:]))
    print("SP11-SP12 numerical trace-square errors", *(f"{e:.4e}" for e in errors))


def check_hidden():
    spectra = ((F(2, 3), F(1, 3)), (F(2, 3), F(1, 6), F(1, 6)))
    assert all(sum(x) == 1 and x[0] == F(2, 3) for x in spectra)
    for base in ((F(1),), (F(3, 5), F(1, 5), F(1, 5))):
        for spec in spectra:
            products = [x*y for x in base for y in spec]
            assert sum(products) == 1 and max(products) == max(base)*F(2, 3)
    print("hidden multiplicities", *(3*len(w) for w in spectra), "same top weight multiplier 2/3")


if __name__ == "__main__":
    check_formal()
    check_windows()
    check_three()
    check_two()
    check_demodulate()
    check_hidden()
