"""Exact finite checks for the time-slice criterion. No files or network."""
from itertools import product

import sympy as sp


Q = sp.Rational


def check_squares():
    """Check all scalar coefficients in the three-projection inequality."""
    b = sp.Symbol("b", positive=True)
    s = sp.sqrt(2) * b
    u = (1 + b - b**2) / (1 + b)
    r = [u - (b + j + u)**2 / (4 * (b + b*j/2 + j*j)) for j in range(3)]
    c = [s * (s + j - 1) / ((1 - s) * (s + j)) for j in range(3)]
    target = (14 - 4*sp.sqrt(2) + (16 + 5*sp.sqrt(2))*b
              + (16*sp.sqrt(2) - 8)*b**2)
    assert sp.cancel(r[0] + (1-2*b**2)**2 / (4*b*(1+b)**2)) == 0
    assert sp.cancel(r[1] + c[1]*r[0]) == 0
    assert sp.cancel((r[2] + c[2]*r[0])*8*(1+b)**2*(2+b)*(2+s) - target) == 0
    assert sp.cancel(1 - sp.sqrt(2)*s - (1 - 2*b)) == 0
    t = sp.Symbol("s", positive=True)
    a = t**2/(1-t**2)
    d = t*(1+t)/((1-t)*(2+t)) - a
    assert sp.cancel(d/(1+a)**2 - t*(1-t**2)/(2+t)) == 0
    for m in range(2, 21):
        weights = [j*(m+1-j) for j in range(1, m+1)]
        off = [sum(x*y for x, y in zip(weights, weights[k:])) for k in range(m)]
        assert off == sorted(off, reverse=True)
        assert off[0] - off[1] == sum(weights) == m*(m+1)*(m+2)//6
        assert off[1] == (m-1)*m*(m+1)*(m+2)*(m+3)//30


def positive(A):
    """Sylvester test via exact Schur complements, in the given basis."""
    assert A == A.T
    while A.rows:
        assert A[0, 0] > 0
        A = A[1:, 1:] - A[1:, :1]*A[:1, 1:]/A[0, 0]


def semidefinite(A):
    assert A == A.T
    while A.rows:
        if A[0, 0] == 0:
            assert A[0, :].is_zero_matrix
            A = A[1:, 1:]
        else:
            assert A[0, 0] > 0
            A = A[1:, 1:] - A[1:, :1]*A[:1, 1:]/A[0, 0]


def configurations(n):
    return list(product(range(2), repeat=n))


def laplacian(weights):
    """Unnormalized Dirichlet form for unit-rate, one-bit heat baths."""
    n = len(weights)
    H = sp.zeros(n)
    for i in range(n):
        for k in range(n.bit_length() - 1):
            j = i ^ (1 << k)
            if j < i:
                continue
            c = weights[i]*weights[j]/(weights[i]+weights[j])
            H[i, i] += c
            H[j, j] += c
            H[i, j] -= c
            H[j, i] -= c
    return H


def variance(w):
    return sp.diag(*w) - w*w.T/sum(w)


def path(T, left, right, m):
    return sp.Matrix([sp.prod(T[i, j] for i, j in zip((left,)+x, x+(right,)))
                      for x in configurations(m)])


def two_site_correlation_squared(w):
    a, b, c, d = w
    return (a*d-b*c)**2 / ((a+b)*(a+c)*(c+d)*(b+d))


def local_tests():
    T = sp.Matrix([[2, 1], [1, 5]])
    U = sp.Matrix([[17, 1], [1, 17]])
    rho = Q(72, 145)
    assert two_site_correlation_squared(path(T, 0, 0, 2)) == Q(18, 35)**2
    assert Q(18, 35) > Q(1, 2)
    for i, j in configurations(2):
        w = path(T, i, j, 3)
        # Fix f(111)=0 to remove additive constants.
        positive((laplacian(w) - Q(11, 30)*variance(w))[:-1, :-1])
        assert two_site_correlation_squared(path(U, i, j, 2)) == rho**2
        w = path(U, i, j, 3)
        v = sp.Matrix([2*x[0] + 3*x[1] + 2*x[2] for x in configurations(3)])
        assert (v.T*(laplacian(w)-Q(3, 10)*variance(w))*v)[0] < 0
    assert (2*Q(19, 30)**2) < (2*Q(5, 8)/(1 + Q(5, 8)**2))**2
    return T, U


def alternating(T, rho2, sharp):
    """Six-site ring: test conditional-projection energy and variance bounds."""
    states = configurations(3)
    J = sp.Matrix(8, 8, lambda i, j: sp.prod(
        T[states[i][k], states[j][k]] * T[states[j][k], states[i][(k+1) % 3]]
        for k in range(3)))
    x, y = J*sp.ones(8, 1), J.T*sp.ones(8, 1)
    B = sp.diag(*[1/v for v in y])*J.T
    Le = sum((laplacian(J[:, i]) for i in range(8)), sp.zeros(8))
    Lo = sum((laplacian(J.T[:, i]) for i in range(8)), sp.zeros(8))
    for E, O in [(Le, Lo), (variance(x), variance(y))]:
        defect = rho2*E - B.T*O*B
        semidefinite(defect)
        uniform_spin = sp.Matrix([2*sum(t)-3 for t in states])
        assert (defect*uniform_spin).is_zero_matrix == sharp


def wall_test(T, rho2):
    """One wall, opposite walls and the original reflected product on a circle."""
    M = 10
    O = sp.diag(1, -1)
    Z = (T**(2*M)).trace()
    K = T**M
    def insertion(r, j):
        return T**(j+1)*O*T**(r-j-1) - T**(j+2)*O*T**(r-j-2)
    W = insertion(M, 0)
    gram = (W.T*W).trace()/Z
    assert gram > 0
    for j in range(1, 6):
        A = insertion(M, j)
        joint = insertion(2*M, j)
        assert joint.trace() == 0
        den = T**(2*M)
        for i in range(2):
            # Conditional expectation of the rotated two-wall prediction.
            assert joint[i, i] == (T**j*W*T**(M-j))[i, i]
        single = sum(joint[i, i]**2/den[i, i] for i in range(2))/Z
        both = sum(K[i,k]**2 * (A[i,k]/K[i,k])**2 for i,k in configurations(2))/Z
        assert 0 < single < both == (A.T*A).trace()/Z
        n = min(j, M-j)//2
        assert single*sp.chebyshevt(n, 2/rho2-1)**2 <= gram


def blind_direction():
    """Three internal states, E_1=log 16 and E_2=log 32 per step."""
    u, v = sp.Matrix([1, -1, 0])/sp.sqrt(2), sp.Matrix([1, 1, -2])/sp.sqrt(6)
    J = sp.ones(3)/3
    T = J + u*u.T/16 + v*v.T/32
    assert min(T) > 0 and T*sp.ones(3, 1) == sp.ones(3, 1)
    A = u*v.T + v*u.T
    for n in (6, 8, 10, 12):
        Z = (T**n).trace()
        p = Q(1, 16)**n/Z
        single = 0
        for i in range(3):
            g = (T*A*T**(n-1) - T**2*A*T**(n-2))[i, i]
            single += g**2 / ((T**n)[i,i]*Z)
        assert single/p <= 36*p
        # Check the finite binomial compensation independently.
        for K in (1, 2, 5):
            a = sum(sp.binomial(K, x)*p**x*(1-p)**(K-x)*Q(K+1, 1+x)
                    for x in range(K+1))
            assert a*p == 1-(1-p)**(K+1)
        W = T*A*T**(n//2-1) - T**2*A*T**(n//2-2)
        both = (W.T*W).trace() / (Z*p)
        assert both == Q(1, 4)*(Q(1, 2)**2+Q(1, 2)**(n-4))
        assert both > Q(1, 16) > single/p


def gram_test():
    """Penalized infimum detects the mass missed by all translated wall probes."""
    D = sp.diag(Q(1, 4), Q(1, 2), Q(3, 4))
    psi = sp.ones(3, 1)
    V = sp.Matrix.hstack(*[D**j*psi for j in range(3)])
    H = V.T*V
    h = V.T*psi
    R = sp.Symbol("R", positive=True)
    for wall, missed in [(sp.Matrix([[1, 1, 0]])/2, 1), (sp.Matrix([[1, 1, 1]])/2, 0)]:
        assert (H-V.T*wall.T*wall*V).is_positive_definite
        W = sum((D**j*wall.T*wall*D**j/2**(j+1) for j in range(3)), sp.zeros(3))
        K = V.T*W*V
        assert sp.limit((h.T*(H+R*K).inv()*h)[0], R, sp.oo) == missed
        # Looking only at degree zero would miss the blind direction.
        assert sp.limit(h[0]**2/(H[0, 0]+R*K[0, 0]), R, sp.oo) == 0


def magnetic_test():
    """Tree gauge on a spatial torus. Label the quaternions by ±1, ±2, ±3, ±4."""
    def mul(a, b):
        table = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
        return (1 if a*b > 0 else -1)*table[abs(a)-1][abs(b)-1]

    def inv(a):
        return a if abs(a) == 1 else -a

    t = sp.Symbol("t")
    assert sp.expand(sp.Matrix([[1, 1, 1], [1, 1, t], [1, t, 1]]).det() + (1-t)**2) == 0
    for size in (4, 6):
        def step(x, i):
            return tuple((z + (j == i)) % size for j, z in enumerate(x))

        def link(x, i, a):
            return i+2 if i == a and x[i] == size-1 else 1

        for a, b in product((-1, 0, 1), repeat=2):
            def edge(x, i):
                return mul(inv(link(x, i, a)), link(x, i, b))

            nneg = 0
            for x in product(range(size), repeat=3):
                for i, j in ((0, 1), (0, 2), (1, 2)):
                    f = mul(mul(edge(x, i), edge(step(x, i), j)),
                            inv(mul(edge(x, j), edge(step(x, j), i))))
                    assert abs(f) == 1
                    nneg += f < 0
            assert nneg == (size if {a, b} == {0, 1} else 0)


def main():
    check_squares()
    T, U = local_tests()
    for kernel, rho2, sharp in [(T, 2*Q(19, 30)**2, False), (U, (2*Q(72, 145))**2, True)]:
        alternating(kernel, rho2, sharp)
        wall_test(kernel, rho2)
    blind_direction()
    gram_test()
    magnetic_test()
    print("PASS: scalar identities, bridges, six-site rings, OS walls, hidden mass, Wilson seams")


if __name__ == "__main__":
    main()
