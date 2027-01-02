"""AS1–4, exact scalar/matrix regression. Synthetic controls only.
Run with python3 -B ym_spectral.py. Only the standard library is used.
"""
from fractions import Fraction as F

def check(truth, msg):
    if not truth:
        raise ArithmeticError(msg)

def matrix(rows):
    return tuple(tuple(F(x) for x in row) for row in rows)

def identity(n):
    return matrix([[i == j for j in range(n)] for i in range(n)])

def transpose(a):
    return tuple(zip(*a))

def mul(a, b):
    return matrix([[sum(x*y for x, y in zip(row, col)) for col in transpose(b)]
                   for row in a])

def scale(c, a):
    return matrix([[c*x for x in row] for row in a])

def plus(a, b):
    return matrix([[x+y for x, y in zip(row, col)] for row, col in zip(a, b)])

def diff(a, b):
    return plus(a, scale(-1, b))

def top(a):
    return matrix([row[:2] for row in a[:2]])

def det(a):
    return a[0][0]*a[1][1] - a[0][1]*a[1][0]

def inf_norm(a):
    return max(sum(abs(x) for x in row) for row in a)

def positive(a):
    # Number of strictly positive eigenvalues of a symmetric real 2 x 2.
    check(a == transpose(a), "symmetric test")
    return 1 if det(a) < 0 else (1+int(det(a) > 0) if a[0][0]+a[1][1] > 0 else 0)

def parameters(n, g):
    check(n >= 16 and 0 < g <= 1, "AS4 range")
    m = 0
    while 2**m * g < 192*n:
        m += 1
    return m, F(g, 14400*n*m)

def moments(G, m):
    p = identity(len(G))
    out = [top(p)]
    for _ in range(m):
        p = mul(p, G)
        out.append(top(p))
    return out

def returns(M):
    A = [None]
    for j in range(1, len(M)):
        a = M[j]
        for i in range(1, j):
            a = diff(a, mul(A[i], M[j-i]))
        A.append(a)
    return A

def evaluate(A, s):
    # Schur polynomial at threshold s for the raw transfer
    out = scale(0, identity(2))
    for a in reversed(A[1:]):
        out = plus(a, scale(F(1)/s, out))
    return out

def sensor(A, x, n, g, eta):
    """Preconditions: AS4 moment errors, x^m >= ||Rhat_m|| / 4,
    true QTQ norm <= 1/4, complete rank-two retained space.
    No call to an eigenvalue or Perron oracle is made here.
    """
    m = len(A)-1
    y = 1+F(g, 4*n)
    e = 6*m*eta
    check(5*e < 1, "small perturbation")
    err = 25*e/(1-5*e) + F(4, 2**m)
    check(err <= F(g, 24*n), "budget")
    upper = diff(evaluate(A, x), scale(x*(1-err), identity(2)))
    lower = diff(evaluate(A, x*y), scale(x*(y+err), identity(2)))
    return positive(upper) <= 1 and positive(lower) >= 1

def test():
    n, g = 16, F(1)
    m, eta = parameters(n, g)
    O = scale(F(1, 3), matrix([[2, 2, -1], [2, -1, 2], [1, -2, -2]]))
    check(mul(transpose(O), O) == identity(3), "orthogonality")
    G = mul(mul(O, matrix([[1, 0, 0], [0, F(3, 20), 0], [0, 0, F(1, 10)]])), transpose(O))
    check(G[2][2] <= F(1, 4), "tail block")
    M = moments(G, m)
    A = returns(M)
    check(mul(M[1], M[2]) != mul(M[2], M[1]), "noncommuting moments")
    B = matrix([G[2][:2]])
    for j in range(2, m+1):
        check(A[j] == scale(G[2][2]**(j-2), mul(transpose(B), B)), "return order")
    check(det(A[2]) == 0, "singular excursion Gram")
    # Each added matrix has operator norm eta/2. Since ||M_j|| >= 8/9, the budget holds.
    noise = matrix([[0, 1], [1, 0]])
    H = [M[0]] + [plus(a, scale((-1)**j*eta/2, noise)) for j, a in enumerate(M[1:], 1)]
    Ahat = returns(H)
    x = 1-F(1, 2*n)
    check(4*x**m >= inf_norm(H[m]), "coarse scale")
    check(sensor(Ahat, x, n, g, eta), "noncommuting rational example")
    # Check all recovered coefficients jointly, in a stronger row-sum norm in this fixture.
    e = 6*m*eta
    check(sum(inf_norm(diff(Ahat[j], A[j]))/x**j for j in range(1, m+1))
          <= 25*e/(1-5*e), "joint perturbation")
    check(positive(matrix([[0, 0], [0, 1]])) == 1, "threshold equality")
    for n, g in [(16,F(1)),(64,F(1,2)),(256,F(1,7))]:
        m, eta = parameters(n, g)
        x = 1-F(g, 2*n)
        check(2*x**m >= 1, "nonempty bracket")
        for tag, second, want in [
            ("tight gapped", 1-F(g,n), True),
            ("massive control", 1-F(1,n), True),
            ("Coulomb slow", 1-F(1,n*n), False),
            ("center tunneling", 1-F(1,2**n), False),
            ("degenerate", F(1), False)]:
            A = [None, matrix([[1,0],[0,second]])]+[scale(0, identity(2))]*(m-1)
            check(sensor(A, x, n, g, eta) == want, tag)
        # A scalar positive probe misses a slow atom of arbitrarily small weight.
        eps = F(1, 2**n)
        slow = 1-F(1,n*n)
        fast = 1-F(1,n)
        check(0 < slow**n-fast**n and 0 < eps*(slow**n-fast**n) <= eps, "rare")
        # Cutting away the slow sector violates the assumed Q-tail.
        check(slow > F(1,4), "illegal truncation")
    print("AS1-AS4: PASS | exact rational multiples, threshold equality, noncommuting")
    print("singular Gram, joint errors, 15 diagonal cases, rare and missing-sector controls")
    print("Synthetic only. No Wilson integral or continuum limit was certified.")

if __name__ == "__main__":
    test()
