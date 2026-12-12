"""Independent exact checks. Run with python3 -B and SymPy. No file or network I/O."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod

import sympy as sp


def upper(x):
    scale = 10**14
    return Q(-(-x * scale // 1), scale)


def series(x, order):
    """Partial sum plus a geometric tail. order=None means exp(x)."""
    n = 32
    if order is None:
        term = lambda j: x**j / factorial(j)
    else:
        term = lambda j: (x / 4)**j / (factorial(j) * factorial(j + order))
    lo = sum(term(j) for j in range(n + 1))
    ratio = term(n + 2) / term(n + 1)
    assert 0 < ratio < 1
    return lo, lo + term(n + 1) / (1 - ratio)


def local_inputs():
    # Recompute the losses from the odd-power series of 2 atanh(z).
    for y, cap, loss in [(".5", ".2519", ".00906"), (".2519", ".12755", ".00225"),
                         ("2.5", "1.0972", ".19073"), ("1.0972", ".53921", ".04415")]:
        x, y = Q(5, 2), Q(y)
        d = x*x + y*y
        flo, fhi = series(d, 1)
        plo, phi = series(d, 2)
        base = series((x-y)**2, 1)[0] if x != y else Q(1)
        assert x*y*phi / (2*flo) < Q(cap)
        z = upper((fhi - base)/(fhi + base))
        assert 0 < z < 1
        log_bound = 2 * (sum(z**j / j for j in range(1, 44, 2))
                         + z**45/(45*(1 - z*z)))
        assert log_bound - x*y*plo / (2*fhi) < Q(loss)
    assert Q(".2519")/4 + Q(".00906")/2 < Q(".0676")
    assert Q(".12755")/4 + (Q(".00906") + Q(".00225"))/2 < Q(".0376")
    assert series(Q(".19073"), None)[1] < 64*Q(".01892")
    assert series(Q(".23488"), None)[1] < 64*Q(".01978")


def schur(k, g, p, r2, lam):
    # A weighted combination of both Schur inequalities eliminates the unknown b.
    alpha, eta = g*(1-p), k*g/(k-1)
    low, high = 1-(k-1)*p, 1+(k-1)*p
    assert 0 < low and alpha < lam < eta < k
    assert (k-high)/(1+(k-2)*high) > alpha and (1-r2)/high > lam

    def poly(q):
        den = 1+(k-2)*q
        A, a = (k-q)/den, (1-r2)/q
        return q*den*((a-lam)*(eta-lam)*(A-alpha) - (lam-alpha)*(k-eta)*(A-a))

    # Bernstein coefficients lower-bound a quadratic over each whole subinterval.
    count = 64
    nodes = [low+(high-low)*j/count for j in range(count+1)]
    endpoints = list(map(poly, nodes))
    middle = [2*poly((x+y)/2)-(u+v)/2
              for x, y, u, v in zip(nodes, nodes[1:], endpoints, endpoints[1:])]
    bound = min(endpoints+middle)
    assert bound > 0
    print("Schur", k, "Bernstein lower bound", bound)


def seam_sets():
    for n in range(12, 258, 2):
        for period in (n, 2*n):
            even = {t + (t % 2) for t in range(n//2, period, n)}
            assert 0 not in even
            support = {(j + shift) % period for j in even for shift in (-1, 1)}
            distance = min((sign * (v-u)) % period for u in (-1, 1)
                           for v in support for sign in (-1, 1))
            assert distance == n//2 - 2 - (n//2 % 2)
            assert distance >= n//2 - 4
    cap = 24*Q(7, 2)*32*288*(3*288**3)*Q(1, 4)*2
    assert cap*Q(37, 50)**140 < Q(1, 65536) < cap*Q(37, 50)**124


def loads():
    # For h>=2 the two bounds reduce to nonnegative products.
    h = sp.symbols("h")
    assert sp.expand(3*h*h-4*(2*h-1)-(3*h-2)*(h-2)) == 0
    assert sp.expand(9*h*h-4*(2*h-1)*(h+1)-(h-2)**2) == 0
    q = Q(191, 192)
    assert (1-Q(8, 9)**7)*q*q > Q(1, 2)
    assert (25*series(Q(52, 125)+Q(1, 20), None)[1])**32 < 280**21
    assert (3**8 * 4**6 * 10**13) < series(Q(5), None)[0]**10
    assert 14*Q(7, 100)**2*10**13 > 20*40**3 * series(Q(13), None)[1]
    assert (Q(8, 9)**7 * Q(54, 55)**192) < Q(1, 64)


def contraction_and_limits():
    D = sp.diag(sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(3, 4))
    psi = sp.ones(3, 1)
    V = sp.Matrix.hstack(psi, D*psi, D**2*psi)
    assert V.det() != 0
    for last in (0, 1):
        row = sp.Matrix([[1, 1, last]])
        assert (row*row.T)[0] > 1
        B = row/2
        assert (B*B.T)[0] <= sp.Rational(3, 4)
        assert (V.T*(sp.eye(3)-B.T*B)*V).is_positive_definite
        channels = sp.Matrix.vstack(B, B*D, B*D**2)
        assert channels.rank() == 2+last
        if not last:
            assert channels.nullspace() == [sp.Matrix([0, 0, 1])]
    # First term of K^+ for the uniform interval [1/8,1/4] already has full rank.
    def moment(k):
        return sp.Rational(8, k+1)*(sp.Rational(1, 4)**(k+1)-sp.Rational(1, 8)**(k+1))
    for n in range(8):
        W = sp.Matrix(n+1, n+1, lambda i, j: moment(i+j)/2)
        assert W.det() > 0
        assert moment(2*n)*sp.Rational(4, 3)**(2*n) <= sp.Rational(1, 9)**n


def finite_os():
    # Same nonsymmetric two-step insertion at each distance. The reflected insertion
    # uses its transpose. Both directions of the intervening circle are retained.
    T = sp.Matrix([[4, 1], [1, 2]])
    U = sp.Matrix([[1, -3], [2, 0]])
    for n in (24, 32, 40):
        Z = (T**n).trace()
        mean = (U*T**(n-2)).trace()/Z
        A = U - mean*T**2
        assert (A*T**(n-2)).trace() == 0
        def reflection(X, t):
            return (X.T*T**(2+t)*X*T**(n-6-t)).trace()/Z
        c = [reflection(A, j) for j in range(n//4+1)]
        assert all(reflection(U, j)-mean**2 == v > 0 for j, v in enumerate(c))
        assert all(y*y <= x*z for x, y, z in zip(c, c[1:], c[2:]))
        m = len(c)-1
        assert all(x**m <= c[0]**(m-j)*c[m]**j for j, x in enumerate(c))
        # A constant error dominates the endpoint before taking a long root.
        assert Q(1, 100) > Q(1, 2)**(2*m)


def hermite():
    # Differentiate each individual normalized monomial first. Then compare
    # the sum of the squares to the total-degree expression for the HS norm.
    s = (Q(1, 5), Q(-2, 5), Q(3, 5), Q(-4, 5))
    radius = sum(x*x for x in s)
    for n in range(1, 10):
        value = grad = Q(0)
        for abc in product(range(n+1), repeat=3):
            if sum(abc) > n:
                continue
            nu = abc+(n-sum(abc),)
            square = prod(x**(2*k)/factorial(k) for x, k in zip(s, nu))
            value += square
            grad += square*sum((k/x)**2 for x, k in zip(s, nu))
        assert value == radius**n/factorial(n)
        assert grad == (n+3)*radius**(n-1)/factorial(n-1)
    x = sp.symbols("x")
    q = 1+2*x
    assert sp.expand(4*q*(1+x)-2*q-q**2-q**2) == 0
    assert sp.expand(4*x*(1+x)**3-(q**2-1)*(1+x)**2) == 0
    assert sp.expand(q*q-(1+x)**3-x*(1+x-x*x)) == 0
    r = [1/(1+2*l) for l in (Q(1, 7), Q(0), Q(1, 2), Q(1))]
    assert sum((1-y*y)*prod(t*t for t in r[i+1:]) for i, y in enumerate(r)) == 1-prod(r)**2


def resistance():
    """Forward inverse differences, back propagation, and shifted Gaussian L² tails."""
    u, v, d = sp.symbols("u v d", positive=True)
    opt = d**2*(1/v-1/u)/4
    remainder = ((u+v)*d-2*u*v)**2/(4*u*v*(u-v))
    assert sp.cancel(opt-remainder-(d-v)+(d-v)**2/(u-v)) == 0

    # A non-symmetric finite Markov chain X--G--Y. The inserted Z is complex.
    # h is propagated by the actual conditional law of G given both endpoints.
    left = sp.Matrix([[3, 1, 4], [1, 5, 9]])
    right = sp.Matrix([[2, 7, 1], [8, 2, 8], [1, 8, 2]])
    raw = left*right
    mass = sum(raw)
    Z = sp.Matrix([1+sp.I, -3, 2-sp.I])
    a = [(raw*Z)[i]/sum(raw.row(i)) for i in range(2)]
    H = [(right*Z)[k]/sum(right.row(k)) for k in range(3)]
    h = left*sp.diag(*H)*right
    d = sum(sum(left.col(k))*sum(right.row(k))*abs(H[k])**2 for k in range(3))/mass
    def mean(fun):
        return sp.expand(sum(raw[i, j]*fun(i, j, h[i,j]/raw[i,j])
                             for i, j in product(range(2), range(3)))/mass)
    norm = lambda z: z*sp.conjugate(z)
    for i in range(2):
        assert sp.expand(sum(h.row(i))-a[i]*sum(raw.row(i))) == 0
    assert sp.expand(mean(lambda i, j, z: sp.conjugate(Z[j])*z)-d) == 0
    loss = sp.expand(d-mean(lambda i, j, z: norm(z)))
    assert loss >= 0
    assert 4*loss+mean(lambda i, j, z: norm(2*z-a[i]-Z[j])) == mean(
        lambda i, j, z: norm(Z[j])-norm(a[i]))

    # Equality in weighted scalar Cauchy, then two non-optimal splittings.
    costs = [Q(2, 7), Q(1, 5), Q(9, 2)]
    resistance_sum = sum(4/c for c in costs)
    best = [4/c/resistance_sum for c in costs]
    def cost(weights):
        assert sum(weights) == 1
        return sum(c*x*x for c, x in zip(costs, weights))
    assert cost(best) == 4/resistance_sum
    assert cost(best) < cost([Q(1, 3)]*3) < cost([Q(2), Q(0), Q(-1)])

    # Independent Gaussian polynomial integration of the density-ratio norm.
    x, s = sp.symbols("x s", real=True)
    for n in range(9):
        poly = sp.Poly(sp.hermite_prob(n, x-s)**2, x)
        raw = sum(c*sp.factorial2(i-1) for (i,), c in poly.terms() if i % 2 == 0)
        scaled = sum(sp.binomial(n, j)*s**(2*j)/factorial(j) for j in range(n+1))
        assert sp.expand(raw/factorial(n)-scaled) == 0
        # Translate the axial mode by s, then integrate against each output
        # Hermite degree. This uses no shifted-coefficient identity.
        for j in range(n+1):
            pol = sp.Poly(sp.hermite_prob(n, x+s)*sp.hermite_prob(j, x), x)
            integral = sum(a*sp.factorial2(i-1) for (i,), a in pol.terms() if i % 2 == 0)
            value = integral**2/(factorial(j)*factorial(n))
            expected = sp.binomial(n, n-j)*s**(2*(n-j))/factorial(n-j)
            assert sp.expand(value-expected) == 0
    assert series(Q(145, 128), None)[1] < 4
    assert 1/(1-Q(3, 8)**2) < 2
    # b² >= 256 m beta and all transverse blocks have the same degree loss b.
    for m, b, beta in ((128, 64, Q(1, 8)), (512, 280, Q(1, 2)),
                       (4096, 1792, Q(3)), (8192, 2600, Q(3))):
        k = m-b
        assert b*b >= 256*m*beta and k >= 1
        for lateral in (0, 1, k//2, k):
            for excess in (1, 4, 16, 100):
                n = m-lateral+excess
                drop = n-(k-lateral)
                assert drop == b+excess
                assert drop**2 >= 256*n*beta
                assert n >= drop >= 1
    assert series(Q(17, 16), None)[1] < 4
    m = sp.symbols("m", integer=True, positive=True)
    tail = 2*((m+6)**2+2)
    following = tail.subs(m, m+1)
    assert sp.expand(tail-following/2-(m+5)**2) == 0
    assert all(t >= 0 for t in sp.Poly((4*(m+6)**2)**2-2*tail**2, m).all_coeffs())


def far_slice():
    # Exponents in units 1/16 of physical time. The symbolic base r models
    # exp(1/16), so that cancellation can be tested with no floating error.
    r = sp.Symbol("r", positive=True)
    t1, t2, period = 7, 9, 256
    half, z = period//2, period//2-32
    flip = sp.Matrix([[0, 1], [1, 0]])

    def transfer(t):
        return sp.diag(1, r**(-t))

    def word(start, end):
        return transfer(start)*flip*transfer(end-start)

    def source(offset, end):
        return word(t1+offset, end)-r**(t2-t1)*word(t2+offset, end)

    B = source(0, half)
    assert sp.expand(B[1, 0]) == 0
    assert sp.expand(B[0, 1]-r**(t1-half)*(1-r**(2*(t2-t1)))) == 0
    reflected = word(16-t1, half)-r**(t2-t1)*word(16-t2, half)
    assert sp.expand(B[0, 1]-r**(16-half)*reflected[1, 0]) == 0
    numerator = ((source(0, z)-source(16, z))*flip*transfer(period-z)).trace()
    assert sp.expand(numerator-(1-r**16)*r**32*B[0, 1]) == 0
    norm2 = (B.T*B).trace()
    assert sp.expand(numerator**2-(1-r**16)**2*r**64*norm2) == 0
    # The ratio squared has an extra factor 1/Z after normalization.
    assert transfer(period).trace() == 1+r**(-period)


def frame_test():
    # Two square cycles on a finite sign group illustrate the frame distinction.
    # One bit per edge, and edge weight 4 if equal, 1 if unequal.
    def cycle(x):
        return (-1)**((x & 15).bit_count())

    def response(y):
        den = num = noninv = 0
        for x in range(256):
            weight = (2+cycle(x)*cycle(x >> 4))*4**(8-(x ^ y).bit_count())
            den += weight
            num += weight*cycle(x)
            noninv += weight*(-1)**(x & 1)
        return Q(num, den), Q(noninv, den)

    val, raw = response(0)
    assert val > 0 and raw > 0
    for y in range(256):
        if cycle(y) == cycle(y >> 4) == 1:
            assert response(y) == (val, (-1)**(y & 1)*raw)
    assert response(1)[0] != val


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    local_inputs()
    schur(3, Q(7, 8), Q(".0676"), Q(".01892"), Q(1693, 2000))
    schur(4, Q(1693, 2000), Q(".0376"), Q(".01978"), Q(161, 192))
    seam_sets()
    loads()
    contraction_and_limits()
    finite_os()
    hermite()
    resistance()
    far_slice()
    frame_test()
    print("PASS: losses, Schur bounds, seam distances, charges, contractions, OS, Hermite, resistance, far slice, frames")
