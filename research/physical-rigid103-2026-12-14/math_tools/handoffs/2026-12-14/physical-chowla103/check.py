"""Exact offline checks for chowla.tex and the three upstream scalar notes.

Run with python3 -B check.py. No external data, dependencies or file writes.
The inequalities for functions and the limits are proved in the text.
"""

from fractions import Fraction as Q
from math import comb, factorial


def scale_moment(a, b):
    """Integral of r^(2a-1)/(1+r^2)^b via u=r^2/(1+r^2)."""
    k = b - a - 1
    assert a >= 1 and k >= 0
    return sum(Q((-1)**j * comb(k, j), 2 * (a+j)) for j in range(k+1))


def polynomial_checks():
    assert [scale_moment(a, b) for a, b in ((1, 4), (2, 4), (1, 3))] == [
        Q(1, 6), Q(1, 12), Q(1, 4)]
    # At six distinct nodes these are identities by degree (at most five).
    # The original correction is affine in d. Check the endpoint pieces.
    for j in range(6):
        a = Q(j, 5)
        for sign in (1, -1):
            b = sign*a
            psi = b**3*(1+4*a)/15
            slope = a*a*(3+16*a)/15
            assert 2*b*psi - (1-a)**2*slope == a*a*(
                a*a - Q(1, 3) + Q(2, 15)*(1-a)*(1-2*a)**2)
            assert psi*b >= 0 and abs(psi) <= abs(b)/3
            for d in (Q(0), Q(1, 4), Q(1)):
                h = 2*(1-a)*(1-2*a)**2 + d*(3+16*a)
                assert 2*b*psi + (2*a-1+d-a*a)*slope == a*a*(a*a-Q(1, 3)+h/15)
                if d == 1:
                    assert h-5 == a*(6+16*a-8*a*a)
                elif d:
                    assert h-2 == 12*(a-Q(1, 4))**2 + 4*a*a*(1-2*a)
        d = a
        assert (1-d) - (1-d)**2/9 == Q(8, 9) - d*(7+d)/9
        # Check the signed identity for the coefficient defect.
        c = Q(99, 100) + a/50
        assert c == c*c - c*c*(c-1) + c*(c-1)**2
    assert Q(2, 9) + Q(1, 3) == Q(5, 9)
    print("PASS  Scale integrals, signed derivative and quartic correction.")


def log2_bounds():
    # The positive series has successive ratios strictly below 1/9.
    lo = sum(2*Q(1, 3)**k/k for k in (1, 3, 5, 7))
    hi = lo + 2*Q(1, 3)**9/9 * Q(9, 8)
    assert Q(6931, 10000) < lo < hi < Q(6932, 10000)
    return lo, hi


def integrate_from_1_to_16(poly, log2):
    # Laurent monomials y^j, where y=1+z. Exact affine expression in log(2).
    return sum(v*(4*log2 if j == -1 else (Q(16)**(j+1)-1)/(j+1))
               for j, v in poly.items())


def mul(left, right):
    """Multiply Laurent polynomials, also used for Fourier products."""
    out = {}
    for i, v in left.items():
        for j, w in right.items():
            out[i+j] = out.get(i+j, 0) + v*w
    return {j: v for j, v in out.items() if v}


def constants():
    lo, hi = log2_bounds()
    cut = Q(1, 16)
    eps = cut*(7+cut)/9
    gap = Q(8, 9)-Q(3, 4)-eps
    assert eps == Q(113, 2304) and gap == Q(23, 256)
    z = {1: Q(1), 0: Q(-1)}
    h = {-1: Q(7, 9), -2: Q(1, 9), 0: -eps}
    assert sum(v*Q(16)**j for j, v in h.items()) == 0
    neg_hprime = {j-1: -j*v for j, v in h.items() if j}
    for t in (lo, hi):
        a0 = integrate_from_1_to_16(h, t)
        a1 = integrate_from_1_to_16(mul(z, h), t)
        assert a0 == (28*t-Q(1455, 256))/9
        assert a1 == (Q(27855, 512)-24*t)/9
        assert integrate_from_1_to_16(mul(z, neg_hprime), t) == a0
        assert integrate_from_1_to_16(mul(mul(z, z), neg_hprime), t) == 2*a1
        assert Q(3, 2) < a0 < Q(1526, 1000) and 0 < a1 < Q(42, 10)
        assert Q(50918, 1000) < 3*a0/gap < Q(50921, 1000)
        improved = Q(12, 5)*a0/gap
        assert improved == 4*(7168*t-1455)/345
        assert Q(40734, 1000) < improved < Q(40737, 1000)
        # Coefficients from MEAN and SHARP before the new normalization.
        assert 3*(6*t-1+Q(1, 64))/(Q(1, 16)-Q(1, 64)) == 384*t-63 < 204
        old_area = (37*4*t + 4*2*t - 3 - Q(37*15, 16))/45
        assert 3*old_area/(Q(5, 36)-Q(37, 720)) == (832*t-201)/7 < 54
    # Use the loose rational bounds printed in the article.
    a0, a1 = Q(1526, 1000), Q(42, 10)
    assert 3*a0/gap < 51
    cases = (
        # maximal perturbation, Young parameter, printed minimum margin, factor
        (1, Q(1, 8), Q(78, 1000), 69),
        (2, Q(1, 4), Q(6086, 100000), 102),
        (3, Q(1, 2), Q(41, 1000), 190),
        (4, Q(3, 4), Q(1065, 100000), 888),
    )
    print("PASS  Unit factors in (50.918, 50.921) and (40.734, 40.737).")
    for percent, alpha, lower, c in cases:
        delta = Q(percent, 100)
        r = delta/(1-delta**2)
        penalty = 3*(1+alpha) + 2*(1+1/alpha)
        assert penalty == 5 + 3*alpha + 2/alpha
        margin = gap - Q(5, 18)*r - (Q(3, 4) + a1*penalty)*r*r
        assert margin > lower > 0
        assert 3*(1+alpha)*a0/(lower*(1-delta)**2*(1-2*delta)) < c
        assert (1+delta/(2*(1-delta)-1))/(1-delta) == 1/(1-2*delta)
        print(f"PASS  {percent}% margin {margin} > {lower}, coefficient < {c}.")
    assert 4*41 < 4*51 < 6**3
    assert all(4*row[-1] < d**3 for row, d in zip(cases, (7, 8, 10, 16)))


def monotone_weight():
    # h=1/3 on [0,a], a^6/(3w^6) above a. The latter is annihilated by
    # 3+(w/2)d/dw and contributes a/15 to the integral.
    for a in (Q(1, 9), Q(1), Q(17, 2)):
        assert a/3 + a**6/(3*5*a**5) == 2*a/5
        for w in (a/2, 2*a, 5*a):
            h = min(Q(1), (a/w)**6)/3
            hp = Q(0) if w < a else -2*a**6/w**7
            assert 3*h + w*hp/2 == int(w < a) and hp <= 0
    # For t=|y|/s the polynomial prefactor after differentiating
    # (1+t)exp(-t) by -t*d/dt is t^2.
    for t in map(Q, range(3)):
        assert -t*(1-(1+t)) == t*t
    print("PASS  Scale derivative and threshold weight, integral factor 2/5.")


def threshold_checks():
    # Check the endpoint estimate for signed H, including negative values.
    # The scalar inputs have the asserted means and nonzero variance.
    g = [Q(0), Q(8), Q(1), Q(3)]
    k = sum(g)/len(g)
    d = k*(k-1)
    error = [Q(-10), Q(3), Q(-1), Q(8)]
    assert sum(error) == 0 and min(error) < -d
    sigma2 = sum(v*v for v in error)/len(g)
    for j in range(121):
        t = Q(j, 8)
        vals = [max(t*(d+v)-y, 0)**2 for v, y in zip(error, g)]
        diff = sum(vals)/len(g)-max(t*d-k, 0)**2
        assert 0 <= diff <= 2*t*k*d+t*t*sigma2
    # A genuine sign-changing L outside the small perturbation range.
    # F=2c cos x, K=2c. At scale 1/2 the zeros of L are cos x=25/32.
    c, q = Q(3, 5), Q(4, 5)
    dc = 2*c*(2*c-1)
    assert dc/(2*c*(1-c)*q**2) == Q(25, 32) < 1
    # Rescale two extreme populations with varying multiplicities.
    for delta in map(lambda i: Q(i, 100), range(1, 5)):
        for left in range(1, 10):
            c = [1-delta]*left + [1+delta]*(10-left)
            sums = [sum(x**j for x in c) for j in range(1, 5)]
            first, second, third, fourth = sums
            eta = third/second
            new = [x/eta for x in c]
            assert sum(x*x*(x-1) for x in new) == 0
            s = sum(x*x for x in new)
            r = delta/(1-delta**2)
            for mean in (eta, second/first):
                centered = delta**2-(mean-1)**2
                assert mean**2*delta**2-(1-delta**2)*centered == (mean-1+delta**2)**2
                assert centered <= mean**2*r**2
            ratio = sum(x*x*(x-1)**2 for x in new)/s
            assert ratio == (fourth/second-eta**2)/eta**2 <= r*r
            assert sum(new)/s == first*third/second**2 <= 1+r*r
    print("PASS  Threshold endpoints with signed H and both weighted variances.")


def optimal_overlap():
    # Separate check of OPTIMAL. Long division from the highest power down.
    degree = 32
    raw = {j: Q(comb(degree, j)*(-2)**j, factorial(j)) for j in range(degree+1)}
    normalizer = sum((-1)**j*c for j, c in raw.items())
    p = {j: c/normalizer for j, c in raw.items()}
    p2 = mul(p, p)
    remainder = {j: -v for j, v in p2.items()}
    remainder[0] += 1
    quotient = {}
    for j in range(2*degree, 0, -1):
        quotient[j-1] = remainder.pop(j)
        remainder[j-1] -= quotient[j-1]
    assert remainder == {0: 0}

    def weighted(poly):
        return sum(v*Q(factorial(j), 2**(j+1)) for j, v in poly.items())

    assert 2*weighted(p2)*normalizer**2 == 1
    lo, hi = 8*weighted(quotient)-2, 8*(weighted(quotient)+weighted(p2))-2
    assert Q(89062893510, 10**11) < lo < hi < Q(89062893513, 10**11)
    # t^4/(1+t)^2 = t^2-2t+3-4/(1+t)+1/(1+t)^2.
    for t in map(Q, range(5)):
        assert t**4 == (1+t)**2*(t*t-2*t+3)-4*(1+t)+1
    for j in ((lo+2)/8, (hi+2)/8):
        c = 4*(weighted({2: 1, 1: -2, 0: 3})-4*j+(1-2*j))
        assert 1-c/3 == 8*j-2
    print("PASS  Separate single-scale optimum in (0.89062893510, 0.89062893513).")


def add(poly, other):
    out = poly.copy()
    for m, c in other.items():
        out[m] = out.get(m, 0) + c
    return {m: c for m, c in out.items() if c}


def dot(poly, other):
    # Either two real even polynomials, or two real odd polynomials whose
    # imaginary Fourier coefficients have both been divided by i.
    return sum(c*other.get(m, 0) for m, c in poly.items())


def transfer_checks():
    """Check the constants and endpoint cancellation from TRANSFER.md."""
    a0, a1, gap = Q(1526, 1000), Q(42, 10), Q(23, 256)
    assert scale_moment(1, 3)/scale_moment(1, 4) == Q(3, 2)
    assert Q(3, 4)+Q(13, 4)/40 < Q(5, 6)
    a = Q(3, 4)+Q(5, 18)
    assert a*a + (8-4*a)*Q(5, 6) < Q(21, 10)**2
    assert max(6*a0, 10*a1) == 42
    assert (Q(21, 10)+Q(5, 18))/40 + (42+Q(5, 18))/1600 < gap
    # Mean and sign of H1 are both free. Here H1 has nonzero mean.
    for j in (Q(0), Q(1), Q(13, 5)):
        for t in (Q(0), Q(1, 4), Q(1), Q(7)):
            for g, z in ((Q(3), Q(-4)), (Q(0), Q(-4)), (Q(5), Q(2))):
                actual = max(t*(j+z)-g, 0)**2
                tangent = (t*j)**2 + 2*t*j*(t*z-g)
                assert tangent <= actual <= (t*(j+z))**2
                assert (t*(j+z))**2-tangent == t*t*z*z+2*t*j*g
    alpha = Q(1, 2)
    b = Q(5, 4)+9*a1*(5+3*alpha+2/alpha)
    c = 9*(1+alpha)*a0
    assert (b, c) == (Q(7963, 20), Q(20601, 1000))
    u, v, w = 300*gap/c-1, 2+300*Q(11, 3)/c, 8299-300*b/c
    assert u > 0 and v*v < 4*u*w
    print("PASS  Transfer estimates 1600 and 8300 + 300 mu.")


def continuous_case(perturb, s):
    # Four distinct exponents with all nonzero ordered differences distinct.
    # g is a squared modulus vanishing at pi, so its constant term is K.
    x = (0, 1, 4, 11)
    weights = (1+perturb, 1-perturb, 1-perturb, 1+perturb)
    assert sum((-1)**a*w for a, w in zip(x, weights)) == 0
    f = {a-b: u*v for a, u in zip(x, weights)
                  for b, v in zip(x, weights) if a != b}
    assert len(f) == 12 and all(Q(99, 100) <= c <= Q(101, 100) for c in f.values())
    k = sum(w*w for w in weights)
    g = {0: k, **f}
    assert sum(c*(-1)**abs(m) for m, c in g.items()) == 0
    defect = {m: c*(c-1) for m, c in f.items() if c != 1}
    assert dot(defect, defect) <= dot(f, f)/10000
    h = {0: k*(k-1), **defect}
    # In these examples L is positive everywhere by the triangle inequality.
    assert h[0] > sum(map(abs, defect.values()))

    def smooth(poly, order):
        return {m: v/(1+(s*m)**2)**order for m, v in poly.items()}

    def derivative(poly):
        return {m: v*s*m for m, v in poly.items() if m}

    u, w, l = smooth(g, 1), smooth(g, 2), smooth(h, 2)
    b, c = derivative(w), derivative(l)
    # Check the scale identity with h(W)=g(0)-W on the actual range.
    # Direct multiplier differentiation is independent of spatial parts.
    wdot = {m: -4*v*(s*m)**2/(1+(s*m)**2) for m, v in w.items() if m}
    bdot = add(b, derivative(wdot))
    qb = smooth(b, 1)
    assert bdot == add({m: 4*v for m, v in qb.items()},
                       {m: -3*v for m, v in b.items()})
    peak = sum(g.values())
    phi_prime = add({m: peak*v for m, v in w.items()},
                    {m: -v/2 for m, v in mul(w, w).items()})
    hb = add({m: peak*v for m, v in b.items()},
             {m: -v for m, v in mul(w, b).items()})
    assert -dot(phi_prime, wdot) == 4*dot(hb, qb) == 3*dot(hb, b)+dot(hb, bdot)
    assert dot(mul(add(w, wdot), b), b) > 0
    r = add(w, l)
    uu = {m: v*v for m, v in u.items()}
    assert uu == r == add(w, add({0: k*(k-1)}, smooth(defect, 2)))
    assert add(w, derivative(b)) == u  # i^2 = -1
    assert dot(b, b) == -sum(b[m]*b[-m] for m in b)
    if perturb:
        assert dot(c, c) > 0
    else:
        assert not c

    # z=1-R/mean(R). The Fourier l1 majorant eta controls |z| everywhere.
    # For even M, p=(1+z+...+z^(M-1))/mean(R) satisfies
    #             (1-eta^M)/R <= p <= 1/R.
    z = {m: -v/r[0] for m, v in r.items() if m}
    eta = sum(map(abs, z.values()))
    assert 0 < eta < 1
    order = 10
    phi = b
    for _ in range(order-1):
        phi = add(b, mul(z, phi))
    phi = {m: v/r[0] for m, v in phi.items()}  # coefficients of B p divided by i
    a, wp = mul(u, phi), mul(w, phi)
    assert all(a.get(-m) == -v for m, v in a.items())
    assert any(m not in f for m in a)  # A really has frequencies outside E.
    tri_cross = sum(v*a.get(m, 0)**2 for m, v in u.items())
    tri_diag = dot(a, mul(uu, phi))
    xlo = dot(a, b)
    xhi = xlo/(1-eta**order)
    dual_norm = sum(v*v/u[m] for m, v in b.items())
    assert 0 < 2*tri_cross < tri_diag <= xlo
    assert xlo*xlo <= tri_cross*dual_norm
    # Enclose the true quotient X_s on both sides, without sampling x.
    lower_rhs = dot(wp, b)/(1-eta**order) - dot(wp, wp)/9
    # Require the gap to exceed any signed correction bounded by
    # (5/9) ||B||_2 ||J||_2.
    assert xlo > lower_rhs
    assert (xlo-lower_rhs)**2 > Q(5, 9)**2*dot(b, b)*dot(c, c)
    assert 0 < lower_rhs < xlo < xhi < dual_norm/2
    return eta**order/(1-eta**order)


def controls():
    # Fejer kernel: mean 1 and minimum 0, with non-idempotent coefficients.
    for n in (2, 5, 32):
        coeff = [Q(n-m, n) for m in range(1, n)]
        assert sum(c*c for c in coeff) > 0
        assert sum((c-c*c)**2 for c in coeff) > 0
    # On a finite cyclic group g=q 1_{0} satisfies g*g=g in Haar normalization.
    for order in (3, 5, 17):
        g = [order]+[0]*(order-1)
        assert min(g) == 0 and sum(g) == order
        for x in range(order):
            assert sum(g[y]*g[x-y] for y in range(order)) == order*g[x]
        assert sum((v-1)**2 for v in g) == order*(order-1)
    print("PASS  Fejer and finite cyclic obstructions.")


def main():
    if not __debug__:
        raise SystemExit("Run without -O so that all checks execute.")
    polynomial_checks()
    constants()
    optimal_overlap()
    monotone_weight()
    threshold_checks()
    transfer_checks()
    errors = [continuous_case(shift, s) for shift in (Q(0), Q(1, 210))
              for s in (Q(1, 6), Q(1, 3), Q(1, 2), Q(1), Q(2))]
    assert max(errors) < Q(1, 1000)
    print("PASS  10 continuous-circle enclosures on two coefficient choices, relative width < 1/1000.")
    controls()


if __name__ == "__main__":
    main()
