"""Exact finite checks for the unequal-circle and first-contact arguments.

Run with python3 -B. No external dependencies, data, network access or writes.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, prod


def demand(condition):
    if not condition:
        raise AssertionError("failed exact check")


def hinge_vectors(tickets, s):
    """Shared list for all components -log(R_i) / log(K_s).

    Lengths are positive rational numbers, all at least s. The r.h. limit at s
    and the limit at infinity are needed even if there are no interior knots.
    """
    knots = {v for ticket in tickets for lengths in ticket for v in lengths}
    for plus, minus in tickets:
        demand(plus and minus and 0 < s <= min((*plus, *minus)))
        demand(sum(plus) == sum(minus))
    rows = {s:tuple(F(p.count(s)-q.count(s)) for p,q in tickets),
            None:tuple(F(len(p)-len(q)) for p,q in tickets)}
    for y in knots:
        if y <= s:
            continue
        def hinge(t):
            return sum(max(0, y-u) for u in t)
        rows[y] = tuple(F(hinge(p)-hinge(q))/(y-s) for p,q in tickets)
    return rows


def hinge_powers(plus, minus, s):
    vals = [v for v, in hinge_vectors([(plus, minus)], s).values()]
    return min(vals), max(vals)


def partitions(n, lo=1):
    if n == 0:
        yield ()
    for first in range(lo, n + 1):
        for rest in partitions(n - first, first):
            yield (first,) + rest


def check_hinges():
    rows = hinge_vectors([((1,1,8,8), (2,16)), ((4,4), (8,))], 1)
    demand(min(F(3,4)*a + F(1,8)*b for a,b in rows.values()) == 1)
    mix = [(18*a+7*b)/25 for a,b in zip(rows[4],rows[8])]
    demand(mix == [F(32,25), F(8,25)])
    demand(F(25,32) == F(3,4) + F(1,8)/4 < F(7,8))
    for r, n in product(range(1, 20), range(1, 26)):
        plus = (r,) + (1,) * n
        demand(hinge_powers(plus, (r+n,), 1) == (n, n + F(n, r+n-1)))
        for k in range(2, min(r, 6)+1):
            rows = hinge_vectors([(plus, (r+n,)), ((1,)*(k-1)+(r-k+1,), (r,))], 1)
            M = F(1, (k-1)*(r+n))
            demand(max(a/n - b*M for a,b in rows.values()) == 1)
            a,b = rows[r+n]
            demand(a/n - b*M == 1 and b > 0)
        plus = (1, 1, r, r)
        demand(hinge_powers(plus, (r+1, r+1), 1) == (2, 2 + F(2, r)))
        if r > 2:
            demand(hinge_powers(plus, (2, 2*r), 1)[0] == F(r, r-1))
    count = 0
    for size in range(2, 14):
        slices = list(partitions(size))
        for roots in ((F(1), F(1, 2), F(1, 4)), (F(1), F(1), F(2, 3))):
            K = [sum(x**t for x in roots) for t in range(size+1)]
            Z = {l:prod(K[t] for t in l) for l in slices}
            for plus, minus in product(slices, repeat=2):
                s = min(plus[0], minus[0])
                low, high = hinge_powers(plus, minus, s)
                inv = Z[plus]/Z[minus]
                demand(inv**low.denominator >= K[s]**low.numerator)
                demand(inv**high.denominator <= K[s]**high.numerator)
                count += 1
    # The strictly positive kernel P + 2^(-k) (I-P), excited multiplicity 2^(r k).
    # At r=8 the second reconnection loses the exponent 2 and approaches 8/7.
    k = 8
    K = lambda t: F(1) + F(2)**(k*(8-t))
    inv = (K(1)*K(8))**2 / (K(2)*K(16))
    demand(K(1)**8 <= inv**7 and inv**5 < K(1)**6)
    return count


def test_polynomial(order, z):
    """Dirichlet kernel as a polynomial in x, with cos(theta) = 2x/z-1."""
    prev = [F(1)] + [F(0)]*order
    total = prev[:]
    before = [F(0)]*(order+1)
    for j in range(order):
        factor = 1 if j == 0 else 2
        curr = [factor*(2*prev[i-1]/z-prev[i])-before[i]
                if i else -factor*prev[0]-before[0] for i in range(order+1)]
        before, prev = prev, curr
        total = [a+2*b for a,b in zip(total, curr)]
    return [v/(2*order+1) for v in total]


def check_root_moments():
    """All arithmetic is rational, including the polynomial Rayleigh quotient."""
    tested = 0
    for mult in ((1,), (2,1,1), (2,2,1), (5,4,3,2,1), (50,49,49,31,9)):
        p = [F(x, sum(mult)) for x in mult]
        z = max(p)
        g = p.count(z)
        for r in (1,2,3,9):
            M = sum(x**r for x in p)
            mu = [x**r/M for x in p]
            m = [sum(a*x**j for a,x in zip(mu,p)) for j in range(26)]
            w = g*z**r/M
            wlo = g*z*(z/m[1])**(r-1)
            demand(1 >= w >= wlo >= z >= m[1] > 0 and m[0] == 1)
            demand(wlo*(z-m[1])**2 <= (1-wlo)*(m[2]-m[1]**2))
            for d in range(13):
                c = test_polynomial(d, z)
                def val(x):
                    return sum(a*x**i for i,a in enumerate(c))
                demand(val(z) == 1)
                demand(all((1-x/z)*val(x)**2 <= F(1, (2*d+1)**2) for x in p))
                def form(k):
                    return sum(a*b*m[i+j+k] for i,a in enumerate(c)
                               for j,b in enumerate(c))
                den = form(0)
                quotient = form(1)/den
                demand(den >= w and 0 <= z-quotient <= (1-z)/(2*d+1)**2)
                if len(set(p)) == 2:
                    u = min(p)
                    demand(m[3]-2*u*m[2]+u*u*m[1] == z*(m[2]-2*u*m[1]+u*u))
                tested += 1
    # Chebyshev exact values for rational square roots of epsilon in (5e).
    for root in (F(1,2), F(1,3), F(1,8)):
        r = (1+root)/(1-root)
        high = (1+root**2)/(1-root**2)
        prev, curr = F(1), high
        for d in range(1, 21):
            demand(curr == (r**d+r**(-d))/2 and curr >= r**d/2)
            prev, curr = curr, 2*high*curr-prev
    # log(2) > 2/3 follows from 2*atanh(1/3) by dropping the tail.
    x = F(32,3)
    term = total = F(1)
    for n in range(1, 12):
        term *= x/n
        total += term
    demand(total > 16**3 and F(2,3) > F(3,16))
    # A certified noisy 2x2 pair. p=(1/2,1/4,1/4), r=3, error <= 1e-5.
    moment = [(4*F(1,2)**n+F(1,4)**n)/5 for n in range(4)]
    lo, hi, err = F(499,1000), F(501,1000), F(1,10**5)
    cert = [hi*a-b for a,b in zip(moment,moment[1:])]
    margin = 2*(1+hi)*err
    demand(cert[0] > margin and
           (cert[0]-margin)*(cert[2]-margin) > cert[1]**2)
    # Test lower Rayleigh quotient with f(x)=x-1/4.
    weights = [F(1,16), -F(1,2), F(1)]
    gap = sum(t*(b-lo*a) for t,a,b in zip(weights,moment,moment[1:]))
    demand(gap > (1+lo)*err*sum(map(abs,weights)))
    return tested


def check_permutations():
    """Enumerate bit-valued time cuts independently of the cycle formula."""
    lengths = (1, 3, 2, 4, 1)
    bits = list(product(range(2), repeat=len(lengths)))
    count = 0
    # Binary kernel has eigenvalues 1 and 1/2. A bit shift reverses the latter.
    # The entries of a t-step kernel have common denominator 2^(1+t).
    for sigma in permutations(range(len(lengths))):
        cycles = []
        seen = set()
        for i in sigma:
            cycle = []
            while i not in seen:
                cycle.append(i)
                seen.add(i)
                i = sigma[i]
            if cycle:
                cycles.append(cycle)
        for h in bits:
            lhs = sum(prod((1 << t) + (-1)**(x[i] ^ x[sigma[i]] ^ h[i])
                           for i,t in enumerate(lengths)) for x in bits)
            rhs = (1 << len(lengths)) * prod(
                (1 << sum(lengths[i] for i in C)) + (-1)**sum(h[i] for i in C)
                for C in cycles)
            demand(lhs == rhs)
            count += 1
    return count


def check_topology():
    # Three binary spatial loops, one common H=(Z/2)^3 twist on all n copies.
    for z in (F(1, 2), F(7, 8), F(999, 1000)):
        for n in range(1, 10):
            K = (1+z)**3
            H = ((1+z)**n+(1-z)**n)**3/8
            demand(K**n / 8 <= H <= K**n)
            demand(H == sum(comb(3, w)*((1+z)**(3-w)*(1-z)**w)**n
                            for w in range(4))/8)
            # n independent neutral projections each leave just one state.
            if n >= 2 and z > F(9, 10):
                demand(K**n > 8)


def check_hot_lengths():
    """Check integration by parts and all lengths for the uniform hot formula."""
    def data(p, q):
        d = len(p)-len(q)
        exact = sum(F(1, t**3) for t in p)-sum(F(1, t**3) for t in q)
        knots = sorted(set(p+q+(1,)))
        variation = 0
        integrated = F(d)
        for a, b in zip(knots, knots[1:]):
            g = sum(t>a for t in p) - sum(t>a for t in q)
            variation += (b-a)*abs(g)
            integrated -= g*(F(1, a**3)-F(1, b**3))
        demand(integrated == exact)
        return d, variation, exact
    for n in range(2, 11):
        choices = list(partitions(n))
        for p,q in product(choices, repeat=2):
            data(p,q)
    for r,n in product(range(1, 51), range(1, 31)):
        d, variation, moment = data((r,)+(1,)*n, (r+n,))
        demand(d == n == variation)
        demand(1 < moment/n <= 1+F(3,r**4))
        if n == r == 1:
            demand(moment == F(15,8))


def su2_sheets(n):
    """Find all unordered distinct four-face sets with zero mod-two boundary."""
    dims = (2, 2, 2, n)
    sites = list(product(*(range(k) for k in dims)))
    index = {x:i for i,x in enumerate(sites)}
    def step(x, axis):
        return x[:axis] + ((x[axis]+1) % dims[axis],) + x[axis+1:]
    def edge(x, axis):
        return 1 + axis + 4*index[x]
    faces, boundary, twist = [], [], []
    for x in sites:
        for i,j in combinations(range(4), 2):
            face = (edge(x, i), edge(step(x, i), j),
                    -edge(step(x, j), i), -edge(x, j))
            demand(len(set(map(abs, face))) == 4)
            # A fixed sign change of links negates every face trace.
            parity = sum(sum(sites[(abs(e)-1)//4][:(abs(e)-1)%4]) for e in face)
            demand(parity % 2 == 1)
            faces.append(face)
            boundary.append(sum(1 << (abs(e)-1) for e in face))
            twist.append(1 << i if j == 3 and x[3] == n-1 and x[i] == 1 else 0)
    demand(len(faces) == len(set(boundary)) == 48*n)
    pairs, closed = defaultdict(list), Counter()
    for a,b in combinations(range(len(faces)), 2):
        diff = boundary[a] ^ boundary[b]
        for c,d in pairs[diff]:
            closed[tuple(sorted((a,b,c,d)))] += 1
        pairs[diff].append((a,b))
    sheets = Counter()
    for ids, copies in closed.items():
        demand(copies == 3 and len(set(ids)) == 4)
        links = [e for k in ids for e in faces[k]]
        demand(len(set(links)) == 16 and set(links) == {-e for e in links})
        demand(len({(abs(e)-1)//4 for e in links}) == 4)
        demand(len({(abs(e)-1)%4 for e in links}) == 2)
        a,b,c,d = ids
        sheets[twist[a]^twist[b]^twist[c]^twist[d]] += 1
    demand(sheets == Counter({0:6*n, 1:4, 2:4, 4:4} if n == 2 else {0:6*n}))
    return sheets


def su2_interval(n, h, beta, sheets):
    """Interval for exp(6 beta V n) Z_n(h). All operations are rational."""
    nf = 48*n
    signed = sum(v*(-1)**((h & k).bit_count()) for k,v in sheets.items())
    second = F(nf, 4)
    fourth = F(nf, 8) + F(6*comb(nf, 2), 16) + F(24*signed, 256)
    expected = -F(13*n, 128) + (F(3-2*h.bit_count(), 64) if n == 2 else 0)
    demand(fourth/24 - second**2/8 == expected)
    lo = 1 + beta**2 * second/2 + beta**4 * fourth/24
    ratio = (nf*beta)**2 / 56
    demand(0 <= ratio < 1)
    remainder = beta**6 * nf**2 * fourth / (720*(1-ratio))
    return lo, lo + remainder


def check_su2():
    beta = F(1, 2**18)
    ordinary, neutral = {}, {}
    for n in (2, 4, 8, 10):
        sheets = su2_sheets(n)
        twisted = [su2_interval(n, h, beta, sheets) for h in range(8)]
        ordinary[n] = twisted[0]
        neutral[n] = tuple(sum(bounds)/8 for bounds in zip(*twisted))
    def quotient(z, n, d):
        return (z[n+d][0]/(z[n][1]*z[d][1]),
                z[n+d][1]/(z[n][0]*z[d][0]))
    lo, hi = quotient(ordinary, 8, 2)
    pair_lo, _ = quotient(ordinary, 4, 4)
    neutral_lo, _ = quotient(neutral, 8, 2)
    # P^(1/5) = (1/P)^(-1/5) is bounded below by its tangent at 1/P=1.
    demand(0 < pair_lo <= 1)
    fifth_lo = 1 + (1-1/pair_lo)/5
    demand(pair_lo <= fifth_lo and fifth_lo**5 <= pair_lo)
    gap_lo = (fifth_lo/hi - 1)/beta**4
    gap_hi = (1/lo - 1)/beta**4
    neutral_hi = (1/neutral_lo - 1)/beta**4
    demand(F(46, 1000) < gap_lo <= gap_hi < F(48, 1000))
    demand(0 <= neutral_hi < F(1, 1000))
    return gap_lo*10**6//1, -((-gap_hi*10**6)//1), -((-neutral_hi*10**6)//1)


ASTAR = F(166925369, 10**8)
COST = F(123, 125)
STANDARD = ((F(3, 2), F(69, 100)), (F(7, 4), F(39, 20)),
            (F(179, 100), F(311, 100)), (F(17903, 10000), F(157, 50)),
            (F(359, 200), F(191, 50)), (F(1797, 1000), F(21, 4)),
            (F(17972, 10000), F(7)), (F(179721, 100000), F(9)))
CHORDS = ((F(101, 100), F(3, 4)), (F(5, 4), F(1)), (F(7, 4), F(13, 5)))


def third_bound(gamma):
    """Upper bound for B(1/2,r)/pi from the monotone series."""
    r = gamma/(1+gamma)
    D = 3*gamma/(1-3*gamma)
    demand(F(1,9) <= r < F(1,4) and D == 3*r/(1-4*r))
    return ASTAR + COST/D


def verify_contour(smax, dmax, A):
    """The two endpoints in d suffice, since all inequalities are affine."""
    kappa, delta = F(1, 10**6), F(1, 10**12)
    alpha, err = F(1, 10**16), F(1, 10**15)
    K, K1 = 1+kappa, 1+kappa-F(1, 10**15)
    demand(1 <= A < 3 and 1 < K1 < K and 36*kappa < 1)
    demand(smax < 9 and dmax < 10)
    for d in (F(11, 10), dmax):
        demand(d-(d-1)*A > F(1, 20000))
        gain = (1-delta)*(d*K-1)*(1-A*kappa)-(d-1)
        demand(gain > F(1, 10**11))
        demand(d*(K-K1)+alpha*smax*K**9+err < delta*(d*K-1))


def verify_stage(rho, gamma, omega):
    demand(1 <= rho <= F(179, 100) and F(1, 8) < gamma < F(1, 3))
    demand(0 < omega < 1 and 1+3*gamma-rho > 0)
    eta = F(1, 10**5)
    for j, A in ((2, (2+rho)/(2*rho)), (3, third_bound(gamma))):
        b = j-rho
        low = rho/b
        demand(F(1, 2) <= low < 9-eta)
        # If beta <= low, use the bound on the entire beta interval.
        s = low+eta
        demand(s > min(1, low)*(1+omega/b))
        d = 1+s+omega/b
        demand(b*d < 5)
        verify_contour(s, d, A)
        if low < 1:
            # Otherwise beta > low >= 1/2 forces A <= 3/2.
            demand(omega/b < eta)
            d = 2+eta+omega/b
            demand(b*d < 5)
            verify_contour(1+eta, d, F(3, 2))


def stage_cost():
    """Rational certificates for a decreasing list of trace exponents."""
    parts = 1024
    x = [1+F(3*i*i, 4*parts*parts) for i in range(parts+1)]
    total = F(0)
    upper = F(16694, 10000)
    demand(upper > ASTAR)
    for t,u in zip(x, x[1:]):
        rho = F(7, 4)/t
        D = COST*rho/(3-upper*rho)
        gamma = D/(3*(1+D))
        demand(3*gamma/(1-3*gamma) == D)
        verify_stage(rho, gamma, F(1, 10**6))
        total += (u-t)*D
    demand(total < F(39, 20))
    return total


def check_roof():
    """Verify slack without floating point evaluation of special functions."""
    root_lo, root_hi = F(14142135623, 10**10), F(14142135624, 10**10)
    pow_lo, pow_hi = F(16817928305, 10**10), F(16817928306, 10**10)
    demand(root_lo**2 < 2 < root_hi**2 and pow_lo**4 < 8 < pow_hi**4)
    zlo, zhi = (3/root_hi-2)/4, (3/root_lo-2)/4
    demand(0 < zlo < zhi < F(1, 32))
    c = [F(comb(2*n, n), 4**n) for n in range(17)]
    # Replacing both endpoints explicitly keeps the signs auditable.
    aq = pow_hi*sum(c[n]**2 * (zhi if n%2 == 0 else -zlo)**n
                    for n in range(5))
    demand(pow_lo*(1-zhi/4) > F(5,3) and aq < ASTAR)
    pi_low = 4*sum(F((-1)**i, (2*i+1)*x**(2*i+1))
                   for i in range(4) for x in (2,3))
    demand(pi_low > F(314, 100))
    series = sum(c[n]/(n+F(1,4))**2 for n in range(17)) + c[16]/16
    demand(3*series/(16*F(314,100)) < COST)
    demand(COST/(3-F(5,3)) > F(3,5))
    demand((2*COST-3-F(5,3))**2 < 12*(F(5,3)-COST))
    for rho, exponent in STANDARD + tuple((r, (r-1)*d) for r,d in CHORDS):
        demand(1 < rho < 3/ASTAR)
        ratio = rho*(3-ASTAR)/(3-ASTAR*rho)
        x = 3*exponent/(COST*rho)
        term = partial = F(1)
        for i in range(1, 81):
            term *= x/i
            partial += term
        demand(1 < ratio < partial)
    verify_stage(F(7, 4), F(333, 1000), F(1, 10))
    verify_stage(F(179, 100), F(333, 1000), F(1, 100))
    demand(F(179, 100)-F(7, 4) == F(1, 25))
    demand(F(700,391) < F(17903,10000) < F(359,200) == F(7,4)+F(9,200))
    # Endpoint constants for h=ceil(m/2^16). Use log(32) > 5/2.
    demand(2**10 == 2*8**3 and F(5, 2*2**10) > F(112, 2**16))
    demand(F(1, 2**21)*32 == F(1, 2**16))
    demand(F(16, 2**16) == F(1, 2**12))
    demand(112*F(9, 4) < F(7, 20)*4095-1)
    demand(112*F(9, 4) < 300*(1-F(1, 4096))-2)
    demand(20+6+5400 < F(32766, 4))
    demand(F(3, 2**19) == F(24, 2**22))


def main():
    check_roof()
    print("logarithmic cost bound, rho and gap power",
          ", ".join(f"{r} -> {p}" for r,p in STANDARD))
    print("adaptive K/m exponents", ", ".join(f"{r} -> {p}" for r,p in CHORDS))
    print("1024 stages for 7/4, contour gains > 1/10^11, cost upper in millionths",
          -((-stage_cost()*10**6)//1))
    print("ordered lengths and spectra checked", check_hinges())
    print("moment and polynomial bounds checked", check_root_moments())
    print("permutations and twists checked", check_permutations())
    check_topology()
    check_hot_lengths()
    lo, hi, neutral = check_su2()
    print("SU(2), beta = 2^(-18), in millionths of beta^4")
    print("K_2 - 1, lower and upper", lo, hi)
    print("K_2 neutral - 1, upper", neutral)


if __name__ == "__main__":
    main()

