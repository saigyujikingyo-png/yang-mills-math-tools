"""Finite checks for physical-quant122. Python standard library only."""

from fractions import Fraction as F
from math import (atan, comb, cos, cosh, exp, fsum, gcd, isclose,
                  log, pi, prod, sin, sinh, sqrt)
from pathlib import Path
import re


def close(x, y, rel=2e-11, absolute=1e-12):
    assert isclose(x, y, rel_tol=rel, abs_tol=absolute), (x, y, x-y)


def check_page():
    page = Path(__file__).with_name("README.md")
    doc = page.read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{([^{}]*)\}", doc)
    assert tags == [f"PQ{i}" for i in range(1, 51)], tags
    assert r"N\ge c\sqrt L/\log L" in doc and r"D\mid q_X" in doc
    links = re.findall(r"\]\(([^)]+)\)", doc)
    assert links and all((page.parent / p.split("#")[0]).is_file() for p in links)
    for left, right in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
        clean = doc.replace("\\\\", "")
        assert clean.count(left) == clean.count(right), (left, right)
    print(f"Page       {len(tags)} tags, {len(links)} local links")


def divisors(n):
    return [j for j in range(1, n+1) if n % j == 0]


def mobius(n):
    p, ans = 2, 1
    while p*p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            ans = -ans
        p += 1
    return ans if n == 1 else -ans


def ram(n, m):
    return sum(d*mobius(n//d) for d in divisors(n) if m % d == 0)


def check_rotation():
    tests, transforms = 0, 0
    for n in range(1, 81):
        a_list = [a for a in range(n) if gcd(n, a) == 1]
        assert sorted(pow(a, -1, n) for a in a_list) == a_list
        radix = max(d for d in divisors(n) if mobius(d))
        for m in range(2*n+1):
            c = ram(n, m)
            close(c, fsum(cos(2*pi*(a*m % n)/n) for a in a_list))
            assert (c != 0) == (m % (n//radix) == 0)
            assert sum(ram(d, m) for d in divisors(n)) == n*(m % n == 0)
            if n > 1 and n & (n-1) == 0:
                expected = 1 if m % n == 0 else -1 if 2*m % n == 0 else 0
                assert c == expected*len(a_list)
            tests += 1
        # At the exact seam a/n, L=n*s. Check all primitive rays before
        # and after the integral basis change, including the old space ray.
        for a in a_list:
            b = pow(a, -1, n)
            c = (1-a*b)//n
            for i in range(5):
                for j in range(-5, 6):
                    if gcd(i, j) != 1:
                        continue
                    k, l = i*a-j*n, -i*c-j*b
                    assert gcd(k, l) == 1 and b*k-n*l == i
                    assert (7*i)**2+(11*(i*a-j*n))**2 == (
                        (11*k)**2+(7*(k*b-l*n))**2)
                    transforms += 1
    supports = 0
    for mod in range(1, 13):
        for exponent in range(3, 7):
            d = (2*mod)**exponent
            q = (2*mod)**(exponent-2)
            for j in range(1, 25):
                # rad(j*d) = rad(2*j*mod), even for very large powers.
                rad = max(l for l in divisors(2*j*mod) if mobius(l))
                assert j*d % (q*rad) == 0 and q % mod == 0
                supports += 1
    print(f"PQ4-PQ11   {tests} residue weights, {transforms} primitive rays,"
          f" {supports} sparse supports")


def mul(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i+j] += ai*bj
    return out


def at(poly, x):
    z = 0
    for ck in reversed(poly):
        z = z*x+ck
    return z


def check_differences():
    a, b = F(1, 4), F(3, 4)
    for n in range(1, 13):
        roots = [F((j*j+3) % (2*n+1), 2*n) for j in range(n)]
        poly = [1]
        for x in roots:
            poly = mul(poly, [x*x, -2*x, 1])
        assert sum(map(abs, poly)) <= 4**n
        assert all(at(poly, x) == 0 for x in roots)
        # Continuous moment + signed atomic contributions on [0,1].
        def moment(k):
            return (b**(k+1)-a**(k+1))/(k+1)

        def sample(k):
            return moment(k)+sum((-1)**j*(j+1)*x**k for j, x in enumerate(roots))

        val = sum(pk*sample(3*n+k) for k, pk in enumerate(poly))
        direct = sum(pk*moment(3*n+k) for k, pk in enumerate(poly))
        assert val == direct and val >= a**(3*n)*(b-a)*((b-a)/6)**(2*n)
        # Interpolation of leading coefficient one with exact error.
        nodes = [F(3*j+(j % 2), 3*n) for j in range(n)]
        y = F(8, 11)
        weights = [prod((y-z)/(x-z) for z in nodes if z != x) for x in nodes]
        assert sum(map(abs, weights)) <= 12**n
        assert y**n-sum(w*x**n for w, x in zip(weights, nodes)) == prod(
            y-x for x in nodes)
    # Fourier series of the signed binomial sequence is sin(pi theta)^(2n).
    for n in range(1, 15):
        seq = [(m, (-1)**abs(m)*comb(2*n, n+m)/4**n) for m in range(-n, n+1)]
        for x in (0.0, .1, .25, .875):
            close(fsum(a*cos(2*pi*x*m) for m, a in seq), sin(pi*x)**(2*n))
        vals = [((-1)**n)*a*prod(sin(pi*(m-k-.5)/(4*n)) for k in range(-n, n))
                for m, a in seq]
        assert min(vals) > 0
        assert (4*n)**(-2*n)*comb(2*n, n)/4**n <= fsum(vals) <= sin(pi/4)**(2*n)
    print("PQ12-PQ16  12 rational annihilators, 12 interpolants, 14 sine products")


def cheb(n, x):
    a, b = 1, 2*x-1
    for _ in range(n):
        a, b = b, 2*(2*x-1)*b-a
    return a


def fejer(n, x):
    if x == 1:
        return F(1)
    return (1-cheb(n, x))/(2*n*n*(1-x))


def check_endpoint():
    count = 0
    for r in range(1, 41):
        poly = [(-1)**(r-k)*4**k*r*F(comb(r+k, 2*k), r+k) for k in range(r+1)]
        for x in map(F, (0, F(1, 5), F(3, 4), F(99, 100), 1, F(101, 100), F(6, 5))):
            assert at(poly, x) == cheb(r, x)
            y, z = fejer(r, x), fejer(2*r, x)
            assert y >= 0 and z >= 0
            assert (z-y)/r**2 == (x-1)*y**2 <= (x-1)*z**2
            if x < 1:
                assert y <= min(1, F(1, r*r)/(1-x))
            if x > 1:
                assert y >= 1
            count += 1
    largest = F(0)
    for n in range(1, 151):
        b = [comb(2*n, n+k) if k <= n else 0 for k in range(n+3)]
        w = [0]+[r*r*(b[r-1]-2*b[r]+b[r+1]) for r in range(1, n+2)]
        assert sum(w) == 4**n
        assert sum(abs(a)*(n+r*r) for r, a in enumerate(w)) < 12*n*4**n
        largest = max(largest, F(sum(map(abs, w)), 4**n))
        for k in range(n+1):
            assert sum((r-k)*(w[r]//(r*r)) for r in range(k+1, n+2)) == b[k]
        assert 8*sum(k**4*a for k, a in enumerate(b)) == (3*n*n-n)*4**n
    assert largest < 3
    # Equal weights at half-integer angles reproduce all moments below 2n.
    for n in (8, 16, 32, 64, 128):
        x = [(1+cos((j+.5)*pi/n))/2 for j in range(n)]
        assert .60 < -n*n*log(x[0]) < .63
        for k in range(2*n):
            close(fsum(z**k for z in x)/n, comb(2*k, k)/4**k)
    print(f"PQ17-PQ27  {count} endpoint tests, max Fejer l1={float(largest):.8f}")


def gauss_legendre(n):
    # Integration weights for [0,1]; generate without a table.
    assert n % 2 == 0
    result = []
    for j in range(n//2):
        x = cos(pi*(j+.75)/(n+.5))
        for _ in range(15):
            p0, p1 = 1., x
            for l in range(2, n+1):
                p0, p1 = p1, ((2*l-1)*x*p1-(l-1)*p0)/l
            dp = n*(p0-x*p1)/(1-x*x)
            step = p1/dp
            if abs(step) < 1e-15:
                break
            x -= step
        else:
            raise AssertionError("Legendre root")
        w = 1/((1-x*x)*dp*dp)
        result.extend([((1-x)/2, w), ((1+x)/2, w)])
    for k in (0, 1, 9, 50, 150, n):
        close(fsum(w*x**k for x, w in result), 1/(1+k))
    return result


def check_nodes():
    gl = gauss_legendre(480)
    r, t = 3., 8.

    def heat(x):
        return exp(t*(r-sqrt(r*r/2+sqrt(r**4/4+x*x))))

    def integral(stop):
        return fsum(w*2*stop*stop*u*heat((stop*u)**2) for u, w in gl)

    cont = integral(16.)
    close(cont, integral(21.))
    # Cauchy formula after y=r^2/2+u^2, with a separate mild time scale.
    for w0 in (0., 1., 5., 17., 31.):
        u0, t0 = 28., 2.

        def cut(u):
            y = r*r/2+u*u
            h = exp(-t0*sqrt((y+r*r/2)/2))*sin(t0*u/sqrt(2))/pi
            return 2*u*h*2*y/(y*y+w0)

        close(fsum(w*u0*cut(x*u0) for x, w in gl),
              exp(-t0*sqrt(r*r/2+sqrt(r**4/4+w0))), absolute=1e-13)
    for power in (0, 2, 3):
        beta = 1/power if power else 0.
        pts = [(1-u**power, w) for u, w in gl] if power else [(1., 1.)]

        def bfun(x):
            return fsum(w*cos(x*v) for v, w in pts)

        roots = []
        for j in range(112):
            a, b = j*pi, (j+1)*pi
            assert bfun(a)*(-1)**j > 0 and bfun(b)*(-1)**j < 0
            for _ in range(49):
                x = (a+b)/2
                if bfun(x)*(-1)**j > 0:
                    a = x
                else:
                    b = x
            roots.append((a+b)/2)
        if power == 0:
            assert max(abs(z-(j+.5)*pi) for j, z in enumerate(roots)) < 2e-13
        for y in (1., 3., 11., 20., 32.):
            exact = (fsum(v*w*sinh(y*v) for v, w in pts) /
                     fsum(w*cosh(y*v) for v, w in pts))
            zsum = fsum(2*y/(y*y+z*z) for z in roots)
            tail_lo = 2/pi*atan(y/(pi*(len(roots)+1)))
            tail_hi = 2/pi*atan(y/(pi*(len(roots)-1)))
            assert zsum+tail_lo <= exact <= zsum+tail_hi
            if y >= 11.:
                assert abs(exact-1+beta/y) < 5*exp(-.91*y)
        differences = []
        for scale in (1., 2., 4., 8.):
            disc = fsum(heat(z/scale) for z in roots)
            differences.append(disc-scale*cont/pi)
        assert abs(differences[-1]+beta/2) < 2e-8
        assert abs(differences[0]+beta/2) > 1e-5
        print(f"PQ28-PQ31  beta={beta:.6f}, normalized corrections "
              +", ".join(f"{x:.10f}" for x in differences))


def check_tower():
    tests = 0
    for v in ((0, 0, 0), (1, 0, 0), (6, 12, 0), (12, 4, -8), (5, 7, 11)):
        m, h1, h2 = v
        for n in range(1, 65):
            div = divisors(gcd(n, *v))
            q = sum(F(1, j**4) for j in div)
            assert 1 <= q <= F(11, 10)
            lifted = sum(F(ram(j, m), j**4)*sum(F(1, a**5)
                         for a in divisors(gcd(n//j, h1//j, h2//j)))
                         for j in divisors(gcd(n, h1, h2)))
            # Cumulative mass scales by an extra 1/j in S_j, in addition
            # to the Ramanujan 1/j^4. Recompute that expression directly.
            corrected = sum(F(ram(j, m), j**5)*sum(F(1, a**5)
                            for a in divisors(gcd(n//j, h1//j, h2//j)))
                            for j in divisors(gcd(n, h1, h2)))
            assert corrected == q
            if h1 == h2 == m == 0 and n == 2:
                assert lifted != q
            phase = sum(ram(j, m) for j in divisors(gcd(n, h1, h2))
                        if (h1//j) % (n//j) == (h2//j) % (n//j) == 0)
            assert phase == n*(n in div)
            tests += 1
    print(f"PQ32-PQ35  {tests} merged thresholds and Ramanujan coefficients")


def check_peak():
    count, maxtail = 0, F(0)
    for r in range(1, 25):
        n = 2*r*r-1
        b = [comb(2*n, n+k) if k <= n else 0 for k in range(n+3)]
        w = [0]+[l*l*(b[l-1]-2*b[l]+b[l+1]) for l in range(1, n+2)]
        assert w[r] == 0 and all((l-r)*a >= 0 for l, a in enumerate(w))
        assert sum(w) == 4**n
        assert 2*sum(k**6*a for k, a in enumerate(b)) <= 2*(n**3)*4**n
        for h in (2, 3, 4, 6, 8, 10, 12):
            tail = F(sum(w[h*r+1:]), 4**n)
            maxtail = max(maxtail, h*h*tail)
            assert 0 <= tail <= F(12, h*h)
            if r > 9 or h not in (2, 4, 8):
                continue
            for y in (F(-3), F(-1), F(0), F(1, 2), F(1), F(2)):
                x = 1-y/(r*r)
                if x < 0:
                    continue
                f = fejer(r, x)
                p = sum(F(a, 4**n)*fejer(l, x)
                        for l, a in enumerate(w[:h*r+1]) if a)
                if y <= 0:
                    assert p >= (1-tail)*f
                    if y < -1:
                        assert f <= -y*f**2
                else:
                    assert 0 <= x**n-p <= tail*min(1, 1/y)
                    assert y*f**2 <= min(1, 1/y)
                count += 1
    print(f"PQ36-PQ41  {count} peak tests, max H^2*tau={float(maxtail):.8f}")


def check_small_boost():
    gl = gauss_legendre(160)
    count, err = 0, 0.
    for mass in (1., 1.75, 4.):
        for p in (.25, 1., 3., 8.):
            for factor in (1.0001, 1.0003):
                q, e = p/factor, sqrt(p*p+mass*mass)
                z, ep = p*p-q*q, sqrt(q*q+mass*mass)
                assert 0 < z < .05
                # Threshold and density parts of the finite difference.
                assert factor*ep-e >= .999*(factor-1)*mass**2/e
                assert factor*mass/ep-mass/e >= .999*(factor-1)*mass/e
                for t in (1., 3., 10.):
                    def integrand(v):
                        arg = z*v*(2*t+v)/4
                        total = term = 1.
                        for j in range(1, 100):
                            term *= arg/(j*(j+1))
                            total += term
                            if term < 1e-18*total:
                                break
                        return total*exp(-e*v)

                    got = 1+z*t/2*fsum(w*64*integrand(64*x) for x, w in gl)
                    target = exp(t*z/(e+ep))
                    err = max(err, abs(got-target))
                    close(got, target)
                    count += 1
    print(f"PQ42-PQ45  {count} small boosts, max normalized error={err:.2e}")


def check_large_boost():
    gl = gauss_legendre(224)
    assert 6*(.96-sqrt(7)/4) > 1.75*.8
    assert 1.5 >= 4/3 and 1.75 < 6
    count, err = 0, 0.
    for mass in (1., 2., 3.):
        for p in (6., 12., 24.):
            q, z = .75*p, 7*p*p/16
            e, ep = sqrt(p*p+mass*mass), sqrt(q*q+mass*mass)
            assert z < (.96*p)**2 and 4*ep/3 > e
            for t in (1., 2., 3.):
                # Positive kernel with a large displacement in momentum
                # squared. Keep the exponent normalized by the new energy.
                def integrand(v):
                    arg = z*v*(2*t+v)/4
                    total = term = exp(t*ep-(t+v)*e)
                    for j in range(1, 360):
                        term *= arg/(j*(j+1))
                        total += term
                        if term < 1e-18*total:
                            break
                    else:
                        raise AssertionError("boost series")
                    return total

                stop = 250/p
                got = exp(-t*z/(e+ep))+z*t/2*fsum(
                    w*stop*integrand(stop*x) for x, w in gl)
                err = max(err, abs(got-1))
                close(got, 1.)
                count += 1
    print(f"PQ46-PQ50  {count} large boosts, max normalized error={err:.2e}")


if __name__ == "__main__":
    check_page()
    check_rotation()
    check_differences()
    check_endpoint()
    check_nodes()
    check_tower()
    check_peak()
    check_small_boost()
    check_large_boost()
