"""Local algebra and numerical controls for physical-spectral133, standard library only."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import cos, exp, fsum, gcd, isclose, log, log1p, pi, sqrt, tanh
from pathlib import Path
import re


def verify_references():
    source = Path(__file__).with_name("README.md")
    md = source.read_text(encoding="utf-8")
    assert md.count(r"\[") == md.count(r"\]")
    assert md.count(r"\(") == md.count(r"\)")
    tags = re.findall(r"\\tag\{S133\.(\d+a?)\}", md)
    assert tags == [str(i) for i in range(1, 17)] + ["16a"] + [str(i) for i in range(17, 22)]
    links = re.findall(r"\]\(([^)]+\.md|check\.py)\)", md)
    if (source.parent / "../../../../research/analysis-collapse-2026-12-15/WINDOWS.md").is_file():
        for target in links:
            assert (source.parent / target).is_file(), target
        print(f"README   {len(tags)} tags, {len(set(links))} distinct local links")
    else:
        print(f"README   {len(tags)} tags, only the current card is present")


def exact_finite():
    cases = 0
    for size in range(2, 8):
        b = [F(i * i + 2, 1 + (i % 3)) for i in range(1, size + 1)]
        p = [v * v / sum(z * z for z in b) for v in b]
        x = 1 / sum(v * v for v in p)
        y = [x * v for v in p]
        moments = [sum(v**t for v in y) for t in range(22)]
        assert moments[1] == moments[2] == x
        variance = sum(v * (v - 1)**2 for v in y)
        assert moments[3] - x == variance
        for q in range(1, 20, 2):
            a, mid, z = moments[q:q+3]
            raw = sum(v**q * (v-1)**2 for v in y)
            assert a - 2*mid + z == raw
            assert max(y)**q * (max(y)-1)**2 <= raw <= max(y)**(q-1) * variance
            dot2 = sum(v**(2*q + 2) for v in b)**2
            dot2 /= sum(v**(2*q) for v in b) * sum(v**(2*q+4) for v in b)
            assert dot2 == mid**2 / (a*z) == (a + z - raw)**2 / (4*a*z) <= 1
            cases += 1
    print(f"S133.2   {cases} exact finite tests, independent amplitude inner products")


def grouped(weights, mult, q, cutoff):
    """Compute grouped physical square-root amplitudes and rank-sensitive readouts."""
    p = [w / sum(u*k for u, k in zip(weights, mult)) for w in weights]
    x = 1 / sum(u**2*k for u, k in zip(p, mult))
    y = [u*x for u in p]

    def moment(t):
        return sum(k*z**t for z, k in zip(y, mult))

    def amp(t):
        norm = moment(t).sqrt()
        return [(k*z**t).sqrt() / norm for z, k in zip(y, mult)]

    def secant(a, b):
        return [x.sqrt()*(v-u)/(b-a) for u, v in zip(amp(a), amp(b))]

    def dot(a, b):
        return sum(u*v for u, v in zip(a, b))

    def filtered(z, k):
        chi = max(0, min(1, 2 - cutoff * abs(z.sqrt() - 1)))
        return (z*k).sqrt()*(z-1)*chi

    tangent = [filtered(z, k) for z, k in zip(y, mult)]
    u, v = secant(q, q+2), secant(1, 2*q+1)
    d = 4*dot(u, u)
    assert abs(d - 2*x*(1 - dot(amp(q), amp(q+2)))) < D("1e-70")
    projection = max(t*t/k for t, k in zip(u, mult))/dot(u, u)
    return {
        "c": max(y).ln(), "D": d, "C2": dot(tangent, tangent),
        "distance2": sum((2*a-b)**2 for a, b in zip(u, tangent)),
        "parallel": dot(u, v) / (dot(u, u)*dot(v, v)).sqrt(),
        "rank_one_fraction": projection,
        "purity": (x - moment(q)**2/moment(2*q))/(q*q),
        "moment": (moment(q)-x)/(q*q),
    }


def spectral_examples():
    with localcontext() as ctx:
        ctx.prec = 190
        previous = D(1)
        for n in (64, 128, 256):
            count, top = 2**n, n**4
            q = 2*n+1
            combo = D(0)
            for rho in (1, 2):
                eps = D(rho)/n**2
                out = grouped([eps.exp(), D(1)], [top, count-top], q, n)
                assert abs(out["c"]/eps-1) < D("1e-9")
                assert abs(out["D"]/rho**2 - 1) < D(6)/n
                assert abs(out["C2"]/rho**2 - 1) < D(6)/n**2
                assert abs(out["moment"]/rho**2 - D("0.5")) < D(4)/n
                assert abs(out["purity"]/rho**2 - 1) < D(8)/n
                assert out["distance2"] < D(30)/n**2
                assert out["parallel"] > D("0.999999")
                assert out["rank_one_fraction"] <= D(1)/top
                combo += out["D"] * (D("0.5") if rho == 1 else D("-0.125"))
            assert abs(combo) < previous
            previous = abs(combo)
            print(f"S133.8   block leading spectrum n={n:3}, two-box difference {combo:+.8f}")
        # A positive floor at exactly square-root amplitude error.
        for n in (10**4, 10**8):
            delta = 1/D(n).sqrt()
            out = grouped([1+delta, 1-delta], [n//2, n//2], 5, 3)
            x = D(n)/(1+1/D(n))
            err2 = x*sum(((1+z*delta).sqrt()-1)**2 for z in (-1, 1))/2
            assert abs(err2 - D("0.25")) < 1/D(n)
            assert abs(out["C2"] - 1) < 5/D(n)
        # A single heavy root, V bounded and c tends to log 2.
        n = 10**80
        out = grouped([D(2), D(n-2)/(n-1)], [1, n-1], 35, 4)
        rate = (1+out["D"]).ln()/35
        assert abs(rate-D(2).ln()) < D("1e-10")
        print(f"S133.1   one heavy root, q=35, rate {rate:.10f}, c={out['c']:.10f}")


@lru_cache(maxsize=None)
def mobius(n):
    value = 1
    for prime in range(2, n+1):
        if n % prime == 0:
            n //= prime
            if n % prime == 0:
                return 0
            value = -value
    return value


@lru_cache(maxsize=None)
def ramanujan(d, k):
    return sum(t*mobius(d//t) for t in range(1, d+1) if d % t == 0 and k % t == 0)


def verify_residues():
    # Compare the coefficients of every possible primitive term separately.
    ncases = 0
    for d in range(1, 40):
        for k in range(d):
            # This independent floating check is not used to set the coefficients.
            value = fsum(cos(2*pi*r*k/d) for r in range(1, d+1) if gcd(r, d) == 1)
            assert abs(value - ramanujan(d,k)) < 1e-10
            coeff = {l: ramanujan(l, k) for l in range(1, d+1) if d % l == 0}
            assert sum(coeff.values()) == d*(k == 0)
            for j in range(1, 65):
                g = gcd(j, d)
                from_seams = sum(z for l, z in coeff.items() if j % l == 0)
                from_subgroup = sum(1 for a in range(d) if j*a % d == k)
                assert from_seams == from_subgroup == g*(k % g == 0)
                ncases += 1
    # S133.16a with exact fractions and no numerical estimate of sqrt(3).
    upper = sum(F(sum(gcd(k,d) == 1 for k in range(1,d+1)), d**4)
                for d in range(2,13)) + F(1,288)
    lower_odd = sum(F(1,d**4) for d in (2,3,5,7)) + F(1,128)
    lower_even = upper - F(1,16)
    assert 4*upper**2 < 3*F(13,100)**2
    assert 4*max(lower_odd, lower_even)**2 < 3*F(1,10)**2
    for k in range(1,840,2):
        assert sum(F(max(0,-ramanujan(l,k)),l**4)
                   for l in range(2,9)) <= lower_odd - F(1,128)
    print(f"S133.16a   universal ratios between {1-2*float(lower_odd)/sqrt(3):.6f}/d "
          f"and {1+2*float(upper)/sqrt(3):.6f}/d")
    # A single primitive mass at 1, using cumulative counts rather than densities.
    def cumulative(t):
        return fsum(4*t*sqrt(t*t-j*j)/j**4 for j in range(1, int(t)+1))

    def by_convolution(t, d, k):
        return fsum(ramanujan(l, k)*cumulative(t/l)/l**2
                    for l in range(1, d+1) if d % l == 0) / d

    for d in (1, 2, 3, 4, 6, 7, 9, 12, 17, 25):
        for t in (.8, 1, 1.2, 2, 3.5, 8.2, 19.6, 45.6, 64):
            masses = [by_convolution(t, d, k) for k in range(d)]
            assert min(masses) >= 0
            assert isclose(fsum(masses), cumulative(t), abs_tol=1e-9)
            total = cumulative(t)-cumulative(t/2)
            for k, m in enumerate(masses):
                portion = (m-by_convolution(t/2, d, k))*d
                assert .90*total <= portion <= 1.13*total
            if d in (2, 3, 7, 17):
                assert max(masses[1:]) - min(masses[1:]) < 1e-10
                assert isclose(masses[0]-masses[1], cumulative(t/d)/d**2, abs_tol=1e-9)
                assert (masses[0] > masses[1]+1e-10) == (t > d)
    # Check the L7-to-density change of variables by independent quadratures.
    m, t = 1.13, 2.4
    step = 1/4000
    left, right = [], []
    for i in range(60000):
        p = (i+0.5)*step
        energy = sqrt(m*m+p*p)
        left.append(4*(energy+1/t)*exp(-t*energy))
        # Integration by parts applied to 4 E sqrt(E^2-m^2), then E=m+p^2.
        energy = m+p*p
        right.append(8*t*p*energy*sqrt(energy*energy-m*m)*exp(-t*energy))
    assert abs(step*(fsum(left)-fsum(right))) < 1e-11
    print(f"S133.10–16   {ncases} residue coefficients, prime thresholds, L7 quadrature")


def verify_hankel():
    # Exact Laplace sums with nodes chosen so all t=4+i/r are rational powers.
    for r in range(1, 10):
        nodes = [F(k, r+2) for k in range(1, r+1)]

        def entry(s):
            return 3*F(4*r+s, r)**2 + sum(y**(4*r+s) for y in nodes)

        h = []
        for i in range(r):
            row = []
            for j in range(r):
                z = i + j
                w = sum(v*entry(z+l*r) for l, v in enumerate((1, -3, 3, -1)))
                assert w == sum(y**(4*r+z)*(1-y**r)**3 for y in nodes)
                row.append(w)
            h.append(row)
        for i in range(r):
            assert h[i][i] > 0
            for j in range(i+1, r):
                factor = h[j][i]/h[i][i]
                for k in range(i+1, r):
                    h[j][k] -= factor*h[i][k]
    print("S133.21   exact Hankel factorizations, r=1..9")


def controls():
    v1, v3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    limits = [(2*sqrt(v1*v3)/(v1+v3))**(2*b) for b in (1, 3)]
    assert 0 < limits[1] < limits[0] < 1

    def theta(s):
        if s < 1:
            return theta(1/s)/sqrt(s)
        return 1+2*fsum(exp(-pi*s*i*i) for i in range(1, 9))

    g = 1.17

    def flux(rho, spatial):
        x, y, z = spatial
        return fsum(3*log(theta(rho*(g**p)*length**2/(y*z)))
                    for p in (-2, 2) for length in spatial)

    def photon(rho, ratios):
        return -6*fsum(log1p(-exp(-2*pi*rho*sqrt(sum((k*r)**2
                       for k, r in zip(ks, ratios)))))
                       for ks in product(range(-7, 8), repeat=len(ratios)) if any(ks))

    x = 96
    traces = {}
    for shape, dims in (((x, x, 1), 2), ((x, 1, 2), 1)):
        sample = []
        for rho in (1, 2, 3):
            exact = flux(rho, shape)+photon(rho, [x/k for k in shape])
            if dims == 2:
                expected = 3*log(x/rho)+photon(rho, [1, 1])
            else:
                expected = photon(rho, [1])+fsum(
                    3*log(theta(rho*g**p*s)) for s in (0.5, 2) for p in (-2, 2))
            assert abs(exact-expected) < 1e-11
            sample.append(exact)
        traces[dims] = sample
        assert sample[0]+sample[2]-2*sample[1] > 0
    a, b, c = traces[2]
    ratio = (64/27)*exp(photon(1, [1, 1])+photon(3, [1, 1])-2*photon(2, [1, 1]))
    assert isclose(exp(a+c-2*b), ratio, rel_tol=1e-11)
    # A finite positive conformal reference trace, and the straight Ising chain.
    simple = [1+2*exp(-2*t) for t in (1, 2, 3)]
    assert simple[0]*simple[2] > simple[1]**2
    for beta in (0.1, 0.2, 0.3):
        transfer = [[1., 0.], [0., 1.]]
        for j in range(6):
            sigma = (-1, 1)
            field = (-1)**j * 4*beta
            transfer = [[fsum(transfer[i][r]*exp(beta*sigma[r]*sigma[k]+field*sigma[k])
                              for r in range(2)) for k in range(2)] for i in range(2)]
        determinant = transfer[0][0]*transfer[1][1]-transfer[0][1]*transfer[1][0]
        assert determinant > 0
        assert isclose(determinant, (exp(2*beta)-exp(-2*beta))**6, rel_tol=2e-8)
    print(f"controls   U(1) affinity caps {limits[0]:.6f}/{limits[1]:.6f}, "
          f"Maxwell square ratio {ratio:.6f}, longitudinal, CFT and Ising checks")


if __name__ == "__main__":
    verify_references()
    exact_finite()
    spectral_examples()
    verify_residues()
    verify_hankel()
    controls()
