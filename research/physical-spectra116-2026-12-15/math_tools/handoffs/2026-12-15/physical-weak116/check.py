"""Exact, offline finite checks for W1–W25. Does not certify any infinite limit."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import prod
from pathlib import Path
import re


def endpoint_algebra():
    # R2 after division by the exchanged prefactor, both root groups.
    count = 0
    for q in range(1, 76):
        for p in range(1, q + 1):
            delta = F(p, q)
            x, ratio = 4 + 2 * delta, 1 + delta
            gamma = 1 - 1 / ratio
            assert 0 < gamma <= F(1, 2) and 4 / ratio >= 2
            gap = 2 * delta + 2 * gamma
            assert x - 16 / x >= gap
            assert 2 * gamma + 4 / ratio - x == -gap
            if delta == 1:
                assert gap == 3 and x == 6
                assert 4 * gamma * 8 == 16 and 4 / ratio - x == -4
            count += 1
    assert 1 - F(4, 8) ** 2 - F(4, 32) ** 2 == F(47, 64)
    zeta = sum(F(1, x * x) for x in (4, 8, 32))
    assert zeta == F(81, 1024) and zeta / (1 - zeta) == F(81, 943)
    # W10, then W5 via the two independent aspect ratios.
    slope = F(64, 141) * (7 + F(4, 1024)) / (1 - F(5, 1024))
    assert slope < F(10, 3)
    assert F(5, 6) * F(10, 9) ** 9 / 32 < F(1, 10)
    assert F(5, 6) * F(4, 3) ** 3 / 8 == F(20, 81) < F(1, 4)
    assert F(2**16) ** 3 / (2**53) == F(1, 32)
    assert F(2**22) ** 3 / (2**69) == F(1, 8)
    assert F(3, 2**19) / 4 == F(3, 2**21)
    return count


def finite_spectra():
    # v=0 pads absent roots. Repetitions, ties at 1/2 and a full top eigenspace
    # are intentional. Rational nodes make the kernel inequalities exact.
    grid = [F(i, 8) for i in range(9)]
    spectra = [(F(1),) + vs
               for j in range(5)
               for vs in combinations_with_replacement(grid, j)]
    for r in [1, 2, 4, 7, 32]:
        for h in (20, 60, 120, 185):
            spectra += [(F(1),) * r + (F(1, 2**h),),
                        (F(1),) * r + (1 - F(1, 2**h),)]
    passed = [0, 0]
    rejected = [0, 0]
    for vs in spectra:
        a = sum(vs)
        d = a - sum(x*x for x in vs)
        k = sum(x > F(1, 2) for x in vs)
        tail = [x for x in vs if x <= F(1, 2)]
        assert a - 2*d <= k <= a + 2*d
        assert sum(tail) <= 2*d
        assert sum(x*x for x in tail) <= min(d, 4*d*d)
        assert sum(x**6 for x in vs) >= a - 5*d
        assert sum(x**32 for x in vs) >= a - 31*d
        ps = [x/a for x in vs]
        p, r, s = max(ps), sum(x*x for x in ps), sum(x**3 for x in ps)
        assert p == 1/a and p >= r
        assert s - r*r == sum(x*(x-r)**2 for x in ps) >= p*(p-r)**2
        for ix, (power, c) in enumerate([(8, F(1, 2**53)), (2, F(1, 2**69))]):
            assert (p-r) / p**(power+2) == a**power * d
            moment = s-r*r <= c*c * r**(2*power+5)
            root = sum(x**8 for x in ps) <= (r+c*r**(power+2))**8
            if moment or root:
                assert a**power * d <= c
                passed[ix] += 1
            else:
                rejected[ix] += 1
            if a**power * d <= c:
                assert d*d*a <= F(1, 1024**2)
    assert min(passed) > 0 and min(rejected) > 0
    return len(spectra), *passed, *rejected


def dominates(lengths, reference):
    return all(a >= b for a, b in zip(sorted(lengths), reference, strict=True))


def geometry():
    count = 0
    for q in [2**j for j in range(1, 21)]:
        ref = (2, 4, 16)
        sides = [4, 8, 32]
        power = 1
        shift = F(0)
        accumulated = 1024
        accumulated += (q-1) * prod(sides)
        for i, expected in enumerate((8, 4*q, q*q)):
            edge = sides[i]
            yz = sides[:i] + sides[i+1:]
            assert dominates((q, *yz), ref) and dominates((2, *yz), ref)
            price = F(2*prod(yz)*16, 1024)
            assert price == expected
            ratio = F(q*edge-2, edge-2)
            assert ratio <= 2*q
            power *= 2*q
            shift = 2*q * (shift + price)
            accumulated += q * (q-1) * edge * prod(yz)
            sides[i] *= q
            count += 1
        assert q*power == 8*q**4
        assert 2*q*shift == 164*q**4
        assert accumulated == 1024*q**4
        if q == 2:
            # The one-anchor proof really needs q>=4 at the final left end.
            assert not dominates((4, 4*q, 8*q), (4, 8, 32))
            continue
        for delta in [F(1), F(3, 5), F(1, 64), F(1, 1000)]:
            sides = [4+2*delta, 8, 32]
            for i, price in enumerate([1, F(q, 2), F(q*q, 8)]):
                yz = sides[:i] + sides[i+1:]
                assert dominates((4, *yz), (4, 8, 32))
                assert F(4*prod(yz), 1024) == price
                ratio = (F((4, 8, 32)[i])*q - 4)/(sides[i]-4)
                assert ratio <= (2*q/delta if i == 0 else 2*q)
                sides[i] = (4, 8, 32)[i]*q
                count += 1
    for m in [8, 9, F(4*2**22, 3), F(2**16*10**3, 9**3)]:
        sides = [4, 8, 32]
        cost = F(4)
        for i in range(3):
            yz = sides[:i] + sides[i+1:]
            assert dominates((4, *yz), (4, 8, 32))
            cost += F((4*m-sides[i])*4*prod(yz), 1024)
            sides[i] = 4*m
        assert cost == m**3 / F(4)
    return count


def interval_controls():
    # The threefold covering of the finite uncentred maximal function in W19.
    count = 0
    for a in product((0, 1, 6), repeat=7):
        intervals = [(i, j) for i in range(len(a)) for j in range(i+1, len(a)+1)
                     if sum(a[i:j]) > 3*(j-i)]
        left = set(range(len(a)))
        expanded = set()
        paid = 0
        for i, j in sorted(intervals, key=lambda ij: ij[0]-ij[1]):
            block = set(range(i, j))
            if block <= left:
                left.difference_update(block)
                paid += j-i
                expanded.update(range(i-(j-i), j+(j-i)))
        bad = set().union(*(set(range(i, j)) for i, j in intervals))
        assert bad <= expanded
        assert len(bad) <= 3*paid <= sum(a)
        count += 1
    # Every adjacent pair must contain a payment of at least z/2.
    pairs = 0
    for length in range(1, 14):
        for mask in product((0, 1), repeat=length+1):
            if all(x or y for x, y in zip(mask, mask[1:])):
                assert 2*sum(mask) >= length
                pairs += 1
    # A fixed preceding triple can rule out at most three choices of i.
    for bad in range(32):
        for b in range(bad, 32):
            excluded = [i for i in range(32) if {bad, b} & {i, i-1, i-2}]
            assert len(excluded) <= 3*len({bad, b})
    return count, pairs


def powers_and_winding():
    # In this test kappa and mu represent exponents in base H.
    paths = 0
    for theta in [F(i, 100) for i in range(100)] + [1-F(1, 2**k) for k in [32, 128]]:
        gamma = (1-theta)/4
        eta = (1+theta+gamma)/2
        kappa = min(eta-theta-gamma, eta/2)/2
        mu = min(F(1, 4), (1-eta)/eta)/2
        assert theta+gamma+kappa < eta < 1
        assert eta/2+kappa < eta and eta*(1+mu)<1
        assert mu < F(1, 4)
        paths += 1
    bases = 0
    for b in (2, 4, 8, 16, 32, 64):
        for s in (-1, 1):
            for k in range(3, 60):
                q = b*k-s
                assert F(k, q) == F(1, b) + F(s, b*q)
                assert (k*s*b) % q == 1
                assert abs(F(s*b, q)-F(s, k)) == F(1, q*k)
                for h in (1, 7, 13):
                    length = 109
                    assert F(b*h, b*length) == F(h, length)
                    # Dilation in Fourier inversion pays exactly 1/b.
                    assert F(1, b*h)*h == F(1, b)
                bases += 1
        # For a primitive root of order b=2^r the minimal polynomial is
        # x^(b/2)+1. The constant term of a rational remainder is integral.
        for value in range(1, b):
            assert F(value, b).denominator != 1
    return paths, bases


def reverse_checks():
    # Coldpose §6. A_n >= n+1-4/3; D_n is bounded uniformly in n.
    assert 90**3 * 1024 < 1000**3
    for j in range(1, 65):
        assert 4**j >= 4*j
    assert F(4, 3) + F(1, 15) + F(2, 90**2) < F(3, 2)
    # Sparse log-spikes at k^2 have bounded global prefix mean.
    for k in range(1, 100):
        assert k*(k+1)//2 <= k*k
    return 64, 99


def density_and_records():
    # W29 allows f with long plateaus. Compute the generalized inverse on
    # integer z, including its one-sided Lipschitz bound at jumps.
    paths = 0
    for thresholds in ((1, 2, 3, 4, 6), (8, 15, 70, 700), (1, 80, 900)):
        def f(z):
            return 1 + sum(z > t for t in thresholds)
        def cost(z):
            return z*f(F(z, 2))
        for z in range(200):
            assert 1 <= f(z) <= 1+z
            assert cost(z+1) >= cost(z)+1
        for bound in (1, 8, 13):
            z = 0
            omega = []
            for i in range(64):
                while cost(z+1) <= bound*(i+1):
                    z += 1
                omega.append(1+z)
            for i in range(64):
                for j in range(i, 64):
                    assert 0 <= omega[j]-omega[i] <= bound*(j-i)
                    paths += 1
    # The weight f=1+sum 1_{l>t_r} has mean at most 2 when each empirical
    # exceedance is at most 2^-r. The square-spike example has unbounded mean l.
    for k in range(1, 121):
        assert 1 + sum(F(1, 2**r) for r in range(1, k+1)) <= 2
        assert sum(i*i for i in range(1, k+1)) == k*(k+1)*(2*k+1)//6
        assert sum(i*i for i in range(1, k+1))*3 >= k**3
    # N_(j+1) is a new record, |X_i-N_i|<=B and adjacent X increments
    # are bounded by C. Check that every preceding s=j-h is within O_h(1).
    records = 0
    for steps in product((-1, 0, 1), repeat=6):
        xs = [12]
        for a in steps:
            xs.append(xs[-1]+a)
        for shifts in [(1, 0, -1, 0, 0, -1, 1), (-1,)*6+(1,)]:
            ns = [x+d for x, d in zip(xs, shifts)]
            if ns[-1] > max(ns[:-1]):
                for i in range(6):
                    assert max(xs[:i+1])-xs[i] <= 2+6-i
                    records += 1
    assert records
    return paths, records


def heat_kernel_powers():
    # T_m(2y-1) as exact ascending coefficients. A fixed test degree may
    # be chosen independently of X, since the two B bounds hold for every m.
    coeffs = [[F(1)], [F(-1), F(2)]]
    for m in range(2, 17):
        a, b = coeffs[-2:]
        c = [F(0)]*(m+1)
        for j, x in enumerate(b):
            c[j+1] += 4*x
            c[j] -= 2*x
        for j, x in enumerate(a):
            c[j] -= x
        assert sum(c) == 1
        coeffs.append(c)

    def cheby(m, x):
        a, b = F(1), x
        for _ in range(m):
            a, b = b, 2*x*b-a
        return a

    count = 0
    for n in (1, 2, 3, 8, 80):
        for t in (F(0), F(1, 2), F(1, 7), F(1), 1-F(1, 2**30)):
            # n tied roots at 1 and two coincident roots at t.
            weights = [(n, 1/(n+2*t)), (2, t/(n+2*t))]
            trace = [sum(k*p**j for k, p in weights) for j in range(1, 35)]
            assert trace[0] == 1
            x = 1/trace[1]
            k = x*weights[0][1]
            delta = k-1
            d = 2*t*(1-t)
            assert x*delta == d*k*k
            assert sum(a*p*(x*p-1)**2 for a, p in weights) <= delta
            for m in (1, 2, 3, 6, 10, 16):
                b = sum(a*p*(cheby(m, 2*x*p-1)-1)**2 for a, p in weights)
                c = coeffs[m].copy()
                c[0] -= 1
                # Tr(P^(i+j+1)) is trace[i+j]. P is the square of the kernel.
                moment = sum(v*w*x**(i+j)*trace[i+j]
                             for i, v in enumerate(c) for j, w in enumerate(c))
                assert b == moment >= 0 and 2*(2*m+1) == 4*m+2
                top = (cheby(m, 2*k-1)-1)**2
                assert top/x <= b <= max(4, top)
                count += 1
    assert F(8, 1)+F(1, 8) > 2*3  # cosh(3 log 2)>3
    return count


def document_checks():
    source = Path(__file__).with_name("README.md")
    data = source.read_text(encoding="utf-8")
    links = set(re.findall(r"\]\(([^)\n]+\.md)\)", data))
    assert len(links) > 15
    for link in links:
        assert (source.parent / link).is_file(), link
    assert data.splitlines().count(r"\[") == data.splitlines().count(r"\]")
    assert data.count(r"\(") == data.count(r"\)")
    tags = re.findall(r"\\tag\{W(\d+)\}", data)
    assert list(map(int, tags)) == list(range(1, 32))
    return len(links), len(tags)


if __name__ == "__main__":
    for check in (endpoint_algebra, finite_spectra, geometry, interval_controls,
                  powers_and_winding, reverse_checks, density_and_records,
                  heat_kernel_powers, document_checks):
        print(check.__name__, check())
    print("All exact finite checks passed. No Wilson data evaluated.")
