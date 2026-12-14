"""Only standard-library exact checks for the winding argument. No writes."""
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, comb, factorial
from pathlib import Path
import re
from itertools import product


def check_diagonal():
    count = 0
    for q in range(3, 30):
        for length in [Q(q), Q(3*q, 4), Q(q, 2)]:
            for ell in [-1, 0, 1]:
                t = length / (q + ell)
                x = length * (1 - Q(ell, q))
                shift = -Q(ell, q*q - ell*ell)
                u, v = t + x*shift, x*shift - t
                assert u == length*(q - ell)/(q*(q + ell))
                assert v == -length/q
                assert x - (q + ell)*u == 0
                assert x - (q + ell)*v == 2*length
                assert v/(2*length) == -Q(1, 2*q)
                assert t*x == u*length
                if ell == 1:
                    assert t*length/x <= 2
                count += 1
    return count


@lru_cache(None)
def tent_fold(period, radius, residue):
    """Sum (radius-|x|)_+ over one residue class of integers."""
    return sum(radius - abs(x) for x in range(-radius + 1, radius)
               if x % period == residue)


def winding_sum(q, t, L, Y, Z):
    # Sum a product of discrete tents over the actual 4D period lattice.
    # Interchanging the first two ambient coordinates preserves the weight.
    assert all(n % q == 0 for n in (L, Y, Z))
    radius = 2*q + 3
    table = {}
    folds = {n: [tent_fold(n, radius, r) for r in range(n)] for n in (L, Y, Z)}
    for a, b, c in product(range(q), repeat=3):
        total = 0
        for j in range(-(radius//t), radius//t + 1):
            total += ((radius - abs(j*t))
                      * folds[L][j*a*(L//q) % L]
                      * folds[Y][j*b*(Y//q) % Y]
                      * folds[Z][j*c*(Z//q) % Z])
        table[a,b,c] = total
    return table


def partial(table, q, a, h):
    # Keep all q coefficients in Z[z]/(z^q-1). The projection normalizer
    # is omitted on both sides. No numerical evaluation of roots of unity.
    coeffs = [0]*q
    for b,c in product(range(q), repeat=2):
        coeffs[(-b*h[0] - c*h[1]) % q] += table[a,b,c]
    return coeffs


def check_swaps():
    unit_cases = projection_cases = inverse_cases = wrong = 0
    for q in [3, 4, 5, 6, 7, 8, 9, 11]:
        t, L, Y, Z = 2, 3*q, q, 2*q
        left = winding_sum(q, t, L, Y, Z)
        right = winding_sum(q, L//q, q*t, Y, Z)
        for a in range(1,q):
            if gcd(a,q) != 1:
                continue
            inv = pow(a,-1,q)
            for b,c in product(range(q), repeat=2):
                assert left[a,b,c] == right[inv,b*inv%q,c*inv%q]
                unit_cases += 1
                if left[a,b,c] != right[inv,b,c]:
                    wrong += 1
        for h in product(range(q), repeat=2):
            if h == (0,0):
                continue
            coeff = {0:partial(left,q,0,h)}
            for a in range(1,q):
                if gcd(a,q) != 1:
                    continue
                inv = pow(a,-1,q)
                ah = tuple(a*s%q for s in h)
                coeff[a] = partial(right,q,inv,ah)
                assert coeff[a] == partial(left,q,a,h)
                projection_cases += 1
            if len(coeff) != q:
                continue
            assert len({tuple(a*s%q for s in h) for a in range(1,q)}) == q-1
            for m in range(q):
                actual = [0]*q
                from_swap = [0]*q
                for a,b,c in product(range(q), repeat=3):
                    actual[(-a*m-b*h[0]-c*h[1])%q] += left[a,b,c]
                for a in range(q):
                    for exponent, value in enumerate(coeff[a]):
                        from_swap[(exponent-a*m)%q] += value
                assert actual == from_swap
                inverse_cases += 1
    assert wrong > 0
    return unit_cases, projection_cases, inverse_cases, wrong


def check_matched_angles():
    cases = 0
    for p in [2, 3, 5, 7, 11, 13, 17]:
        for k in range(1,p):
            for q0 in [3, 11, 103, 1009]:
                q = p*q0 + (-pow(k,-1,p)) % p
                a = (1 + k*q)//p
                assert gcd(a,q) == 1 and a*p%q == 1
                assert Q(a,q) == Q(k,p) + Q(1,p*q)
                assert q//p == q0
                assert abs(Q(p,q) - Q(1,q0)) < Q(p,q*q0)
                for xi, t in [(Q(1), Q(3,7)), (Q(7,13), Q(5,2))]:
                    L = xi*q
                    assert p*L/(p*q) == xi
                    assert abs(L/q0 - p*xi) < p*xi/q0
                    assert abs(p*L/q - L/q0) < p*xi/q0
                    assert abs(q*t - p*q0*t) < p*t
                    cases += 1
    return cases


@lru_cache(None)
def sigma(n, exponent):
    return sum(Q(1,k**exponent) for k in range(1,n+1) if n%k==0)


def check_multiplicity():
    formal = integer_failures = 0
    for p in [2, 3, 5, 7, 11, 13, 17, 19]:
        for d in range(1,61):
            for exponent, degree in [(1,1), (5,2)]:
                base = sum(sigma(gcd(r,d),exponent) for r in range(d))
                target = sum((p*(r%p == 0)-1)*sigma(gcd(r,p*d),exponent)
                             for r in range(p*d))
                # In degree two, E -> p E in the continuous heat integral
                # gives p^3. The spatial length was divided out beforehand.
                target *= p**(3*(degree-1))
                assert target == Q(p-1,p**degree)*base
                formal += 1
        for n in range(1,100):
            assert (Q(p-1,p)*n).denominator == (1 if n%p == 0 else p)
            integer_failures += n%p != 0
    return formal, integer_failures


def check_weak_limit():
    # The mass on a cell is 0 or 1. Every pair of adjacent cells has mean
    # 1/2, but the L^1 distance to that density never tends to 0.
    for cells in [2, 4, 16, 128, 1024]:
        values = [k%2 for k in range(cells)]
        assert Q(sum(values), cells) == Q(1,2)
        assert sum(abs(x-Q(1,2)) for x in values)/cells == Q(1,2)
    return 5


def check_high_differences():
    cases = 0
    for b in [4, 5, 6, 12, 16, 24, 52]:
        terms = [(j, (-1 if j % 2 else 1)*comb(2*b,j+b)) for j in range(-b,b+1)]
        for k in range(2*b+1):
            assert sum(c*j**k for j,c in terms) == (0 if k<2*b else (-1)**b*factorial(2*b))
            cases += 1
        for j in range(1,2*b):
            for r in range(1+j//2):
                assert r + max(0,2*b-j-r) >= 2*b-j
                cases += 1
        for z in [Q(3,7), Q(2,5), Q(-17,3)]:
            assert sum(c*z**j for j,c in terms)==(2-z-1/z)**b
            cases += 1
    for d in range(2,16):
        assert Q(-1,2)+Q(d-2,128) <= Q(-3,8)
    assert Q(16,13) > 1 and Q(9,4)*3 < 8 and Q(5,2)*3 < 8
    assert (1+Q(1,16))*(1+Q(3,24)) < Q(4,3)
    return cases


def check_phase_change():
    shifts = saddles = 0
    for q in [71, 197, 419]:
        for ell in range(-20,21):
            z = Q(ell,q)
            w = z/(1-z*z)
            tau = 1/(1-z*z)
            assert tau*tau-tau==w*w and tau>=1
            assert tau+w == 1/(1-z)
            assert Q(ell,q*q-ell*ell) == w/q
            for v in [Q(1,7),Q(1),Q(31)]:
                assert v/(1-z)/(q+ell) == v*tau/q
                shifts += 1
    # 2s=2r/(1+r^2), so sqrt(1-4s^2) is rational.
    for n in range(-64,65):
        r = Q(n,10**7)
        s = r/(1+r*r)
        root = (1-r*r)/(1+r*r)
        assert root*root == 1-4*s*s
        tau = (1+root)/2
        for lam,a in [(Q(137),Q(0)),(Q(307),Q(197)),(Q(991),Q(991))]:
            beta = 2*s*(lam+a/root)
            assert s*beta>=0 and abs(s)<=abs(beta)/(2*lam)
            assert 2*lam + 2*a/root**3 > 0
            assert -a*tau + lam*s*s-beta*s <= 0
            saddles += 1
    return shifts,saddles


@lru_cache(None)
def mobius(n):
    return 1 if n==1 else -sum(mobius(d) for d in range(1,n) if n%d==0)


def divisors(n):
    return [d for d in range(1,n+1) if n%d==0]


def ramanujan(d, marks):
    return sum(r**len(marks)*mobius(d//r) for r in divisors(d)
               if all(m%r==0 for m in marks))


def check_joint_residues():
    tests = 0
    for q in range(1,13):
        for j in [1,2,3]:
            for a in product(range(q),repeat=j):
                assert sum(ramanujan(d,a) for d in divisors(q)) == (0 if any(a) else q**j)
                value = sum(Q(ramanujan(d,a),d**8) for d in divisors(q))
                regrouped = sum(Q(1,r**(8-j))*sum(Q(mobius(k),k**8) for k in divisors(q//r))
                                for r in divisors(q) if all(k%r==0 for k in a))
                assert value==regrouped and value>0
                tests += 1
    assert Q(1,2)*(1-Q(1,2**8))==Q(255,512)
    return tests


def check_local_inverses():
    cases = impossible = 0
    for p in range(2,20):
        for a in range(1,p):
            if gcd(a,p)!=1:
                continue
            for d in range(1,21):
                if gcd(d,p)>1:
                    assert all((a*d*k+1)%p for k in range(p))
                    impossible += 1
                    continue
                q = d*(5*p + (-pow(a*d,-1,p))%p)
                q0 = (q//(p*d))*d
                b = (a*q+1)//p
                assert (p*b)%q == 1
                for m in [-11,0,7]:
                    theta = Q(1,d)+Q(m,q)
                    assert (q*theta).denominator == 1
                    assert (q0*(Q(p,d)+Q(m,q0))).denominator == 1
                    assert p*theta == Q(p,d)+Q(p*m,q)
                    assert abs(p*theta-Q(p,d)-Q(m,q0)) < Q((abs(m)+1)*p*d,q*q0)
                    cases += 1
    return cases,impossible


def check_files():
    folder = Path(__file__).resolve().parent
    numbers = []
    links = 0
    for source in sorted(folder.glob("*.md")):
        body = source.read_text()
        numbers.extend(map(int,re.findall(r"\\tag\{W(\d+)\}",body)))
        for link in re.findall(r"\]\(([^)\s]+\.md)\)",body):
            assert (folder/link).is_file(), (source,link)
            links += 1
        assert body.count(r"\[")==body.count(r"\]"), source
        assert body.count(r"\(")==body.count(r"\)"), source
    assert sorted(numbers)==list(range(1,max(numbers)+1)), sorted(numbers)
    return len(numbers),links


if __name__ == "__main__":
    print("diagonal",check_diagonal())
    print("swaps projections inversions wrong_unscaled",*check_swaps())
    print("matched_angles",check_matched_angles())
    print("relaxed_models integer_failures",*check_multiplicity())
    print("weak_limit",check_weak_limit())
    print("high_differences",check_high_differences())
    print("phase_changes saddles",*check_phase_change())
    print("joint_residues",check_joint_residues())
    print("local_swaps incompatible",*check_local_inverses())
    print("formulae links",*check_files())
    print("all exact checks passed")

