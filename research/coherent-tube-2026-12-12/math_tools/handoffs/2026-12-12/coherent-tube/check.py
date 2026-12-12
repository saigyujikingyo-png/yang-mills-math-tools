"""Exact finite controls for the time interpolation and the limiting seam mask."""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import combinations


def mask():
    M0 = Q(539, 100)
    assert 6 * Q(22, 7) ** 2 / 11 < M0
    y = Q(83, 1000)
    assert M0 / 65 < y and 1 - 8 * y > Q(57, 100) ** 2
    d = Q(157, 100)
    assert 4 * d > M0 and 32 / d < 64
    assert 2 / (64 - 32 / d) < Q(46, 1000)
    t = Q(144, 100)
    assert t * t / 2 * (1 - t * t * y / 12) > 1
    for f, n, c, k in ((4, 46, Q(109, 100), 320), (6, 83, Q(118, 100), 480)):
        z = Q(8 * n, 1000) * c ** 2
        # sin(cu)/u is decreasing on this interval by its derivative.
        assert z < Q(3, 2) and c * sum((-z)**j/factorial(2*j+1) for j in range(4)) > 1
        q = 32 * (f+3) * c**2
        assert k > q + t**2 and (k - q - t**2)**2 > 4*t**2*q
        assert k*n < 9*f*1000
        lower = min(
            65 * Q(i, 1000) + f * (1+sum((-Q(k*(i+1),1000*f))**j/factorial(2*j) for j in range(8)))
            for i in range(n)
        )
        assert lower > M0
        print(f"odd faces {f}, cells {n}, action > {int(lower*10**6)/10**6:.6f}")
    for j in range(2001):
        d = Q(j, 1000)
        end = 1/(2-d) if d < 1 else Q(1)
        length = end - (1+d)/(2+d)
        assert length == (d**2/(4-d**2) if d <= 1 else 1/(2+d))
        assert 0 <= length <= Q(1, 3)
    assert 1-Q(2, 65) == Q(63, 65)


def wick():
    # A Gaussian one-step model. Y has variance a. X=Y+B_1, Z_t=Y+B_t.
    # The Wick polynomial of degree p predicts to the same degree at Z_t.
    count = 0
    for a in (Q(0), Q(1, 13), Q(1), Q(31, 7)):
        for p in range(1, 21):
            n = factorial(p)
            delta = n*((a+1)**p-a**p)
            total = [Q(0)]*(2*p-1)
            for k in range(1, p+1):
                for j in range(p-k+1):
                    x = n*k*comb(p,k)*comb(p-k, j)*a**(p-k-j)
                    for r in range(k):
                        total[2*j+k-1+r] += x*comb(k-1,r)*(-1)**r
            target = [n*p*comb(p-1,j)*a**(p-1-j) for j in range(p)]
            assert total == target + [0]*(p-1)
            assert sum(b/Q(i+1) for i,b in enumerate(total)) == delta
            # E[v_s v_t]=p p! (a+st)^(p-1).
            diag = sum(b/Q(2*i+1) for i,b in enumerate(target))
            mean = sum(b/Q(i+1)**2 for i,b in enumerate(target))
            slope = sum(b*(Q(1,i+2)-Q(1,2*i+2))**2 for i,b in enumerate(target))
            dx = sum(b/Q(i+2)**2 for i,b in enumerate(target))
            dy = sum(b*(Q(1,i+1)-Q(1,i+2))**2 for i,b in enumerate(target))
            assert mean+4*slope == 2*(dx+dy) <= mean+12*slope <= diag <= delta
            assert (delta == 2*(dx+dy)) == (p == 1)
            assert (diag == mean+12*slope) == (p <= 2)
            count += 1
    print(f"{count} Wick identities, all powers of t, degrees 1 through 20")


def mask_splits():
    # Finite parameter meshes. Cauchy tests, including support at both endpoints.
    # No weak convergence or compactness inference is made from these tests.
    for m in (3, 13, 65):
        for width in range(1, m+1):
            values = [Q((11*i+7) % 23 - 11, 3) if i < width else 0 for i in range(m)]
            mass = sum(x*x for x in values)/m
            mean = (sum(map(abs, values))/m)**2
            assert mean <= Q(width,m) * mass
            values = [Q(i < width) for i in range(m)]
            assert (sum(values)/m)**2 == Q(width,m)*sum(x*x for x in values)/m
    print("parameter masks, including sharp constant profiles, passed")


def split_colours():
    for k in range(1, 10):
        for t in (Q(1, 29), Q(1, 3), Q(1,2), Q(27,29)):
            a = [(1-t)*Q(i+2, 3)/t for i in range(k)]
            def product(items):
                r = 1
                for x in items:
                    r *= x
                return r
            mixed = sum(r*product(y) for r in range(1,k+1) for y in combinations(a,r))
            assert mixed == sum(x*product(1+u for j,u in enumerate(a) if i != j)
                                for i,x in enumerate(a))
            lower = a[0]
            assert mixed/(1-t) >= k*Q(2,3)/t*(1+lower)**(k-1)
    # Pairwise optimal allocation, k=3, u=1
    den = Q(2,5)+2*sum(Q((-1)**i*comb(2,i),i+3) for i in range(3))
    assert 6/den == Q(90,7) > 12
    print("36 mixed-derivative decompositions and the 90/7 allocation passed")


if __name__ == "__main__":
    mask()
    wick()
    mask_splits()
    split_colours()
