"""Read-only independent arithmetic checks for the round 111 audit."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, prod
from pathlib import Path
import re


def heat_test():
    ntests = short = 0
    for w in combinations_with_replacement(range(1, 7), 5):
        if w[0] == w[-1]:
            continue
        # Repeating each eigenvalue makes the short-time regime nontrivial.
        for repeat in (1, 7):
            p = [F(x, sum(w)) for x in w]
            H = repeat / sum(x*x for x in p)
            u = [H*x/repeat for x in p]
            d = [x-1 for x in u]
            delta = max(d)
            M = sum(a*b*b for a, b in zip(p, d))
            assert sum(a*b for a, b in zip(p, d)) == 0
            for T in (2, 3, 5, 9, 16):
                r = T-1
                v = [x**r for x in u]
                mu = sum(a*b for a, b in zip(p, v))
                P = sum(a*(b-1)**2 for a, b in zip(p, v))
                V = sum(a*(b-mu)**2 for a, b in zip(p, v))
                cov = sum(a*b*c for a, b, c in zip(p, d, v))
                rank = F(repeat*sum(x**T for x in w)**2, sum(x**(2*T) for x in w))
                loss = 1-rank/H
                assert 0 <= mu-1 <= r*cov
                assert P <= (1+r*r*M)*V
                assert min(1, P) <= 4*(1+r*r*M)*loss
                assert loss <= min(1, (3+delta)*P)
                assert V <= mu*mu*loss/(1-loss)
                neg = sum(a*min(1, T*T*b*b) for a, b in zip(p, d) if b <= 0)
                assert neg <= 32*loss
                assert mu == F(sum(x**T for x in w), sum(w)**T)*(H/repeat)**r
                for di, vi in zip(d, v):
                    assert 0 <= vi-1-r*di <= r*di*(vi-1)
                    if di <= 0:
                        assert 1-vi/mu >= -r*di/(1-r*di)
                for theta in (F(1, 4), F(1, 2), F(4, 5)):
                    left = repeat*sum(x**T for x in u if x>1+theta*delta)
                    right = repeat*sum(x**T for x in u if x<=1+theta*delta)
                    den = repeat*sum(x**(2*T) for x in u)
                    assert left**2*(theta*delta)**2 <= H*M*den
                    assert right <= H*(1+theta*delta)**r
                    assert den >= (1+delta)**(2*T)
                    assert (left+right)**2 == rank*den
                short += T*T <= H
                ntests += 1
    return ntests, short


def moving_test():
    seams = corners = recurrences = 0
    for e in range(1, 17):
        L = 2**e
        T = 2*L**3
        sides = [1, 1, 1]
        for axis, q in enumerate((2, L, L)):
            # Pair coordinates are (short, long). The new basis is
            # (q*short,0), (short,T/q), with old-basis determinant one.
            x = sides[axis]
            assert T % q == 0
            for a, b in product(range(-3, 4), repeat=2):
                left = (a*x, a*(T//q)+b*T)
                right = (-b*q*x+(a+q*b)*x, (a+q*b)*(T//q))
                assert left == right
                seams += 1
            sides[axis] *= q
            T //= q
            assert T*prod(sides) == 2*L**3
        assert T == L and sides == [2, L, L]
        assert F(L**2, 2*L-1) >= F(L, 2)
        for h, A, B in product((1, 900), (0, 3), (1, 5)):
            def z(v):
                return h+A*v**3+B*v**6
            diff = z(2*L)-9*z(L)+8*z(L//2)
            assert diff == F(441, 8)*B*L**6
            assert z(2*L)-z(L) == 8*(z(L)-z(L//2))+diff
            recurrences += 1
    for S in product((F(1, 3), F(7, 5), F(2), F(13, 4)), repeat=3):
        c = 8
        D = max(1, 8/prod(S))
        for signs in product((0, 1), repeat=3):
            factors = [c//x+(int(c % x != 0) if bit else 0) for x, bit in zip(S, signs)]
            assert prod(factors) <= D*c**3
            assert F(1, prod(factors)) >= 1/(D*c**3)
            corners += 1
    return seams, corners, recurrences


def arch_test():
    count = 0
    # The Cauchy kernel uses i * i**j / i**(j+1).
    for j in range(30):
        assert 1j*(1j)**j/(1j)**(j+1) == 1
    for m, n, R in product(range(1, 9), range(1, 13), (1, 4, 7)):
        if m>n:
            continue
        v = F(m, n)
        x, y = (1-v*v)/(1+v*v), 2*v/(1+v*v)
        assert x*x+y*y == 1
        # g=R(x+iy)/(1-(x+iy)^2)=iR/(2y).
        assert 2*y*y == 1-x*x+y*y
        den = (1-x*x+y*y)**2 + 4*x*x*y*y
        assert (R*x*(1-x*x+y*y)-2*R*x*y*y)/den == 0
        assert (R*y*(1-x*x+y*y)+2*R*x*x*y)/den == R/(2*y)
        for j in range(1, 9):
            shift = F(R, 7)
            g = F(5, 9)
            mass = ((F(1, 4), F(0)), (F(3, 4), v))
            series = sum(comb(j, l)*shift**(j-l)*g**l *
                         sum(a*b**l for a, b in mass) for l in range(j+1))
            assert series == sum(a*(shift+g*b)**j for a, b in mass)
            count += 1
    return count


def tails_test():
    fixed = discounted = 0
    for start in (1, 3, 5, 7):
        v = F(2048*(100+start), 100)
        for j in range(18):
            w = (v-F(384, 8**j))/3
            assert w>v/4>F(2048, 8**(j+1))
            assert F(16**j, 2**(6*j)) == F(1, 4**j)
            v = w
            fixed += 1
    # eta=1/m, ell an integer, using mth powers to avoid irrational M.
    for m, ell in product(range(1, 9), range(32, 161)):
        c = F(1, 4*m)
        r = 2+c/(ell-c)
        assert (2**ell*c/ell)**2 >= 2**ell
        assert r**m <= (2*(1-F(1, 2*m*ell)))**m * F(ell+1, ell)
        assert 2**m*F(ell+1, ell) <= 3**m
        # C/(WB) <= (r-1)*4*2**(2+eta)/(c*t*ell**(1+eta)).
        K = 1024*m*m
        assert K*F(1, 2*m) > (r-1)*32/c
        discounted += 1
    return fixed, discounted


def recurrence_test():
    checked = 0
    for n in range(1, 12):
        for word in product((0, 1), repeat=n):
            if not any(word):
                continue
            ones = [j for j, bit in enumerate(word) if bit]
            gaps = [(i, j-i) for i, j in zip(ones, ones[1:]+[ones[0]+n])]
            cover = [(i+j) % n for i, g in gaps for j in range(g)]
            assert sorted(cover) == list(range(n))
            for base in (1, 4, 9):
                # zeta=2/3. Count a union over all centers in the periodic word.
                observed = {(i-k) % n for i, g in gaps for k in range(base, 3*g//2+1)}
                upper = sum(1+F(3*g, 2) for _, g in gaps if 3*g >= 2*base)
                assert len(observed) <= upper
            checked += 1
    return checked


def series_test():
    # A17, allowing fast drops in the tail sequence. The rational guard
    # 2**(-floor(k/4)) is a majorant for the guard in the proof.
    tests = 0
    for power in (0, 2, 4, 16):
        def lower(k):
            return F(1, 2**(k//4))
        def root_d(k):
            return F(1, (k+1)**power) if power else F(int(k<30), 16)
        u = [root_d(k//2)+lower(k) for k in range(180)]
        L = [F(0)]*181
        for k in reversed(range(180)):
            L[k] = L[k+1]+u[k]
        for k in range(32, 140):
            if L[k] > F(1, 2):
                continue
            multiplicity = F(1)
            for step in range(1, 9):
                i = k+step-1
                r = 2+u[i]/(1-u[i])
                M = 2*L[i]/L[i+1]
                assert 1-r/M >= u[i]/(2*L[i])
                assert (r-1)*4*root_d(i//2)**2/u[i] <= 8*u[i]
                assert 8*u[i] < 64*L[i]*(1-r/M)
                assert 2**i * u[i] >= 2**(i//2)
                multiplicity *= M
                assert multiplicity == 2**step * L[k]/L[k+step]
                assert multiplicity <= 2**step * L[k]/lower(k+step)
                tests += 1
    return tests


def counter_test():
    # Unit-scale positive heat weights 1+lambda, with just one exceptional top.
    # The normalized positive second moment can vanish while X(T)/H tends to 0.
    out = []
    for k in (8, 16, 32):
        N = k**4
        m = N-k*k-1
        a = F(1, k)
        raw = ((1, 1+a), (k*k, 1-a), (m, 1+(k-a)/m))
        def z(t):
            return sum(count*val**t for count, val in raw)
        assert z(1) == N
        H = N*N/z(2)
        d = [(count, val, H*val/N-1) for count, val in raw]
        D = sum(count*val*abs(dv) for count, val, dv in d)/N
        assert N-2 <= H < N and 1 <= D*k**3 <= 3
        assert H*d[0][2]*D >= 1
        assert sum(count*val*max(dv, 0)**2 for count, val, dv in d) <= F(4, k*k)
        rank = z(k*k)**2/z(2*k*k)
        assert rank < H/4
        if k >= 16:
            assert rank < 2
        out.append((k, int(1000000*rank/H)))
    return out


def local_index():
    root = Path(__file__).resolve().parent
    tags = []
    links = 0
    for path in root.glob("*.md"):
        doc = path.read_text(encoding="utf-8")
        for op, cl in ((r"\[", r"\]"), (r"\(", r"\)")):
            assert doc.count(op) == doc.count(cl)
        tags.extend(int(x) for x in re.findall(r"\\tag\{A(\d+)\}", doc))
        for target in re.findall(r"\]\(([^()]+\.md)\)", doc):
            assert (root / target).is_file(), target
            links += 1
    assert sorted(tags) == list(range(1, 18))
    return len(tags), links


if __name__ == "__main__":
    for fn in (heat_test, moving_test, arch_test, tails_test,
               recurrence_test, series_test, counter_test, local_index):
        print(fn.__name__, fn())
