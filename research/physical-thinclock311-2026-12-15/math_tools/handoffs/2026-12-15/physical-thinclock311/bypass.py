"""Integer scale, shell and lift checks for B1–B12. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product


def scale():
    count = 0
    for z, w, d in product(range(0, 41, 2), range(0, 43, 3), range(1, 17)):
        z, w, b = 2**z, 2**w, 2**d
        m = lambda t: min(z, t) * min(w, t)
        m0 = m(b)
        for i in range(1 + (m0.bit_length() - 1)//12):
            g = 2**i
            R = b*g
            eps = F(1, b**3*m0)
            assert m0 <= m(R) <= g*g*m0
            assert F(1, R**3*m(R))*g**3 <= eps
            assert (eps*R**3)**2*m(R) <= F(g**8, m0)
            assert eps*R**3*g**9 <= 1
            for j in range(d + i + 1):
                t = 2**j
                assert F(1, t**3*m(t)) <= F(1, t**3)
                assert eps**2*t**6*m(t) <= F(g**8, m0)
                assert 7**2*m(t) >= m(4*t+3)
                count += 1
    return count


def geometry():
    count = labels = 0
    for b, z, w in product(range(1, 33), range(2, 37), range(2, 37, 3)):
        # product of the largest occupancies of two residues in [-3b,3b]
        p = (6*b//z+1)*(6*b//w+1)
        m = min(z,b)*min(w,b)
        assert p*m <= 49*b*b
        # At most O(t^2) shifts in a shell and O(t^2) points per inverse-read plane.
        for t in (b, 2*b):
            a = 2*(t//z)+1
            c = 2*(t//w)+1
            assert a*c <= (2*t+1)**2
            labels += a*c-1
        count += 1
    return count, labels


def sparse():
    count = 0
    for n in range(1, 12):
        for bits in range(1, 1 << n):
            sites = [i for i in range(n) if bits >> i & 1]
            t = len(sites)
            for j in range(1, n + 1):
                occ = [0]*j
                pairs = 0
                for i in sites:
                    occ[i % j] += 1
                    pairs += (bits >> (i+j)) & 1
                assert pairs <= t and sum(occ) == t
                # Cauchy loss at a fixed dyadic column width.
                assert sum((a+b)//1 for a in occ for b in occ) == 2*j*t
                count += 1
    return count


def shell():
    count = 0
    for d in (1,2,3,4):
        for j in range(1, 19):
            r = 2**j
            # l-infinity shell r <= |z| < 2r
            card = (4*r-1)**d - (2*r-1)**d
            assert 0 < card <= (4*r)**d
            # powers used separately in B7 and tilted E22.
            assert F(card,(1+r)**d) <= 4**d
            count += 1
    # exact positive dyadic majorants; use only the first 80 terms.
    for j in range(1, 50):
        total = sum(F(i+1, 2**i) for i in range(j, j+80))
        assert total == F(j+2,2**(j-1)) - F(j+82,2**(j+79))
    return count+49


if __name__ == '__main__':
    print('B1-B12 scale branches', scale(), 'geometry (cases, nonzero shifts)', geometry(),
          'support', sparse(), 'shells', shell())
