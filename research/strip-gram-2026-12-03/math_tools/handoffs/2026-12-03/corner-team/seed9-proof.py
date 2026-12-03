"""Checks for the charge-sector note. Standard library, no external input."""
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt


def fourier():
    # f_0=1, h_w=D*f_w. The six proper components are nonnegative.
    D = 4
    count, negative, neutral = 0, 0, 0
    for a,b,c in product(range(D+1), repeat=3):
        for d,e,f in product(range(min(a,b)+1), range(min(a,c)+1), range(min(b,c)+1)):
            z = min(d,e,f)
            for triple in range(-z,z+1):
                h = (D,a,b,d,c,e,f,triple)
                assert all(h[w ^ bit] >= abs(h[w])
                           for w in range(8) for bit in (1,2,4) if w & bit)
                sector = [sum((-1)**((w&j).bit_count())*h[w] for w in range(8))
                          for j in range(8)]
                if min(sector) < 0:
                    continue
                count += 1
                negative += int(triple < 0)
                neutral += int(sector[0] == D)
                assert sum(sector) == 8*D and sector[0] >= D
                assert all(sector[0] >= q for q in sector)
                for i in (1,2,4):
                    assert sector[i] >= sector[7]
                    assert all(sector[i] >= sector[i | j] for j in (1,2,4) if i != j)
    assert negative and neutral
    print("Fourier arrays", count, "negative full twist", negative, "sharp 1/8", neutral)


def projection():
    # Walsh first-level projector kernel at Hamming distance k is n-2k.
    z = F(1,2)
    for n in (2,3,8,25,80):
        law = [comb(n,k)*((1-z)/2)**k*((1+z)/2)**(n-k) for k in range(n+1)]
        assert sum(law) == 1
        trA = sum((n-2*k)*w for k,w in enumerate(law))
        trD = sum(F((n-2*k)**2,n)*w for k,w in enumerate(law))
        assert trA == n*z and trD == 1+(n-1)*z*z
        assert trA**2 <= n*trD
        print(f"Walsh n={n}   (Tr AT)^2/(n Tr DT)={float(trA**2/(n*trD)):.8f}")


def threshold(s, M, Q):
    # s is an unnormalized, descending, finite heat profile. Q is a weight ratio.
    return sum(s[i-1] for i in range(1,len(s)//M+1) if Q*s[M*i-1] >= s[i-1])


def mismatch_test():
    # Check the real two-sided overlap identity on a finite cube. h is one Walsh bit.
    count = 0
    for n in (3,4,5,6,7):
        for z in (F(1,2), F(1,3), F(3,4)):
            den = (1+z*z)**n
            even = sorted([z**(2*k)/den for k in range(0,n+1,2)
                           for _ in range(comb(n,k))], reverse=True)
            odd = sorted([z**(2*k)/den for k in range(1,n+1,2)
                          for _ in range(comb(n,k))], reverse=True)
            roots_even = [z**k for k in range(0,n+1,2) for _ in range(comb(n,k))]
            roots_odd = [z**k for k in range(1,n+1,2) for _ in range(comb(n,k))]
            exact = sum((x-y)**2 for x,y in zip(roots_even,roots_odd))/den
            defect = 2-4*z/(1+z*z)
            assert 2*exact <= defect
            for M, J, Q in product((2,3,5),(1,2,3),(1,2,4,9)):
                L = F(4)
                upper = L*threshold(even, M, Q*L*L)+4*(1+F(Q,J))*exact
                assert threshold(odd,M+J,Q) <= upper
                count += 1
    print("profile and angular mismatch tests", count)


def two_components(P):
    # R=(log 2)/2, Delta=log 2, E=1.5 log 2, E0=2.25 log 2.
    # No state-space truncation: bound the whole hidden cube by its product partition.
    assert P%4 == 0 and isqrt(P)**2 == P
    d = 2**isqrt(P)
    M = P**2
    assert d+1 >= M >= 3
    eta = F(1,2**(4*P))
    assert 2*P*eta < 1
    # log2(1+2^-P) <= 2 * 2^-P
    assert 6*d <= 2**P
    tail = F(2,2**(P//2))
    z_low = 8*(1-2*P*eta)
    lower_b = (1-2*P*eta)/(8+tail)
    upper_b = (1+tail)/z_low
    upper_0 = tail/z_low
    mismatch = 8*(9*P*P*eta*eta+tail)/z_low
    assert lower_b > F(12499,100000) and upper_b < F(12501,100000)
    assert upper_0 < F(1,2**(P//2+1)) and mismatch < 3*F(1,2**(P//2))
    print(f"two components P={P}, log2 d={isqrt(P)}, M={M}   "
          f"eps0<2^(-{P//2+1})  .12499<eps_b<.12501  D_h<3*2^(-{P//2})")


def pooled(P):
    n = 3*P*2**P
    M = P**2
    assert 2*P*P < n
    assert 1+F(n-P**2,(P**2+1)**2) >= M
    assert F(3*P,2**P+1)*2**P <= 3*P
    print(f"pooled P={P}   total within sectors <= {1/M:.7g}   "
          f"pooled eps >= {1-3/P:.7g}")


if __name__ == "__main__":
    fourier()
    projection()
    mismatch_test()
    for p in (256,1024,4096):
        two_components(p)
    for p in (32,64,256,1024):
        pooled(p)
