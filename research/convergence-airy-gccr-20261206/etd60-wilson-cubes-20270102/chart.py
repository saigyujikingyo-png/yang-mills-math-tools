"""CH: finite geometry, absolute weight and delay checks, no RG sampling."""
from fractions import Fraction as Q
from math import exp, log, ceil, pi


def windows():
    nbox = shell = long = 0
    for P in (60, 64, 80, 88, 96, 100, 104, 120):
        rho = (P-1)//10
        assert 2*rho+3 <= P//4
        for a in range(P//3):
            for b in range(P//3):
                # Connected interval anchored at zero before final predicate.
                reset = max(a,b) <= rho
                boxed = a+b+3 <= P//4
                assert not reset or boxed
                if boxed:
                    nbox += 1
                    for H in (P,2*P):
                        for parity in (-1,1):
                            anchor = H-2
                            image = [(anchor+parity*i)%H for i in range(-a-1,b+2)]
                            rel = sorted((parity*(x-anchor)+H//2)%H-H//2 for x in image)
                            assert (rel[0],rel[-1]) == (-a-1,b+1)
                            assert (max(abs(rel[0]+1),abs(rel[-1]-1)) <= rho) == reset
                            for L in (3,5):
                                side = L*len(image)
                                assert side <= L*P//4 and side <= L*H//4
                else:
                    for r in (1,2,3,4):
                        d = (a+b+1+2*r)//(2*r+1)
                        assert 4*(2*r+3)*d>P and 20*r*d>P
                if rho < max(a,b) <= (2*P-1)//10:
                    if boxed:
                        shell += 1
                    else:
                        long += 1
    assert shell and long
    return nbox,shell,long


def algebra():
    checks = 0
    for I in (0,1):
        for a in range(-5,6):
            for b in range(-5,6):
                left,right = Q(a,7),Q(b,11)
                c1,c2 = Q(2*a-1,17),Q(b+2,13)
                def terms(x,c):
                    return (-I*(x-c),-c,(1-I)*c)
                pieces = tuple(x+y for x,y in zip(terms(left,c1),terms(right,c2)))
                assert pieces == terms(left+right,c1+c2)
                assert sum(pieces) == -I*(left+right)
                checks += 1
    return checks


def schedule():
    n = 0
    for b in (10,100,10**6,10**40):
        ell = log(b)
        n0 = 4*ceil(160*ell**3/4)
        for L in (3,5,9,27):
            for i in range(24):
                D = L**i
                x = log(D)
                hb = b+11*x/(3*pi*pi)
                r = ceil(log(hb)**2)
                assert r <= 2*ell**2*D**(1/8)
                gamma = n0*D/(20*r)
                assert gamma >= 4*log(hb)
                assert 2*exp(-gamma) <= 2/hb**4
                n += 1
    return n


if __name__ == "__main__":
    nbox,shell,long = windows()
    print(f"CH: {nbox} boxed intervals, {shell} boxed and {long} unboxed changed decisions, {algebra()} flag identities, {schedule()} scale checks.")
