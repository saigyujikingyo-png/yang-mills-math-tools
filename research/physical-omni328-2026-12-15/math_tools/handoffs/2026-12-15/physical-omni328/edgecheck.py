"""Exact finite differences and arithmetic, plus sampled checks of cutoff and model."""
from math import floor, ceil, sqrt, log, exp, pi, comb, factorial, cos, lcm, prod
from fractions import Fraction as F

def dist(z):
    t = z % 1
    return min(t, 1-t)

def diff_checks():
    n = m = 0
    for j in range(1,13):
        for q in (1,7,13,2301,65537):
            for h in (1,5,12,113,5443):
                sig = sum(F((-1)**i*comb(j,i), q+i*h) for i in range(j+1))
                exact = F(factorial(j)*h**j,prod(q+i*h for i in range(j+1)))
                assert sig == exact
                n += 1
        for R in (1,6,120):
            for l in (1,2,3,4,17,655,32176,10**12+1):
                b = next(i for i in range(1,1000000) if i**j>=l) if j>1 and l<=10**9 else l
                Q = 128*j*R*b
                lo, hi = 0, Q//R
                # ceil of theoretical step in grid units without irrational arithmetic
                while hi-lo>1:
                    v = (lo+hi)//2
                    if (v*32*j*R)**j*l < Q**j: lo = v
                    else: hi = v
                h = hi*R
                assert (32*j*h)**j*l>=Q**j and (16*j*h)**j*l<=Q**j
                for q0 in (Q//2+1, Q-R+1):
                    for q in (Q//2+1, 5*Q//8+1,3*Q//4-R+1):
                        assert Q//2<=q<=q+j*h<=Q
                        yy = [F(l*q0,q+i*h) for i in range(j+1)]
                        tot = sum((-1)**i*comb(j,i)*p for i,p in enumerate(yy))
                        rhs = sum(comb(j,i)*dist(p) for i,p in enumerate(yy))
                        assert F(1,2*96**j)<=tot<=F(2,8**j)<=F(1,4)
                        assert tot<=rhs
                        m += 1
    print('difference, integer separation', n, m)

def mod_checks():
    n = m = 0
    for R in (1,6,24,120,720):
        for b in range(12,151,2):
            Q=R*b
            qs=[q for q in range(Q//2,Q+1) if (q-1)%R==0]
            l=len(qs)
            assert l*3*R>=Q
            assert 4*sum(4*q<=3*Q for q in qs)>=l
            L=lcm(*qs)
            assert L*factorial(l-1)>=prod(qs)
            if R>=6: assert prod(qs)>=factorial(l-1)*2**l
            n+=1
            for k in (qs[0],qs[-1],qs[1]*qs[2],-qs[0]*qs[3]):
                assert L>abs(k) and any(k%q for q in qs)
                m+=1
    print('arithmetic progressions, witness',n,m)

def local_checks():
    n = m = 0
    for h in (12,25,40,150):
        for a in (1.,0.25,1/137,1/1024):
            deg=2*ceil(4096*h*h/a)
            radius=sqrt(a/deg)
            d=ceil(8*pi*128/radius)
            j=deg//(4*d)
            top=2*(deg//8-1)+(d-1)*j
            assert top<=deg//2 and j*(d/deg)**2<=1
            for l in range(161):
                theta=radius*l/80
                for i in range(-8,9):
                    z=radius*i/1024
                    r=-deg/a*log(cos(theta))
                    y=-deg/a*log(cos(theta-z))
                    err=8*deg/a*2**-52
                    if min(r,y)<=1:
                        assert abs(r-y)<=4*abs(z)/radius+err
                    if r<=.5: assert y<.75
                    if r>1: assert y>.75
                    if r>.5: assert y>.25
                    n+=1
    for h in (10,15,20,25,30,35,40,45):
        for k in range(51):
            Y=exp(h)
            M=h+.5*log(h)
            delta=exp((1-k/50)*log(1/h)+(k/50)*log(h**3/Y**2))
            probe=sqrt(h/delta)
            assert .999999*h<=probe<=1.000001*Y/h
            # E_M(0) minimum. Include both signs and zero as a transverse charge.
            q=Y*sqrt(delta*(2*M+delta))/(2*pi)
            count=1+2*floor(q)
            target=Y*sqrt(h*delta)
            assert .35*target<=count<=.65*target
            m+=1
    print('local cutoff samples, model windows',n,m)

if __name__=='__main__':
    diff_checks()
    mod_checks()
    local_checks()
