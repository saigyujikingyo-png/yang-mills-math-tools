"""Exact checks for the spatial probes, Lie bracket calibration and circular cuts."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, isqrt
import json

def overlap(k, n):
    return sum((-1)**(2*j+n)*comb(k,j)*comb(k,j+n) for j in range(k-n+1))

def spatial_checks():
    count=0
    for k in [1,2,4,7,16,32,64]:
        assert overlap(k,0)==comb(2*k,k)
        for m in range(k):
            assert sum((-1)**j*comb(k,j)*j**m for j in range(k+1))==0
        for w in [1,2,3,4,7,12,47]:
            t={j:w-abs(j) for j in range(1-w,w)}
            ss=F(sum(u*u for u in t.values()),w*w)
            assert ss==F(2*w*w+1,3*w)
            v={j+4*w*i:y*comb(k,i)*(-1)**i for j,y in t.items() for i in range(k+1)}
            norm=comb(2*k,k)*w*w
            assert F(sum(y*y for y in v.values()),norm)==ss
            assert F(sum((v.get(j,0)-v.get(j-1,0))**2
                         for j in range(-w,4*w*k+w+1)),norm)==F(2,w)
            assert ss**3/w**2<=w and 3*ss**2*F(2,w)/w**2<=F(6,w)
            count+=1
    return count

def uniform():
    # Archimedes' 22/7 bound also follows by integrating
    # x^4(1-x)^4/(1+x^2) on [0,1] by polynomial division.
    dividend=[0,0,0,0,1,-4,6,-4,1]
    s=F(0)
    for i in range(8,1,-1):
        d=dividend[i]
        s+=F(d,i-1)
        dividend[i-2]-=d
    assert dividend[:2]==[-4,0] and s==F(22,7)
    p=F(22,7)
    c=8*(2/p)**12/(17*p**4)
    assert c>F(1,50000) and 17**2>18*16 and 8+p**2<18
    return int(c*10**12)

def exp_bound(x,N=35):
    x=F(x)
    assert 0<=x<N+2
    z=t=F(1)
    for j in range(1,N+1):
        t*=x/j
        z+=t
    return z,z+t*x/(N+1)/(1-x/(N+2))

def gamma():
    # Chi_3 times Chi_2 has moments M(0)=1, M(1)=2 and M(n+2)=(n+3)(n+2)M(n).
    m=[1,2]
    for n in range(80):
        m.append(m[n]*(n+2)*(n+3))
        assert m[-1]==factorial(n+3)
    # Solve (1+x/2)*exp(-x/2)=1/2 using rational upper and lower bounds.
    scale=10**12
    lo,hi=0,5*scale
    while hi-lo>1:
        x=(lo+hi)//2
        y=F(x,2*scale)
        a,b=exp_bound(y)
        if a>2*(1+y):
            hi=x
        else:
            assert b<2*(1+y)
            lo=x
    return [lo,hi]

def spectrum():
    # Fractional-power estimates in PACKET, WIDTH. d means delta.
    rows=0
    for j in range(1,250):
        d=F(j,2000)
        r=F(1,8)-d
        t=d/4
        a=r/t
        k=(F(5,2)*a+5).__floor__()+1
        assert k>F(5,2)*a+5
        assert r*4+12*t<F(1,2) and r*4+11*t<F(1,2)
        R=r+t
        # Largest terms from the time-matching version of (P3)-(P6).
        assert max(4*R+6*t,4*R+8*t,F(7,2)*R+7*t,2*R+7*t)<F(1,2)
        assert F(5,2)*r+(5-k)*t<0
        rows+=1
    return rows

def cuts():
    checked=0
    for n in range(2,15):
        for mask in range(1,2**(n-1)):
            # Use every second pattern by complement symmetry.
            crossing=[i for i in range(n) if ((mask>>i)^(mask>>((i+1)%n)))&1]
            used=set()
            for i in crossing:
                j=(i+1)%n
                if {i,j}.isdisjoint(used):
                    used.update([i,j])
            assert len(used)%2==0 and 3*len(used)//2>=len(crossing)
            checked+=1
    grid=0
    for R in range(40,128):
        for n in [10*R,10*R+1,11*R,12*R-1,51*R]:
            for r in (1,2,R//16):
                if 16*r>R:
                    continue
                assert F((n//(2*R))*(R//2-r-2),n)>F(1,10)
                grid+=1
    return checked,grid

def coarea():
    # Integer one-dimensional placements, possibly coincident.
    checks=0
    for pos in product(range(-2,3),repeat=5):
        ring=sum(abs(x-y) for x,y in zip(pos,pos[1:]+pos[:1]))
        sets=((0,1),(2,3,4),(0,3,4),(0,1,2,3,4))
        width=[max(pos[j] for j in e)-min(pos[j] for j in e) for e in sets]
        price=[0]*len(sets)
        edge=0
        for t in range(-2,2):
            left=tuple(x<=t for x in pos)
            edge+=sum(x!=y for x,y in zip(left,left[1:]+left[:1]))
            for i,e in enumerate(sets):
                price[i]+=len({left[j] for j in e})>1
        assert edge==ring and price==width
        checks+=1
    return checks

def rank():
    # Uniform diagonal plus a small signed outlier with arbitrarily large L2.
    rows=0
    for n in (2**15,2**17,2**21):
        for denom in [10,20,100]:
            delta=F(1,denom)
            eta=1-delta
            L=24/eta
            # Q=P+delta e00 -delta e01, still mass one.
            total=1+2*delta
            abs_row=1+2*delta*n
            abs_col=1+delta*n
            assert total<=3 and max(abs_row,abs_col)>L
            # After dropping row 0 and columns 0,1 the retained rank is n-2.
            assert 1-F(2,n)>=eta/2 and F(n-2,n)>=eta**2/(4*L**2)
            assert n**2*delta**2>n
            rows+=1
    return rows

def main():
    if not __debug__:
        raise RuntimeError("run with assertions")
    out=dict(c0_floor_1e12=uniform(),tent_and_derivative_cases=spatial_checks(),
             su2_median_interval_1e12=gamma(),rate_cases=spectrum(),
             cuts_and_periodic_placements=cuts(),coarea=coarea(),signed_robust=rank())
    print(json.dumps(out,indent=2))

if __name__=="__main__":
    main()
