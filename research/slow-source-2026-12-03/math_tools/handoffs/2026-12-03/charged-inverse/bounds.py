"""Rational enclosures on complete beta intervals. Floating point for display only."""
from fractions import Fraction as Q
import json

def u(b):
    return max(Q(68,157),1-Q(3,2)/b)

def lam(b):
    return b*u(b)/(b+2)

def r(b):
    return 1-1/(4*b)+1/(32*b*b)

def cap(a,b):
    # λ(β),u(β),r(β) increase, λ(β) <= u(β).
    l=lam(a)
    p=r(b)
    g=8*b*(1-2*l*u(a)+l*l)+16*b*(1-u(a)**2)
    second=16*lam(b)**2
    return p*g+second+48*p*p+128*p/a+128/a**2

def heat(b, n):
    # Sharp envelopes at 2n layers from d0>=L and d[-1]<=J.
    # t=2cosh(y); t increasing in z=d[-1]/d0.
    s=1/(4+6*b)
    L=2*(2*s+3*s/(3+12*b))/(3+12*b)
    J=cap(b,b)/b**2
    z=J/L
    def entries(q):
        h=[Q(0),Q(1)]
        for _ in range(n-1):
            h.append(q*h[-1]-h[-2])
        return h
    a=Q(2)
    k=Q(10**16)
    lo,hi=int(a*k),int((z+2)*k)
    while hi-lo>1:
        mid=(lo+hi)//2
        h=entries(Q(mid,k))
        if h[n]<z*h[n-1]:lo=mid
        else:hi=mid
    h=entries(Q(hi,k))
    assert h[n]>=z*h[n-1]
    ds=[L*h[n-1-j]/h[n-1] for j in range(n-1)]
    assert all(x>0 for x in ds)
    assert all(v>=L*(L/J)**j*Q(n-1-j,n-1) for j,v in enumerate(ds))
    return ds

def down(q,d=12):
    return str((q*10**d).__floor__())

def row(b):
    l=lam(b)
    B=cap(b,b)
    N=8*b*(1-2*l*u(b)+l*l)+16*b*(1-u(b)**2)+16*l*l+48+128/b+128/b**2
    ans=dict(beta=str(b),lambda_star=str(l),r_cap=str(r(b)),charged_cap=str(B),diagonal_cap=str(N),
             trial_denominator=str(B+N),full_denominator=str(2*B))
    for n in [3,6,12]:
        ds=heat(b,n)
        ans[str(2*n)]=[down(x,12+5*j) for j,x in enumerate(ds)]
    return ans

def budget():
    step=1000
    intervals=[cap(Q(i,step),Q(i+1,step)) for i in range(2*step,5*step)]
    assert max(intervals)<162
    assert 136+Q(92,5)+Q(128,25)<162
    assert Q(5,3)**3 < (2*Q(2,5)*Q(65,24))**2
    return dict(count=len(intervals),max_upper=str(max(intervals)),argmax=intervals.index(max(intervals)),
                rows=[row(Q(i,10**6)) for i in [2299188,2510363]])

if __name__=="__main__":
    print(json.dumps(budget(),indent=2))
