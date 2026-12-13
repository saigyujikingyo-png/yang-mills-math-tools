"""DILATION (D1,D7), directional exact real-box tests, no floating point."""
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
from argparse import ArgumentParser
from math import isqrt
from fine_verify import ep,ln,check
import json

def rat(x):
    check(isinstance(x,(F,int,str)) and not isinstance(x,bool),"rational required")
    return F(x)

@lru_cache(maxsize=20000)
def cosine(j,m,bits):
    """cos(pi j/m), m dyadic, bounds on a 2^-bits grid."""
    check(type(m)==int and m>0 and m&(m-1)==0 and type(j)==int and
          type(bits)==int and bits>=24,"dyadic grid")
    j%=2*m
    if j>m:j=2*m-j
    if j==0:return F(1),F(1)
    if 2*j==m:return F(0),F(0)
    if j*2>m:
        l,u=cosine(m-j,m,bits)
        return -u,-l
    c,d=cosine(j,m//2,bits)
    S=1<<bits
    return (F(isqrt(((1+c)*S*S/2).__floor__()),S),
            F(isqrt(((1+d)*S*S/2).__floor__())+1,S))

def times(x,y):
    vals=[a*b for a in x for b in y]
    return min(vals),max(vals)

def abs_bounds(l,h):
    return max(0,l,-h),max(-l,h)

def coefficients(values,chi,bits=200):
    """Joint table in node order x_l = cos(pi*(l+1/2)/d). Return each term of (D1)."""
    chi=rat(chi)
    d=len(values)
    check(d>0 and d&(d-1)==0 and chi>1,"d must be dyadic, chi>1")
    rows=[]
    for z in values:
        a,b=map(rat,z) if isinstance(z,(list,tuple)) else (rat(z),)*2
        check(0<=a<=b and b>0,"invalid nonnegative node enclosure")
        rows.append((a,b))
    results=[]
    for j in range(d):
        lo=hi=F(0)
        for i,row in enumerate(rows):
            l,u=times(row,cosine(j*(2*i+1),2*d,bits))
            lo+=l;hi+=u
        w=chi**j*(1+(j!=0))/d
        mn,mx=abs_bounds(lo*w,hi*w)
        results.append(dict(j=j,raw=[str(lo*w),str(hi*w)],absolute=[str(mn),str(mx)]))
    return results

def proof():
    # Only pi<22/7 and pi>3 are needed.
    psi=F(7,12)
    kmin=3/psi
    kmax=F(22,7)/psi
    t=ep(-kmin*F(5,3))[1]
    lam=kmax/2+4*kmax*t/(1-t*t)
    check(psi<F(3,5) and lam<F(27,10) and F(18,5)*7/22>F(8,7),"width")
    check(ep(-F(9,5))[0]>F(33,200),"tail factor")
    check(ep(F(1))[0]-ep(F(-1))[1]*200/33>F(167,400),"D7")
    # Uniform signal gives no signed high coefficients. A cubic defect is detected.
    checked=0
    for d in (1,2,4,8,16,32):
        a=coefficients([1]*d,5,160)
        for r in a:
            lo,hi=map(F,r["raw"])
            check(lo<=int(r['j']==0)<=hi and hi-lo<F(1,1<<68),"zero mode")
            checked+=1
    d=8
    v=[]
    for i in range(d):
        a,b=cosine(3*(2*i+1),2*d,180)
        v.append((1+a/8-F(1,10**8),1+b/8+F(1,10**8)))
    z=coefficients(v,5,180)[3]
    l,h=map(F,z["absolute"])
    check(F(1562,100)<l<F(125,8)<h<F(1563,100),"defect")
    return dict(checked_modes=checked,example=dict(stretch_interval="[-1/4,1/4]",
                chi=5,strict_exponent_lower="8/7",Lambda_upper="27/10",
                scalar_D7_lower_if_e_equals_c_over_t="c/(2 t^2)",tested_mode=z['j'],
                absolute_in=["15.62","15.63"]),claim="conditional, no Wilson measurement")

if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--values",help="JSON list of positive rationals or joint [lo,hi] rational boxes")
    p.add_argument("--chi",default="5")
    p.add_argument("--bits",type=int,default=200)
    a=p.parse_args()
    print(json.dumps(proof() if not a.values else
          coefficients(json.loads(Path(a.values).read_text()),a.chi,a.bits),indent=2))
