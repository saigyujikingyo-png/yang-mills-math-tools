"""Outward rational comparison at r=1,2,4 and L=2. No Wilson samples."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from functools import lru_cache
from io import StringIO
from pathlib import Path
from runpy import run_path
import json
with redirect_stdout(StringIO()):
    ref=run_path(str(Path(__file__).resolve().parent.parent/'corner-team'/'seed29-calibrate.py'))
add,sub,scale,mul,log,pt,gam,shell,det,rnd=[ref[k] for k in
    ('add','sub','scale','mul','log','pt','gam','shell','det','rnd')]
r=(1,2,4)
def parts(x,s):
    # derivative s of I_0(2sqrt(x)) and harmonic-weighted series
    assert s in (0,1,2) and 0<x<=22
    a=Q(1);h=Q(0);A=B=Q(0)
    for k in range(50):
        if k>0:a*=x/(k*k);h+=Q(1,k)
        if k<s:continue
        term=a if s==0 else a*k/x if s==1 else a*k*(k-1)/(x*x)
        if k<49:A+=term;B+=term*h
        else:
            assert x/((k+1)*(k+1-s))*(1+Q(1,k+1))<Q(1,2)
            return (A,A+2*term),(B,B+2*h*term)
def radial(t,c,m):
    x=m*m*(t*t+c)/4
    I0,H0=parts(x,0);I1,H1=parts(x,1);I2,H2=parts(x,2)
    L=add(gam,scale(log(x),Q(1,2)))
    d1=sub(sub(H1,mul(L,I1)),scale(I0,1/(2*x)))
    d2=add(sub(sub(H2,mul(L,I2)),scale(I1,1/x)),scale(I0,1/(2*x*x)))
    return rnd(add(scale(d2,(m*m*t/2)**2),scale(d1,m*m/2)))

@lru_cache(None)
def numerator(t,m,kind):
    if kind=='energy2':
        if m==0:return pt(Q(4*(3*t*t+4),t*t*(t*t+4)**2))
        return sub(radial(t,0,m),radial(t,4,m))
    a,b=kind
    return add(sub(shell(t,m),shell(t+a,m)),sub(shell(t+a+b,m),shell(t+b,m)))

def root(m,kind):
    def signs(q):
        a=[[sub(numerator(i+j,m,kind),scale(shell(i+j,m),q)) for j in r] for i in r]
        return [det(a,i) for i in range(1,4)]
    def ok(q):return all(interval[0]>0 for interval in signs(q))
    u=0;v=2*10**12
    assert ok(0) and not ok(Q(v,10**12))
    while v-u>1:
        w=(u+v)//2
        if ok(Q(w,10**12)):u=w
        else:v=w
    lo,hi=Q(u,10**12),Q(v,10**12)
    assert ok(lo) and any(b<0 for a,b in signs(hi))
    return [f'{x//10**12}.{x%10**12:012d}' for x in (u,v)]

def run():
    assert __debug__
    # Degree six, equal probabilities on X=E^2 at one mass. Cube root derivative.
    X=(Q(1),Q(2))
    M=sum(y**3 for y in X)/2
    c=Q(5,6)*sum(y**2 for y in X)/2+Q(1,6)*M*sum(1/y for y in X)/2
    assert c**3<M**2
    masses=[Q(0),Q(1,10),Q(1,4),Q(1,2)]
    a={str(m):{str(k):root(m,k) for k in ((1,1),(1,2),'energy2')} for m in masses}
    for m in masses[1:]:
        assert Q(a[str(m)]['energy2'][0])-Q(a['0']['energy2'][1])>m*m
    return dict(r=r,L=2,strict_minimum_brackets=a,sixth_power_derivative_cubed=str(c**3/M**2))
if __name__=='__main__':print(json.dumps(run(),indent=2))
