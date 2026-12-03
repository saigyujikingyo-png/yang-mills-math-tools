"""Independent enclosures, sharp resolvent filter and uniform frequency grouping."""
import json
from pathlib import Path
from fractions import Fraction as F
from math import factorial,ceil,pi,sin
from functools import lru_cache
import mpmath as mp
here=Path(__file__).resolve().parent
mp.mp.dps=80
unit=10**50
def out(z,up=False):
    return F(-((-z*unit)//1) if up else z*unit//1,unit)
@lru_cache(None)
def iv(x,n):
    z=sum((x/2)**(n+2*j)/(factorial(j)*factorial(n+j)) for j in range(58))
    a=(x/2)**(n+116)/(factorial(58)*factorial(n+58))
    return out(z),out(z+a/(1-(x/2)**2/(59*(59+n))),True)
def eu(x):
    return out(sum(x**j/factorial(j) for j in range(105))+x**105/factorial(105)/(1-x/106),True)
def one(info):
    b=F(info['beta'])
    A,B=iv(b,1)
    l=[out((j+1)*iv(b,j+1)[0]/B) for j in range(7)]
    h=[out((j+1)*iv(b,j+1)[1]/A,True) for j in range(7)]
    rho=7*(iv(5*b,7)[1]/iv(5*b,1)[0])**4/l[6]
    assert rho<F(info['rho_upper'])<1
    def co(r):return [sum(2*r[i]/(l[k]*l[k+1]) for k in range(i,6)) for i in range(6)]
    high=co(h)
    low=[sum(2*l[i]/(h[k]*h[k+1]) for k in range(i,6)) for i in range(6)]
    trial=[F(i,info['denominator']) for i in info['numerators']]
    assert all(0<a<=c/sum(high) for a,c in zip(trial,low)) and sum(trial)<=1
    loss=sum((d/sum(low)-a)*(j+1)*(2+j/b) for j,(a,d) in enumerate(zip(trial,high)))
    bound=((1-rho)/sum(high)-loss)/eu(b)
    assert bound>F(info['contact_lower'])>0
    AG=eu(4*b)*max(a*b/(2*A*c) for a,c in zip(trial,l))
    J1=info['J_old']
    assert 120*eu(4*b)*AG/F(info['contact_lower'])<=J1
    # A rational upper on pi, from Machin's identity and alternating series.
    atan=lambda q,n:sum((-1)**i*F(1,q)**(2*i+1)/(2*i+1) for i in range(n))
    p=F(314159265359,10**11)
    assert 16*atan(5,13)-4*atan(239,6)<p
    def good(N):
        s=2*N/p-6
        return s>2 and s*s*((4*s/p)**2-4)>=J1**2
    a,c=7,info['width']//2
    while a+1<c:
        m=(a+c)//2
        if good(2*m):c=m
        else:a=m
    assert not good(2*a) and good(2*c)
    return dict(beta=str(b),lower=info['contact_lower'],J1=J1,old=info['width'],
                sufficient_even=2*c,improvement_floor=info['width']//(2*c))
def signed():
    count=0
    for J in range(1,13):
        u=[mp.mpf(1)+mp.mpf(2*i+1)/J for i in range(J)]
        angle=lambda A:sum(mp.asin(mp.sqrt(v/A)) for v in u)
        a,c=max(u),64*J*J
        for _ in range(234):
            m=(a+c)/2
            if angle(m)>mp.pi/4:a=m
            else:c=m
        A=(a+c)/2
        B=sum(mp.sqrt(x*(A-x)) for x in u)
        v=[A*x/(A-x) for x in u]
        def R(s):
            if not s:return (-1)**(J+1)/B
            y=A*s/(s+A)
            return -mp.cos(2*sum(mp.atan(mp.sqrt(t/y)) for t in v))/B
        w=mp.lu_solve(mp.matrix([[1/(i+x) for x in u] for i in range(J)]),mp.matrix([R(i) for i in range(J)]))
        assert abs(sum(w)-1)<mp.mpf('1e-46')
        for s in [0,mp.mpf(1)/23,mp.mpf(5)/7,1,7,100,10**8]:
            z=sum(a/(s+x) for a,x in zip(w,u))
            assert abs(z-R(s))<mp.mpf('1e-45')
            assert abs(z)*B<=1+mp.mpf('1e-45')
            count+=1
    return count
def groups():
    n=0
    for L0 in range(16,82,2):
        for L in range(L0,6*L0+2,2):
            r=L//L0
            for i in range(r):
                f=[2*pi*k/L for k in range(r+i,L//2-r+1,r)]
                assert f and len(f)<=L0 and min(map(sin,f))>=2/L0
                assert sum(2*sin(t/2) for t in f)>=2*L0/pi-6
                n+=1
    return n
if __name__=='__main__':
    old=json.loads((here.parent/'line-transfer/contact.json').read_text())
    print(json.dumps(dict(check=[one(v) for v in old['trials']],signed_float=signed(),groups_float=groups()),indent=2))
