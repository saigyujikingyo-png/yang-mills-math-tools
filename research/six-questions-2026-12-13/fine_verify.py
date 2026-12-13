"""Independent replay. Integer fixed-point log/exp, no search and no fine.py imports."""
import json
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from functools import lru_cache

U=1<<220

def check(g,msg):
    if not g:
        raise ValueError(msg)

def low(x):
    return F((U*x).__floor__(),U)

def high(x):
    return -low(-x)

def sqrt0(x):
    return F(isqrt((x*U*U).__floor__()),U)

def sqrt1(x):
    return sqrt0(x)+F(1,U)

@lru_cache(None)
def series(z):
    check(0<=z<=F(1,3),"log argument")
    t=F(z)
    S=F(0)
    for k in range(1,142,2):
        S+=t/k
        t=low(t*z*z)
    # Accumulated lower rounding < 142*3/U.
    # 2*(1/3)^143/(1-1/9) < 2^-222.
    v=low(2*S)
    return v,v+F(1,1<<204)

@lru_cache(None)
def ln(x):
    check(x>=1,"ln")
    k=x.numerator.bit_length()-x.denominator.bit_length()
    if 2**k>x:k-=1
    u,v=series((x-2**k)/(x+2**k))
    a,b=series(F(1,3))
    return k*a+u,k*b+v

@lru_cache(None)
def ep(z):
    if z<0:
        if z<=-200:return F(0),F(1,1<<210)
        lower,upper=ep(-z)
        return low(1/upper),high(1/lower)
    check(z<=256,"exp")
    x=z/256
    a=b=L=H=F(1)
    for k in range(1,58):
        a=low(a*x/k)
        b=high(b*x/k)
        L+=a
        H+=b
    # 2/58! < 2^-250
    H+=F(1,U)
    for k in range(8):
        L=low(L*L)
        H=high(H*H)
    return L,H

def up(x,k,shift=0):
    check(0<=x<=1 and k>0,"power")
    if not x:return F(0)
    return ep(shift-k*ln(1/x)[0])[1]

def down(x,k,shift=0):
    if not x:return F(0)
    return ep(shift-k*ln(1/x)[1])[0]

def verify_cell(M,p,l,u,t,route):
    check(0<=l<u<=1 and F(1,2)<t<1 and M>=12 and F(1,3)<p<=F(1,2),"input")
    q=F(7,4)
    if route=='first':
        check((1/p-1)*up(u,M/q-1)<F(1,55),"one peak")
        return
    # Use the rationalized smaller root, then validate without referring to the formula.
    def cutoff(x):
        a=p*(1+x)
        y=1+x*x-p*(1+x)**2
        return high(y/(a+sqrt0(a*a-(1-p)*y)))
    b=max(cutoff(l),cutoff(u))
    check(0<=b<1 and 2*p*(1+l+b)>b and all(p*(1+x+b)**2>=1+x*x+b*b
                for x in (l,u)),"total tail")
    if route=="first+tail":
        check(up(u,M/q)+up(b,M/q)<F(1,55),"direct cooling")
        return
    r=F(1,M)
    g=high(ln(1/p)[1]/(1-r*r))
    c=(t-r)/(1-r)
    v0=down(l,t*M/c,-(t*(1/c-1)+r)*g)
    def cap(z):
        alpha=(t-z)/(1-z)
        return up(u,M*t*alpha,t*(1-alpha)*r*g/z)
    v1=min([F(1)]+[cap(z) for z in (r,F(1,2),F(1,3),F(1,5))])
    tails={}
    for k in (1,2,3,4,5):
        alpha=(k*t-r)/(1-r)
        if alpha>1: alpha=1/alpha
        check(M*t*alpha>=1,"shrunk power")
        tails[k]=up(b,M*t*alpha,t*(1-alpha)*g)
    check(0<=v0<=v1<=1 and tails[1]<F(1,100),"heads")
    S=1+up(u,M)+up(b,M)
    if route=="H4":
        check(t==F(7,8) and S<=F(129,64) and
              3*max(tails[i] for i in (1,2,3))*2**110<=1 and
              3*tails[5]*2**50<=1,"nearly coincident")
        return
    check(route in ("pair","single1","single2","single3"),"unknown exit")
    A=1-v1*v1
    check(A>tails[2],"split too wide")
    D=high((1-v0*v0+tails[2])/2)
    J=lambda v:1+6*v*v+v**4
    W1=4*v0**3*(1-v1)**2/J(v1)
    W2=4*v1**3*(1-v0)**2/J(v0)
    H=F(1)/(1-t*t)
    base=F(200,297)*(1+H+H*H)
    for i in range(26):
        def triple(n):
            d=v1**n+tails[1]**n+(n-1)*D
            return high(tails[n]*min((2+tails[1])**2/2,d+d*d/2))
        def second(j):
            dx,dp={3:(13,3),4:(34,11),5:(130,27)}[j]
            z=high((F(402,100)*tails[1]**j+dx*tails[1]**2+dp*triple(2))/2)
            check(z+F(201,100)**2/2<F(21,10),"derivative range")
            return z
        def error(j):
            dx,dy,dp={4:(67,25,11),5:(232,84,27)}[j]
            return high(dx*tails[1]**3+dy*second(3)+dp*triple(3)
                        +19*tails[1]**j+7*second(j))
        A4,A5=error(4),error(5)
        s=3*triple(5)+A5+F(5,4)*(1+v1)*(1+v1*v1)*A4
        bound=sqrt1(s*8/(15*(1+v0)*(1+v0*v0)**2*(1-v1)**2))
        # Use the positive quadratic root, not the looser linear-plus-root inequality.
        w=min(bound,high((W2+sqrt1(W2**2+F(8,3)*(3*triple(4)+A4)/J(v0)))/2))
        if w<W1:
            w=min(w,high(2*A4/(3*J(v0)*(W1-w))))
        D=min(D,high(2*w/(A-tails[2])))
        if D<=F(1,100):
            if route=='pair':
                if base*832**3*D < 1-F(8,17)*S:return
            else:
                nu=int(route[-1])
                z=base*(nu*q)**3*D
                if z<1 and (S*ep(z)[1]-1)**nu<F(1,55):return
    raise ArithmeticError((M,p,l,u,t,route))

def run(rows=None):
    rows=rows if rows is not None else json.loads(Path(__file__).with_name('fine-table.json').read_text())
    cells=0
    for data in rows:
        a=F(0)
        for v,w,t,route in data['cover']:
            check(a==F(v),"omitted interval")
            verify_cell(data['m'],F(data['p']),a,F(w),F(t),route)
            a=F(w)
            cells+=1
        check(a==1 and data['cells']==len(data['cover']),"unclosed interval")
    return {'independent_rows':len(rows),'verified_closed_intervals':cells}

if __name__=="__main__":print(json.dumps(run(),indent=2))
