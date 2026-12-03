"""Fixed physical thickness. Directed, integer arithmetic on the free scalar cylinder."""
from fractions import Fraction as Q
from math import isqrt
import json
import numpy as np
B=10**24
def cv(x):
    if isinstance(x,I):return x
    return I(x*B)
class I:
    def __init__(self,l,r=None):
        self.l=l;self.r=l if r is None else r
        assert isinstance(self.l,int) and isinstance(self.r,int) and self.l<=self.r
    def __neg__(self):return I(-self.r,-self.l)
    def __add__(self,x):
        x=cv(x);return I(self.l+x.l,self.r+x.r)
    __radd__=__add__
    def __sub__(self,x):return self+(-cv(x))
    def __rsub__(self,x):return cv(x)+(-self)
    def __mul__(self,x):
        x=cv(x);z=[i*j for i in (self.l,self.r) for j in (x.l,x.r)]
        return I(min(z)//B,-(-max(z)//B))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=cv(x);assert x.l>0
        return self*I(B*B//x.r,-(-B*B//x.l))
    def __rtruediv__(self,x):return cv(x)/self
    def sqrt(self):
        assert self.l>=0
        return I(isqrt(self.l*B),isqrt(self.r*B)+1)
    def expminus(self):
        assert self.l>=0
        n=30;z=self/(1<<n)
        y=I((1-z).l,(1/(1+z)).r);assert y.l>0
        for _ in range(n):y=y*y
        return y
    def digits(self):return [self.l*10**7//B,-(-self.r*10**7//B)]
def atan(d):
    a=sum(Q((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(30))
    assert a>0
    return I(int(a*B),int((a+Q(1,61*d**61))*B)+1)
def evaluate(n=384):
    pi=16*atan(5)-4*atan(239)
    u=cv(2).sqrt()/2
    co=[cv(1),u,cv(0),-u,cv(-1),-u,cv(0),u]
    S=([cv(0) for _ in range(4)]+[cv(0) for _ in range(6)])
    for i in range(1,n+1):
        k=i*pi/4;E=(1+k*k).sqrt();v=1/(E*k*k);p=1-co[i%8];q=co[i%8]-co[(2*i)%8]
        r=E.expminus()
        row=[v*p*p,v*q*q,v*p*q,v*(1-co[i%8]*co[i%8]),v*p*q*r,v*q*q*r,
             v*q*q*r*r,v*p*q*r*r,v*q*q*r*r,v*q*q*r*r*r*r]
        S=[x+y for x,y in zip(S,row)]
    tail=(128/(pi*pi*pi))/(n*n)
    a,b,h,e,c,d,D,c2,d2,D2=[v+I(-tail.r,tail.r) for v in S]
    e=e+cv(1)/2
    out=[]
    for y,z,N in [(c,d,D),(c2,d2,D2)]:
        old=y*y/((a+e)*N)
        pstep=y*y/(2*a*N)
        A=z-h*y/a
        gain=A*A/(2*(b-h*h/a)*N)
        vals=[old,pstep-old,pstep,gain]
        assert min(i.l for i in vals)>0 and sum(i.r for i in vals)<B
        out.append([i.digits() for i in vals])
    return out
def lattice(m,t,w=2):
    # L=8, M=1, a=1/m. Endpoints are half-weighted trapezoids.
    n=8*m
    u=2*np.arange(n)*np.pi/n
    E=2*np.arcsinh(np.sqrt(m**-2+4*np.sin(u/2)**2)/2)
    W=1/(2*np.sinh(E))
    z=np.zeros(n);q=z.copy()
    z[:m+1]=1;z[0]=z[m]=.5
    q[m:w*m+1]=1;q[m]=q[w*m]=.5
    rev=(-np.arange(n))%n
    p,q,r=(np.fft.fft(x) for x in (z-z[rev],q-q[rev],z+z[rev]))
    def dot(x,y,s=0):return float((x.conj()*y*W*np.exp(-s*m*E)).real.sum())
    a=dot(p,p);b=dot(q,q);h=dot(p,q);e=dot(r,r)
    c=dot(p,q,t);d=dot(q,q,t);N=dot(q,q,2*t)
    old=c*c/((a+e)*N)
    step=c*c/(2*a*N)
    gain=(d-h*c/a)**2/(2*(b-h*h/a)*N)
    return [float('%.9g'%x) for x in [old,step-old,step,gain]]
if __name__=='__main__':
    ref=evaluate()
    rows={t:[lattice(s,t) for s in (4,16,64,256,1024)] for t in (1,2)}
    for t,row in rows.items():
        assert all(x*10**7>l and x*10**7<h for x,(l,h) in zip(row[-1],ref[t-1]))
    print(json.dumps(dict(columns=['negative_p','add_wall','add_positive_p','add_positive_q'],
          scale=10**7,continuum=ref,steps_per_unit=[4,16,64,256,1024],lattice=rows),indent=2))
