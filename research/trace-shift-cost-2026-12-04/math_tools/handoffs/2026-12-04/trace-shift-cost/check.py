"""Exact short-distance threshold and massless controls; independent massive shell quadratures."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import numpy as np
from scipy.special import roots_genlaguerre, roots_legendre
from row import compile_row, interval

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]

def w(t, x):
    return 1 / (F(t*t) + x*x)**4

def D(t, x=0, h=1):
    return w(t,x)-2*w(t+h,x)+w(t+2*h,x)

def L(t, r, R):
    return 4*D(t,r)-2*D(t,r-R)-2*D(t,r+R)-2*D(t)+2*D(t,R)

def cost(t, d, r, R):
    return (D(t)-D(t+d))/d-F(42,5)*(r*r+R*R/12)*(D(t-d)-2*D(t)+D(t+d))/(t*d*d)

def matrix(fn):
    return [[fn(i+j) for j in (1,2)] for i in (1,2)]

def det(A):
    return A[0][0]*A[1][1]-A[0][1]*A[1][0]

def adj(A):
    return [[A[1][1],-A[0][1]],[-A[1][0],A[0][0]]]

def mm(A,B):
    return [[sum(A[i][q]*B[q][j] for q in (0,1)) for j in (0,1)] for i in (0,1)]

def gram_threshold():
    mother=matrix(D)
    K=matrix(lambda k:D(k)-D(k+1))
    R=matrix(lambda k:D(k,F(1,2))-D(k+1,F(1,2)))
    assert all(A[0][0]>0 and det(A)>0 for A in (mother,K))
    target=mm(R,mm(adj(K),R))
    def accept(a):
        x=[[target[i][j]-a*det(K)*mother[i][j] for j in (0,1)] for i in (0,1)]
        return x[0][0]>0 and det(x)>0
    lo,hi=0,10**12
    while hi-lo>1:
        m=(lo+hi)//2
        if accept(F(m,10**12)):lo=m
        else:hi=m
    assert lo>5040*10**8 and accept(F(lo,10**12)) and not accept(F(hi,10**12))
    return lo,hi

def massless():
    count=0
    for t in (4,8,16,32,64,128,512,2048,8192):
        for d in (F(1,2),F(1),F(2)):
            for r in (F(3,2),F(3),F(4)):
                for R in (F(1,2),F(1)):
                    assert F(t)*L(t,r,R)/R**2>=cost(F(t),d,r,R)
                    count+=1
    for t in (10**3,10**4,10**5,10**6):
        ratio=F(t)**2 * L(t,F(3),F(1))/D(t)
        assert abs(ratio-F(110,9))<F(40,t)
    print(count,"exact massless costs; T² L/D tends to 110/9 for R=1")

def compiled_checks():
    count=0
    for t in (F(9),F(41),F(128)):
        for d in (F(1),F(3,2)):
            for h in (F(1),F(2)):
                for order in (0,1,2):
                    from math import comb
                    R,r,target=F(1),F(3),F(1,100)
                    a,b=compile_row(t,d,R,r,h,order,target)
                    raw={v:w(v,0) for v in b}
                    source=lambda v:sum((-1)**i*comb(2*order,i)*w(v+i*h,0) for i in range(2*order+1))
                    value=sum(k*source(v) for v,k in a.items())
                    assert sum(k*raw[v] for v,k in b.items())==value
                    eps=F(1,10**30)
                    lo,hi=interval(b,{v:(x-eps,x+eps) for v,x in raw.items()})
                    assert value-lo==hi-value==eps*sum(abs(k) for k in b.values())
                    count+=1
    print(count,"exact row merges and signed enclosure costs")


def shells():
    # u=T(E-M). Use u**.5 exp(-u) Laguerre measure; angular integration is independent.
    u, wg=roots_genlaguerre(128,.5);z,wz=roots_legendre(42);wz=wz/2
    count=0
    for M in (0.,.2,1.,3.):
        for t in (2.,8.,40.,150.):
            for h in (.25,1.,3.):
                E=M+u/t
                p=np.sqrt(u/t*(2*M+u/t))
                for order in (0,1,2):
                    weights=wg*np.sqrt(2*M+u/t)*(-np.expm1(-h*E))**(2*order)
                    weights/=weights.sum()
                    # Integrate all four multipliers on the very same shell and normalize only once.
                    R,r,d=1.,2.5,.25
                    q=p[:,None]*z[None,:]
                    mult=4*np.sin(R*q/2)**2*(1-4*np.sin(r*q/2)**2)
                    signed=t/R**2*weights@(mult@wz)
                    factor=(5+2*order)*(4+2*order)/5*(r*r+R*R/12)
                    mu=weights@E;mu2=weights@(E*E)
                    lower1=mu-factor*mu2/t
                    lower2=weights@(-np.expm1(-d*E))/d-factor*(weights@(4*np.sinh(d*E/2)**2))/(t*d*d)
                    assert signed>=lower1-2e-5 and lower1>=lower2-2e-8
                    assert signed<=(1+2*order/3)*mu+2e-5
                    count+=1
    print(count,"mass-shell quadratures including repeated time differences")

def lean():
    source=(HERE/"TraceShift.lean").read_text()
    names=re.findall(r"^theorem (\w+)",source,re.M)
    code=source+"".join("#print axioms TraceShift."+s+"\n" for s in names)
    proc=subprocess.run(["lean","-DwarningAsError=true","--stdin"],input=code,text=True,
                        capture_output=True,cwd=ROOT/"math_tools/lean")
    if proc.returncode:raise RuntimeError(proc.stdout+proc.stderr)
    assert len(names)==5 and "sorryAx" not in proc.stdout and all("TraceShift."+s in proc.stdout for s in names)
    print(len(names),"Lean scalar identities")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for flag in ("full","lean"):parser.add_argument("--"+flag,action="store_true")
    args=parser.parse_args()
    if not __debug__:parser.error("active assertions required")
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest,p=line.split("  ",1)
        assert sha256((ROOT/p).read_bytes()).hexdigest()==digest,p
    lo,hi=gram_threshold()
    print("Limiting minimum eigenvalue in [",lo,"/10^12,",hi,"/10^12 ]")
    massless()
    compiled_checks()
    if args.full:shells()
    if args.lean:lean()
