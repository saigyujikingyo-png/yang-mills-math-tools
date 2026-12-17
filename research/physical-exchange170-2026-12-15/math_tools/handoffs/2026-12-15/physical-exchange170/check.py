"""Offline checks for XC1-31. No downloaded or production data."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product, combinations
from collections import Counter
from math import factorial, comb, log, prod
import os
import argparse
import re
import subprocess
import numpy as np

HERE = Path(__file__).resolve().parent
checks = Counter()
rng=np.random.default_rng(20261217170)


def verify(tag, condition):
    if not condition:
        raise AssertionError((tag,checks[tag]))
    checks[tag]+=1


def matrix_inputs():
    # Nonconstant marginals. Exact conditional kernel for the pair sum.
    for p in (0.17, 0.45, 0.77):
        e=np.array([np.sqrt(1-p),np.sqrt(p)])
        for k in (1,2):
            n=4*k
            dist=np.sqrt(np.array([prod((p if j else 1-p) for j in v)
                                for v in product(range(2),repeat=n)]))
            # On Bernoulli coordinates a pair heat bath is random transposition.
            configs=np.array(list(product(range(2),repeat=n)))
            weights=2**np.arange(n-1,-1,-1)
            T=np.zeros((2**n,2**n))
            Ms=list(matchings(tuple(range(n))))
            for M in Ms:
                for bits in product(range(2), repeat=n//2):
                    perm=list(range(n))
                    for bit,(a,b) in zip(bits,M):
                        if bit: perm[a],perm[b]=perm[b],perm[a]
                    T[np.arange(len(T)),configs[:,perm]@weights]+=1
            T/=len(Ms)*2**(n//2)
            verify("self-adjoint",np.max(abs(T-T.T))<1e-13)
            verify("stationary",np.max(abs(T@dist-dist))<1e-13)
            verify("positive",np.linalg.eigvalsh(T)[0]>-1e-11)
            eye=np.eye(len(T))
            H=eye-T
            V=np.eye(2**k)
            for _ in range(n-k):
                V=np.kron(V,e[:,None])
            D=V.T@H@V
            B=H@V-V@D
            verify("Bessel",np.linalg.eigvalsh(
                    k/(n-k)*(D-D@D)-B.T@B)[0]>-1e-11)
            for m in (1,2,3,5,13,64,512):
                Y=np.eye(len(D))-V.T@np.linalg.solve(eye+m*H,V)
                u=m/(1+k*m/(n-k))
                low=reg(D,u)
                high=reg(D,m)
                for key,F in [("left",Y-low),("right",high-Y)]:
                    verify("Schur "+key,np.linalg.eigvalsh(F)[0]>-2e-10)
                Z=V.T@(eye-np.linalg.matrix_power(T,m))@V
                verify("power",np.linalg.eigvalsh(Z-Y)[0]>-2e-10)
                verify("twice",np.linalg.eigvalsh(2*Y-Z)[0]>-2e-10)
            # Check the total-sum conditional support of the antisymmetric tests.
            for s in range(n+1):
                a=np.where(configs.sum(1)==s)[0]
                M=T[np.ix_(a,a)]
                J=(configs[a,0]-configs[a,1]).astype(float)
                verify("conserve",np.max(abs(M.sum(1)-1))<1e-12)
                verify("fixed",abs(J.sum())==0)
                verify("pair order",abs(np.mean(J**2)-
                                  2*s*(n-s)/(n*(n-1)))<1e-13)
                if 0<s<n:
                    verify("gap mode",np.max(abs(
                        M@J-(n-2)/(2*(n-1))*J))<1e-11)


def matchings(rest):
    if not rest:
        yield ()
        return
    for j,y in enumerate(rest[1:],1):
        for M in matchings(rest[1:j]+rest[j+1:]):
            yield ((rest[0],y),)+M


def reg(D,m):
    return np.eye(len(D))-np.linalg.inv(np.eye(len(D))+m*D)


def type_checks():
    for n in range(2,10,2):
        ms=list(matchings(tuple(range(n))))
        for k in range(1,n):
            odds=Q(n-k,n-1)
            activations=Counter()
            for m in ms:
                outside=frozenset(min(a,b) for a,b in m if (a<k)!=(b<k))
                for x in outside: activations[x]+=1
            for x in range(k):
                verify("external",Q(activations[x],len(ms))==odds)
        for q in range(2,5):
            words=list(product(range(q),repeat=n))
            tab=Counter(tuple(w.count(i) for i in range(q)) for w in words)
            for counts,num in tab.items():
                verify("type rank",num==factorial(n)//prod(map(factorial,counts)))
                h=sum(z*max(0,log(z*min(q,n)/n)) for z in counts if z)/n
                verify("log type",log(num)>=n*(log(min(q,n))-h-1)-1e-12)
                for a in range(1,n//2+1):
                    verify("pair dilution",Q(n**(2*a)*factorial(n-2*a),
                            factorial(n))<=Q((2*a)**(2*a),factorial(2*a)))
            for d in (n+1,2*n+1):
                verify("sum code",len({sum(x*d**j for j,x in enumerate(c))
                                         for c in tab})==len(tab))

def convolution_checks():
    for n in range(3,12):
        for N in range(4,21,2):
            for run in range(7):
                u=rng.integers(0,200,size=(n,N))
                total=int(u.sum())
                g=u-rng.binomial(u,0.04)
                b=int((u-g).sum())
                v=(u[:,::2]+u[:,1::2]).repeat(2,axis=1)
                t=lambda a: np.array([2*np.convolve(a[i],a[j])
                             for i,j in combinations(range(n),2)])
                w,wg,wv=map(t,(u,g,v))
                def top(a,r): return int(np.sort(a,axis=0)[-r:,:].sum())
                eq=sum(int(z)**2 for z in u.sum(1))
                verify("ordered counts",total**2==eq+top(w,len(w)))
                for r in {1,2,n//2,n-1,len(w)}:
                    s=top(w,r)
                    score=top(np.pad(w,((0,0),(0,1))).reshape(
                             len(w),-1,2).sum(axis=2),r)
                    verify("box loss",0<=s-score<=
                         abs(np.diff(wg,axis=1)).sum()+2*total*b)
                    verify("no rank",abs(4*s-top(wv,r))<=
                                  4*total*abs(2*u-v).sum())
                    verify("one-list",s<=total*top(u,2*r))
                    cap=r*int(wg.max())
                    verify("best list",s<=2*total*b+int(
                        np.minimum(w.sum(axis=0),cap).sum()))
            # Linear interpolation after a histogram must have a triangular kernel.
            for i,j in product(range(N),repeat=2):
                t=sum((i*N+a+j*N+b)//N>i+j for a in range(N) for b in range(N))
                verify("mixed bins",2*t==N*(N-1))


def schur_test():
    for r in range(2,30):
        for k in range(1,8):
            b=Q(r,100)
            g=Q(k,10)
            for m in (1,2,13,98,1217):
                verify("rank-one",b-b*g/(g+Q(1,m))==b/(1+m*g))
                x=Q(1,r)
                e=x**3
                p=x+e*(1-x)
                verify("rare bit",0<p<1 and p>=x)
    for j in range(1,71):
        for k in range(2,43):
            a,b=Q(j-1,71),Q(k-1,43)
            verify("wedge",2-a-b<=2*(1-a*b)<=2*(2-a-b))
    for k in range(1,24):
        for n in range(4*k,4*k+120):
            for m in (1,4,51,78,5165):
                verify("dilution",Q(3,4)<=Q(m*(n-k),n-k+k*m)<=m)


def audit():
    docs=[HERE/p for p in ("SHELL.md","TYPE.md","DILUTE.md","PAIR.md")]
    nums=[]
    for p in docs:
        nums+=list(map(int,re.findall(r"\\tag\{XC(\d+)\}",p.read_text())))
    verify("indices",sorted(nums)==list(range(1,32)))
    for p in HERE.glob("*.md"):
        for link in re.findall(r"\]\(([^)]*)\)",p.read_text()):
            if not link.startswith(("http:","https:","#")):
                verify("local", (HERE/link.split("#")[0]).exists())
def lean():
    root=HERE.parents[3]/"VerifiedCore"
    libs=sorted((root/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Requires a local read-only Mathlib cache")
    env=dict(os.environ, LEAN_PATH=os.pathsep.join(str(p) for p in libs))
    res=subprocess.run(["elan","run","leanprover/lean4:v4.32.0","lean","-j2",
                        "-DwarningAsError=true","Audit.lean"],cwd=HERE,env=env,
                       check=True,text=True,stdout=subprocess.PIPE)
    assert "sorryAx" not in res.stdout
    print(res.stdout,end="")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser=argparse.ArgumentParser()
    parser.add_argument("--lean",action="store_true")
    args=parser.parse_args()
    for test in matrix_inputs,type_checks,convolution_checks,schur_test,audit:
        test()
    print("XC170",dict(checks),sum(checks.values()),flush=True)
    if args.lean:
        lean()
