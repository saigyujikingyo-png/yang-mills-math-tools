"""Independent finite recursions for the word experiment."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, pi, sqrt, erf, exp, sin, cos, log, fsum

def split_test():
    # Four letters modulo the type of the singleton, plus a common one.
    def D(x):
        return len(x)-x.count(4)-max(x.count(i) for i in range(3))
    def pack(seq, thresh):
        count = start = 0
        for end in range(1,len(seq)+1):
            if D(seq[start:end])>=thresh:
                assert D(seq[start:end]) == thresh
                count += 1
                start = end
        return count
    def optimum(seq, thresh):
        best=[0]
        for end in range(1,len(seq)+1):
            best.append(max([best[-1]] + [best[j]+1 for j in range(end)
                                           if D(seq[j:end]) >= thresh]))
        return best[-1]
    n=0
    for seq in product(range(5),repeat=6):
        for t in range(1,5):
            assert pack(seq,t)==optimum(seq,t)
            n += 1
    print("F1 N1 greedy maximum by dynamic programming",n)

# Noncommuting Haar-preserving maps on a finite group.
def mul(g,h):
    a,b=g
    c,d=h
    return ((a+(-1)**b*c)%3,(b+d)%2)
def inv(g):
    a,b=g
    return ((-a*(-1)**b)%3,b)
one=(0,0)
def recover(n,order,parents,gs,d0):
    endpoints=[d0]*n
    for i in reversed(order):
        for j in range(n):
            k=j
            while k>i:
                k=parents[k-1]
            if k==i:
                endpoints[j]=mul(gs[i-1],endpoints[j])
    got=[one]*(n-1)
    prior=[one]*n
    for i in order:
        parent=parents[i-1]
        x=mul(endpoints[i],inv(endpoints[parent]))
        got[i-1]=mul(mul(inv(prior[i]),x),prior[i])
        assert prior[i]==prior[parent]
        for j in range(n):
            k=j
            while k>i:
                k=parents[k-1]
            if k==i:
                prior[j]=mul(prior[j],got[i-1])
    assert gs==tuple(got) and all(mul(prior[j],d0)==x for j,x in enumerate(endpoints))
def tree_test():
    n=0
    for size in range(2,5):
        edges=tuple(range(1,size))
        for order in permutations(edges):
            for parents in product(*(range(i) for i in edges)):
                for tup in product(product(range(3),range(2)),repeat=size):
                    recover(size,order,parents,tup[:-1],tup[-1])
                    n+=1
    print("R1 tree recovery over S3", n)
def density():
    # Conditional convolution of 2 independently tilted pairs over the noncommutative S3.
    group=list(product(range(3),range(2)))
    def pair(i,x,y):
        return 1+F(((3+i)*group.index(x)+2*group.index(y)+1)%13,140)
    g=6
    n=0
    for i in range(1,6):
        for x,v in product(group,repeat=2):
            D={b:pair(i,mul(x,b),b) for b in group}
            E={b:pair(i+1,mul(b,v),b) for b in group}
            d,e=sum(D.values())/g,sum(E.values())/g
            u=max(abs(t/d-1) for t in D.values())
            w=max(abs(t/e-1) for t in E.values())
            for z in group:
                b=sum(D[h]*E[mul(inv(h),z)] for h in group)/g
                assert abs(b/(d*e)-1)<=u*w
                n+=1
    print("R6 conditional common-factor convolution",n)

def scalar():
    # Schoenberg bound at (n,n), t=a^2.
    n=0
    for i in range(1,257):
        a=F(i,1024)
        t=a*a
        q=1-12*t
        for d in range(3,130):
            y=1-16*t*(1-F(1,d*d))
            assert 0<=y and y**27<=q**32
            n+=1
    print("R4 rational harmonic tails",n)
    for j in range(0,7):
        # A batched fair two-point quadrature for 2*T, matching the variance.
        # The law is not Haar at finite j. The limiting values use the same CLT.
        lam=F(1,16)*4**j
        def curve(power):
            import math
            t=2**power
            z=sqrt(float(lam)/t)*2
            # under reference the log likelihood is n+ log(1+z)+(t-n+) log(1-z)
            cut=int(-t*math.log1p(-z)/(math.log1p(z)-math.log1p(-z)))
            def mass(k,p):
                return exp(math.lgamma(t+1)-math.lgamma(k+1)-math.lgamma(t-k+1)
                        +k*log(p)+(t-k)*log(1-p))
            def cdf(p):
                if p<0.5 or p>1: raise ValueError
                start=max(0,int(t*p-9*sqrt(t)))
                return fsum(mass(k,p) for k in range(start,cut+1))
            return cdf(.5)-cdf((1+z)/2)
        val=curve(16)
        target=erf(sqrt(float(lam)/2))
        assert abs(val-target)<.0001
        print("R2 CLT two-point calibration",lam,format(val,'.8f'),format(target,'.8f'))

if __name__=='__main__':
    if not __debug__:raise RuntimeError("assertions required")
    split_test()
    tree_test()
    density()
    scalar()
