"""Finite-moment obstruction. No Wilson data."""
from math import comb, log, exp, log1p
from fractions import Fraction as Q


def trace(n, m, t, parity):
    r = Q(n-1,n)
    return 1+r**t*(1+n*sum(comb(m,k)*Q(2*m-k,2*m)**t
                              for k in range(parity,m+1,2)))


def realization(lam):
    # P_i consists of i-1 singletons followed by a uniform last group.
    d = len(lam)
    T = [[lam[-1]*(i==j) for i in range(d)] for j in range(d)]
    for k in range(d-1):
        for i in range(d):
            for j in range(d):
                w = int(i==j) if min(i,j)<k else Q(1,d-k)
                T[i][j] += (lam[k]-lam[k+1])*w
    for i in range(d):
        assert sum(T[i])==1 and min(T[i])>0
        assert all(T[i][j]==T[j][i] for j in range(d))
    for k in range(d):
        v = [1]*d if k==0 else [0]*(k-1)+[d-k]+[-1]*(d-k)
        assert all(sum(x*y for x,y in zip(row,v))==lam[k]*v[i]
                   for i,row in enumerate(T))


def tests():
    for m in range(2,18):
        for t in range(m):
            assert trace(100,m,t,0)==trace(100,m,t,1)
        assert trace(100,m,m,0)>trace(100,m,m,1)
    for parity in (0,1):
        n,m=6,3
        lam=[Q(1),Q(n-1,n)]
        for k in range(parity,m+1,2):
            lam.extend([Q(n-1,n)*Q(2*m-k,2*m)]*(n*comb(m,k)))
        realization(lam)
    print("IR2 exact: 152 equal short moments, 16 first unequal and 2 nested matrices PASS")
    for n in (256,1024,4096):
        m = int(n/log(n)**2)
        # Evaluate the actual finite spectrum in log space; no tail model.
        def f(j,parity):
            l=0.
            z=0.
            for k in range(m+1):
                if k%2==parity:
                    z+=exp(l+j*log1p(-k/(2*m)))
                if k<m:
                    l+=log((m-k)/(k+1))
            return log1p(exp(j*log1p(-1/n))*(1+n*z))
        a,b=(2*f(n,p)-f(2*n,p) for p in (0,1))
        assert abs(a-log(n))<.1 and b<1
        print("IR2 spectator n, m, D_even, D_odd:",n,m,round(a,7),round(b,7))


if __name__=="__main__":
    tests()
