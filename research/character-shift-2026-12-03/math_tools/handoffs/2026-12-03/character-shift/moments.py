"""Positive thermal circles including ratios above 1, and vacuum same-arm signs."""
from fractions import Fraction as Q
from math import prod
from random import Random
import json

def det(M):
    a=[list(r) for r in M]
    d=Q(1)
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:return Q(0)
        if i!=j:
            d=-d
            a[i],a[j]=a[j],a[i]
        d*=a[i][i]
        for j in range(i+1,len(a)):
            r=a[j][i]/a[i][i]
            for k in range(i,len(a)):a[j][k]-=r*a[i][k]
    return d

def hank(c,k,m):
    return [[c[m+i+j] for j in range(k)] for i in range(k)]

def cross(a,b):
    return [a[i-2]*b[i-1]-b[i-2]*a[i-1] for i in range(3)]

def trials():
    rng=Random(20261203)
    circles=same=triple=0
    for k in range(2,6):
        for N in range(k+1,k+6):
            for _ in range(8):
                xs=[Q(x,15) for x in sorted(rng.sample(range(2,14),k+1))]
                ws=[Q(rng.randint(1,9),20) for _ in xs]
                c={j:sum(w*(x**j+x**(2*N-j)) for x,w in zip(xs,ws)) for j in range(-1,2*N+1)}
                J=[det(hank(c,k,j)) for j in range(2*N-2*k+3)]
                assert min(J)>0 and J==J[::-1] and J[1]>=J[2]
                assert all(y*y<=x*z for x,y,z in zip(J,J[1:],J[2:]))
                A,H,D=[hank(c,k,i) for i in range(3)]
                A1=det(hank(c,k,-1))
                C=c[-1]
                sub=det(hank(c,k-1,1))
                assert J[1]**2/(J[0]*J[2])>=J[1]/J[0]>=J[0]/A1>=J[0]/(C*sub)
                # The union has k+1 different powers. Schur complements on the common k-1.
                common=det(hank(c,k-1,2))
                assert J[0]*J[2]-J[1]**2==common*det(hank(c,k+1,0))
                if k==3:
                    a=cross(*H[:2])
                    assert [sum(x*y for x,y in zip(row,a)) for row in H]==[0,0,J[1]]
                    triple+=1
                circles+=1
                v=[sum(w*x**i for w,x in zip(ws,xs)) for i in range(9)]
                s=[a-b for a,b in zip(v,v[1:])]
                z=s[2]/s[1]
                coeff={1:-z,2:1+z,3:-1}
                assert sum(w*v[t] for t,w in coeff.items())==0
                assert sum(w*v[t-1] for t,w in coeff.items())==s[1]-z*s[0]<0
                ref=sum(w*a*v[t+u-1] for t,w in coeff.items() for u,a in coeff.items())
                assert 0<ref==sum(w*x*(1-x)**2*(x-z)**2 for x,w in zip(xs,ws))<=s[3]-s[2]**2/s[1]
                same+=1
    c={i:sum(Q(x)**i for x in (1,2,3)) for i in range(5)}
    J=[det(hank(c,2,i)) for i in range(3)]
    assert J[2]>J[1]
    # A third column can still vanish when a two-point spectral measure meets all pair tests.
    c={i:Q(1,4)**i+Q(1,2)**i for i in range(9)}
    assert det(hank(c,2,1))>0 and det(hank(c,3,1))==0
    # Gapless beta tail contribution to the Rayleigh loss is O(1/j).
    def tail(i):return Q(360,prod(range(i+1,i+7)))
    f=lambda i: (Q(1,2)**i+Q(1,4)**i)/4+tail(i)
    ratios=[(f(i)-f(i+1))/f(i) for i in [16,32,128,512]]
    assert all(r>s for r,s in zip(ratios,ratios[1:]))
    return dict(circles=circles,triple=triple,same_arm=same,unpaired_determinants=list(map(str,J)),
                two_atoms_third_rank=False,gapless_loss_times_1e9=[int(x*10**9) for x in ratios])

if __name__=='__main__':print(json.dumps(trials(),sort_keys=True))
