"""Finite exact adaptive conditional bridge operator assembly.
This is a synthetic path model, not a Wilson spectrum.
"""
import json, math
from itertools import product
from fractions import Fraction as F
from random import Random
import numpy as np
from checks import chain, cr, rev, adaptive_z, full, norm
rng=Random(3737)

def main():
    N=6; L=2; m=2; c=F(101,100); eps=c**((N+3)*m)-1
    states=list(product(range(2),repeat=m+1));idx={s:i for i,s in enumerate(states)}
    n=len(states);cases=0;hist=0;entry=0;goodcount=0;badcount=0;max_err=0.
    for rep in range(12):
        A=[[F(0) for _ in states] for _ in states]
        C=[[F(0) for _ in states] for _ in states]
        E=[[F(0) for _ in states] for _ in states]
        # symmetric edge rule, time-reflection compatible
        Ktab={}
        for e in range(m):
            for pair in [(0,0),(0,1),(1,1)]:
                if (e+rep)%3==0 and pair==(1,1): K=[[F(100),F(1)],[F(1),F(100)]]
                else: K=[[F(rng.randrange(10,13)),F(rng.randrange(10,13))],[F(0),F(rng.randrange(10,13))]];K[1][0]=K[0][1]
                Ktab[e,pair]=K
        gt={(e,h):[F(rng.randrange(1,4)),F(rng.randrange(1,4))] for e in range(m) for h in range(2)}
        for H in product(range(2),repeat=N+1):
            J=[];Jnew=[];weight=F(1);wf=F(1);wr=F(1);good=0
            for e in range(m):
                K=[Ktab[e,tuple(sorted((H[t],H[t+1])))] for t in range(N)]
                g=[gt[e,h] for h in H]
                z,P=full(K,g);weight*=z;J.append(P)
                zf,_,_=adaptive_z(K,g,L,c);kr,gr=rev(K,g);zr,_,_=adaptive_z(kr,gr,L,c);wf*=zf;wr*=zr
                a=chain(K,g,0,L);b=chain(K,g,N-L,N)
                if cr(a)<=c and cr(b)<=c:
                    aa=norm([sum(row) for row in a]);bb=norm([sum(col) for col in zip(*b)])
                    Jnew.append([[x*y for y in bb] for x in aa]);good+=1
                else:Jnew.append(P)
            bad=good==0
            goodcount+=not bad;badcount+=bad
            w=(wf+wr)/2
            for u,v in product(product(range(2),repeat=m),repeat=2):
                i=idx[(H[0],)+u];j=idx[(H[-1],)+v]
                old=weight*math.prod(J[e][u[e]][v[e]] for e in range(m))
                new=w*math.prod(Jnew[e][u[e]][v[e]] for e in range(m))
                assert old/(1+eps)<=new<=old*(1+eps)
                A[i][j]+=old
                if bad:E[i][j]+=old
                else:C[i][j]+=new
                entry+=1
            hist+=1
        for i,j in product(range(n),repeat=2):
            assert A[i][j]==A[j][i] and C[i][j]==C[j][i] and E[i][j]==E[j][i]
            assert abs(C[i][j]-A[i][j])<=eps*A[i][j]+E[i][j]
        f=lambda a:np.array(a,dtype=float)
        aa,cc,ee=map(f,(A,C,E));normA=np.linalg.norm(aa,2)
        err=np.linalg.norm(cc-aa,2)/normA;budget=float(eps)+np.linalg.norm(ee,2)/normA
        assert err<=budget+1e-13;max_err=max(max_err,err/budget);cases+=1
    print(json.dumps({'status':'PASS','operator_cases':cases,'histories':hist,'entrywise_contribution_checks':entry,'kept_histories':goodcount,'exceptional_histories':badcount,'max_norm_error_to_budget':max_err},indent=2))
if __name__=='__main__':main()
