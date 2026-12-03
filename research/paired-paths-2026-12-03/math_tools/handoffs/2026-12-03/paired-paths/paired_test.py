"""Enumerate directed inhomogeneous paths; compare with a separate transfer calculation."""
from fractions import Fraction as Q
from itertools import product
import json,math
import numpy as np

def directional(w,k):
    # Three-state directed cycle with the prescribed one-time invariant probabilities.
    n=len(w)
    p=[v/sum(w) for v in w]
    u=min(p)/8
    flux=[[u*(1+(j==(i+k)%n)) for j in range(n)] for i in range(n)]
    for i in range(n):flux[i][i]+=p[i]-sum(flux[i])
    K=[[flux[i][j]/p[i] for j in range(n)]for i in range(n)]
    R=[[flux[j][i]/p[i] for j in range(n)]for i in range(n)]
    assert K!=R and all(sum(row)==1 for row in K+R)
    return K,R

def arm(a,b,j,coins):
    u=[Q(z) for z in [2+j,8-j,1]]
    v=[Q(z) for z in [6,1+j,3]]
    w=[[((3-k)*a*x/sum(u)+k*b*y/sum(v))/3 for x,y in zip(u,v)]for k in range(4)]
    ops=[directional(z,c) for z,c in zip(w[1:-1],coins)]
    F=[];G=[];wrong=0
    for path in product(range(3),repeat=3):
        f=w[0][path[0]]
        g=bad=w[-1][path[-1]]
        ratio=Q(1)
        for i,x in enumerate(path):
            ratio*=w[i+1][x]/w[i][x]
            if i:
                k,r=ops[i-1];y=path[i-1]
                f*=k[y][x];g*=r[x][y];bad*=k[x][y]
        assert g==f*ratio
        wrong+=bad!=g
        F.append(f/a);G.append(g/b)
    assert sum(F)==sum(G)==1
    return np.array(F,float),np.array(G,float),wrong

def main():
    T=np.array([[11,2],[2,7]],dtype=np.int64)
    tests=wrong=paths=0
    for h,l in [(1,2),(2,3),(2,4),(3,3)]:
        a,b=[np.linalg.matrix_power(T,k).ravel() for k in (h,l)]
        Zo=int(a@a)*int(b@b);Zc=int(a@b)**2
        X=Zo/Zc
        Ho=Hc=J=Jp=acc=asym=0.
        for x,y in product(range(4),repeat=2):
            A=int(a[x])*int(b[y]);B=int(b[x])*int(a[y])
            for coins in product((-1,1),repeat=2):
                f,g,w=arm(Q(A),Q(B),1,coins)
                k,r,z=arm(Q(A),Q(B),2,coins)
                paths+=len(f)*len(k);wrong+=w+z
                P=A*A/Zo*np.outer(f,k);Q1=B*B/Zo*np.outer(g,r)
                C=A*B/Zc*np.outer(f,r);R=A*B/Zc*np.outer(g,k)
                # Prior 1/2 for a protocol and its reverse if necessary.
                def obs(P,Q):
                    W=np.log(P/Q)
                    return (float(np.sum((P+Q)/2/np.cosh(W/2))),
                            float(np.sum((P+Q)/2/np.cosh(W/4)**2)))
                u,v=obs(P,Q1);s,t=obs(C,R)
                Ho+=u/4;Jp+=v/4;Hc+=s/4
                J+=(A*A+B*B)/(2*Zo)*4*A*B/(A+B)**2/4
                acc+=np.minimum(P,Q1).sum()/4
                asym+=np.sum(P*np.log(P/Q1))/4
                assert abs(u-np.sqrt(P*Q1).sum())<1e-12 and abs(s-u*X)<1e-12
                assert abs(np.sqrt(P*Q1).sum()-A*B/Zo*np.sqrt(f*g).sum()*np.sqrt(k*r).sum())<1e-12
                wp=(Q1/P)**.5
                w1=(B/A*g/f)[:,None];w2=(B/A*r/k)[None,:]
                assert abs(np.sum(P*(np.sqrt(w1)-np.sqrt(w2))**2)/2-A*B/Zo+u)<1e-12
                assert np.allclose(w1*w2,wp**2)
                tests+=1
        assert abs(Ho*X-Hc)<1e-12 and acc<=Ho+1e-12<=1/X+2e-12
        assert 1-1e-12<=X*J<=2+1e-12 and asym>=0
        assert .5*(1/X-Ho)-1e-12<=J-Jp<=2*(1/X-Ho)+1e-12
    # Products of independent small adverse coordinates. Artificial area loss with X=1.
    loss=[(2*math.sqrt(.9*.1))**v for v in (1,4,16,64)]
    assert loss[-1]<1e-13 and wrong>0
    print(json.dumps(dict(endpoint_coin_tables=tests,full_paths=paths,
        wrong_order_failures=wrong,coin_pair=["5/8","9/16"],
        fixed_interior_affinity=[float('%.8g'%x) for x in loss]),indent=2))
if __name__=='__main__':main()
