"""Check (67)-(79) on positive latent laws and finite-field moment curves."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial
from pathlib import Path
import json
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'physical-balance92'))
from rotor import logq, rootq, interval, SCALE

def prime(q):
    return q>=2 and all(q%t for t in range(2,q))

def curve(q,d):
    assert prime(q) and q>4*d and d>=2 and d%2==0
    N=q**(4*d)
    # Counts of pairs of j-tuples with identical multiplicities in each box.
    # Choose the occurrences of this symbol in both j-tuples.
    n=4*d
    moments=[1]+[0]*n
    table=[1]+[0]*n
    for step in range(q):
        moments=[sum(comb(j,h)**2*moments[j-h] for h in range(j+1))
                 for j in range(n+1)]
        table=[sum(table[j-h]/F(factorial(h)**2) for h in range(j+1))
               for j in range(n+1)]
    assert all(table[j]*factorial(j)**2==moments[j] for j in range(n+1))
    Tr=[F(N*moments[j],q**(2*j)) for j in range(n+1)]
    assert all(q**j*Tr[j]>=N and q**j*Tr[j]<=N*factorial(j) for j in range(n+1))
    Tb=[sum(comb(j,h)*Tr[h]*(q*q-1)**h for h in range(j+1))/F(q**(2*j))
        for j in range(n+1)]
    assert all(q**j*Tb[j]<=3*N*factorial(j) for j in range(n+1))
    Tk=[1+F(N-1,N)**j*(Tb[j]-1) for j in range(n+1)]
    assert all(F(1)<=Tk[i]<=Tb[i] for i in range(n+1))
    check=0
    if d==2 and q<=19:
        vectors=[tuple(pow(t,j,q) for j in range(1,4*d+1)) for t in range(q)]
        for j in range(1,5):
            sums=Counter(tuple(sum(t)%q for t in zip(*vs,strict=True))
                         for vs in product(vectors,repeat=j))
            assert sum(c*c for c in sums.values())==moments[j]
            assert len(sums)==comb(j+q-1,q-1)
            check+=q**j
    # For s>=5d, C=T^(s-d) has diagonal <= Tk[4d]/N.
    # The positive bound in (78) commutes with the rank-one uniform projection.
    lo=(q**d)*2**(d//2)
    norm4=lo**4*Tb[4*d]+(lo+d)**4-lo**4
    t_high=Tk[4*d]**2*norm4/(2*N**2)
    # In the very long circle s=2 N^2, use Tr C<=1+1/N and
    # extinction of the nonuniform part. Also Z>=1.
    assert 2*N-5*d>=4 and N>=2
    small_high=F((N+1)**2,N**2)*norm4/(2*N**2)
    assert Tk[d]>=1 and Tk[d]<=q**(3*d)*3*factorial(d)
    assert 2*N*t_high>=1 and small_high>=F(1,2*N)
    return {'q':q,'d':d,'points':N,'sum_checks':check,'TrS4d':int(Tr[-1]),
            'scale_ratio':interval(Tk[d]/q**(3*d), Tk[d]/q**(3*d)),
            'short_integral_upper_multiple':int(t_high*N)+1,
            'long_integral_upper_multiple':int(small_high*N)+1}

def shadow(T):
    # X,Y are the rows. T[x,u] are integer joint weights for X and U.
    n,h=T.shape
    z=int(T.sum())
    mu=np.array([F(int(v),z) for v in T.sum(1)],dtype=object)
    nu=np.array([F(int(v),z) for v in T.sum(0)],dtype=object)
    f=T.astype(object)/(z*mu[:,None]*nu[None,:])
    L=(f*nu)@f.T
    P=L*mu[:,None]*mu[None,:]
    assert all(P.sum(1)==mu)
    p=P[:,:,None,None]*P[None,None,:,:]
    q=p.transpose(0,3,2,1)
    TT=sum(2*a*b/(a+b) for a,b in zip(p.flat,q.flat,strict=True) if a+b)
    lo,hi=(np.array([rootq(a)[j] for a in P.flat],dtype=object).reshape(n,n)
           for j in (0,1))
    q0=np.linalg.matrix_power(lo,4).trace()
    q1=np.linalg.matrix_power(hi,4).trace()
    assert 0<TT<=q1 and q0<=q1
    def entropy(g):
        ans=[F(0),F(0)]
        for i,j in np.ndindex(g.shape):
            if g[i,j]:
                a,b=logq(g[i,j])
                r=(mu[i]*nu[j] if g is f else mu[i]*mu[j])*g[i,j]
                ans[0]+=a*r
                ans[1]+=b*r
        return ans
    I=entropy(L); J=entropy(f)
    assert I[0]<=J[1]
    # Avoid comparing interval bounds at ties by direct test of rank-one tables.
    rank_one=all(x==1 for x in L.flat)
    if rank_one:
        assert TT==1
    elif set(L.flat)=={F(0),F(2)} and set(f.flat)=={F(0),F(2)}:
        # Two equiprobable disjoint classes, so I=J=log(2) exactly.
        assert TT==F(1,2) and q0<=TT<=q1 and np.all(nu==F(1,2))
    else:
        assert logq(q0)[0]>=max(-2*I[0],I[1]-2*J[0])
    assert 3*logq(TT)[0]>=2*logq(F(8,9))[1]-8-4*J[0]
    o=np.array([[sum(min(v,w)*m for v,w,m in zip(r,s,mu,strict=True))
                 for s in L] for r in L],dtype=object)
    assert sum((o**2*mu[:,None]*mu[None,:]).flat)<=TT
    tests=0
    for B in set(f.flat)|{F(1),F(1,11),F(1,2),F(3,5),F(7,5),F(3)}:
        if not B: continue
        g=np.minimum(f,B)
        Lb=(g*nu)@g.T
        assert (Lb<=B*o).all()
        ans=Lb*mu[:,None]*mu[None,:]
        mass=sum(ans.flat)
        H=sum((Lb*ans).flat)
        assert H<=B*B*TT
        assert TT**3*B**4>=F(8,9)**2*mass**6
        assert sum((g*mu[:,None]*nu).flat)**2<=mass
        tests+=1
    return tests,interval(TT,TT),interval(q0,q1)

def examples():
    tests=0
    cases=0
    sample=[]
    for vec in product(range(3),repeat=6):
        mat=np.array(vec,dtype=int).reshape((3,2))
        if min(mat.sum(0))==0 or min(mat.sum(1))==0: continue
        r,t,Q=shadow(mat)
        tests+=r
        cases+=1
    for m in ([3,1,2,1,4,2,2,1,1],[1,0,4,2,3,6,5,1,7],[7,0,1,0,10,3,1,0,5]):
        r,t,Q=shadow(np.array(m,dtype=int).reshape((3,3)))
        tests+=r
        cases+=1
        sample.append({'weights':m,'T':t,'Q':Q})
    return dict(scale=SCALE,examples=sample,count=cases,cut_checks=tests)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions required')
    out={'tables':examples(),'curves':[curve(q,d) for q,d in
          [(11,2),(17,2),(31,4),(59,6),(131,8),(263,10)]]}
    print(json.dumps(out,sort_keys=True))
