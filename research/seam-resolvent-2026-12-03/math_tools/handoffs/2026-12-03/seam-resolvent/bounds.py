"""Geometric cut, small-coupling seed and exact spectral controls."""
from fractions import Fraction as Q
from math import prod, comb
from itertools import combinations
import json

def layout(L):
    V=L**3
    def edge(x,t,d=0):
        if d and t in (0,3):return None
        return 9*x+(0 if t==0 else (1+d if t==1 else 5+d))
    def move(x,i):
        s=L**(i-1)
        return x+s*(1-L if x//s%L==L-1 else 1)
    # groups: outer temporal, inner spatial, middle temporal
    g=[0,2,1,1,1,0,1,1,1]
    diff=[0]*(9*V+1)
    touched=[0]*(9*V)
    census=[[0,0,0] for _ in range(9*V)]
    faces=0
    def add(z):
        nonlocal faces
        faces+=1
        v=[j for j in z if j is not None]
        assert len(set(v))==len(v)
        diff[min(v)+1]+=1
        diff[max(v)+1]-=1
        for i in v:
            touched[i]+=1
            for j in v:
                if i!=j:census[i][g[j%9]]+=1
    for x in range(V):
        for t in range(3):
            for i in range(1,4):
                add([edge(x,t),edge(x,t+1,i),edge(move(x,i),t),edge(x,t,i)])
        for t in (1,2):
            for i,j in combinations(range(1,4),2):
                add([edge(x,t,i),edge(move(x,i),t,j),edge(move(x,j),t,i),edge(x,t,j)])
    assert faces==15*V and set(touched)=={6}
    A=[[6,6,0],[2,13,2],[0,12,6]]
    assert all(row==A[g[i%9]] for i,row in enumerate(census))
    weight=[3,5,6]
    coeff=max(Q(sum(a*b for a,b in zip(row,weight)),w) for w,row in zip(weight,A))
    assert coeff==Q(83,5)
    cut=u=0
    for d in diff:
        u+=d
        cut=max(u,cut)
    assert u==0 and cut<=14*(L*L+L+1)+36
    return dict(L=L,sites=V,free=9*V,faces=faces,cross=cut,coefficient=str(coeff),matrix=A)

def strong(b):
    V=12**3
    r=Q(83,5)*b
    assert 0<r<1
    t=b/4
    u=V*(Q(3,128)*b**4+45*t**4/(1-(6*t)**2))
    assert 0<u<1
    thermal=2*(u/(1-u))**6
    direction=r*r/(1-r*r)
    d=V*b*b*(3+15*(3*b/2)**2)/2048
    path=(1+r)*d/(2*(1-r))
    assert thermal+path<Q('0.0611654072')
    return dict(beta=str(b),square_norm_bound=str(r**2),resolvent_relative=str(direction),
                flat_log_upper=str(u),true_loss_upper=float(thermal),D_upper=str(d),
                path_upper=str(path),joint=float(thermal+path),
                slack=float(Q('0.0611654072')-thermal-path))
def control():
    out={}
    # Two positive contraction realizations with 4 matched nonconstant moments.
    for i in [3,9,24]:
        x=[Q(j,5) for j in range(5)]+[1-Q(1,10**i)]
        a=[1/prod(t-s for s in x if s!=t) for t in x]
        z=sum(t for t in a if t>0)
        dist=[[max(0,s*t)/z for t in a] for s in (1,-1)]
        def E(d,f):return sum(w*f(t) for w,t in zip(d,x))
        for j in range(5):
            assert E(dist[0],lambda t:t**j)==E(dist[1],lambda t:t**j)
        values=[E(d,lambda t:t/(1-t)) for d in dist]
        kill=[E(d,lambda t:t/(1+Q(1,2048)-t)) for d in dist]
        assert max(kill)<2048 and min(values)<=4
        out[str(i)]=dict(full=[float(t) for t in values],regularized=[float(t) for t in kill])
    return out

def chebyshev(k,lam):
    a,b=Q(1),1+2*lam
    # Only the exact endpoint determines the uniform multiplicative loss.
    for _ in range(1,k):a,b=b,2*(1+2*lam)*b-a
    e=1/b
    return dict(k=k,epsilon=float(e),ratio=float((1+e)/(1-e)))

def main():
    g=[]
    for L,b in [(4,Q('2.299188')),(12,Q('2.299188')),(24,Q('2.510363'))]:
        t=layout(L)
        assert 324*t['free']<10**8
        t['beta']=str(b)
        # log(10)>2.30258 by a positive atanh series
        assert 2*sum(Q(9,11)**(2*k+1)/(2*k+1) for k in range(50))>Q('2.30258')
        t['direction_log10_upper']=int(4*b*(3+t['cross'])/Q('2.30258'))+9
        g.append(t)
    a=[strong(b) for b in (Q(1,24),Q(1,20),Q(1,19),Q(53,1000))]
    assert a[-1]['joint']<.057356
    print(json.dumps(dict(layout=g,strong=a,matched=control(),
                          relative=[chebyshev(k,Q(1,2048)) for k in [16,32,64,96,128]]),indent=2))
if __name__=='__main__':main()
