"""Exact small controls and a massive Euclidean angular test. No data fitting."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json, math
import mpmath as mp
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
def geometry():
    n=0
    for Lx,Ly,Lz,Lt in product((4,6,8,10),(4,6,8),(4,6,8),(8,16,24)):
        for k in range(1,Lx):
            ll=[(x,y,(x+t)%2,t) for x,y,t in product((0,k),(0,2),(0,1))]
            used=set()
            for x in ll:
                for axis in (0,2,3):
                    for sign in (0,-1):
                        v=list(x)
                        v[axis]=(v[axis]+sign)%(Lx,Ly,Lz,Lt)[axis]
                        p=(axis,*v)
                        assert p not in used
                        used.add(p)
            n+=1
    return n
def thermal():
    assert Q(319,8)*72-1==2870 and Q(25,8)*2*72==450
    assert 450**2*(1+Q(2,2870)+Q(4,2870**2))<451**2
    hits=0
    for n,k,i in product(range(1,9),range(2,22),range(1,21)):
        x=Q(i,k)
        if x>=1:continue
        v=lambda j: x**j+x**(8*n-j)
        mu=(1-x)*(1-x**(8*n-1))
        assert (1+1/x)*mu<=v(-1)-v(1)
        assert v(n)-v(3*n)>=x**n*mu and v(2*n)>=x**(2*n)*mu
        assert v(0)>v(4*n) and v(2*n)*(v(n)-v(3*n))>0
        hits+=1
    return hits
def sparse():
    count=0
    for r in range(1,65):
        q=3*r
        phi=lambda j:(j%r)*(r-j%r)
        for j in range(q):
            assert phi(j-1)+phi(j+1)-2*phi(j)==2*(r*(j%r==0)-1)
            assert 0<=phi(j)<=r*r//4
            count+=1
    return count
def model(q,r):
    # Positive-time point shifted internally by 1/4, transverse difference of length 1.
    # Three Euclidean dimensions. Divide all correlations by a common exponential.
    with mp.workdps(60):
        th=2*mp.pi/q
        T=mp.cot(th)
        m=mp.mpf(2)
        d=mp.tan(th/2)
        def G(x):
            y=mp.sqrt(x*x+1)
            return mp.exp(-m*(x-T))/x-mp.exp(-m*(y-T))/y
        def pair(l,k):
            dt=T+(mp.cos(l*th)+mp.cos(k*th))/4
            dx=1+(mp.sin(k*th)-mp.sin(l*th))/4
            return G(mp.sqrt(dt**2+dx**2))
        D=[G(T+mp.cos(l*th)/2) for l in range(q)]
        C=[G(T+d+mp.cos(l*th)/2) for l in range(q)]
        err=max(abs(pair(l-1,l+1)-C[l]) for l in range(q))
        assert err<mp.mpf('1e-50')
        wrong=max(abs(pair(l,l)-C[l]) for l in range(q))/max(D)
        assert wrong>0
        A=[(D[l-1]+D[(l+1)%q])/2-pair(l-1,l+1) for l in range(q)]
        assert min(A)>0 and min(u-v for u,v in zip(D,C))>0
        e=sum(A)/sum(D)
        eta=sum(A[::r])/sum(D[::r])
        assert e>=eta/(r+(r*r//4)*eta)
        return dict(q=q,r=r,scaled=float(2*T*e),same_label_error=float(wrong),
                    tested=float(eta),crossed=True)
def data():
    with mp.workdps(60):
        t=mp.findroot(lambda t:t*mp.tan(t/2)-1,1.3)
        v=mp.findroot(lambda v:mp.sin(v)*mp.tan(3*v/2)-mp.mpf('0.2'),.3)
        vec=[mp.cos(v*(i-mp.mpf('1.5'))) for i in range(3)]
        for j in range(3):
            assert abs(mp.cos(v)*vec[j]+(mp.mpf('.2') if j==0 else 0)*vec[j]
                       -(vec[j-1]+vec[(j+1)%3])/2)<mp.mpf('1e-55')
        res=dict(analytic_n1=str(Q(1,451**2*2870**4)),sparse_constant=float(4/(5*mp.pi)),
                 stronger=float(t*t/(2*mp.pi)),root=float(t))
    res.update(bare=thermal(),geometry=geometry(),angle_nodes=sparse(),
               euclidean=[model(j*j,j) for j in (4,8,16,32)])
    return res
if __name__=="__main__":print(json.dumps(data(),indent=2))
