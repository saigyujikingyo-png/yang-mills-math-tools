"""Independent rational and numerical controls for relative midpoint coarsening."""
from fractions import Fraction as F
from itertools import combinations, product
from hashlib import sha256
from math import isqrt, ceil, sqrt, log10
from pathlib import Path
import json
import numpy as np
from scipy.special import ndtr
from scipy.stats import t as student

def schedule(L,beta,m=66):
    # R >= 2 sqrt(beta) + t, t²/2 >= 4 beta + log(8 M m).
    M=3*L**3
    beta=F(beta)
    j=(8*M*m).bit_length()
    t=1
    while F(t*t,2)<4*beta+F(7*j,10):
        t+=1
    # exp(7/10) > 2 by the first four terms
    assert 1+F(7,10)+F(49,200)+F(343,6000)>2
    R=t+isqrt(int(4*beta))+1
    k=isqrt(int(beta*M*m))+1
    assert k*k>=beta*M*m and (R-t)**2>=4*beta
    return dict(L=L,beta=str(beta),m=m,R=R,step='1/'+str(k),per_coordinate=2*R*k+2,
                dimension=4*M,log10_cells_ceiling=ceil(4*M*log10(2*R*k+2)),epsilon='1/'+str(m-2))

def det(A):
    a=A.copy()
    v=F(1)
    for k in range(len(a)):
        i=next((i for i in range(k,len(a)) if a[i,k]),None)
        if i is None:return F(0)
        if i!=k:a[[k,i]]=a[[i,k]];v=-v
        v*=a[k,k]
        for j in range(k+1,len(a)):
            a[j,:]-=(a[j,k]/a[k,k])*a[k,:]
    return v

def psd(A):
    assert (A.T==A).all()
    for k in range(1,len(A)+1):
        for s in combinations(range(len(A)),k):
            assert det(A[np.ix_(s,s)])>=0
    return 2**len(A)-1

def rational():
    # Conditional on hidden g, endpoints are iid with law A[g]/sum(A[g]).
    # g has prior proportional to sum(A[g])². Surds disappear in the affinities.
    counts=lagchecks=0
    for r in (1,3,7,15):
        h=np.array([[8*r,3*r,2*r],[8*r+1,3*r-1,2*r],
                    [r,9*r,3*r],[r+1,9*r,3*r-1],
                    [4*r,r,6*r],[4*r,r+1,6*r+1]],dtype=object)
        A=h*h*F(1)
        Z=A.T@A
        pi=Z.sum(1)
        D=np.diag(pi)
        Di=np.diag([1/t for t in pi])
        E=A.sum(1)[:,None]*A
        B=E.reshape(3,2,3).sum(1)
        W=np.diag(1/B.sum(1))
        P=Di@Z
        Q=Di@B.T@W@B
        R=W@B@Di@B.T
        assert all(i==1 for i in R.sum(1)) and (P@Q!=Q@P).any()
        # Hellinger between laws of g within a block given a pair x,y.
        eta=F(0)
        for j in range(0,len(A),2):
            pairs=[h[j:j+2,x]*h[j:j+2,y] for x,y in product(range(3),repeat=2)]
            gap=max(F(int((v@v)*(w@w)),int(v@w)**2)-1 for v,w in product(pairs,repeat=2))
            bad=A[j:j+2,:].T@A[j:j+2,:]
            if j==0:charge=gap*bad
            else:charge+=gap*bad
        eta=max(charge[x,y]/Z[x,y] for x,y in product(range(3),repeat=2) if x!=y)/2
        counts+=psd(D@(P-Q))+psd(eta*(D-Z)-D@(P-Q))
        I=np.eye(3,dtype=object)
        pn,qn,rn=I,I,I
        for n in range(1,17):
            if n%2==1:
                u=np.linalg.matrix_power(P,n//2)
                H=D@(pn@P-u@Q@u)
                lagchecks+=psd(H)+psd(eta*D@(pn-pn@P)-H)+psd(eta*D/n-H)
            pn=pn@P
            qn=qn@Q
            assert (D@qn==B.T@rn@W@B).all()
            rn=rn@R
            counts+=psd(eta**2*D-(1+eta)*D@(pn-qn)@(pn-qn))
        assert det((D@(pn-qn))[:2,:2])<0
    return dict(lag_principal_minors=lagchecks,indefinite_step16=4,noncommuting_models=4,steps_per_model=16,exact_principal_minors=counts)

def gaussian():
    # Independent 2-coordinate realization with nonconstant spherical prior.
    X=np.array([[1.,0.],[0.,1.],[-1.,0.],[0.,-1.]])
    alpha=np.array([1.,2.,3.,5.])
    beta=2.3
    Z=np.outer(alpha,alpha)*np.exp(beta*(X@X.T))
    Z/=Z.sum()
    pi=Z.sum(1)
    out=[]
    for k in (1,2,4,8):
        edge=np.r_[-np.inf,np.arange(-10*k,10*k+1)/k,np.inf]
        mu=np.sqrt(beta)*(X[:,None,:]+X[None,:,:])
        # Subtract in the nearer Gaussian tail.
        l=edge[:-1]-mu[...,None]
        h=edge[1:]-mu[...,None]
        cells=np.where(l>0,ndtr(-l)-ndtr(-h),ndtr(h)-ndtr(l))
        B=np.einsum('xy,xya,xyb->xab',Z,cells[:,:,0],cells[:,:,1]).reshape(len(X),-1)
        assert np.min(B)>0 and np.max(abs(B.sum(1)-pi))<1e-13
        Q=(B/B.sum(0))@B.T
        A=np.diag(pi)-Z
        from scipy.linalg import eigvalsh
        e=max(eigvalsh((Z-Q)[1:,1:],A[1:,1:]))
        eps=np.expm1(beta/k**2+8*np.exp(4*beta-(10-2*np.sqrt(beta))**2/2))/2
        assert 0<e<eps
        out.append(dict(width=1/k,relative_max=round(float(e),10),certified_formula_display=round(float(eps),10)))
    return out

def thermal():
    # The four-slice conditional diameter is certified against the target in rational arithmetic.
    out=[]
    for L,b in [(4,"2.299188"),(6,"2.510363"),(12,"2.299188")]:
        M=3*L**3
        beta=F(b)
        k=isqrt(int(2000*M*beta**2+3*beta))+1
        loss=2*M*beta**2/(k*k-3*beta)
        assert loss<=F(1,1000)
        assert F(94636,100000)/(1-F(1,1000))<F(947308,1000000)
        out.append(dict(L=L,beta=b,max_chord="1/"+str(k),negative_log_cap=str(loss)))
    # Integrated transfer with a nontrivial binary cut, no Wilson identification.
    T=np.array([[5,2,1],[2,7,2],[1,2,3]],dtype=object)
    assert psd(T)==7
    half=T@T@T
    total=(half*half).sum()
    joint=half*half*F(1,total)
    p=F(int(np.trace(half@half@half@half)),int(total)**2)
    incidence=np.array([[1,0],[1,0],[0,1]],dtype=object)
    small=incidence.T@joint@incidence
    # Tr((SS*)²) for a two by two table equals 1-2 det(S)².
    x,y=small[0,0]*small[1,1],small[0,1]*small[1,0]
    c=1-2*(x+y)
    assert c+4*min(x,y)>p or (p>c and (p-c)**2<16*x*y)
    assert x!=y and 0<p<1
    return dict(geometry=out,sufficient_binned_purity="0.947308",toy_purity=str(p),
                toy_coarse_display=round(float(c)+4*sqrt(x*y),10))

def stage265():
    f=Path(__file__).with_name('mixed_paired_spatial_clipped_probe_data')/'results.json'
    assert sha256(f.read_bytes()).hexdigest()=='862d8ee82ce8b1f67bfb7f16390ca0b9aa477326390031c29f18d21c1fe8ecd7'
    d=json.loads(f.read_text())
    roots=d['rows']
    assert len(roots)==len({x['root'] for x in roots})==24
    i=d['reference_order'].index('magnetic')
    j=d['lambdas'].index(.1)
    def up(x):
        return np.mean(x)+student.ppf(.975,len(x)-1)*np.std(x,ddof=1)/sqrt(len(x))
    a=up([r['fine']['mark'][i][d['marks'].index('A1')]/.1 for r in roots])
    budget=(1-sqrt(.94636))/3457
    ans=dict(per_chord=budget,roots=len(roots))
    for key,target in [('T4','upper95_T4'),('T4_cell_upper','upper95_cell_T4')]:
        t=up([r['fine']['tail'][i][j][d['tail_fields'].index(key)] for r in roots])
        h=(sqrt(a)+sqrt(t))**2/8
        assert abs(h-d['grids']['fine']['magnetic']['settings']['0.1'][target])<1e-13
        ans[key]=dict(upper=round(h,13),over_budget=round(h/budget,6))
    return ans

if __name__=='__main__':
    print(json.dumps(dict(designs=[schedule(L,b) for L,b in [(4,'2.299188'),(6,'2.510363'),(12,'2.299188')]],
                          exact=rational(),gaussian=gaussian(),archive=stage265(),thermal=thermal()),indent=2))
