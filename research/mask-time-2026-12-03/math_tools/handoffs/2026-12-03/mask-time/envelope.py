"""Exact rational containment conditional on a separate retrospective working event.
No assertion of equilibrium, iid Gaussian chain means, or certified simulation round-off.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb,isqrt
from functools import lru_cache
import json
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.linalg import eigvalsh
from audit import frames

N=80
T=Q(93,25)
R2=Q(429,40)
BETA=Q('2.299188')
A=[i*(3+6*BETA) for i in [4,8,8]]
AMP=[A[i]*A[j] for i in range(3) for j in range(i,3)]
EPS=Q('.43')**27+Q('.43')**28
NUM=Q(1,10**9)
RHO=Q(7,200)
GAMMA=Q('0.99938')
RODD=Q(1,10)
ODD=Q('0.051')
FM=Q(1,10**8)
ZERO=(Q(0),Q(0))
COUNT=0


def up(x,digits=15):
    u=10**digits
    return Q(-((-x*u)//1),u)


def sqrt_hi(q):
    assert q>=0
    return Q(isqrt((q.numerator*10**40)//q.denominator)+1,10**20)


def tails():
    # Absolute t79 tail and F(3,77) Hotelling tail via incomplete beta integrals.
    pi=Q(333,106)
    x=79/(79+T*T)
    bt=pi*comb(78,39)/4**39
    tprob=sqrt_hi(x**79/(1-x))/(Q(79,2)*bt)
    x=79/(79+R2)
    bh=pi*comb(76,38)/4**38/78
    fprob=sqrt_hi(x**77*(1-x*Q(77,79)))/(Q(77,2)*bh)
    assert tprob*36<Q('.015') and fprob<Q('.020')
    return [float(up(36*tprob)),float(up(fprob))]


def mean(v):return sum(v,Q(0))/len(v)


def chain(v):
    return [mean(list(map(Q.from_float,map(float,r)))) for r in v]


def diff(a,b):
    return [u-v for u,v in zip(a,b)]


def cov(a,b):
    x,y=mean(a),mean(b)
    return sum((u-x)*(v-y) for u,v in zip(a,b))/(N*(N-1))


def interval(v,pad):
    assert len(v)==N
    m=mean(v)
    r=T*sqrt_hi(cov(v,v))+pad*EPS+NUM
    return -up(r-m,12),up(r+m,12)


def mat(a):
    p,q,r,s,t,u=a
    return [[p,q,r],[q,s,t],[r,t,u]]


def lin(*pairs):
    def single(i,j):
        return (sum(min(c*x for x in m[i][j]) for c,m in pairs),
                sum(max(c*x for x in m[i][j]) for c,m in pairs))
    return [[single(i,j) for j in range(3)] for i in range(3)]


def worst(M):
    # Minimize each quadratic form using just the signs of its vector.
    # There are 2^(n-1) matrices, including duplicate off-diagonal choices.
    n=len(M)
    for rest in product((-1,1),repeat=n-1):
        s=(1,)+rest
        yield [[M[i][j][int(s[i]!=s[j])] for j in range(n)] for i in range(n)]


def pd(A):
    global COUNT
    COUNT+=1
    a=[r.copy() for r in A]
    for i in range(len(a)):
        d=a[i][i]
        assert d>0,('nonpositive pivot',float(d),i)
        for j in range(i+1,len(a)):
            for k in range(i+1,len(a)):
                a[j][k]-=a[j][i]*a[i][k]/d


def verify(M):
    for m in worst(M):pd(m)


def data():
    x=frames('validation')
    t=frames('tangent')
    @lru_cache(None)
    def read(i):return chain(x[:,:,i])
    def group(i,amps):
        return mat([interval(read(i+k),p) for k,p in enumerate(amps)])
    G=group(6,[16*a for a in AMP])
    H=group(72,[Q(90)]*6)
    U=group(54,[8*a for a in AMP])
    Delta=group(60,AMP)
    # Cutoff on the whole shared-coin correction includes the direction bias term.
    coin=group(18,[20*a for a in AMP])
    L=mat([ZERO]*3+[interval(diff(chain(t[:,:,3+i]),chain(t[:,:,i])),Q(256))
                   for i in range(3)])
    b=[interval(diff(read(66+i),read(60+i)),5*AMP[i]) for i in range(3)]
    js=[read(3+i) for i in range(3)]
    C=[[cov(a,d) for d in js] for a in js]
    j=[(mean(v)-pad,mean(v)+pad) for v,a in zip(js,A)
        for pad in [EPS*8*(6+Q(4,64))*4*a+NUM]]
    return G,H,U,Delta,coin,L,b,j,C


def extend(K,b):
    return [row+[z] for row,z in zip(K,b)]+[b+[b[0]]]


def residual(low,high,j,C,cap):
    """Bound the population residual after time elimination.
    Upper cost uses a fixed vector with last coefficient 1. Range of j includes
    rotation of that vector by an unknown population Schur projection.
    """
    w=[Q(-107,100),Q(-123,1000),Q(1)]
    L=[]
    for A in worst(low):
        # A can have a fourth coordinate for the optional one-word correction.
        u=np.array(A,float)
        L.append(1/np.linalg.inv(u)[2,2])
    r=Q(int(min(L)*100000)-1,100000)
    assert r>0
    test=[z.copy() for z in low]
    test[2][2]=tuple(x-r for x in low[2][2])
    verify(test)
    hi=sum(max(x*w[i]*w[k] for x in high[i][k]) for i,k in product(range(3),repeat=2))
    assert hi>=r
    v=sum(w[i]*w[k]*C[i][k] for i,k in product(range(3),repeat=2))
    move=sqrt_hi((hi-r)*Q(str(cap)))
    radius=sqrt_hi(R2*v)+move
    l=sum(min(x*y for x in row) for row,y in zip(j,w))-radius
    u=sum(max(x*y for x in row) for row,y in zip(j,w))+radius
    assert l<0<u
    return dict(orthogonal_squared_cost=[float(r),float(up(hi,9))],
                orthogonal_response=[float(-up(-l,12)),float(up(u,12))])


def bound(K,j,C):
    """Fit a scalar multiplier numerically, then prove the rounded block PD over Q."""
    n=len(K)
    v=j+[ZERO]*(n-3)
    row=[a+[b] for a,b in zip(K,v)]+[v+[ZERO]]
    P=np.zeros((n,n))
    P[:3,:3]=np.array(C,float)/float(FM)
    samples=np.array(list(worst(row)),float)
    A=samples[:,:n,:n]
    m=samples[:,:n,-1]
    lower=max(eigvalsh(P,a)[-1] for a in A)
    def obj(l):
        X=A-P/l
        val=np.linalg.solve(X,m[:,:,None])[:,:,0]
        return float(l*R2)+np.max(np.sum(m*val,axis=1))/float(FM)
    res=minimize_scalar(obj,bounds=(lower*(1+1e-7),lower*5),method='bounded')
    lam=Q(round(res.x*10**5),10**5)
    # Intentionally include an outward guard, then independently check the claim.
    U=Q(int(obj(float(lam))*10**5)+2,10**5)
    a=lam*FM
    M=[r.copy() for r in row]
    for i in range(3):
        for k in range(3):
            M[i][k]=tuple(q-C[i][k]/a for q in M[i][k])
    M[-1][-1]=(FM*(U-lam*R2),)*2
    verify(M)
    return dict(lambda_e8=float(lam),full_upper=float(U*FM),half_upper=float(U*FM/2),
                sign_corners=2**n)


def report():
    global COUNT
    COUNT=0
    tail=tails()
    G,H,Y,D,M,L,b,j,C=data()
    assert GAMMA**2 < 1-RHO**2 and ODD*(1+Q(994,1000))>RODD
    assert Q(994,1000)**2<1-RODD**2
    verify(G)
    for k in [-2,2]:verify(lin((RHO,G),(k,H)))
    verify(lin((RODD,G),(-1-RODD,D)))
    pd(C)
    # p-floor .240290728 gives (1/p-1)<3.162 and 2.5*(1/p-1)<8.
    assert (1/Q('.240290728')-1)*Q(5,2)<8
    assert 1/Q('.240290728')<5
    assert 1-(1-Q('.24'))**2>Q('.42') and 128*(1/Q('.42')-1)<256
    A=lin((GAMMA,G))
    O=lin((1,G),(-1-ODD,D))
    cases={'unmasked':A,'shared':lin((1,A),(1,M)),
           'whole_wall':lin((1,A),(1,L)),'joint':lin((1,A),(1,Y)),
           'hybrid':extend(lin((1,A),(1,Y)),b),
           'even_whole_wall':lin((1,O),(1,L)),'even_joint':lin((1,O),(1,Y)),
           'even_hybrid':extend(lin((1,O),(1,Y)),b)}
    caps={k:bound(v,j,C) for k,v in cases.items()}
    for k,m in cases.items():
        high=lin((1,G),(-1,D)) if k.startswith('even_') else G
        if k!='unmasked':high=lin((1,high),(1,M if k=='shared' else Y))
        caps[k].update(residual(m,high,j,C,caps[k]['full_upper']))
    def box(m):return [[[float(a),float(b)] for a,b in r] for r in m]
    q=1/GAMMA-1
    e=(1-GAMMA)**2/(2*GAMMA)
    # The ellipsoid itself still includes the zero response.
    m=[(a+b)/2 for a,b in j]
    pd([r+[v] for r,v in zip(C,m)]+[m+[R2]])
    return dict(tail_ceiling=tail,chain_scalars=36,student=float(T),hotelling=float(R2),
        estimated_joint_risk_upper=float(up(sum(map(lambda a:Q(str(a)),tail))+Q('.015'))),
        zero_response_in_ellipsoid=True,rho=float(RHO),gamma=float(GAMMA),
        relative_gain_vs_center=float(up(q)),relative_gain_vs_radius_one=float(up(e)),
        projected_rho=float(RODD),projected_subtraction=float(ODD),
        G=box(G),H=box(H),union=box(Y),delta=box(D),coin=box(M),pair_floor=box(L),
        beta_mask=[[float(x) for x in r] for r in b],mean_j=list(map(float,m)),covariance=np.array(C,float).tolist(),
        caps=caps,exact_pd_checks=COUNT)


if __name__=='__main__':
    print(json.dumps(report(),indent=2,allow_nan=False))
