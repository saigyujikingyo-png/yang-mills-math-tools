"""Check one-link estimates, signed vertex duals and time prices with rational data."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial as fac,comb,isqrt,ceil
import json
from algebra import mv, dot, mul, sc, inv, psd, tr, add, gram, quad, det, eye
def I(j,r):
    t=(r/2)**j/fac(j)
    lo=t
    for i in range(1,62):
        t*=r*r/(4*i*(i+j)); lo+=t
    nxt=r*r/(4*62*(62+j))
    return lo,lo+t*nxt/(1-nxt)
def U(j,x):
    f,g=Q(1),2*x
    for i in range(j):f,g=g,2*x*g-f
    return f
def T(j,x):
    f,g=Q(1),x
    for i in range(j):f,g=g,2*x*g-f
    return f
def edges():
    cnt=0
    for r in map(Q,[0,1,3,6,12,18]):
        Z=[I(j,r) for j in range(25)]
        for j in (2,4,6,8,10):
            if r:
                upper=(Z[0][1]-Z[2*j+2][0])/(Z[0][0]-Z[2][1])
                assert upper<=1+r/2
                assert (j+1)*Z[j+1][1]/Z[1][0]<=(r/2)**j/fac(j)
            for m in range(-16,17):
                x=Q(m,16);assert U(j,x)**2==sum(U(2*l,x) for l in range(j+1))
                assert U(j,x)-1==2*sum(T(2*l,x) for l in range(1,1+j//2))
                assert abs(U(j,x))<=j+1
                cnt+=1
    return cnt
def vertices(d):
    return [[Q(0)]*(d-j)+[Q(comb(j,k)*(-1)**(j-k)) for k in range(j+1)] for j in range(d+1)]
def simplex(b):
    for k in range(1,len(b)+1):
        for ids in combinations(range(len(b)),k):
            a=[[b[i][j] for j in ids] for i in ids]
            if not det(a):continue
            r=mv(inv(a),[1]*k)
            if min(r)<0 or not sum(r):continue
            u=[Q()]*len(b)
            for i,w in zip(ids,r):u[i]=w/sum(r)
            if min(mv(b,u))>=quad(u,b):
                return u
    raise AssertionError('no certificate')
def sqrt_up(q,digits=13):
    h=10**digits
    k=isqrt(int(q*h*h))
    return Q(k+int(k*k<q*h*h),h)
def vertex_trial():
    d=3;n=d+1;ss=[Q(i,7) for i in range(1,7)]
    W=[[s**(2+2*i) for i in range(n)] for s in ss]
    G=[[(1+s)*c for c in w] for s,w in zip(ss,W)]
    A=mul(tr(W),W);E=mul(tr(W),G);J=mul(tr(G),G)
    v=vertices(d)
    c=mv(inv(E),[0]*d+[1]);assert mv(E,c)==[0]*d+[1]
    P=mul(E,mul(inv(J),tr(E)))
    assert psd(add(A,P,-1))
    h=[sqrt_up(quad(x,A)) for x in v]
    U0=[[x/y for x in r] for r,y in zip(v,h)]
    b=mul(U0,mul(P,tr(U0)));u=simplex(b);r=quad(u,b)
    assert min(mv(b,u))==r and r>0
    # Direction built before any given roots. The active-face certificate uses upper heights.
    w=mv(tr(U0),u)
    cf=mv(inv(J),mv(tr(E),w))
    assert quad(cf,J)==r
    ct=0
    for roots in product([Q(i,6) for i in range(7)],repeat=d):
        p=[Q(1)]; z=p[:]
        for t in roots:
            p=[a-t*y for a,y in zip([0]+p,p+[0])]
            z=[a*(1-t)+t*y for a,y in zip(z+[0],[0]+z)]
        assert mv(tr(v),z)==p and min(z)>=0 and sum(z)==1
        assert dot(p,mv(E,c))==1
        assert dot(p,mv(E,cf))>=r*dot(h,z) and dot(h,z)**2>=quad(p,A)
        ct+=1
    assert dot([0,1],[1,2])>0>dot([-1,1],[1,0]) and not dot([-Q(1,2),1],[2,1])
    assert dot([0,1],[2,1])==-dot([-1,1],[2,1])==1
    return dict(root_cases=ct,vertex_weights=list(map(str,u)),oriented_squared_lower=str(r),
                decimal=float(r),last_coordinate_lower=float(1/(len(ss)*quad(c,J))))
def prices():
    cnt=0
    for i in range(1,24):
        s=Q(i,24)
        for l in range(1,17):
            x=Q(l,8)
            if s*x*x>(1-s)**2:continue
            for b in range(1,8):
                assert 1/(1-s**b)<=1+1/(b*x)
                for r in [1,2,9]:
                    assert min(1,r*r*x*x)<=r*x
                    cnt+=1
    return cnt
def design(beta,n=3):
    k=n;C=Q(1);A0=Q(5,2);rho=Q(1,2870);N=Q(319,4);gamma=Q(1,36)
    lam=gamma**4*(1-rho**4)*rho**(4*n)/(2*A0**6)
    def ok(j):
        eps=(3*beta)**j/fac(j)
        return 4*k*eps**2<=1 and eps*8*C*k*A0*beta<=lam
    j=2
    while not ok(j):j+=2
    M=sqrt_up(N/2)/beta+C*(sqrt_up(1+3*beta)+Q(1,2))
    B2=2*A0**2/beta**2
    Y2=C**2*(1+sqrt_up(1+3*beta))**2
    eps=(3*beta)**j/fac(j)
    assert sum(Q(1,fac(i)) for i in range(9))+Q(10,9*fac(9)) < Q(87,32)
    ik2=Q(44,5)**2*Q(87,32)**ceil(12*beta)
    def report(t,p,up=False):
        u=t*10**p
        return str(ceil(u) if up else int(u))+"e-"+str(p)
    def at(r):
        return 2*A0**2*C**2*k*k*((3*beta)**r/fac(r))**2*ik2/lam
    space=lam/(32*beta**2*M*M)
    j2=j
    while at(j2)>=space:j2+=2
    assert j2>=j and at(j2)<space
    return dict(beta=str(beta),j=j,M_upper=str(M),space_lower=report(space,62),
                one_trial_lower=report(lam**2/(32*beta**4*M*M*B2),113),
                energy_lower=report(lam/(32*beta**2*(M*M+Y2*9)),63),
                net_upper=report(at(j),55,True),net_below_total_at=j2,
                net_upper_at_j2=report(at(j2),72,True))
if __name__=='__main__':
    assert __debug__
    print(json.dumps(dict(one_link=edges(),joint_cone=prices(),vertices=vertex_trial(),
        basic_h1_times_123=[design(Q(x,10**6)) for x in (2000000,2299188,2510363,3000000)]),sort_keys=True,indent=2))
