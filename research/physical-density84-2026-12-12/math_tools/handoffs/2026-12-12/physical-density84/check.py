"""Finite checks for the rectangular Wilson density bounds and their limitations.
Only numpy and the Python standard library. All random tables have fixed seeds.
No network, disk writes, fitting of lattice data or formal proof claims.
"""
from fractions import Fraction as F
from itertools import product, combinations, permutations
from math import log, ceil, pi, exp, sinh
import numpy as np


def mm(a,b):
    return [[sum(x*y for x,y in zip(u,v)) for v in zip(*b)] for u in a]


def mpow(a,n):
    b=[[F(i==j) for j in range(len(a))] for i in range(len(a))]
    while n:
        if n&1:b=mm(b,a)
        n//=2
        if n:a=mm(a,a)
    return b


def det(a):
    n=len(a)
    if n==1:return a[0][0]
    return sum((-1)**i*a[0][i]*det([r[:i]+r[i+1:] for r in a[1:]]) for i in range(n))


def four_state():
    a,g,w=F(1,2),F(1,5),F(100)
    v=[w,1,1,w]
    P0=[[1-a/w,a/w,0,0],[a,1-a-g,g,0],[0,g,1-a-g,a],[0,0,a/w,1-a/w]]
    e=F(1,10**6)
    P=[[(1-e)*x+e*z/sum(v) for x,z in zip(r,v)] for r in P0]
    J=[[u*x for x in r] for u,r in zip(v,P)]
    assert J==list(map(list,zip(*J)))
    assert min(det([r[:k] for r in J[:k]]) for k in range(1,5))>0
    assert min(min(r) for r in P)>0 and all(sum(r)==1 for r in P)
    def tr(a):return sum(a[i][i] for i in range(len(a)))
    V=mpow(P,11)
    U=mm(V,P)
    N=[[P[i][j]*V[j][i]/U[i][i] for j in range(4)] for i in range(4)]
    assert all(sum(r)==1 for r in N) and tr(N)>tr(P)
    gap=tr(mm(P,P))-tr(mm(N,N))
    assert F(45,1000)<gap<F(46,1000)
    print('four-state  Tr(P^2)-Tr(N^2) =',float(gap),'[exact comparison]')


def unbounded_ratio():
    # Group reduction is not used on these small instances.
    for r in (2,3,5):
        m=r*r
        W=1e10
        q=4*ceil(log(W)**2)
        eta=W**(-.5)
        a=.5-eta
        n=r*(1+m)
        v=np.ones(n)
        v[:r]=W
        P=np.zeros((n,n))
        P[:r,:r]=(1-m*a/W)*np.eye(r)
        for i in range(m):
            I=slice(r*(1+i),r*(2+i))
            P[I,:r]=a*np.eye(r)
            P[:r,I]=a/W*np.eye(r)
            P[I,I]=eta*np.eye(r)+.5/r
        P=(1-W**(-2))*P+W**(-2)*(v/v.sum())[None,:]
        T=P*np.sqrt(v[:,None]/v[None,:])
        assert np.linalg.eigvalsh(T).min()>0 and P.min()>0
        assert np.allclose(P.sum(1),1)
        M=T*np.linalg.matrix_power(T,q-1)
        N=M/M.sum(1,keepdims=True)
        c=.75/r
        target=r+m/(4*r)*(1+(r-1)*(c/(.25+c))**2)
        assert abs(np.trace(N@N)-target)<.003
    print('large/small states:',3,'finite matrices')


def wilson_transfer(beta):
    # Two spatial links in one row parallel to the y-axis, two periodic x links.
    # Spatial 2 by 1 torus Z2 with both x-periodic plaquettes kept.
    U=np.array(list(product((-1.,1.),repeat=4)))
    H=np.array(list(product((-1.,1.),repeat=2)))
    M=np.exp(-beta*(1-U[:,2]*U[:,3]))
    # Each of the two x links touches both temporal links, y loops touch one twice.
    gauges=np.column_stack([H[:,0]*H[:,1],H[:,0]*H[:,1],np.ones((4,2))])
    dot=np.einsum('ia,ja,ga->ijg',U,U,gauges)
    A=np.exp(beta*(dot-4))*M[:,None,None]*M[None,:,None]/(len(U)*len(H))
    T=A.sum(2)
    top=np.linalg.eigvalsh(T)[-1]
    assert np.max(np.abs(T-T.T))<2e-15
    return A/top


def lp(a,p):
    return np.sum(np.linalg.svd(a,compute_uv=False)**p)


def tilts():
    rng=np.random.default_rng(420831)
    n=0
    for beta in (.09,.57,2.299188):
        W=wilson_transfer(beta)
        T=W.sum(2)
        for p,q in product((8,10,14,32,80),repeat=2):
            r=q//4*2
            th=(1/r-1/q)/(1/r-1/p) if p>q else 1.
            assert 0.5<=th<=1
            for amp in (0,.2,.85):
                # Arbitrary insertions before Gauss integration, no symmetry assumed.
                f=amp*rng.normal(size=W.shape)
                A=(W*np.exp(th*f)).sum(2)
                B=(W*np.exp(f)).sum(2)
                assert log(lp(A,q))/q<=(1-th)*log(lp(T,r))/r+th*log(lp(B,p))/p+3e-12
                # Nonzero tilt of the short circle is chosen as its Gibbs optimizer
                # for this inserted observable. The marginal dual test is exact.
                Ap=(W*f*np.exp(th*f)).sum(2)
                G=A@A.T
                d=np.trace(np.linalg.matrix_power(G,q//2-1)@A@Ap.T)/lp(A,q)
                D=q*th*d-log(lp(A,q)/lp(T,q))
                bound=(p/q)*(D+0.)+log(lp(T,p)) if p<=q else (2*p/q)*(D+4*log(lp(T,r))+log(lp(T,p)))
                assert D>=-2e-10 and p*d-log(lp(B,p)/lp(T,p))<=bound+1e-9
                n+=1
    print('alternating Wilson arc and tilted entropy tests:',n)


def entropy(p,axes):
    q=p.sum(axis=tuple(i for i in range(p.ndim) if i not in axes))
    return -(q*np.log(q)).sum()


def colored_conditions():
    rng=np.random.default_rng(94891)
    # a group of three intervals, local variables U_i, G_i, T_i.
    n=0
    for _ in range(90):
        weight=rng.lognormal(0,1.5,(2,)*6)
        weight/=weight.sum()
        ref=weight[(...,)+(None,)*3]
        for j in range(3):
            loc=rng.uniform(.002,.998,(2,2))
            dims=[1]*9
            dims[j]=dims[3+j]=dims[6+j]=2
            ref=ref*np.stack([loc,1-loc],axis=-1).reshape(dims)
        assert abs(ref.sum()-1)<2e-14
        nu=ref*rng.lognormal(0,1,ref.shape)
        nu/=nu.sum()
        kl=np.sum(nu*np.log(nu/ref))
        def h(us,g):return entropy(nu,us+g)-entropy(nu,g)
        a=sum(h([6+i],[i]) for i in range(3))-h([6,7,8],[0,1,2])
        b=sum(h([6+i],[i])-h([6+i],[i,i+3]) for i in range(3))
        assert a<=kl+b+2e-12
        n+=1
    # The joint version is needed even if only one parity bias is inserted.
    for r in range(2,10):
        p=(1+.6*np.array([(-1)**sum(s) for s in product((0,1),repeat=r)]))/2**r
        p=p.reshape((2,)*r)
        d=r*log(2)-entropy(p,list(range(r)))
        total=sum(entropy(p,[i])+entropy(p,[j for j in range(r) if j!=i])
                  -entropy(p,list(range(r))) for i in range(r))
        assert abs(total-r*d)<3e-13 and d>.19
    print('joint conditional entropy tests:',n,'parity amplification examples:',8)


def polymer_test():
    # Exhaust the signed sum in two orders. Long labels conflict by adjacent
    # sites, the short factor at a site sees up to three of its neighbours.
    rng=np.random.default_rng(19345)
    count=0
    for n in range(2,8):
        vertices=list(range(n))
        for _ in range(5):
            z=[F(int(k),10**4) for k in rng.integers(-11,12,size=n)]
            short=[F(int(k),17) for k in rng.integers(-5,9,size=n)]
            sets=[frozenset(i for i in vertices if abs(i-a)<=1) for a in vertices]
            def prod(ls):
                v=F(1)
                for l in ls:v*=l
                return v
            def weight(c):
                return (prod(z[i] for i in c)
                         /prod(1+short[j] for j,S in enumerate(sets) if S&c))
            def adjacent(i,j):
                return abs(i-j)<=1 or any({i,j}<=s for s in sets)
            direct=F(0)
            poly=[]
            for m in range(n+1):
                for a in combinations(vertices,m):
                    if any(y-x==1 for x,y in zip(a,a[1:])):continue
                    c=set(a)
                    direct+=weight(c)
                    if not a:continue
                    if all(adjacent(x,y) for x,y in zip(a,a[1:])):
                        poly.append(c)
            def total(p):
                if not p:return F(1)
                c=p[-1]
                q=[s for s in p[:-1] if not any(adjacent(i,j) for i in s for j in c)]
                return total(p[:-1])+weight(c)*total(q)
            assert 0<total(poly)==direct
            assert abs(log(float(direct)))<=2*sum(abs(float(weight(c)))*exp(len(c)) for c in poly)
            count+=1
    print('rational signed small/long expansions:',count)


def four_axis():
    n=0
    # Trapezoid quadrature in log u on (0, infinity); independent of Fock sum.
    du=.035
    us=np.exp(np.arange(-10,18,du))
    def theta(l):
        w=2*pi*(np.arange(800)+.5)/l
        val=2*np.exp(-np.outer(us,w*w)).sum(1)/l
        small=us<.02
        val[small]=(1-2*np.exp(-l*l/(4*us[small])))/np.sqrt(4*pi*us[small])
        return val
    inf=1/np.sqrt(4*pi*us)
    for sides in [(1.8,2.1,2.5,2.8),(1.7,2.,3.45,4.2)]:
        vals=[theta(l) for l in sides]
        for i,t in enumerate(sides):
            other=[j for j in range(4) if j!=i]
            # cancellation at small u done before summing
            difference=du*.5*np.prod(sides)*np.sum((inf-vals[i])*np.prod([vals[j] for j in other],axis=0))
            w=[2*pi*(np.arange(26)+.5)/sides[j] for j in other]
            squares=sum(x*x for x in np.ix_(*w))
            E=np.sqrt(squares)
            S=8*np.log1p(np.exp(-t*E)).sum()
            H=S+8*np.sum(t*E*np.exp(-t*E)/(1+np.exp(-t*E)))
            assert abs(S-difference)<1e-9, (t,S,difference)
            assert S<=H<=2*np.prod([1/sinh(pi*t/(2*3**.5*sides[j])) for j in other])
            n+=1
    print('symmetric four-axis heat integral against discrete spectrum:',n)


if __name__=='__main__':
    four_state()
    unbounded_ratio()
    tilts()
    colored_conditions()
    polymer_test()
    four_axis()
