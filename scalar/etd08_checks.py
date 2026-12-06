"""ETD08 finite controls. Exact GF2/quaternion rational tests where specified;
Bessel, matrix and entropy diagnostics are floating, not interval certification.
No weak-coupling Wilson production simulation or continuum proof.
"""
import itertools as it, math, random
from fractions import Fraction as F
import numpy as np
from scipy.special import ive
from scipy.integrate import quad


def qmul(a,b):
    w,x,y,z=a; s,i,j,k=b
    return (w*s-x*i-y*j-z*k,w*i+x*s+y*k-z*j,w*j-x*k+y*s+z*i,w*k+x*j-y*i+z*s)
def qinv(a):return (a[0],-a[1],-a[2],-a[3])
def qm(a,s):return tuple(s*x for x in a)
I=(1,0,0,0); A=(0,1,0,0)
Q8=[tuple(s if i==j else 0 for i in range(4)) for j in range(4) for s in (-1,1)]

def c1():
    n=0; worst=0.
    for r in np.geomspace(.001,1000,120):
        ks=ive(np.arange(1,256),r)/ive(1,r)
        assert np.all(ks[1:]<=r/(1+r)+1e-13)
        assert np.all(np.diff(ks)<=1e-13)
        # Parseval of translated normalized vMF; truncated sum is <= cap upper.
        assert np.dot(np.arange(1,256)**2,ks**2)<=6*math.pi*math.exp(.5)*(1+r)**1.5
        for L in (2,4,16,64,256):
            val=np.dot(np.arange(2,256)**2,ks[1:]**L)
            bd=6*math.pi*math.exp(.5)*(1+r)**1.5*(r/(1+r))**(L-2)
            assert val<=bd+1e-12; n+=1
    # actual 4D winding loops: no elementary plaquette contains two chosen links
    for N in [(2,2,2,2),(3,2,3,4),(4,4,3,5)]:
        sites=list(it.product(*(range(s) for s in N)))
        def plus(x,i):y=list(x);y[i]=(y[i]+1)%N[i];return tuple(y)
        chosen={(x,3) for x in sites if x[:3]==(0,0,0)}
        assert len(chosen)==N[3]
        for x in sites:
            for i,j in it.combinations(range(4),2):
                p={(x,i),(plus(x,i),j),(plus(x,j),i),(x,j)}
                assert len(p&chosen)<=1
    print('R1 Bessel/convolution floating bounds',n,'actual 4D incidence geometries',3)


def so4(rng):
    q,r=np.linalg.qr(rng.normal(size=(4,4)));q=q@np.diag(np.sign(np.diag(r)));q[:,-1]*=np.linalg.det(q);return q

def c2():
    rng=np.random.default_rng(802);n=0;err=0.
    for L in (2,3,5,8):
      for _ in range(64):
        R=[so4(rng) for j in range(L)];tau=[-1]+[1]*(L-1);H=np.eye(4)
        for v in R:H=H@v
        ts=[]
        for j in range(4):
            O=[so4(rng) for k in range(L)];S=[O[k].T@R[k]@O[(k+1)%L] for k in range(L)]
            en=sum(np.linalg.norm(v-t*r,'fro')**2 for v,r,t in zip(S,R,tau))
            assert en+1e-11>=np.trace(H)**2/L
            ts.append(S)
        M=np.mean(ts,axis=0);cost=sum(np.linalg.norm(v-t*r,2) for v,r,t in zip(M,R,tau));bd=np.trace(H)**2/(8*L)
        assert cost+1e-11>=bd;n+=1
    print('R2 mixed orthogonal cycle lower bounds',n,'floating')


def c3():
    # Exact finite two-point analog of conditional Haar-density sandwich.
    # q(H|X,Y) depends arbitrarily on frozen X,Y; f(X,H) Haar-odd.
    rng=random.Random(803);n=0
    for _ in range(256):
        pxy=[F(rng.randint(1,20)) for i in range(6)];z=sum(pxy);pxy=[x/z for x in pxy]
        eps=F(1,5);rho=[F(rng.randint(-2,2),10) for _ in pxy];f=[F(rng.randint(-20,20),7) for i in range(3)]
        py=[sum(pxy[2*x+y] for x in range(3)) for y in (0,1)]
        mean=[sum(pxy[2*x+y]*rho[2*x+y]*f[x] for x in range(3))/py[y] for y in (0,1)]
        sq=sum(pxy[2*x+y]*f[x]**2 for x in range(3) for y in (0,1))
        assert sum(py[y]*mean[y]**2 for y in (0,1))<=eps**2/(1-eps)*sq;n+=1
    print('R3 exact source-relative conditional erasure analogs',n)


def c4():
    # 2 longitudinal chains of length 2, all raw transverse edges I.
    a=(F(3,5),F(4,5),0,0)
    chains0=[[I,I],[I,I]];chains1=[[a,qinv(a)],[I,I]]
    for ch in [chains0,chains1]:assert [qmul(*a) for a in ch]==[I,I]
    detour0=qmul(chains0[0][0],chains0[1][1]);detour1=qmul(chains1[0][0],chains1[1][1]);assert detour0[0]==1 and detour1[0]==F(3,5)
    # Dressed transverse link at z=1, between chains, transforms to A.
    assert qmul(chains1[0][0],qinv(chains1[1][0]))==a
    assert qmul(chains1[0][0],qm(chains1[1][1],-1))[0]==-detour1[0]
    print('R4 exact quaternion raw-product insufficiency example passed')


def c5():
    # Cylinder of reoriented time 2 with 2x2x2 transverse torus, n=2.
    # Actual Q8-valued frozen SU2 variables. Internal direction3 variables
    # allowed two signs each around a frozen lift: exact rational subintegral.
    # This tests face assignment and gauge relocation, not the full Haar integral.
    N=(2,2,3,2); sites=list(it.product(*(range(n) for n in N)))
    def plus(x,i):y=list(x);y[i]=(y[i]+1)%N[i];return tuple(y)
    edges=[(x,i) for x in sites for i in range(4) if i!=2 or x[2]<2]
    P=[]
    for x in sites:
      for i,j in it.combinations(range(4),2):
        if (i==2 or j==2) and x[2]==2:continue
        es=[(x,i),(plus(x,i),j),(plus(x,j),i),(x,j)]
        assert all(e in edges for e in es)
        priv=[e for e in es if e[1]==3 and e[0][2]==1]
        if priv:assert all(e[0][3]==priv[0][0][3] for e in priv)
        # any face with dir3 belongs to exactly one longitudinal layer
        layer=x[3] if j==3 else None
        P.append((es,layer))
    priv=[e for e in edges if e[1]==3 and e[0][2]==1]
    assert len(priv)==8
    rng=random.Random(805);checks=0
    def energy(U,faces):
        out=0
        for es,_ in faces:
            q=qmul(qmul(U[es[0]],U[es[1]]),qmul(qinv(U[es[2]]),qinv(U[es[3]])))
            out+=q[0]
        return out
    for _ in range(12):
      base={e:rng.choice(Q8) for e in edges}
      for ss in it.product((0,1),repeat=2):
        U={e:qm(q,-1 if e[1]==3 and e[0][2]==2 and ss[e[0][3]] else 1) for e,q in base.items()}
        # compare relocation from ss to canonical single layer, difference even.
        target=(ss[0]^ss[1],0);diff=[a^b for a,b in zip(ss,target)];assert diff[0]==diff[1]
        # top center gauge transformation g(z)=(-1)^r_z, r0=0, r1=diff0
        def g(x):return -1 if x[2]==2 and x[3]==1 and diff[0] else 1
        Ug={e:qm(q,g(e[0])*g(plus(*e))) for e,q in U.items()}
        assert energy(U,P)==energy(Ug,P)
        for e in edges:
          if e[1]!=2 and e[0][2]==2:
            assert Ug[e]==qm(base[e],-1 if e[1]==3 and target[e[0][3]] else 1)
        # independent layer integrals vs full sum; base 2**action exact.
        fac=F(2)**energy(U,[p for p in P if p[1] is None])
        for j in range(2):
            ee=[e for e in priv if e[0][3]==j];ff=[p for p in P if p[1]==j]
            vv=F(0)
            for signs in it.product((-1,1),repeat=len(ee)):
                V=dict(U);V.update({e:qm(U[e],s) for e,s in zip(ee,signs)});vv+=F(2)**energy(V,ff)
            fac*=vv/(1<<len(ee))
        full=F(0)
        for signs in it.product((-1,1),repeat=len(priv)):
            V=dict(U);V.update({e:qm(U[e],s) for e,s in zip(priv,signs)});full+=F(2)**energy(V,P)
        assert fac==full/(1<<len(priv));checks+=1
    print('R5 exact actual-cylinder frozen Q8 face/gauge/layer-sign controls',checks)


def c6():
    rng=random.Random(806);E=[(0,1),(0,2),(1,2),(1,3),(2,3),(2,4),(3,4)];n=5
    def paths(x=0,seen=None,used=()):
      if seen is None:seen={x}
      if x==4:yield used;return
      for j,(a,b) in enumerate(E):
        if x==a:y=b
        elif x==b:y=a
        else:continue
        if y not in seen:yield from paths(y,seen|{y},used+(j,))
    ps=list(paths())
    def corr(v):
        Z=[F(0),F(0)]
        for s in it.product((-1,1),repeat=n-2):
            for k,t in enumerate((-1,1)):
                a=(1,*s,t);Z[k]+=math.prod(1+w*a[i]*a[j] for w,(i,j) in zip(v,E))
        return (Z[1]-Z[0])/sum(Z)
    for _ in range(256):
        v=[F(rng.randrange(-9,10),10) for _ in E];av=list(map(abs,v));x=corr(v);y=corr(av);w=sum(math.prod(av[i] for i in p) for p in ps)
        assert abs(x)<=y<=w
    print('R6 exact signed wired endpoint graph comparisons',256,'simple paths',len(ps))


def c7_c8_c10():
    rng=np.random.default_rng(807);n=6;count7=count8=count10=0;excess=0.
    for _ in range(512):
        W=rng.random((n,n));W=(W+W.T)/2;np.fill_diagonal(W,0)
        L=np.diag(W.sum(axis=1))-W;Q=np.eye(n)-L/(2*np.max(W.sum(axis=1)))
        assert np.linalg.eigvalsh(Q)[0]>=-1e-12
        B=rng.uniform(0,.999,size=(n,n));B=(B+B.T)/2;R=Q*B;k=1-R.sum(axis=1);kap=k.mean();gamma=1-np.linalg.eigvalsh(Q)[-2]
        d=1-np.linalg.eigvalsh(R)[-1]
        low=gamma*kap/(kap+(1+math.sqrt(gamma))**2);assert d+1e-12>=low;count7+=1
        m=3;Qm=np.linalg.matrix_power(Q,m);H=np.trace(Qm)
        eta=float(np.median(k));bad=k<eta;ix=np.where(bad)[0];s=np.linalg.eigvalsh(Qm[np.ix_(ix,ix)])[-1] if len(ix) else 0.;mass=np.trace(Qm[np.ix_(ix,ix)])
        assert s<=mass+1e-12
        zeta=1-s
        low=1/(1/eta+(math.sqrt(m)+1/math.sqrt(eta))**2/zeta);assert d+1e-12>=low;count8+=1
        # balanced reference label exact conditional KL, then combined rare-source gate
        D=-.5*np.log1p(-B**2);Dx=(Q*D).sum(axis=1);mu=np.diag(Qm)/H;K=mu@Dx;threshold=2*H*K+1.;eta=.5*math.exp(-2*threshold);zeta=1-H*K/threshold
        low=1/(1/eta+(math.sqrt(m)+1/math.sqrt(eta))**2/zeta)
        assert d+1e-12>=low;count10+=1
        H2=(Q*Q).sum();K2=((Q*Q)*D).sum()/H2
        assert np.linalg.eigvalsh(R)[-1]**2<=H2*(1-math.exp(-2*K2))+1e-12
    # rare trap control, actual center-equivariant positive Markov extension
    for eps in (.01,.0001,1e-6):
        pi=np.array([1-eps,eps]);delta=eps;Q=(1-delta)*np.eye(2)+delta*np.tile(pi,(2,1));R=np.zeros_like(Q);R[1,1]=(1-eps)*Q[1,1]
        assert (pi@(1-R.sum(axis=1)))>1-2*eps and R[1,1]>1-2*eps
    print('R7 soft kill, R8 rare-region trace, R10 entropy composition',count7,count8,count10,'floating; rare trap controls',3)


def c9():
    rng=np.random.default_rng(809);count=0;err=0.
    for _ in range(256):
        w=np.exp(rng.uniform(-12,2,size=8));p=w/w.sum();q=p.reshape(-1,2)[:,::-1].ravel();D=np.dot(p,np.log(p/q));sign=np.tile([1,-1],4);b=p@sign
        assert b*b<=1-math.exp(-D)+1e-12
        assert b*math.log((1+b)/(1-b))<=D+1e-12
        R=np.log(q/p)
        def var(t):v=p*np.exp(t*R);v/=v.sum();return np.dot(v,(R-v@R)**2)
        out=quad(lambda t:(1-t)*var(t),0,1,epsabs=1e-10)[0];err=max(err,abs(out-D));assert abs(out-D)<1e-8;count+=1
    # conditional entropy min-layer construction; balanced parity follows from
    # exactly one uniform independent sign, other factors unchanged.
    for _ in range(128):
        p=rng.uniform(.001,.999,4);j=int(np.argmin(-.5*np.log(4*p*(1-p))));q=p.copy();q[j]=.5
        ss=np.array(list(it.product((0,1),repeat=4)));actual=np.prod(np.where(ss==1,p,1-p),axis=1);ref=np.prod(np.where(ss==1,q,1-q),axis=1)
        assert abs(ref@((-1)**ss.sum(axis=1)))<1e-12
        D=ref@np.log(ref/actual);assert abs(D+.5*math.log(4*p[j]*(1-p[j])))<1e-12
    print('R9 entropy-flip variance controls',count,'max integration residual',err,'R10 balanced layer construction controls',128)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('do not use -O')
    c1();c2();c3();c4();c5();c6();c7_c8_c10();c9()
