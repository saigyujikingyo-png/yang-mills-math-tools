"""CB-0/1/2/3A: exact finite binary/geometry controls and numerical bound displays.
No SU(2) continuum or Monte Carlo claim. Run with Python standard library.
"""
from fractions import Fraction as F
from itertools import product
from math import prod, exp, log, log1p, tanh
import random

# 23 torus with independent oriented edges; exact positive 1+v I_{constraint} factors.
def lattice(nx,ny):
    cells=list(product(range(nx),range(ny)))
    edges={(x,y,d):i for i,(x,y,d) in enumerate((x,y,d) for x,y in cells for d in range(2))}
    rows=[]
    for x,y in cells:
        es=[(x,y,0),((x+1)%nx,y,1),(x,(y+1)%ny,0),(x,y,1)]
        assert len(set(es))==4
        rows.append(sum(1<<edges[e] for e in es))
    return cells,edges,rows

def rank(rows):
    piv={}
    for a in rows:
        while a:
            k=a.bit_length()-1
            if k not in piv:piv[k]=a;break
            a^=piv[k]
    return len(piv)

def exact_tubes():
    cells,edges,rows=lattice(4,2)
    skeleton=[i for (x,y,d),i in edges.items() if d==1 and x in (0,2)]
    sk=sum(1<<i for i in skeleton)
    groups=[[i for i,(x,y) in enumerate(cells) if x//2==j] for j in range(2)]
    ints=[]
    for g in groups:
        mask=0
        for i in g:mask|=rows[i]
        mask&=~sk;ints.append([i for i in range(len(edges)) if mask>>i&1])
    assert set(ints[0]).isdisjoint(ints[1]) and set(skeleton+ints[0]+ints[1])==set(edges.values())
    def assignments(indices):return [sum(1<<i for i,b in zip(indices,bs) if b) for bs in product((0,1),repeat=len(indices))]
    rng=random.Random(20261206);cases=0
    for _ in range(12):
        v=[F(rng.randrange(1,6),rng.randrange(1,5)) for r in rows];z=[rng.randrange(2) for r in rows]
        zz=[F(0),F(0)];num=den=F(0)
        # Exact conditional tube integrals. Twist one plaquette per tube, uniform bit average.
        for boundary in assignments(skeleton):
            zs=[]
            for j,g in enumerate(groups):
                local=[]
                for m in (0,1):
                    val=F(0)
                    for x in assignments(ints[j]):
                        val+=prod(1+v[i] if ((rows[i]&(x|boundary)).bit_count()%2)==(z[i]^(m if i==g[0] else 0)) else F(1) for i in g)
                    local.append(val/(1<<len(ints[j])))
                zs.append(local)
            num+=(zs[0][0]-zs[0][1])*(zs[1][0]-zs[1][1])
            den+=(zs[0][0]+zs[0][1])*(zs[1][0]+zs[1][1])
            for m1,m2 in product((0,1),repeat=2):zz[m1^m2]+=zs[0][m1]*zs[1][m2]
        assert num/den==(zz[0]-zz[1])/sum(zz)
        # Check all four original twist allocations by independent rank expansion.
        Z=[]
        for m1,m2 in product((0,1),repeat=2):
            target=[z[i]^(m1 if i==groups[0][0] else 0)^(m2 if i==groups[1][0] else 0) for i in range(len(rows))]
            total=F(0)
            for mask in range(1<<len(rows)):
                B=[i for i in range(len(rows)) if mask>>i&1];r=rank([rows[i] for i in B])
                if rank([rows[i]|(target[i]<<len(edges)) for i in B])==r:total+=prod(v[i] for i in B)*F(1,1<<r)
            Z.append(total)
        assert Z[0]==Z[3] and Z[1]==Z[2]
        assert num/den==(Z[0]-Z[1])/(Z[0]+Z[1]);cases+=1
    print('exact nontrivial conditional tubes and independent rank sums:',cases,'cases, skeleton/internal dimensions',len(skeleton),list(map(len,ints)))

# Independently check dual witness by explicit nullspace enumeration in the small 23 torus.
def dual_and_generalized_terms():
    cells,edges,rows=lattice(3,2);n=len(edges);r=len(rows)
    rng=random.Random(519);cases=0
    # Generalized interactions with arbitrary mod2 fillings (faces + two-face rectangles).
    patches=[1<<i for i in range(r)]+[(1<<i)|(1<<((i+2)%r)) for i in range(r)]
    for _ in range(256):
        B=[i for i in range(len(patches)) if rng.randrange(2)]
        R=[];t=[]
        for i in B:
            s=0
            for p,row in enumerate(rows):
                if patches[i]>>p&1:s^=row
            R.append(s);t.append(patches[i]&1)
        detected=rank([a|(b<<n) for a,b in zip(R,t)])>rank(R)
        witness=False
        for y in range(1<<len(B)):
            bd=FILL=0
            for j,i in enumerate(B):
                if y>>j&1:bd^=R[j];FILL^=patches[i]
            if bd==0 and FILL&1:
                # Nontrivial projected closed chain is full 23 torus.
                assert FILL==(1<<r)-1
                assert sum(patches[i].bit_count() for j,i in enumerate(B) if y>>j&1)>=r
                witness=True;break
        assert witness==detected
        cases+=1
    print('generalized interaction detection/area:',cases,'exact cases')

def exact_generalized_expansion():
    cells,edges,rows=lattice(2,2);n=len(edges);r=len(rows)
    patches=[1<<i for i in range(r)]+[(1<<i)|(1<<((i+1)%r)) for i in range(r)]
    D=[];t=[]
    for Fp in patches:
        row=0
        for p in range(r):
            if Fp>>p&1:row^=rows[p]
        D.append(row);t.append(Fp&1)
    rng=random.Random(124);ncase=16
    for _ in range(ncase):
        v=[F(rng.randrange(0,5),rng.randrange(1,5)) for i in D];z=[rng.randrange(2) for i in D]
        direct=[];expansion=[];Bweight=F(0);Dweight=F(0)
        for m in (0,1):
            val=sum(prod(1+v[i] if ((D[i]&x).bit_count()%2)==(z[i]^m*t[i]) else F(1) for i in range(len(D))) for x in range(1<<n))/F(1<<n)
            direct.append(val);total=F(0)
            for mask in range(1<<len(D)):
                B=[i for i in range(len(D)) if mask>>i&1];rr=rank([D[i] for i in B])
                if rank([D[i]|((z[i]^m*t[i])<<n) for i in B])!=rr:continue
                w=prod(v[i] for i in B)*F(1,1<<rr);total+=w;Bweight+=w
                if rank([D[i]|(t[i]<<n) for i in B])>rr:Dweight+=w
            expansion.append(total)
        assert direct==expansion and abs(direct[0]-direct[1])<=Dweight<=Bweight
    print('generalized signed positive expansions and imbalance/detection bounds:',ncase,'exact cases')

def weighted_tree_controls():
    rng=random.Random(673);n=8;cases=0
    for _ in range(100):
        adj=[set() for i in range(n)]
        for i in range(n):
            for j in range(i):
                if rng.randrange(4)==0:adj[i].add(j);adj[j].add(i)
        X=[F(rng.randint(1,4),50) for i in range(n)]
        w=[X[i]/prod(1+X[j] for j in adj[i]) for i in range(n)]
        total=[F(0) for i in range(n)]
        for mask in range(1,1<<n):
            C={i for i in range(n) if mask>>i&1};seen={min(C)};front=list(seen)
            while front:
                i=front.pop()
                for j in (adj[i]&C)-seen:seen.add(j);front.append(j)
            if seen==C:
                v=prod(w[i] for i in C)
                for i in C:total[i]+=v
        assert all(total[i]<=X[i] for i in range(n));cases+=n
    print('weighted rooted tree supersolution checks:',cases,'exact rational root bounds')

def signed_seam_counterexample():
    # Pauli quaternion axes: A=e1, B=e2, original wrap holonomies P1=B,P2=P3=I.
    # Pair multiplication in a unit-quaternion basis (real-first, Hamilton signs).
    def mul(a,b):
        w,x,y,z=a;s,i,j,k=b
        return (w*s-x*i-y*j-z*k,w*i+x*s+y*k-z*j,w*j-x*k+y*s+z*i,w*k+x*j-y*i+z*s)
    def inv(a):return (a[0],-a[1],-a[2],-a[3])
    def com(a,b):return mul(mul(mul(a,b),inv(a)),inv(b))
    I=(1,0,0,0);A=(0,1,0,0);B=(0,0,1,0);minus=(-1,0,0,0)
    P=(B,I,I);Q=(B,A,B)
    assert all(com(P[i],P[j])==I for i,j in ((0,1),(0,2),(1,2)))
    assert [com(Q[i],Q[j]) for i,j in ((0,1),(0,2),(1,2))]==[minus,I,minus]
    assert mul(mul(B,A),inv(B))==tuple(-x for x in A)
    print('CB2 projective-transport counterexample: extra spatial m12=1 in addition to m23=1')

def bounds():
    d=20;zc=F(d-2)**(d-2)/F(d-1)**(d-1);v=F(d-1,(d-2)**2)
    print('tree threshold p_c',float(zc),'beta_c (exact p)',-log1p(-float(zc))/2,'beta_c (p<=2beta)',float(zc/2),'root prefactor',float(v))
    target=F(256739,10**10)
    for beta in (F(1,1000),F(1,500),F(1,400),F(3,1000),F(49,10000),F(1,200),F(1,125)):
        p=2*beta;assert p<zc
        b=32*v*(p/zc)**16
        print('4^3x8 beta',float(beta),'kappa',log(float(zc/p)),'b upper (rational)',float(b),'p upper',float(b/(1+b)),'pass',b<=target)
    print('K=16 amplification',.5**16,'correlated all-good failure example',.01+.99*.5**16)
    # Branch u=z(1+u)^19; root v=z(1+u)^20. Test rational supersolution at zc.
    u=F(1,18);assert zc*(1+u)**19==u and zc*(1+u)**20==v
    # generalized weighted edge criterion at alpha=1, kappa=1/2, face and two-face terms.
    # Example six plaquette terms per edge and 12 rectangle terms, uniform amplitudes bounds.
    a=1.;k=.5;bp=.002;br=.00025
    budget=6*(1-exp(-2*bp))*exp(k+a)+12*(1-exp(-2*br))*exp(2*(k+a))
    print('illustrative mixed-action edge budget',budget,'threshold',a/4,'passes',budget<=a/4)
    # A collective error bound for log partition ratio (not an RG estimate).
    err=1e-5;bcoarse=1e-5;print('RG illustrative transfer',tanh(.5*(2*__import__('math').atanh(bcoarse)+err)))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    exact_tubes();dual_and_generalized_terms();exact_generalized_expansion();weighted_tree_controls();signed_seam_counterexample();bounds()
