"""ETD-04: actual Wilson slab algebra, symmetric Jensen and polar checks.
Finite diagnostics + exact incidence and quaternion identities, not a continuum proof.
"""
from fractions import Fraction as F
from itertools import product, combinations
import math
import numpy as np

I=np.array([1.,0.,0.,0.]); e1=np.array([0.,1.,0.,0.]); e2=np.array([0.,0.,1.,0.]); e3=np.array([0.,0.,0.,1.])
def mul(a,b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
def inv(a):return a*np.array([1.,-1.,-1.,-1.])
def con(a,b):return mul(mul(a,b),inv(a))
def left(a):return np.stack([mul(a,v) for v in np.eye(4)],axis=1)
def right(a):return np.stack([mul(v,a) for v in np.eye(4)],axis=1)
def rot(b,a):return left(b)@right(inv(a))
def unit(rng,n=4):
    a=rng.normal(size=n);return a/np.linalg.norm(a)
def polar(X):
    U,s,V=np.linalg.svd(X);return U@V,float(s[-1])
def op(X):return np.linalg.norm(X,2)

def slab_checks():
    rng=np.random.default_rng(20261206);count=0;err=0.;twc=0
    for N in [(2,2,2,2),(4,2,2,4),(2,4,4,4)]:
        xs=list(product(*(range(n) for n in N)))
        def plus(x,j):
            y=list(x);y[j]=(y[j]+1)%N[j];return tuple(y)
        S={(x,2) for x in xs if x[2]==N[2]-1}
        U={(x,j):unit(rng) for x in xs for j in range(4)}
        for x in xs:
            for i,j in combinations(range(4),2):
                ids=[(x,i),(plus(x,i),j),(plus(x,j),i),(x,j)]
                private=sum(z in S for z in ids)
                assert private in (0,2)
                assert (private==2)==(2 in (i,j) and x[2]==N[2]-1)
                twist=(i,j)==(2,3) and x[2]==N[2]-1 and x[3]==N[3]-1
                if twist:assert private==2;twc+=1
                if private:
                    l=j if i==2 else i
                    u=U[x,2];v=U[plus(x,l),2]
                    b=U[x,l];a=U[plus(x,2),l]
                    raw=mul(mul(mul(U[ids[0]],U[ids[1]]),inv(U[ids[2]])),inv(U[ids[3]]))[0]
                    R=rot(b,a)
                    err=max(err,abs(raw-u@R@v));assert abs(raw-u@R@v)<2e-14
                    assert np.max(abs(R.T@R-np.eye(4)))<2e-14
                    assert abs(np.trace(R)-4*b[0]*a[0])<2e-14
                    count+=1
        print('slab geometry',N,'private links',len(S),'affected faces',3*len(S),'twist faces',N[0]*N[1])
    print('actual slab plaquette/matrix/trace controls',count,'twist faces',twc,'max action error',err)

def symmetrized_checks():
    rng=np.random.default_rng(422);maxerr=0.;maxineq=0.;maxfield=0.
    for _ in range(2048):
        b,a=unit(rng),unit(rng);R=rot(b,a)
        p=np.r_[0.,unit(rng,3)];q=np.r_[0.,unit(rng,3)];t,s=rng.uniform(-math.pi,math.pi,2)
        ca,sa,cb,sb=math.cos(t),math.sin(t),math.cos(s),math.sin(s)
        A=left(ca*I+sa*p);B=left(cb*I+sb*q)
        C=ca*cb*I-sa*sb*mul(p,con(b,q))
        M=(A.T@R@B+A@R@B.T)/2
        er=np.linalg.norm(M-left(C)@R);maxerr=max(er,maxerr);assert er<1e-12
        for tau in (-1,1):
            exact=op(M-tau*R)
            assert abs(exact-np.linalg.norm(C-tau*I))<1e-12
            for eta in (-1,1):
                bound=1-tau*math.cos(eta*s-t)+abs(sa*sb)*np.linalg.norm(con(b,q)-eta*p)
                maxineq=max(maxineq,exact-bound);assert exact<=bound+1e-12
        # two-sided polar residual check with exact frozen field invariance
        h=unit(rng);k=unit(rng);P=np.eye(4)-np.outer(h,h);Q=np.eye(4)-np.outer(k,k)
        X=np.outer(h,h)+P@(np.eye(4)+.3*rng.normal(size=(4,4)))@P
        Y=np.outer(k,k)+Q@(np.eye(4)+.3*rng.normal(size=(4,4)))@Q
        U,sx=polar(X);V,sy=polar(Y);tau=-1 if rng.random()<.5 else 1
        assert sx>0 and sy>0
        assert np.linalg.norm(U@h-h)<1e-12 and np.linalg.norm(V@k-k)<1e-12
        lhs=np.linalg.norm(U@R-tau*R@V,'fro');rhs=2*np.linalg.norm(X@R-tau*R@Y,'fro')/(sx+sy)
        assert lhs<=rhs+1e-12;maxfield=max(maxfield,max(0.,lhs-rhs))
    print('symmetrized quaternion and polar controls',2048,'matrix identity max error',maxerr,'bound excess',maxineq,'polar excess',maxfield)

def exact_flat_examples():
    # Hamilton basis. A and B imaginary units anticommute exactly.
    assert np.array_equal(mul(e1,e3),-mul(e3,e1))
    Q=left(e1)
    assert np.array_equal(Q.T@rot(e3,I)@Q,-rot(e3,I))
    assert np.array_equal(Q.T@rot(I,I)@Q,rot(I,I))
    # On each 3-direction cycle of the fully trivial slab, distribute a sign twist.
    # Exact algebraic formula for min energy uses antiperiodic Fourier spectrum; numeric checks below.
    for L in [2,3,4,6,8,16,32,64]:
        Qs=[left(math.cos(math.pi*i/L)*I+math.sin(math.pi*i/L)*e1) for i in range(L)]
        cost=sum(op(Qs[i].T@Qs[(i+1)%L]-(-1 if i==L-1 else 1)*np.eye(4))**2 for i in range(L))
        exact=4*L*math.sin(math.pi/(2*L))**2
        assert abs(cost-exact)<1e-12
        B=np.zeros((L,L))
        # periodic L=2 has independent parallel bonds, add both incidences
        for i in range(L):
            j=(i+1)%L;v=np.zeros(L);v[i]=1;v[j]=-(-1 if i==L-1 else 1);B+=np.outer(v,v)
        assert abs(np.linalg.eigvalsh(B)[0]-4*math.sin(math.pi/(2*L))**2)<1e-12
        avg=0.
        for i in range(L):
            j=(i+1)%L;tau=-1 if i==L-1 else 1
            avg+=op((Qs[i].T@Qs[j]+Qs[i]@Qs[j].T)/2-tau*np.eye(4))
        assert abs(avg-L*(1-math.cos(math.pi/L)))<1e-12
        print('trivial cycle L',L,'optimal squared op defect',format(cost,'.12g'),'symmetric log-ratio budget/beta',format(avg,'.12g'))
    print('flat non-Abelian twisted holonomy: exact zero exchange defect at all beta')
    # Exact rank-deficient signed-connection null mode, but no invertible intertwiner.
    H=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,-1],[0,0,1,0]],dtype=int)
    X=np.diag([0,0,1,-1]);assert np.array_equal(X@H,-H@X)
    assert np.trace(H)==2 and np.linalg.matrix_rank(X)==2
    # A full orthogonal intertwiner Q would imply tr(H)=tr(-H), impossible.
    print('signed connection exact rank obstruction: zero linear energy, rank 2, trace H=2')

def two_side_checks():
    rng=np.random.default_rng(2048);me=0.;mb=0.
    for _ in range(1024):
        b,a=unit(rng),unit(rng);R=rot(b,a)
        p,q,r,s=[np.r_[0.,unit(rng,3)] for i in range(4)]
        x,y,z,w=rng.uniform(-math.pi,math.pi,4)
        def expq(n,t):return math.cos(t)*I+math.sin(t)*n
        Lx,Ly,Rx,Ry=expq(p,x),expq(q,y),expq(r,z),expq(s,w)
        def mat(l,r):return left(l)@right(inv(r))
        M=sum(mat(Lx if i==1 else inv(Lx),Rx if j==1 else inv(Rx)).T @R@mat(Ly if i==1 else inv(Ly),Ry if j==1 else inv(Ry)) for i,j in product((-1,1),repeat=2))/4
        CL=math.cos(x)*math.cos(y)*I-math.sin(x)*math.sin(y)*mul(p,con(b,q))
        CR=math.cos(z)*math.cos(w)*I-math.sin(z)*math.sin(w)*mul(r,con(a,s))
        er=np.linalg.norm(M-left(CL)@right(inv(CR))@R);me=max(me,er);assert er<1e-12
        for tl,tr in product((-1,1),repeat=2):
            cost=op(M-tl*tr*R);bound=np.linalg.norm(CL-tl*I)+np.linalg.norm(CR-tr*I)
            mb=max(mb,cost-bound);assert cost<=bound+1e-12
    # Two flat sides. Left P1=i sigma3, P3=I; right P1=P3=i sigma3.
    # Neither single side has a pure 3-sign parallel imaginary field. Combined
    # conjugation by e1 produces the desired 3-sign, with 1-signs canceling.
    Q=left(e1)@right(inv(e1))
    assert np.array_equal(Q.T@rot(e3,e3)@Q,rot(e3,e3))
    assert np.array_equal(Q.T@rot(I,e3)@Q,-rot(I,e3))
    assert np.array_equal(Q.T@rot(I,I)@Q,rot(I,I))
    print('two-sided four-map averaging controls',1024,'max matrix error',me,'bound excess',mb)
    print('two-sided flat cooperative exchange: exact, each left/right-only signed-parallel test fails')

def finite_jensen_control():
    # Integrate a 4-spin cyclic toy graph on the 8 signed coordinate vectors.
    # For exact rational grid-preserving Q, compare the full sums directly.
    # This is not quadrature for Haar: only a finite invariant reference law control.
    import itertools
    from scipy.special import logsumexp
    rng=np.random.default_rng(763);xs=np.array(list(itertools.product(np.vstack((np.eye(4),-np.eye(4))),repeat=4)))
    for _ in range(32):
        # signed permutations as allowed local changes; arbitrary orthogonal edge transports
        Os=[];Rs=[]
        for i in range(4):
            Os.append(np.eye(4)[:,rng.permutation(4)]*rng.choice([-1,1],4))
            Rs.append(rot(unit(rng),unit(rng)))
        tau=np.array([1,1,1,-1]);beta=float(rng.uniform(.05,4));a=np.zeros(len(xs));b=a.copy();d=0.
        for i in range(4):
            j=(i+1)%4;r=Rs[i];u=xs[:,i];v=xs[:,j]
            e=np.einsum('bi,ij,bj->b',u,r,v);a+=beta*e;b+=beta*tau[i]*e
            d+=beta*op((Os[i].T@r@Os[j]+Os[i]@r@Os[j].T)/2-tau[i]*r)
        assert abs(logsumexp(a)-logsumexp(b))<=d+1e-12
    print('finite invariant reference Jensen controls',32)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    slab_checks();symmetrized_checks();exact_flat_examples();two_side_checks();finite_jensen_control()
