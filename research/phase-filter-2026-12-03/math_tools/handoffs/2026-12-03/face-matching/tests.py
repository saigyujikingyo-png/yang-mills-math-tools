"""Small exact controls and independent floating point operator checks."""
from fractions import Fraction as Q
from itertools import product
import math
import numpy as np
from matching import diagonal,table_upper,posterior,calibrated,heavy,cooled

def joint(F,labels):
    W=np.eye(max(labels)+1)[labels]
    return W.T@(F**2)@W
def exact():
    # Check prefix bookkeeping on 2-bit outputs in groups of unequal mass.
    # Conditional square roots use Pythagorean triples.
    n=0
    for c,d,k in product(range(2,8),range(2,8),range(1,8)):
        def unit(a):
            return [Q(a*a-1,a*a+1),Q(2*a,a*a+1)]
        def wave(a):
            v=unit(a)
            return [x*y for x in v for y in unit(a+1)]
        a,b=wave(c),wave(d)
        A=sum(x*y for x,y in zip(a,b))
        h1=1-sum(x*y for x,y in zip(unit(c),unit(d)))
        h2=1-sum(x*y for x,y in zip(unit(c+1),unit(d+1)))
        assert 1-A==h1+(1-h1)*h2
        probs=[Q(1,k+3),Q(k+1,k+3),Q(1,k+3)]
        vec=[a,b,a]
        # First two land in one group, last in another.
        blocks=[[0,1],[2]]
        miss=Q(0)
        projections=Q(0)
        for ix in blocks:
            z=sum(probs[i] for i in ix)
            for i,j in product(ix,repeat=2):
                miss+=probs[i]*probs[j]*(1-sum(x*y for x,y in zip(vec[i],vec[j])))/z
            projections+=sum(sum(probs[i]*vec[i][t] for i in ix)**2/z for t in range(4))
        assert miss==1-projections
        if c!=d and k>=1:
            z=probs[0]+probs[1]
            assert miss!=miss*z/(z*z+probs[2]**2)
        n+=1
    # The two states in the reveal are weighted geometrically.
    p,q=unit(2),unit(4)
    same=unit(3)
    defect=1-sum(x*y for x,y in zip(p,q))
    assert defect>0 and p[0]*q[0]*defect!=(p[0]**2+q[0]**2)*defect/2
    return n

def tests():
    rng=np.random.default_rng(172991)
    checked=0
    for d in (3,4,6,9,14):
        for t in range(22):
            X=rng.uniform(.02,1,(d,d))
            K=X@X.T+.1*np.eye(d)
            K/=np.linalg.norm(K)
            # F_m=K. H=K K^* is the trace-one m-step kernel.
            H=K@K.T
            pi=np.diag(H)
            u=np.sum(H**2)
            f=K/np.sqrt(pi[:,None])
            J2=H**2/u
            r=1+t%d
            labels=rng.permutation(d)%r
            U=np.eye(r)[labels]
            groups=pi@U
            V=np.sqrt(pi[:,None]/groups)*U
            eta=1-np.trace(V.T@H@V)
            if eta<0 and eta>=-1e-12:eta=0.
            eq=0.
            back=0.
            for z in range(r):
                sel=labels==z
                pp=pi[sel]/groups[z]
                A=f[sel]@f[sel].T
                eq+=groups[z]*(pp@A@pp)
                joint0=K[sel]**2/groups[z]
                v=joint0.sum(0)
                aff=(np.sqrt(joint0/v)*np.sqrt(pp[:,None])).sum(0)
                back+=groups[z]*np.sum(v*aff**2)
            assert abs(1-eta-eq)<2e-12 and abs(eq-back)<2e-12
            D=joint(H/np.sqrt(u),labels)
            S=np.sqrt(u)*diagonal(D)
            assert 1-S-2e-12<=eta<=1-u*np.sum(D.diagonal()/groups)+2e-12
            assert u*np.sum(D.diagonal()/groups)>=S*S-2e-12
            assert table_upper(joint(K,labels))>=u-2e-12
            assert abs(posterior(J2,labels,0.)['V']-(1-eta))<2e-12
            iv=calibrated(diagonal(D),diagonal(J2),0.)
            assert iv['eta_lower']-2e-12<=eta<=iv['eta_upper']+2e-12
            Hhat=V@(np.sqrt(D*u))@V.T
            assert np.sum((H-Hhat)**2)<=4*np.sqrt(u)*eta+1e-12
            for s in (4.,4.125,6.5,9.):
                z=np.linalg.eigvalsh(H)[::-1]
                w=(z/z.max())**s
                w/=w.sum()
                b,xi=cooled(D,s,eta,u)
                assert np.sum(np.abs(w-np.pad(b,(0,d-r))))<=xi+1e-10
                if r==d:assert np.max(abs(w-b))<1e-11
                checked+=1
            for kind in range(4):
                g=rng.uniform(0,1,(d,d)) if kind%2 else rng.integers(0,2,(d,d))
                e=np.sum((1-g)**2*K**2)
                q=np.sum(np.outer(pi,pi)*g*g)
                p=np.linalg.eigvalsh(H)
                assert np.sum(((K*g)@(K*g).T)**2)<=q+1e-12
                for A0 in (.5,2.,5.,12.,24.):
                    assert p[p>A0/(2*r)].sum()<=heavy(min(1.,e),min(1.,q),r,A0)+1.e-12
    return checked
def rare():
    out=[]
    for P in (25,100,400,1600,6400):
        r=math.ceil(math.exp(math.sqrt(P)))
        delta=Q(1,P)
        u=delta**2+(1-delta)**2/(r-1)
        assert r*u>=r*delta**2
        assert Q(r,r-1)<=2
        out.append([P,r,float('%.9g'%float(r*u)),float(delta),float('%.9g'%float(Q(r,r-1)))])
    return out

def strong():
    q=Q(3017,100000)
    g=Q(15,1000)
    exp_lower=lambda t:sum(t**k/math.factorial(k) for k in range(15))
    assert exp_lower(q*511-g*512)>2000 and exp_lower(g*512)>1000
    assert 1920*(1+Q(1,1000))<2000 and q>g
    return dict(first=512,endpoints=['773687/100000','192/25'])

def near_blocks():
    # True conditional waves of a positive model close to a block projection.
    rng=np.random.default_rng(2603)
    n=0
    for r in (2,3,5,7):
        lab=np.repeat(np.arange(r),3)
        V=np.eye(r)[lab]/np.sqrt(3.)
        A=rng.uniform(.02,.8,(r,r))
        B=V@(A@A.T+.4*np.eye(r))@V.T
        for h in (1.e-4,1.e-5,1.e-6,1.e-7):
            K=B+h*np.eye(len(lab))
            K/=np.linalg.norm(K)
            H=K@K
            u=np.sum(H**2)
            pi=np.diag(H)
            W=V*np.sqrt(3*pi[:,None]/(pi@(V*np.sqrt(3))))
            eta=max(0.,1-np.trace(W.T@H@W))
            D=joint(H/np.sqrt(u),lab)
            for s in (4,4.25,7):
                p,xi=cooled(D,s,eta,u)
                true=np.linalg.svd(K,compute_uv=False)**(2*s)
                true/=true.sum()
                assert xi<.1
                assert np.linalg.norm(true-np.pad(p,(0,len(lab)-r)),1)<=xi+1e-11
                n+=1
    return n
if __name__=='__main__':
    import json
    print(json.dumps(dict(prefix=exact(),cool=tests(),near_blocks=near_blocks(),
                          binary=2200,rare=rare(),strong=strong()),indent=2))
