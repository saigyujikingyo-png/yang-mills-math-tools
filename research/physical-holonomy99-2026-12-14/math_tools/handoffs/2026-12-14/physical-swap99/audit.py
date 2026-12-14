"""Independent checks of the Gram normalization, strip identity,
quantum measured tests, and the rank-merge arithmetic.
"""
from fractions import Fraction as F
from itertools import combinations
from math import ceil,log
import numpy as np


def norm_cut():
    t=np.array([[4,1],[1,2]],dtype=object)
    k=int(np.trace(t@t))
    u=np.kron(t,t)
    g=int(np.trace(u@u))
    assert k==22 and g==484 and g!=1 and F(g,k*k)==1
    return [k,g]


def strip():
    rng=np.random.default_rng(727421)
    dims=(2,3,2,4,5)
    counts=0
    for _ in range(16):
        u=rng.normal(size=dims)+1j*rng.normal(size=dims)
        u/=np.linalg.norm(u)
        def ent(x):
            left=list(x)
            right=[i for i in range(len(dims)) if i not in left]
            m=u.transpose(left+right).reshape(int(np.prod([dims[i] for i in left])),-1)
            p=np.linalg.svd(m,compute_uv=False)**2
            return float(-p@np.log(p))
        s=ent(range(4))
        losses=[]
        for j in (0,1):
            a,b,c,d=[(i+j)%4 for i in range(4)]
            ac=ent((a,c))
            abc=ent((a,b,c))
            cda=ent((c,d,a))
            score=abc+cda-ent((b,))-ent((d,))+ent((a,))+ent((c,))-ac
            cmi=abc+cda-ac-s
            assert cmi>=-1e-10
            losses.append(score-cmi-s)
        assert abs(sum(losses))<2e-10
        counts+=int(abs(losses[0])>1e-5)
    return counts


def sharp_rank():
    # Uniform (i,j,t) with 1<=i,j<=2 and 1<=t<=m. Unit vector
    # sqrt(1-delta) |i,j> + sqrt(delta) |i,j,t>. For a given (i,j)
    # the Gram is a constant matrix plus delta I, divided by m.
    m=10**7
    count=0
    for e in (F(1,4),F(1,5),F(1,6),F(1,8)):
        for delta in (F(1,9),F(1,7),F(1,5)):
            child=delta*(1-F(1,m))
            r=ceil(64*4/e**4)
            root=delta*(1-F(r,4*m))
            assert 4<r<4*m
            assert 0<root<2*child+e<1
            assert F(64*4,r+1)<e**4
            count+=1
    return count


def test_effects():
    # Orthogonal local bases yield projective reports. All success
    # effects are evaluated once by conditioning and once on |Psi>.
    rng=np.random.default_rng(42518)
    c=0
    for d in (2,3,4):
        for _ in range(5):
            u=rng.normal(size=(d*d,2*d*d))+1j*rng.normal(size=(d*d,2*d*d))
            psi=u@u.conj().T
            psi/=np.linalg.norm(psi)
            raw=rng.normal(size=psi.shape)+1j*rng.normal(size=psi.shape)
            alt=psi+.001*raw
            alt/=np.linalg.norm(alt)
            z=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
            basis,_=np.linalg.qr(z)
            B=np.zeros((d**4,d**4),complex)
            sig=0.
            for v in basis.T:
                M=np.kron(np.outer(v,v.conj()),np.eye(d))
                # The reference is the second tensor factor of vec(Psi).
                comp=psi.T@M.T@psi.conj()
                vals,V=np.linalg.eigh(comp)
                n=2
                P=V[:,-n:]@V[:,-n:].conj().T
                B+=np.kron(M,P)
                sig+=vals[-n:].sum()
            score=lambda p:float(np.vdot(p.ravel(),B@p.ravel()).real)
            assert abs(score(psi)-sig)<1e-10
            assert abs(score(psi)-score(alt))<=np.linalg.norm(psi-alt)+1e-10
            c+=1
    return c


def run():
    return dict(cut=norm_cut(),asymmetric=strip(),merge=sharp_rank(),povm=test_effects())


if __name__=='__main__':
    print(run())

