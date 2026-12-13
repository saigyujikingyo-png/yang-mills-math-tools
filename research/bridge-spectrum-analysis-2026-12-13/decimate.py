"""Multiscale tests for a positive thermal transfer; every denominator is the input circle."""
import numpy as np
from math import cos,sin,log,sqrt,pi


def coin_budget(j,eps):
    return .5*eps*4.**(-j)


def counts(depth):
    return [1]+[2**(i-1) for i in range(1,depth+1)]


def _projection(q):
    return q@q.T.conj()


def compress(B,bases):
    """B is one finest transfer. bases[j] is an orthonormal column matrix.
    Columns for lower j lie in spaces for higher j. No commutation assumed.
    """
    if not bases:
        raise ValueError("empty schedule")
    for i,U in enumerate(bases):
        if U.shape[0]!=len(B) or np.linalg.norm(U.conj().T@U-np.eye(U.shape[1]))>1e-8:
            raise ValueError("not an isometry")
        if i and np.linalg.norm(bases[i-1]-U@(U.conj().T@bases[i-1]))>1e-8:
            raise ValueError("non-nested schedule needs a different cost")
    q=bases[-1]
    C=q.T.conj()@B@q
    for p in reversed(bases[:-1]):
        v=q.T.conj()@p
        D=C@v
        C=D.T.conj()@D
        q=p
    return C


def certify(B,bases):
    q=len(bases)-1
    n=2**q
    rho=np.linalg.matrix_power(B,n)
    z=np.trace(rho).real
    assert z>0
    rho=rho/z
    full=np.linalg.eigvalsh(rho)[::-1]
    loss=[max(0.,1-np.trace(U.T.conj()@rho@U).real) for U in bases]
    eps=sum(a*b for a,b in zip(loss,counts(q)))
    C=compress(B,bases)
    partial=np.linalg.eigvalsh(C)[::-1]/z
    assert np.max(partial-full[:len(partial)])<=1e-8
    frac=partial.sum()
    floor=max(0.,(1-eps)/(1+eps))
    assert floor<=frac+1e-8<=1+2e-8
    orig=float(full@full)
    approx=float(partial@partial/frac**2) if frac else 0.
    assert orig>=floor**2*approx-1e-8
    return dict(positions=n,ranks=[a.shape[1] for a in bases],
                epsilon=float(eps),ratio=float(frac),lower_fraction=float(floor),
                full_purity=orig,compressed_purity=approx,lower_purity=float(floor**2*approx))


def thermal_plan(B,depth,eps):
    """Control schedule using the exact spectrum. This path is an oracle benchmark."""
    lam,q=np.linalg.eigh(B)
    w=np.maximum(0,lam[::-1]/lam[-1])**(2**depth)
    target=w/w.sum()
    sizes=[min(len(lam),np.searchsorted(np.cumsum(target),1-coin_budget(j,eps))+1)
           for j in range(depth+1)]
    return [q[:,::-1][:,:k] for k in sizes]


def test_disks():
    rng=np.random.default_rng(12773)
    count=0
    direct=0
    for m in range(2,11):
        for order in (2,3,6,12,18):
            for mode in range(6):
                # T is in the energy basis. z can also have imaginary time increments.
                logs=-np.r_[0,np.sort(rng.uniform(.8,13,size=m-1))]
                W=np.exp(logs)
                x=rng.dirichlet(np.ones(order))
                y=rng.normal(size=order)
                y-=y.mean()
                if mode%3==0:
                    x[:]=0
                    x[0]=1
                steps=x+1j*y*(mode%2)
                value=np.eye(m,dtype=complex)
                arm=np.eye(m,dtype=complex)
                eps=0.
                for z in steps:
                    v=rng.normal(size=m)+1j*rng.normal(size=m)
                    v[0]*=.01 if mode>=3 else 1.
                    v/=np.linalg.norm(v)
                    h=(rng.uniform() if mode%2 else 1.)
                    e=np.eye(m)-h*np.outer(v,v.conj())
                    eps+=h*(W@np.abs(v)**2)/W.sum()
                    value=(value*np.exp(z*logs)[None,:])@e
                    arm=(arm*np.exp(.5*z*logs)[None,:])@e
                a=np.trace(value)/W.sum()
                assert abs((1+eps)*a-1)<=eps+2e-10
                assert np.linalg.norm(arm-np.diag(np.sqrt(W)))**2 <= eps*W.sum()+2.e-10
                direct+=1
                count+=1
    return dict(trace=count,arms=direct)


def sharp():
    # Actual positive powers of a positive definite transfer. Real rank-one projectors.
    result=[]
    for k in (2,8,32,128):
        angle=.0001
        near=1.e-11
        t=1.e-16
        v=np.eye(2)
        for i in range(k):
            u=np.array([cos(angle),(-1)**i*sin(angle)])
            v=v@np.diag([1.,t**(near if i else (1-(k-1)*near))])@np.outer(u,u)
        a=np.trace(v)/(1+t)
        e=k*(sin(angle)**2+t*cos(angle)**2)/(1+t)
        assert 1.49<(1-a)/e<=2/(1+e)+1e-7
        result.append(float((1-a)/e))
    return result


def test_nested():
    rng=np.random.default_rng(12677)
    count=0
    for d in (4,8,12):
        for depth in (1,2,4,6):
            Q=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))[0]
            T=(Q*np.exp(-np.arange(d))[None,:])@Q.T.conj()
            for size in (0,.001,.1):
                R=np.linalg.qr(Q+size*rng.normal(size=(d,d)))[0]
                bases=[R[:,:min(2+j,d)] for j in range(depth+1)]
                row=certify(T,bases)
                # Expand the full dyadic word, removing coincident nested projections.
                word=np.eye(d,dtype=complex)
                n=2**depth
                for h in range(n):
                    layer=0 if h==0 else depth-((h&-h).bit_length()-1)
                    word=word@T@_projection(bases[layer])
                assert abs(np.trace(word)-np.trace(compress(T,bases)))<2e-11
                count+=1
    try:
        compress(np.eye(2),[np.eye(2)[:,:1],np.eye(2)[:,1:]])
        raise AssertionError("non-nested input accepted")
    except ValueError:
        pass
    return count


def real_test(chain,beta,steps,noise):
    B=chain(beta)
    B=B/np.linalg.eigvalsh(B)[-1]
    basis=thermal_plan(B,steps,.04)
    # The same random rotation generates a nested but non-commuting family.
    rng=np.random.default_rng(7991)
    rotated=np.linalg.qr(basis[-1]+noise*rng.normal(size=basis[-1].shape)/sqrt(len(B)))[0]
    row=certify(B,[rotated[:,:v.shape[1]] for v in basis])
    row.update(beta=beta,dimension=len(B))
    return row


def verify():
    import finite
    rows=[real_test(f,b,4,.013) for f in (finite.parity,finite.quaternion)
          for b in (.42,1.15,2.299188,2.510363)]
    return dict(complex_disks=test_disks(),nested=test_nested(),sharp=sharp(),wilson=rows,
                null=zero_spectrum(),schedule=multiscale_cost())


def zero_spectrum():
    # The null space is present. Zero exponents act by the identity on it.
    # They cannot all simply be replaced by the support projection.
    W=np.diag([1.,0.])
    u=np.array([1.,1.])/sqrt(2.)
    E=np.outer(u,u)
    true=np.trace(W@E@E)
    wrong=np.trace(W@E@W@E)
    assert abs(true-.5)<1.e-14 and abs(wrong-.25)<1.e-14
    return [float(true),float(wrong)]


def multiscale_cost():
    from fractions import Fraction as F
    stop=[1,2,4,8,16,32,128]
    total=F(0)
    rows=[]
    for j,c in enumerate(counts(128)):
        total+=F(c,2*4**j)
        assert total==F(3,4)-F(1,4*2**j)
        if j in stop:
            rows.append([j,str(total)])
    return rows
