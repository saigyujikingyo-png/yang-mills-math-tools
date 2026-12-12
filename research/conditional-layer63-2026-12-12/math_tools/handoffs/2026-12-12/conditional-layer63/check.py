"""Finite-volume checks for a single Wilson circle. Python 3 and NumPy."""
import importlib.util
import math
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path
import numpy as np


def parent_table():
    path = Path(__file__).resolve().parent.parent / 'arc-pressure62' / 'check.py'
    spec = importlib.util.spec_from_file_location('ym62check', path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m.make_table()


def close(x, y, tol=4e-11):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol, equal_nan=False)


def compare(p, q):
    close(p.sum(), 1)
    close(q.sum(), 1)
    assert np.all(p > 0) and np.all(q > 0)
    m = (p+q)/2
    h2 = np.sum((np.sqrt(p)-np.sqrt(q))**2)
    D = .25*np.sum((p-q)**2/m)
    I = .5*(np.sum(p*np.log(p/m)) + np.sum(q*np.log(q/m)))
    assert .5*h2-1e-14 <= D <= h2+1e-14
    assert .5*math.log(2)*h2-1e-14 <= I <= .5*h2+1e-14
    return h2, D, I


def prefix_info(p, q):
    # p, q axes x, z, y.  The 32 representatives encode five free edges.
    size = p.shape[1]
    assert size == 32
    prev = 0.
    chain = []
    for k in range(6):
        i, j = 2**k, 2**(5-k)
        one, two = (r.reshape(32, i, j, 32).sum(2) for r in (p, q))
        value = compare(one,two)[2]
        chain.append(value-prev)
        prev = value
        if k == 0:
            close(one, two)
        else:
            # Single-bit heat, generator Lf(x)=f(-x)-f(x).
            laws = np.array([one, two]).reshape(2, 32, i//2, 2, 32) / 2
            average = (laws+laws[:,:,:,::-1,:])/2
            contrast = laws-average
            def heat(s):
                joint = average + math.exp(-2*s) * contrast
                den = joint.sum(axis=0,keepdims=True)
                weight = joint.sum(axis=3,keepdims=True)
                return np.sum(joint*np.log(joint*weight.sum(axis=0,keepdims=True)/(den*weight)))
            def diss(s):
                joint = average + math.exp(-2*s)*contrast
                den = joint.sum(axis=0,keepdims=True)
                return np.sum(2*math.exp(-2*s)*contrast*np.log(joint/den))
            pts, wt = np.polynomial.legendre.leggauss(20)
            D = sum(.5*(b-a)*w*diss(.5*((b-a)*x+b+a))
                    for a,b in ((0.,.03125),(.03125,.125),(.125,.5),(.5,1.))
                    for x,w in zip(pts,wt))
            close(heat(0.),chain[-1])
            close(D,heat(0.)-heat(1.))
            assert (1-math.exp(-2))*chain[-1]-1e-13<=D<=chain[-1]+1e-13
    close(sum(chain), compare(p,q)[2])
    return chain


def normal(T):
    lam = np.linalg.eigvalsh(T)
    assert lam.min() > 0
    return T/lam[-1]


def layout(T, w, b, d, full=False):
    K = lambda i: np.linalg.matrix_power(T,i)
    Z = lambda n: float(np.trace(K(n)))
    c, R = b+2*d, 2*(w+b+d)
    ZR = Z(R)
    tau = R-2*b
    m = math.log(Z(R-tau)/Z(R+tau))/(2*tau)
    J = math.log(Z(R-tau)*Z(R+tau)/ZR**2)
    A,B = K(b),K(c)
    M = np.sqrt(A*B)
    cap = K(w)
    N = cap @ M
    head = np.sqrt(K(w+b)*K(w+c))
    H3 = 2.-2.*np.sum(head*N)/ZR
    H4 = 2.-2.*np.sum(N*N.T)/ZR
    close(2*H3-H4, 2*np.sum((head-N)*(head-N.T))/ZR)
    assert H3-2e-13 <= H4 <= 2*H3+2e-13
    hc = np.sum((A/math.sqrt(Z(2*b))-K(R-b)/math.sqrt(Z(2*R-2*b)))**2)
    close(hc, -2*math.expm1(-.5*J))
    assert H4 <= min(3*hc,4*math.expm1(.5*J))+1e-12
    zbase = math.sqrt(ZR*math.exp(m*R))
    Ca, Cb = math.exp(m*b)*A/zbase, math.exp(m*c)*B/zbase
    u = .5*(Ca+Cb)
    Cw = cap*math.exp(m*w)
    delta = Cw @ u @ Cw - u
    sigma = np.linalg.norm(Ca-Cb)
    assert H4<=sigma**2+2*sigma*np.linalg.norm(delta)+1e-12
    assert .75*sigma**2+np.linalg.norm(delta)**2<=2*math.expm1(.5*J)+1e-12
    # Direct summation in the order (x,z,y,z').
    if full:
        p,q=(np.einsum("ij,jk,kl,li->ijkl",cap,U,cap,V)/ZR for U,V in ((A,B),(B,A)))
        close(compare(p,q)[0],H4)
        p,q=p.sum(axis=3),q.sum(axis=3)
        close(compare(p,q)[0],H3)
        chain=prefix_info(p,q)
        print("five free edge increments", [float(v) for v in chain[1:]])
    return H3,H4,J


def ordered_pair(T, width):
    K = np.linalg.matrix_power(T,width)
    a = np.einsum("ik,jl->ijkl",K,K)
    b = a.swapaxes(2,3)
    val = .5*(a-b)**2/(a+b)
    return val.reshape(K.size,K.size)


def swap(T, w, b, d, spectral=False):
    K = lambda i: np.linalg.matrix_power(T,i)
    Z = np.trace(K(2*(w+b+d)))
    left,right = K(2*w), K(2*d)
    C = K(b)
    # z,z',u,u' in that order.
    p = np.einsum("ij,kl,ik,jl->ijkl",left,right,C,C)/Z
    q = p.swapaxes(2,3)
    sw, corr, _ = compare(p,q)
    chi = (p-q)/(p+q)
    close(corr,np.sum(p*chi**2))
    close(sw,2*np.sum(p*(1-np.sqrt(1-chi**2))))
    assert corr <= sw + 1e-12 and sw <= 2*corr + 1e-12
    def value(parts):
        row = left.ravel()
        for a in parts:
            row = row @ ordered_pair(T,a)
        return float(row @ right.ravel()/Z)
    close(corr,value([b]))
    fine = value([1]*b)
    if b>2:
        mid=value([b//2,b-b//2])
        assert corr-2e-13<=mid<=fine+2e-13
    if spectral:
        Sw = small = high = 0.
        X,Y,J = K(w),K(d),K(w+d+b)
        for x,y in product(range(len(T)), repeat=2):
            pi = (X[x,:,None]*C*Y[:,y])/J[x,y]
            close(pi.sum(),1.)
            amp = np.sqrt(pi)
            mass = J[x,y]**2/Z
            def2 = 1-np.linalg.svd(amp,compute_uv=False)[0]**2
            small += mass*def2
            high += mass*np.sum((amp-np.sqrt(pi.sum(0)[None,:]*pi.sum(1)[:,None]))**2)
            Sw += 2*mass*(1-np.sum((amp@amp.T)**2))
        close(Sw,sw)
        assert 2*small-1e-12 <= sw <= 4*small+1e-12
    H3,H4,J = layout(T,w,b,d)
    assert H3 <= sw+1e-12 and H4 <= 4*fine+1e-12
    if spectral:
        assert H3<=high+1e-12
    return sw,corr,fine


def exact_swaps():
    # Unnormalized transfer.  All operations on a pair are rational.
    K=np.array([[Fr(7),Fr(2),Fr(1)],[Fr(2),Fr(5),Fr(2)],[Fr(1),Fr(2),Fr(9)]],dtype=object)
    T=lambda n: np.linalg.matrix_power(K,n)
    left=T(2).ravel()
    right=T(4).ravel()
    def pair(t):
        A=np.kron(T(t),T(t))
        B=A.reshape(3,3,3,3).swapaxes(2,3).reshape(9,9)
        return (A+B)/2,(A-B)**2/(2*(A+B))
    pts=[pair(i) for i in range(1,6)]
    P,Q=pts[0]
    Z=np.trace(T(16))
    F=lambda t: left@t@right/Z
    assert F(np.linalg.matrix_power(P,5))==1
    assert (pts[4][1]<=np.linalg.matrix_power(Q,5)).all()
    chain=F(np.linalg.matrix_power(Q,5))
    naive=math.prod(F(np.linalg.matrix_power(P,i)@Q@np.linalg.matrix_power(P,4-i)) for i in range(5))
    assert chain != naive
    print("coarse chi^2, five cuts, false product",float(F(pts[4][1])),float(chain),float(naive))
    cases=0
    for i,j,k in product(range(3),repeat=3):
        for t in range(1,4):
            for u in range(1,5):
                a,b=(T(t)[h]*T(u)[:,k]/T(t+u)[h,k] for h in (i,j))
                assert sum(a)==sum(b)==1
                r=sum((a-b)**2/(2*(a+b)))
                pn=np.outer(a,b)
                J=np.sum((pn-pn.T)**2/(2*(pn+pn.T)))
                assert 0<=r<=J<=2*r-r*r<=1
                cases+=1
    print("rational single-arm tests",cases)


def signal(T, signs):
    K=lambda s:np.linalg.matrix_power(T,s)
    T2=K(2)
    eig,U=np.linalg.eigh(T)
    E=-np.log(eig)
    M=T@np.diag(signs)@T
    assert np.all(np.abs(M)<=T2+1e-14)
    W=U.T@M@U
    omega=E[None,:]-E[:,None]
    for b in (1,2,3,4):
        for d in (1,2,3):
            h=2*d
            R=6+2*b+h
            Z=np.trace(K(R))
            mu=eig[:,None]**(R-4)*W**2/Z
            Q=lambda s: np.trace(M.T@K(s)@M@K(R-s-4))/Z
            amp=.5*(Q(b)-Q(b+1)-Q(b+h)+Q(b+h+1))
            vals=.5*mu*np.exp(-b*omega)*np.expm1(-omega)*np.expm1(-h*omega)
            close(amp,vals.sum())
            H3,H4,J=layout(T,3,b,d)
            assert vals.min()>=-1e-24 and amp>0
            assert amp**2<=4*H4+1e-13
    print("12 fixed-source window tests")


def high_dimension():
    # A single step can reveal the relative sign on many independent spins.
    # Affinity of the two endpoint assignments on V spins.
    for volume in [1,8,64,512,4096]:
        lam=Fr(1,2)
        one=(1-lam**2/2)**volume
        block=(1-lam**16/2)**volume
        assert 0<one<block<1
        if volume==512:
            print("paired stationary endpoint affinities at V=512",float(one),float(block))


def run():
    for script in ('posterior.py','sewing.py'):
        path=Path(__file__).resolve().parent/script
        spec=importlib.util.spec_from_file_location('ym63'+path.stem,path)
        block=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(block)
        block.run()
    exact_swaps()
    high_dimension()
    raw,_,_,signs=parent_table()
    K=normal(raw)
    for w,b,d in [(1,2,1),(2,3,1),(3,4,2)]:
        triple=layout(K,w,b,d,True)
        values=swap(K,w,b,d,True)
        print("Z2 Wilson",w,b,d,"H3^2 H4^2 J",*[float(x) for x in triple],
              "Hswap^2 coarse refined",*[float(x) for x in values])
    signal(K,signs)
    rng=np.random.default_rng(0x6311)
    tests=0
    for m in [2,3,5,7]:
        for trial in range(16):
            F=rng.uniform(0.,1.,(m,m))
            T=normal(F@F.T+(.1+trial)*np.eye(m))
            for b in [1,2,3,6]:
                w,d=trial%3+1,trial%4+1
                vals=swap(T,w,b,d,True)
                Z=lambda k:np.trace(np.linalg.matrix_power(T,k))
                rhs=2*(2*Z(2*b)-Z(2*b+2*w)-Z(2*b+2*d))/Z(2*(w+b+d))
                assert vals[0]<=rhs+1e-12
                tests+=1
    print("full layout and swap, positive finite transfers",tests)
    print("all checks passed")


if __name__=="__main__":
    run()
