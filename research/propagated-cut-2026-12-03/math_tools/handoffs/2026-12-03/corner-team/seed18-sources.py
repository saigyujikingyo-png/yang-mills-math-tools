"""Diagonal Wilson comparison checks.  Offline.  Python 3 + NumPy."""
from fractions import Fraction as Q
from itertools import product
import numpy as np


def cov(L, tilt=False, a=.25, b=.125):
    # On the diamond store (t+x,t-x) mod 2L.  Its periods are (L,+/-L).
    if tilt:
        reduce = lambda t, x: ((t+x) % (2*L), (t-x) % (2*L))
        points = [(d, k) for d in range(2*L) for k in range(2*L) if (d-k) % 2 == 0]
        reps = [((d+k)//2, (d-k)//2) for d,k in points]
    else:
        reduce = lambda t, x: (t % L, x % L)
        points = reps = list(product(range(L), repeat=2))
    index = {p:i for i,p in enumerate(points)}
    ix = lambda t,x: index[reduce(t,x)]
    A = np.zeros((len(points),)*2)
    for i,(t,x) in enumerate(reps):
        for u,v in product((-1,0,1), repeat=2):
            if u or v:
                A[i,ix(t+u,x+v)] += b/4 if u*v else a/2
    assert np.allclose(A,A.T) and np.allclose(A.sum(1),2*a+b)
    return np.linalg.inv(np.eye(len(points))-A), reps, ix


def mirrors():
    C,pts,ix = cov(8)
    def eig(C,pts,ix,half,refl):
        left = [(t,x) for t,x in pts if half(t,x)]
        cols = [ix(t,x) for t,x in left]
        rows = [ix(*refl(t,x)) for t,x in left]
        K = C[np.ix_(rows,cols)]
        assert np.max(abs(K-K.T)) < 3e-14
        return np.linalg.eigvalsh(K)[0]
    vals = [eig(C,pts,ix,lambda t,x: t<=4,lambda t,x:(-t,x)),
            eig(C,pts,ix,lambda t,x: 1<=t<=4,lambda t,x:(1-t,x))]
    # Two interior points, both at t+x=3 mod 8.
    bad = 2*(C[0,ix(3,3)]-C[0,ix(1,1)])
    assert bad < -.1
    # Exact Neumann series with row sum 20/32.  Bound the two remainders.
    counts = {(0,0):1}
    diff = Q(0)
    for k in range(61):
        diff += Q(counts.get((3,3),0)-counts.get((1,1),0),32**k)
        nxt = {}
        for (t,x),n in counts.items():
            for u,v in product((-1,0,1),repeat=2):
                if u or v:
                    y = (t+u)%8,(x+v)%8
                    nxt[y] = nxt.get(y,0)+n*(1 if u*v else 4)
        counts = nxt
    err = Q(5,8)**61 / (1-Q(5,8))
    assert 2*(diff+err) < -Q(1,10) and abs(float(diff*2)-bad) < float(2*err)
    C,pts,ix = cov(6,True)
    for s in (-1,1):
        vals.append(eig(C,pts,ix,lambda t,x:(t+s*x)%12<=6,
                        lambda t,x:(-s*x,-s*t)))
    assert min(vals)>-3e-14
    print('adapted and axial Gram minima', *(f'{v:.3g}' for v in vals))
    print('ordinary diagonal interior contrast', f'{bad:.12f}',
          'rigorous interval width',f'{float(4*err):.3g}')


def branches():
    # Odd and even moments on the two sheets of the diagonal shift.
    a,b = .25,.125
    alpha = 2*np.pi*np.arange(512)/512
    err = 0
    for k in np.linspace(-np.pi,np.pi,27):
        A, B = 1+b*np.sin(k/2)**2, 2*a*np.cos(k/2)
        R = np.sqrt(B*B+4*b*A)
        roots = (-B+np.array([R,-R]))/(2*b)
        weights = 1/(R*np.sqrt(roots**2-1))
        h = np.sign(roots)/(np.abs(roots)+np.sqrt(roots**2-1))
        w = np.exp(1j*k/2)*h
        assert np.allclose(w*w,np.exp(1j*k)*h*h)
        den = A-B*np.cos(alpha)-b*np.cos(alpha)**2
        for m,e in product(range(9),(0,1)):
            direct = np.mean(np.exp(1j*((2*m+e)*alpha+e*k/2))/den)
            predicted = weights @ (w**e*h**(2*m))
            err = max(err,abs(direct-predicted))
    assert err < 3e-14
    print('two-sheet moment error',f'{err:.3g}')


def pressure():
    # Exact enumeration of 4096 spins for the convex-pressure arithmetic only.
    P = np.array(list(product((-1.,1.),repeat=12)))
    arr = P.reshape(-1,3,4)
    action = .23*sum((arr*np.roll(arr,1,axis=i)).sum((1,2)) for i in (1,2))
    p,q = np.meshgrid(2*np.pi*np.arange(3)/3,2*np.pi*np.arange(4)/4,indexing='ij')
    f = abs(np.fft.fft2(arr))**2/12
    def quad(a,b):
        return (f/(1-a*(np.cos(p)+np.cos(q))-b*np.cos(p)*np.cos(q))).sum((1,2))/2
    X,Y = quad(.25,.125),quad(.32,.06)
    J,H = .35*X+.65*Y,-X+.24*Y
    def law(a):
        logZ = np.logaddexp.reduce(a)
        return logZ,np.exp(a-logZ)
    p0,w = law(action)
    s,c = .1,.2
    p1,v = law(action+s*J)
    p2,z = law(action+s*(J+c*H))
    rem = p1-p0-s*(w@J)
    assert abs(w@np.log(w/v)-rem)<2e-13
    assert s*c*(w@H)-rem<=p2-p1+1e-12<=s*c*(z@H)+2e-12
    print('pressure remainder per site',f'{rem/12:.10g}')


def thermal():
    rng=np.random.default_rng(1803)
    worst=0
    for N in (12,16,24,28):
        for _ in range(25):
            t = np.r_[1.,rng.uniform(.2,.74,6)]
            j = np.r_[1,rng.choice([-1,1],6)]
            A = rng.normal(size=(7,7))+1j*rng.normal(size=(7,7))
            d = t**((N/4-1)/2)
            B = d[:,None]*A*d[None,:]
            norm4 = np.linalg.norm(B.conj().T@B,'fro')**.5
            u = lambda m: np.sum(t[1:]**m)
            assert u(N/2)<1
            ratio = (j*t**(N/2-1))@A.diagonal()/((j*t**(N/2)).sum())
            bound = norm4*(u(N/3)**.75+u(N/2))/(1-u(N/2))
            worst = max(worst,abs(ratio-A[0,0])/bound)
    assert 0<worst<1
    # Expansion exponents, without evaluating the exponentially small tail.
    exps=[]
    for L in range(600,10001,2):
        M=44*(L//2-1)//25
        n=(25*M+22)//44
        assert M>=256 and L//2-2<=n<=L//2
        A=Q(M,M-n)*Q(L-n,M-n)**3
        assert A<6
        exps.append(A)
    print('twisted error/bound max',f'{worst:.8f}',
          'stretch exponent max',f'{float(max(exps)):.8f}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    mirrors()
    branches()
    pressure()
    thermal()
