"""Replay the centre jump tests and the integer diagonal certificates."""
import itertools
import math
from fractions import Fraction as Q
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import cube


def require(cond,label):
    if not cond:
        raise ArithmeticError(label)


def powers():
    h = Q(1)
    kappa = Q(2,3)
    root = Q(1,10)
    small = Q(17,80)
    rad = Q(3,8)
    local = Q(4,5)
    require(2*root < min(small,2*(rad-small)-root,2*local-h-rad,
                         3*local-2*h,2*h-2*local,kappa), "tilt and Hessian")
    require(rad<local/2 and root < small,"angular transfer")
    n = Q(47,30)
    require(n-kappa==1-root and n-2*root>1 and n-Q(1,4)>1,"contour cutoff")
    for m,v,l,top in [(Q(3,10),Q(9,10),Q(1,5),Q(4,5)),
                      (Q(1,5),Q(4,5),Q(0),Q(3,5))]:
        require(v>=m and h-3*m/2-v/2>=Q(1,12),"conditional coordinate")
        require(max(l+v-m,3*(m+v)/2-h,3*m+2*v-2*h)==top,"two-window estimate")
    for r in range(2,100):
        gamma=min(2*r-Q(107,30),Q(7,5)*r-Q(23,10))
        require(2*r-2-max(n,Q(9,10)+Q(3,5)*(r-1))==gamma>=Q(13,30),"rate comparison")
    print("tilt, contour and two-window exponents OK")


def finite_centre():
    # Fourier inversion and exact pushforward of a genuine jump law.
    from scipy.linalg import expm
    for d in [2,3,4]:
        a=np.array(list(itertools.product(range(d),repeat=3)))
        roots=np.exp(2j*np.pi*(a@a.T)/d)
        r=np.exp(-np.sum(np.minimum(a,d-a)**2,axis=1))
        r[0]=0.
        E=(1-roots.real)@r
        r0=-roots.conj().T@E/len(a)
        require(np.max(abs(r0[1:]-r[1:]))<1e-13,"inverse characters")
        for t in [.001,.4,7.,100.]:
            law=(roots.conj().T@np.exp(-t*E)).real/len(a)
            diff=(a[None,:,:]-a[:,None,:])%d
            j=diff@np.array([d*d,d,1])
            G=r[j]-r.sum()*np.eye(len(a))
            via=expm(t*G)[0]
            require(np.max(abs(via-law))<2e-13,"semigroup")
            if d==4:
                push=(a%2)@np.array([4,2,1])
                r2=np.bincount(push,weights=r)
                r2[0]=0
                b=np.array(list(itertools.product(range(2),repeat=3)))
                s=(-1)**(b@b.T)
                Q=(s@np.exp(-t*((1-s)@r2)))/8
                require(np.max(abs(Q-np.bincount(push,weights=law)))<1e-13,"cover")
        if d==2:
            d1,d2,d3=E[[1,3,7]]
            require(abs(3*d2-3*d1-d3+8*r[7])<5e-14,"three-way coefficient")
    # Positivity of the original symmetric transfer is insufficient in isolation.
    a=np.arange(4)
    P=np.array([.7,.149,.002,.149])[(a[:,None]-a[None,:])%4]
    eig=np.fft.fft(P[0]).real
    require(np.min(eig)>0 and np.min(P)>0,"positive finite comparison")
    require(np.fft.ifft(np.log(eig)).real[2]<-.03,"negative off-diagonal logarithm")
    print("three finite centre tables, positive semigroups, cover and sign counterexample OK")


def plane_test(k):
    # Raw finite momentum differences, no Poisson transform in this half of the test.
    val=lambda x: (x.lo+x.hi)/(2*cube.D)
    f,g=cube.coefficients(k)
    ts=np.array([.13,.75,1.5,2.,3.])
    F0=math.sqrt(k)*ts*(2*np.pi-ts)/(2*np.pi)+sum(val(b)*(1-np.cos(n*ts)) for n,b in enumerate(f))
    G0=math.sqrt(k)*(k+1)*ts**2*(2*np.pi-ts)**2/(96*np.pi)+sum(val(b)*(1-np.cos(n*ts)) for n,b in enumerate(g))
    err=[]
    for L in (8,16,32,64):
        def eval_phi(t):
            a=np.arange(L)
            z=np.sin(np.pi*a/L)**2
            y=np.sin((np.pi*a+t/2)/L)**2
            w=[y]*k+[z]*(3-k)
            return 2*L*np.arcsinh(np.sqrt(w[0][:,None,None]+w[1][None,:,None]+w[2][None,None,:]))
        f0=eval_phi(0)
        G1=(np.array([(eval_phi(t)-f0).sum() for t in ts])-F0)*L*L
        require(np.all(G1>0),"lattice sign")
        err.append(np.max(abs(G1-G0)))
    require(err[-1]<.003*k and all(u>3.9*v for u,v in zip(err,err[1:])),"scaled remainder")
    return list(map(float,err))


def diagonal():
    ref=[
        ("6.231862277415281858","2.215056998027966824","1.959156431547054946"),
        ("9.862564473180813970","5.805627624630542422","2.422909238950295577"),
        ("12.824899845324190314","9.993932426034276121","2.757456542729973569")
    ]
    for k in [1,2,3]:
        ans=cube.evaluate(k)
        for s,y in zip(ans[:3],ref[k-1]):
            require(cube.norm(s-Q(y))<Q(1,10**18),"printed interval")
        print("k",k,"S C T",*(x.line(20) for x in ans[:3]),"direct",plane_test(k))
    for x in (Q(64,25),Q(59,25)):
        y=cube.exp_box(cube.Box.of(-x))
        ratio=y*Q(46,45)**6
        total=8*10**6*45**6*y**45/(1-ratio)
        require(ratio.hi*8<cube.D and total.hi<(10**32 if x>Q(5,2) else 10**36),
                "omitted plane modes")
    print("integer intervals and 60 raw momentum tests OK")


if __name__=="__main__":
    powers()
    finite_centre()
    diagonal()
