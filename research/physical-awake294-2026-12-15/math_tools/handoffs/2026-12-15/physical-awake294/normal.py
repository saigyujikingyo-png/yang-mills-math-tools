"""N3–15. Exact Haar and odds checks, with a separate finite Gaussian test."""
from fractions import Fraction as F
from itertools import product
from math import comb
import numpy as np


def exact():
    # Axial points on S3 integrate linear and quadratic coordinates exactly.
    q8 = tuple(range(8))
    def mult(l, r):
        a, b = l // 2, r // 2
        minus = int(a*b != 0 and (b-a) % 3 != 1)
        return 2*(a ^ b) + ((l ^ r ^ minus) & 1)
    def real(x):
        return int(x == 0) - int(x == 1)
    def bar(x):
        return x ^ int(x >= 2)
    assert all(mult(x, bar(x)) == 0 for x in q8)
    assert all(mult(x, mult(y,z)) == mult(mult(x,y),z)
               for x,y,z in product(q8, repeat=3))
    for r in q8:
        for s in q8:
            x = [2*real(mult(a,r)) for a in q8]
            y = [2*real(mult(a,s)) for a in q8]
            assert sum(x) == 0 and sum(v*v for v in x) == 8
            assert sum(a*b for a,b in zip(x,y)) == 8*real(mult(r,bar(s)))
        assert sum(real(mult(r,bar(s))) for s in q8) == 0
    trials = 0
    for k in range(1,45):
        for j in range(1,21):
            d = F(j,5)
            x = F(k,11)
            g = (1+d)*x/(1+d*x)
            assert 1/g == (1/x+d)/(1+d)
            assert g <= (x+d)/(1+d)
            z = d*x
            assert z/(1+z) <= min(z,1) <= 2*z/(1+z)
            trials += 1
    for n in range(1,40):
        for a in range(1,8):
            p=F(1,2**a)
            assert sum(comb(n,k)*p**k for k in range(n+1)) == (1+p)**n
    for i in range(-80,81):
        y = F(i,40)
        f = lambda u: u*(1-u)/2-u*y
        a=min(F(1),max(F(0),F(1,2)-y))
        assert f(a) == a*a/2+max(0,F(1,2)-y-a)
        for j in range(41):
            b=F(j,40)
            assert f(a) >= f(b)+(b-a)**2/2
            trials += 1
    print('N3 N5 N6 rational trials',trials)


def integration():
    x, w = np.polynomial.hermite_e.hermegauss(60)
    z=np.asarray(list(product(x,x)))
    w=np.outer(w,w).ravel()
    w=w/w.sum()
    rng = np.random.default_rng(109482)
    trials=0
    for j in range(72):
        m=2+j%6
        v=rng.uniform(-.73,.73,(m,2))
        v[0]=0
        pi=rng.uniform(.2,2,m)
        pi=pi/pi.sum()
        a=np.sum(v*v,axis=1)
        maxsq=max(a)
        mean=pi@v
        ell=z@v.T-a/2
        law=np.exp(ell)@pi
        assert abs(w@law-1)<2e-13
        logl=np.log(law)
        d=-w@logl
        rev=w@(logl-ell@pi)
        assert abs(d+rev-pi@a/2)<2e-12
        lower=np.log(pi@np.exp((pi@a-a)/2))
        upper=(pi@a-mean@mean)/2+np.log(pi@np.exp(mean@mean-v@mean))
        assert lower-2e-12<=rev<=upper+2e-12
        for t in np.linspace(0,1,11):
            f=np.log(w@np.exp(t*logl))
            assert -t*pi@a/2+t*t*(mean@mean)/2-1e-10<=f
            assert f<=-t*d+t*t*maxsq/2+1e-10
            trials+=1
        for s in [.13,.41,.89,1.,1.71]:
            e=np.exp(np.sqrt(s)*(z@v.T)-s*a/2)*pi
            post=e/e.sum(axis=1)[:,None]
            score=post@v
            direct=w@(np.sum(z*score,axis=1)/np.sqrt(s)-post@a)
            assert abs(direct+w@np.sum(score*score,axis=1))<2e-10
            trials+=1
    print('N10 N11 N13 N15 two-dimensional numerical checks',trials)


def exchange():
    # Three dependent signs with pairwise orthogonal moments.
    u=np.array(list(product((-1.,1.),repeat=3)))
    z=u*np.roll(u,1,axis=1)
    assert np.array_equal(z.T@z,8*np.eye(3)) and np.all(z.prod(axis=1)==1)
    g,w=np.polynomial.hermite_e.hermegauss(14)
    x=np.asarray(list(product(g,g,g)))
    a=np.array(list(product(w,w,w))).prod(axis=1)
    a=a/a.sum()
    p=np.array([.24,.53,.23])
    v=np.array([[1,.4,.7],[-1,.1,-.8],[.5,.9,.3]])
    def read(y,t):
        r=np.exp(t*(y@v.T)-t*t*np.sum(v*v,axis=1)/2)@p
        return np.vstack([np.log(r),np.sqrt(r),1/r,r/(1e-7+r),r/(1e7+r)])
    for y in (1/4,1/8,1/16,1/32,1/64,1/128):
        ref=read(x,y)@a
        raw=read(z,y).mean(axis=1)
        assert abs(raw[0]-ref[0])<=2*y**3
        assert max(abs(np.log(raw[1:]/ref[1:])))<=2*y**3
        assert .01*y**3<raw[4]/ref[4]-1
    print('N7 N8 dependent signs with joint third moment one, 6 scales')


if __name__ == '__main__':
    exact()
    integration()
    exchange()
