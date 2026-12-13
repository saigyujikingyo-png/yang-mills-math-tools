"""Independent checks of entropy sewing and free thermal dispersion."""
import math
import numpy as np


def entropy(p):
    p = p[p>0]
    return -np.sum(p*np.log(p))


def sewing(rng, cases=250):
    for i in range(cases):
        d, a, b = rng.integers(2, 6, 3)
        C = rng.uniform(.01,1.,(d,d+1))
        K = C @ C.T
        vals, vecs = np.linalg.eigh(K)
        K /= vals[-1]
        v = np.abs(vecs[:,-1])
        P = K*v[None,:]/v[:,None]
        assert abs(P.sum(axis=1)-1).max()<1e-12
        z = (K*K).sum()
        p = rng.exponential(1.,(a,d,d,b))
        p /= p.sum()
        L, B = p.sum(axis=(2,3)), p.sum(axis=(0,1))
        x, y, xy = L.sum(axis=0), B.sum(axis=1), p.sum(axis=(0,3))
        plus = L[:,:,None,None]*P[None,:,:,None]*(B/y[:,None])[None,None,:,:]
        minus = B[None,None,:,:]*P.T[None,:,:,None]*(L/x)[...,None,None]
        div = np.sum(p*np.log(p**2/(plus*minus)))
        I, J = entropy(L)+entropy(B)-entropy(p), entropy(x)+entropy(y)-entropy(xy)
        ref = 2*I-J+np.sum(xy*np.log(xy*z/K**2))-math.log(z)
        assert abs(div-ref)<1e-12
        assert div+math.log(z) >= I-1e-12
        tau = rng.exponential(1.,(a,d,a,d))
        tau += tau.transpose(2,3,0,1).copy()
        tau /= tau.sum()
        Hc = entropy(tau.sum(axis=(1,2,3)))
        Hcd = entropy(tau.sum(axis=(1,3)))
        Hcld = entropy(tau.sum(axis=3))
        Hcdf = entropy(tau.sum(axis=1))
        info = 2*Hc-Hcd
        cond = Hcld+Hcdf-entropy(tau)-Hcd
        assert abs(info+2*(Hcld-Hc)-entropy(tau)-cond)<1e-12
        assert cond>=-1e-12
    return cases


def winding(rng):
    count = 0
    for n in [1,2,3,4,8,17,24,33,64,129]:
        for omega,theta in rng.uniform([.01,-math.pi],[2.,math.pi],(80,2)):
            theta_grid = (theta+2*math.pi*np.arange(n))/n
            value = np.log(2*(math.cosh(omega)-np.cos(theta_grid))).sum()
            expected = math.log(2*(math.cosh(n*omega)-math.cos(theta)))
            assert abs(value-expected)<1e-10
            assert value>=math.log(2*(math.cosh(n*omega)-1))-1e-10
            count += 1
    return count


def dispersion(n, nodes):
    # Integrate the *difference* up to the face or 110. For n >= 16
    # the continuum tail outside the face needs no numerical correction.
    x, w = np.polynomial.legendre.leggauss(nodes)
    x, w = .5*(1+x), .5*w
    end = min(n*math.pi,110)
    xx, yy = x[:,None], x[None,:]
    def phi(z):
        return -np.log(-np.expm1(-z))
    terms = []
    for t, weight in zip(end*x, end*w):
        s = t/(2*n)
        h = np.sin(s)**2+np.sin(s*xx)**2+np.sin(s*yy)**2
        a = 2*n*np.arcsinh(np.sqrt(h))
        b = t*np.sqrt(1+xx**2+yy**2)
        correction = np.sum((phi(a)-phi(b))*w[:,None]*w[None,:])
        terms.append(t*t*weight*correction)
    return n*n*6/math.pi**3*math.fsum(terms)


def main():
    rng = np.random.default_rng(290132)
    print("two entropy identities",sewing(rng),"winding",winding(rng))
    target = 8*math.pi**4/945
    errors = []
    for n in (16,32,64,128,256):
        a, b = dispersion(n,56), dispersion(n,84)
        print("n^2 correction",n,round(a,10),round(b,10))
        errors.append(abs(b-target))
        assert abs(a-b)<2e-7
    assert all(t < s*.30 for s,t in zip(errors,errors[1:]))
    assert errors[-1]<1.5e-4
    print("per colour",math.pi**2/45,"free correction",target)


if __name__ == '__main__':
    main()
