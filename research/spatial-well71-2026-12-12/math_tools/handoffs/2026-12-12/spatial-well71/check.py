"""Deterministic checks of the slow/fast split and the contractible observables.
Run at the project root with OPENBLAS_NUM_THREADS=1 python3 -B .../check.py.
No chain files and no network are used.
"""
import itertools
import math
from fractions import Fraction as F

import numpy as np


def close(actual, target, tol=2e-10):
    err = np.max(np.abs(actual - target))
    assert err < tol, (err, tol)
    return float(err)


def curl_table(lengths):
    dims = tuple(lengths)
    vertex = list(np.ndindex(*dims))
    order = {v: i for i, v in enumerate(vertex)}
    n = len(vertex)
    shift = np.array([[order[tuple((v[j]+(j==i))%dims[j] for j in range(3))]
                       for i in range(3)] for v in vertex])
    curl = np.zeros((3*n, 3*n))
    grad = np.zeros((3*n, n))
    for p in range(n):
        for i in range(3):
            grad[3*p+i, p] = 1
            grad[3*p+i, shift[p, i]] = -1
        for a, (i,j) in enumerate(itertools.combinations(range(3),2)):
            b = curl[3*p+a]
            b[[3*p+i,3*shift[p,i]+j]] = 1
            b[[3*p+j,3*shift[p,j]+i]] = -1
    return curl, grad


def check_fast():
    out = []
    for dims in [(4,4,4), (4,5,4), (4,4,7), (5,5,6)]:
        n = math.prod(dims)
        curl, grad = curl_table(dims)
        close(curl @ grad, np.zeros((3*n,n)))
        squared = np.linalg.eigvalsh(curl.T @ curl)
        laplace = np.linalg.eigvalsh(grad.T @ grad)
        p = np.array(list(np.ndindex(*dims)))
        ell = np.sort(4*(np.sin(np.pi * p/np.array(dims))**2).sum(axis=1))
        close(laplace, ell)
        close(squared, np.r_[np.zeros(n+2),np.repeat(ell[1:],2)])
        omega = 2*np.arcsinh(np.sqrt(ell[1:])/2)
        b = np.sinh(omega)
        c = 1 + ell[1:]/2
        # Integrating exp[-(c(x²+y²)-2xy)/2] against exp[-b y²/2].
        close(c-1/(c+b), b)
        close((c+b)**(-.5), np.exp(-omega/2))
        close(1/(c+b), np.exp(-omega))
        # Real conjugate momenta must both count in the determinant.
        fast = 2*np.arcsinh(np.sqrt(squared[n+2:])/2)
        close(.5*fast.sum(), omega.sum())
        assert (1-np.exp(-omega.min()))*max(dims) > 1
        out.append((dims, round(-3*omega.sum(), 6)))
    return out


def algebra(n):
    out = []
    for a, b in itertools.combinations(range(n), 2):
        m = np.zeros((n,n), dtype=complex)
        m[a,b] = math.sqrt(n/2)
        out.extend([m-m.T, 1j*(m+m.T)])
    for a in range(1,n):
        m = [1]*a+[-a]+[0]*(n-a-1)
        out.append(1j*np.diag(m)*math.sqrt(n/(a*(a+1))))
    out = np.array(out)
    q = out.reshape(len(out),-1)
    close((q @ q.conj().T).real/n, np.eye(len(out)))
    return out


def bracket(x, y):
    return x@y-y@x


def pairing(x, y):
    return (x.conj()*y).sum().real / x.shape[-1]


def build_readout(xs):
    b = [bracket(xs[i],xs[j]) for i,j in itertools.combinations(range(3),2)]
    return b, [bracket(x,z) for x in xs for z in b]


def solve_readout(generators, b, c):
    # Only two of the three B values are needed almost everywhere.
    design = np.array([[bracket(z,w) for w in b[:2]] for z in generators])
    design = design.reshape(len(generators), -1).T
    real = lambda u: np.concatenate([u.real, u.imag],axis=0)
    mat = real(design)
    sing = np.linalg.svd(mat,compute_uv=False)
    assert sing[-1] > 1.e-6 * sing[0]
    out = []
    for i in range(3):
        target = real(np.array(c[3*i:3*i+2]).reshape(-1))
        v = np.linalg.lstsq(mat, target, rcond=None)[0]
        out.append(np.einsum('i,ijk->jk',v,generators))
    return np.array(out)


def shifted_exp(a):
    # Work with exp(a)-I throughout. Direct subtraction would swamp the
    # two nested brackets in (34).
    result = np.zeros_like(a)
    v = np.eye(len(a),dtype=complex)
    for j in range(1,20):
        v = v @ a / j
        result += v
    return result


def loop(xs):
    total = np.zeros_like(xs[0])
    for x in xs:
        shifted = shifted_exp(x)
        total = total + shifted + total @ shifted
    return total


def comm(u, v):
    ans = bracket(u,v)
    ans += ans @ u.conj().T
    ans += ans @ v.conj().T
    return ans


def lie(x):
    a = (x-x.conj().T)/2
    return a-np.eye(len(x))*np.trace(a)/len(x)


def check_words(rng):
    vals = {}
    for n in (2,3,4,5):
        generators = algebra(n)
        record = []
        for _ in range(12):
            xs = np.einsum('ij,jkl->ikl', rng.normal(size=(3,len(generators))),
                           generators)/n
            b, c = build_readout(xs)
            close(solve_readout(generators,b,c), xs)
            # An explicit blindness test. The first brackets cannot distinguish
            # the two triples. The second brackets carry the missing sign.
            bs, cs = build_readout(-xs)
            close(np.array(bs),np.array(b))
            close(np.array(cs),-np.array(c))
            if n == 2:
                for a in b+c:
                    for v in b:
                        close(pairing(a,v), -np.trace(a@v).real/2)
                for w in b:
                    close(np.trace(w@w).real/2, np.linalg.det(w).real*(-1))
            dims = (4,5,6)
            noise = [np.einsum('ij,jkl->ikl', rng.normal(size=(m,len(generators))),
                              generators)/n for m in dims]
            errs = []
            for beta in (2.**36, 2.**60, 2.**84):
                k = (beta * math.prod(dims))**(-1/3)
                tau = beta**(-.5)
                hs = [loop(k*x+tau*z) for x,z in zip(xs,noise)]
                pairs = list(itertools.combinations(range(3),2))
                raw = [comm(hs[i],hs[j]) for i,j in pairs]
                b1 = [lie(w)/(dims[i]*dims[j]*k*k) for w,(i,j) in zip(raw,pairs)]
                c1 = [lie(comm(hs[l],w))/(dims[l]*dims[i]*dims[j]*k**3)
                       for l in range(3) for w,(i,j) in zip(raw,pairs)]
                errs.append(float(np.linalg.norm(np.array(b1+c1)-np.array(b+c))))
            assert errs[1]<.12*errs[0] and errs[2]<.12*errs[1],errs
            record.append(errs)
        vals[n] = np.round(np.max(record,axis=0),7).tolist()
    return vals


def check_magnetic(rng):
    # A direct plaquette calculation uses signed links. The average below
    # tests a full colour contraction, not a random flat background.
    dims = (4,5,4)
    pairs = list(itertools.combinations(range(3),2))
    vol = math.prod(dims)
    curl, grad = curl_table(dims)
    sq, basis = np.linalg.eigh(curl.T @ curl)
    assert min(sq[vol+2:]) > 0.05
    generators = algebra(2)
    q = np.einsum('ij,jkl->ikl',rng.normal(size=(3,3)),generators)
    def terms(h):
        total = 0.
        linear = 0.
        for i,j in pairs:
            links = [h[...,i,:,:], np.roll(h[...,j,:,:],-1,axis=i),
                     -np.roll(h[...,i,:,:],-1,axis=j), -h[...,j,:,:]]
            bg = [q[i],q[j],-q[i],-q[j]]
            first = sum(links)
            second = sum((bracket(links[k],bg[l])+bracket(bg[k],links[l]))/2
                          for k,l in itertools.combinations(range(4),2))
            total += pairing(first,second)
            linear += pairing(first,bracket(q[i],q[j]))
        return total, linear
    norms = []
    for _ in range(10):
        modes = rng.normal(size=(2*(vol-1),3))
        hsv = (basis[:,vol+2:] @ modes).reshape(*dims,3,3)
        hs = np.einsum('...i,ijk->...jk',hsv,generators)
        traces = []
        for j in range(3):
            traces.append(terms(hsv[...,0,None,None]*generators[j])[0])
        close(sum(traces),0.)
        value,linear=terms(hs)
        close(linear,0.)
        norms.append(abs(value))
    assert max(norms)>1.
    return round(max(norms),6)


def check_orders():
    # Each bound is a power of beta in the worst admissible box.
    l = F(1,100)
    v = 3*l
    h = F(1,3)+l
    assert F(1,4)-v/2 > 0
    assert h+11*l < F(1,2)
    assert h+v < F(1,2)
    assert F(1,4) > 12*l+3*v/2
    assert F(1,12)-l-F(1,2)*l > F(1,24) > v
    assert F(1,6) > F(7,2)*l
    assert F(1,8)-F(3,2)*l-F(5,4)*v == F(29,400) > F(1,24)
    assert F(1,12)-l/2 >= h/5
    return {'remainder': str(F(1,2)-h-11*l),
            'cutoff': str(F(1,12)-F(3,2)*l-F(1,24)),
            'trace': str(F(1,24)-v)}


def check_sector():
    # Tensor model with an exactly soluble splitting below the kappa scale.
    e = np.array([1.3,1.75,1.75,3.,4.,5.])
    t = 1.7
    for z in (1,2,3,5,7):
        for n in (8,16,32):
            k=t/n
            K=np.diag(np.exp(-k*e))
            g=1-np.exp(-n)
            r=(np.ones((z,z))/z)*(1-g)+np.eye(z)*g
            m=np.kron(K,r)
            fast=np.linalg.eigvalsh(m)
            close((fast**n).sum(),(1+(z-1)*g**n)*np.exp(-t*e).sum())
            close(np.trace(np.linalg.matrix_power(K,n)),np.exp(-t*e).sum())
            if z>1 and n<=16:
                assert -math.log(fast[-2]/fast[-1]) < .01*k*(e[1]-e[0])
            assert np.min(fast)>0.


def main():
    rng=np.random.default_rng(710039)
    print("Comparison exponents", check_orders())
    print("Fast log levels (SU2)",check_fast())
    print("Mixed derivative before contraction", check_magnetic(rng))
    print("Scaled Wilson group commutators and nested commutators",check_words(rng))
    check_sector()
    print("All small-box comparison checks passed. No four-dimensional extrapolation.")


if __name__=="__main__":
    main()
