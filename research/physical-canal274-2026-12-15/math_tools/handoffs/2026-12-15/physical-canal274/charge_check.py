"""CHG6 and CCV4 by two evaluations. Logarithmic threshold checked on cylinders."""
import math
import numpy as np


def harmonic(k, a, l):
    w = np.pi * k / 2
    z = a + 1j*w
    val = 2*(l/z+np.expm1(-z*l)/z**2).real
    cap = (2*l*a+4)/(a*a+w*w)
    assert -1e-13 < val <= cap+1e-12
    # Integrate on two triangles reduced to the lag variable.
    compare = 2*np.dot(lagweights, (1-nodes)*np.cos(l*w*nodes)*np.exp(-l*a*nodes))*l*l
    assert abs(compare - val) < 3e-12
    return val


def cov():
    nh = 0
    for l in (.0004, .017, .125, .5):
        for a in (0., .01, .5, 2., 8., 31., 100., 500.):
            h = 0
            for k in range(1, 65):
                h += harmonic(k,a,l)/k
                assert h*(1+a) <= 12*math.log(2+min(k,a))
                nh += 1
    print("lag coefficients", nh)
    assert nh == 2048


def gaps():
    cases = 0
    for n in (5, 7, 10, 12):
        for bits in range(1, 2**n):
            sites = [i for i in range(n) if bits >> i & 1]
            gaps = [j-i for i,j in zip(sites, sites[1:]+[sites[0]+n])]
            w = n-max(gaps)
            for m in range(1,1+n//4):
                # Shift by half a mesh cell to avoid endpoint ambiguities.
                count = sum(all((2*i-2*j-1)%(2*n) < 2*m for i in sites)
                            for j in range(n))
                assert count == max(0, m-w)
                cases += 1
    print('circle one-gap checks', cases)


def weights():
    for n in range(1,9):
        m = 2**n
        # finite positive heat on iid bits with dyadic conditional averages
        ev = np.array([0]+[2**j * j**1.5 for j in range(1,n+1)])
        rank = np.array([1]+[2**(j-1) for j in range(1,n+1)])
        edges = np.arange(m)
        av = np.array([(edges[:,None]//(m>>j)==edges[None,:]//(m>>j))/(m>>j)
                       for j in range(n+1)])
        eig = np.diff(av, axis=0, prepend=np.zeros_like(av[:1]))
        assert np.array_equal(rank,np.trace(eig,axis1=1,axis2=2))
        heat = np.einsum("a,aij->ij",np.exp(-.07*ev),eig)
        assert heat.min() > 0 and abs(heat.sum(axis=0)-1).max() < 1e-12
        for alpha in (0,.25,.5,.75,1):
            cost = (1+ev)/np.log(2+ev)**alpha
            gram = np.einsum("a,aij->ij",cost,eig)/m
            representer = np.linalg.solve(gram,np.eye(m)[0])
            exact = np.sum(rank/cost)
            assert abs(representer[0]/exact-1)<1e-11
            v = representer/exact
            assert abs(v @ gram @ v-1/exact)<1e-10
    print("cylinder dual checks",40)
    j = np.arange(1.,50001.)
    loglam = np.log(2)*j+1.5*np.log(j)
    raw = .5/(j**1.5+np.exp(-np.log(2)*j))
    scores = []
    for alpha in (0,.25,.5,.75,1.):
        terms = raw*np.logaddexp(np.log(2),loglam)**alpha
        sums = terms.cumsum()
        scores.append(1/(1+sums[-1]))
    assert all(x>y for x,y in zip(scores,scores[1:]))
    print('min energy at 50000 levels', [round(x,7) for x in scores])


nodes, lagweights = np.polynomial.legendre.leggauss(112)
nodes = (nodes+1)/2
lagweights = lagweights/2
if __name__ == '__main__':
    cov()
    gaps()
    weights()
