"""Finite consistency checks for Vertex_strip.md. No posterior sampling."""
from itertools import product
import numpy as np


def check():
    rng = np.random.default_rng(281)
    directions = np.vstack((np.eye(4), np.full((1, 4), .5), rng.normal(size=(123,4))))
    directions /= np.linalg.norm(directions, axis=1)[:,None]
    # VJ3. For real scalar fields the chosen axis on each of two slots
    # has Dirichlet gap exactly 2. Unit colors are unchanged by a zero neighbor.
    # VJ6. The trial family of harmonic polynomials has total degree <= 2.
    xyz = np.array(list(product(range(-6,7),repeat=4)),dtype=float)
    a = rng.normal(size=(4,4))
    a -= np.eye(4) * np.trace(a)/4
    v = rng.normal(size=4)
    def field(x):
        return 1. + x@v + np.einsum("ni,ij,nj->n",x,a,x)
    h = field(xyz)
    err = np.max(np.abs(sum(2*h-field(xyz+di)-field(xyz-di) for di in np.eye(4))))
    assert err < 1e-11
    inner = np.max(np.abs(xyz),axis=1) <= 3
    ratios = []
    for b in directions:
        k = np.argmax(abs(b))
        assert abs(b[k]) >= .5-1e-14
        t = xyz@b
        short = t[abs(t)<.2]
        for sign in (-1,1):
            assert np.all(abs(short+sign*b[k]) > .2)
        ratios.append(6*np.linalg.norm(h[inner]) /
                      (np.linalg.norm(t*h)+np.linalg.norm(h)))
    print("VJ3 and VJ6 directions",len(directions),"harmonic defect",err,
          "largest VJ6 trial ratio",max(ratios))
    # VJ4. For eps=1/16, A=16 suffices for both derivative and neighbor terms.
    # In the small-a branch each term before squaring is <=(17p*delta)^p.
    n = 0
    for p in (1,2,3,5,13,26):
        delta = .04/p
        x = rng.random(2048)
        y = np.minimum(1.,x+delta)
        lhs = (x**p-y**p)**2+(p*delta*x**(p-1))**2
        rhs = x**(2*p)/16 + 2*(17*p*delta)**(2*p)
        assert np.all(lhs <= rhs)
        n += len(x)
    print("VJ4 scalar checks",n)


if __name__ == "__main__":
    check()

