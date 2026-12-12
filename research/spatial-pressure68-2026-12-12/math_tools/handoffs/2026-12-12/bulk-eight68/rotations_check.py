"""Unit quaternions, conditional data, and the signs in the two transport maps."""
from itertools import product
from math import pi
import numpy as np


def mul(x, y):
    u, v = x[..., 1:], y[..., 1:]
    a, b = x[..., :1], y[..., :1]
    return np.concatenate([a*b-(u*v).sum(axis=-1, keepdims=True),
                           a*v+b*u+np.cross(u,v)], axis=-1)


def inv(x):
    return x * np.array([1.,-1.,-1.,-1.])


def many(*xs):
    y = xs[0]
    for x in xs[1:]:
        y = mul(y, x)
    return y


def norm(x):
    return np.linalg.norm(x, axis=-1, keepdims=True)


def uq(x):
    return x / norm(x)


def expq(v):
    return np.concatenate([np.cos(norm(v)), np.sinc(norm(v)/pi)*v],axis=-1)


def adj(x, y):
    return many(x, np.concatenate([y[...,:1]*0,y],axis=-1), inv(x))[...,1:]


def quaternions():
    rng = np.random.default_rng(684508)
    n = 340
    one = np.array([1.,0.,0.,0.])
    def group():
        return uq(rng.normal(size=(n,4)))
    for k in (1,2,3,7):
        x = [group() for _ in range(k+1)]
        edge_o = [group() for _ in range(k)]
        edge_z = [group() for _ in range(k)]
        ho, hz = many(*edge_o), many(*edge_z)
        left = many(x[0], hz, inv(x[-1]), inv(ho))
        out = one
        frame = one
        for l in range(k):
            step = many(x[l], edge_z[l], inv(x[l+1]), inv(edge_o[l]))
            out = many(out, frame, step, inv(frame))
            frame = mul(frame, edge_o[l])
        assert np.max(norm(left-out)) < 1e-13
        lower, upper = [group() for _ in range(2)]
        turned = many(lower, ho, inv(upper))
        assert np.max(norm(many(inv(turned),lower,ho)-upper)) < 1e-13
    alpha = rng.uniform(size=(n,1))
    ez = pi*uq(rng.normal(size=(n,3)))
    ew = pi*uq(rng.normal(size=(n,3)))
    assert np.max(norm(expq(ez)+one)) < 2e-15
    v = group()
    g = many(v,expq(alpha*ew),inv(v))
    assert np.max(norm(expq(alpha*ez)-g)-norm(ez-adj(v,ew))) < 1e-13
    assert np.max(norm(g-expq(alpha*adj(v,ew)))) < 1e-14
    for t in (.001,.05,.125):
        x, y, hz, hw = (group() for _ in range(4))
        g1 = expq(alpha*ez)
        g2 = expq(np.minimum(1,alpha+t)*ew)
        old = norm(hz-many(x,hw,inv(y)))
        new = norm(mul(g1,hz)-many(x,g2,hw,inv(y)))
        assert np.max(new-old-norm(ez-adj(x,ew))-t*pi)<1e-12
    print("SU(2) products",4*n,"moving slab edges",3*n)


def prefixes():
    rng = np.random.default_rng(687)
    atoms = rng.normal(size=(2048,8))
    atoms -= atoms.mean(axis=1,keepdims=True)
    orders = ((1+atoms.cumsum(axis=1).argmax(axis=1))[:,None]+np.arange(8))%8
    after = np.take_along_axis(atoms, orders, axis=1)
    assert np.max(after.cumsum(axis=1)) < 6e-15
    for n in (2,3):
        pts = list(product(range(n),repeat=3))
        hits = {}
        for a,b in product(pts,repeat=2):
            x = list(a)
            for j in range(3):
                while x[j] != b[j]:
                    d = int(np.sign(b[j]-x[j]))
                    x[j] += min(0,d)
                    edge = (tuple(x),j)
                    hits[edge] = hits.get(edge,0)+1
                    x[j] += max(0,d)
        assert max(hits.values())<=n**4
    radii = np.linspace(0,4,901)
    for freq in (1,2,17,4097,2**22):
        c = 2*pi*freq
        deriv = 4*pi*(np.sin(c*radii)/c+radii*np.cos(c*radii))
        assert np.max(np.abs(deriv))<=4*pi*(4+1/c)
    print("prefix schedules",len(atoms),"cube edge congestion",max(hits.values()))


def information():
    # A two-direction binary periodic gauge law, for exact finite identities only.
    # Three spatial sites and three time slices, each with X and h.
    n = 3
    table = np.arange(1 << 18, dtype=np.uint32)[:,None]
    state = ((table >> np.arange(18)) & 1).astype(np.uint8).reshape(-1,2,n,n)
    x, h = state[:,0],state[:,1]
    flux = x ^ np.roll(x,-1,axis=1) ^ h ^ np.roll(h,-1,axis=2)
    weight = np.exp(-.77 * flux.sum(axis=(1,2)))
    weight /= weight.sum()
    def entropy(*obs):
        code = np.zeros(len(table),dtype=int)
        for m in obs:
            for bit in m.T:
                code = 2*code+bit
        p = np.bincount(code, weights=weight)
        return -np.dot(p[p>0], np.log(p[p>0]))
    def mutual(a,b):
        return entropy(a)+entropy(b)-entropy(a,b)
    for k in (1,2):
        hz = np.bitwise_xor.reduce(h[:,:k],axis=1)
        yk = hz ^ x[:,k] ^ np.roll(hz,-1,axis=1)
        a = mutual(x[:,0], yk)
        b = mutual(x[:,0],x[:,k])
        c = entropy(hz)+entropy(x[:,0],x[:,k])-entropy(hz,x[:,0],x[:,k])
        assert abs(a-b-c) < 5e-11
        assert abs(entropy(hz)-3*np.log(2.))<1e-11
        assert abs(mutual(hz,x[:,0]))<2e-11
        assert abs(mutual(hz,x[:,k]))<2e-11
        e = hz[:,1:] ^ hz[:,:-1]
        assert abs(entropy(hz,x[:,0],x[:,k])-entropy(e,x[:,0],x[:,k])
                   - np.log(2.))<5e-11
        print("binary periodic law",len(table),"k",k,
              "aligned / unaligned / difference",*[f"{u:.9f}" for u in (a,b,c)])


def run():
    quaternions()
    prefixes()
    information()


if __name__ == "__main__":
    run()
