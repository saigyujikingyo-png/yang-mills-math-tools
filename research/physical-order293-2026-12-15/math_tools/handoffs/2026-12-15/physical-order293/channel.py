"""Finite checks of OP1-6 on Gaussian and discrete sources, and the box geometry."""
from itertools import combinations, product
from math import log
import numpy as np

def shells(l, n, m):
    release = {}
    shell = {}
    for j in range(n//l):
        edges = set()
        for idx in product(range(l+1), *([range(-l-1, l+2)]*3)):
            q = ((j*l+idx[0]) % n,) + tuple(x % m for x in idx[1:])
            for d in range(4):
                y = list(idx)
                y[d] += 1
                if y[0] > l or max(y[1:]) > l+1:
                    continue
                if (d == 0 or 0 < idx[0] < l) and all(
                    abs(x) <= l for x in (*idx[1:], *y[1:])):
                    assert (q,d) not in release
                    release[q,d] = j
                else:
                    edges.add((q,d))
        shell[j] = edges
    period = (n,m,m,m)
    def adj(q, d):
        return tuple((x+(d==i)) % s for i,(x,s) in enumerate(zip(q,period)))
    for j, edges in shell.items():
        assert edges.isdisjoint(release)
        graph = {}
        for q,d in edges:
            r = adj(q,d)
            graph.setdefault(q, set()).add(r)
            graph.setdefault(r, set()).add(q)
        seen = set()
        stack = [((j*l)%n,0,0,0)]
        while stack:
            q = stack.pop()
            if q not in seen:
                seen.add(q)
                stack.extend(graph[q]-seen)
        assert seen == set(graph)
    checked = 0
    for q in product(*map(range,period)):
        for i,j in combinations(range(4),2):
            p = ((q,i), (q,j), (adj(q,i),j), (adj(q,j),i))
            labs = {release[e] for e in p if e in release}
            assert len(labs)<=1
            for lab in labs:
                assert all(e in release or e in shell[lab] for e in p)
            checked += 1
    return checked

print("OP5 faces in wrapped/full and partial cylinders",
      sum(shells(*args) for args in ((2,6,8),(2,7,8),(3,9,10),(3,11,10))))

def info(p):
    return (p*np.log(p/p.sum(1,keepdims=True)/p.sum(0,keepdims=True))).sum()

def finite(k, rho, theta):
    signs = np.array(list(product((-1., 1.),repeat=k)))
    p = np.prod((1+rho*signs[:,1:]*signs[:,:-1])*.5,axis=1)*.5
    assert abs(p.sum()-1)<1.e-12
    payoff = signs@signs.T
    q = np.full(2**k,1/2**k)
    tilts = np.exp(theta*payoff)
    for _ in range(900):
        z = tilts @ q
        ratio = (p/z) @ tilts
        if max(ratio) < 1+1.e-9:
            break
        q *= ratio
        q /= q.sum()
    z = tilts@q
    joint = (p/z)[:,None]*tilts*q[None,:]
    assert abs(joint.sum()-1)<1.e-12
    val = np.sum(joint*payoff)
    dual = theta*val-p@np.log(z)-log(max((p/z)@tilts))
    cost = info(joint)
    assert dual<=cost+1.e-12
    assert cost <= theta*val-p@np.log(z)+1.e-12
    a = np.array([[1+rho,1-rho],[1-rho,1+rho]])*.25
    charges = sum(info(np.array([joint[signs[:,j]==s].sum(0) for s in (-1.,1.)]))
                  for j in range(k))
    assert charges <= cost + (k-1)*info(a) +1.e-12
    return cost/k, dual/k

results = [finite(k,rho,t) for k in range(1,6) for rho in (0.,.25,.7,-.65)
           for t in (.12,.35,.67,1.11)]
assert max(a-b for a,b in results)<.0005
print('OP1/IF2 discrete block bracketing',len(results),'max interval',max(a-b for a,b in results))

p = np.arange(16) * (2*np.pi/16)
a, b, d, f = [2-2*np.cos(v) for v in np.meshgrid(p,p,p,p,indexing='ij',sparse=True)]
den = a+b+d+f
den[0,0,0,0] = 1.
cov = np.fft.ifftn((a+b)/den).real
for l in range(1,8):
    idx = np.arange(2*l)
    r = (idx[:,None]//2 - idx[None,:]//2) % 16
    dy = (idx[:,None]%2 - idx[None,:]%2) % 16
    c = cov[r,dy,0,0]
    assert np.linalg.eigvalsh(c).min()>=1/16
    for cut in range(2,2*l,2):
        cov1 = c[:cut,:cut]
        cov2 = c[cut:,cut:]
        off = c[:cut,cut:]
        def ld(x):
            sign, val = np.linalg.slogdet(x)
            assert sign>0
            return val
        val = 1.5*(ld(cov1)+ld(cov2)-ld(c))
        assert 0<= val <= 384*np.sum(off**2)
        schur = cov1 - off@np.linalg.solve(cov2,off.T)
        assert np.linalg.eigvalsh(schur).min()>=1/16
        assert abs(val-1.5*(ld(cov1)-ld(schur)))<2e-12
print('OP4 21 Gaussian double cuts verified')
