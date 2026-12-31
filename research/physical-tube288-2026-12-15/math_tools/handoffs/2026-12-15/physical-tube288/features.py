"""Finite consistency tests for two-copy positive features. Does not simulate the Wilson measure."""
from collections import defaultdict
from itertools import product
import numpy as np

rng = np.random.default_rng(288)
tol = 2e-11
def near(a, b):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def positive_features():
    # T3 through T5 on point clouds, with a real, entrywise positive PSD remainder.
    n = 12
    x = rng.normal(size=(n, 4))
    x /= np.linalg.norm(x, axis=1)[:, None]
    z = rng.uniform(size=(n, 8))
    for beta in (0.7, 3., 20., 100.):
        differences = x[:, None, :] - x[None, :, :]
        joint = (z @ z.T) * np.exp(-beta * (differences**2).sum(-1) / 2)
        joint /= joint.sum()
        for _ in range(8):
            u = rng.normal(size=4)
            u /= np.linalg.norm(u)
            t = rng.uniform(0.1, 2.)
            a = t * (x @ u)
            assert (joint * np.cosh(a[:, None] - a[None, :])).sum() <= np.exp(t*t/(2*beta)) + tol
            f = np.sin(a)
            noise_var = .5 * np.expm1(t*t/beta) + .5 * (1.-np.exp(-t*t/beta))*np.cos(2*a)
            d2 = (joint * (f[:, None]-f[None, :])**2).sum()
            assert d2 <= joint.sum(0) @ noise_var + tol
    print("T3–5   32 exponential and 32 zero-bias variance tests")


def generators(ell):
    m = ell+1
    a = np.sqrt(np.arange(1,m)*np.arange(m-1,0,-1))
    up = np.diag(a, k=1)
    return (1j*(up+up.T), up-up.T, 1j*np.diag(np.arange(ell,-ell-1,-2)))


def spin_pair():
    for ell in range(8):
        js = generators(ell)
        ident = np.eye(ell+1)
        c = ell*(ell+2)
        near(sum(j@j for j in js), -c*ident)
        for x,y,z in ((.23,.22,.05), (.21,.21,.0), (.24,.25,.16)):
            reps = [(np.kron(j,ident),np.kron(ident,j.conj())) for j in js]
            q = -sum(x*l@l+y*r@r+z*(l@r+r@l) for l,r in reps)
            cas = -sum((l+r)@(l+r) for l,r in reps)
            near(q, c*(x+y-2*z)*np.eye((ell+1)**2)+z*cas)
            near(np.linalg.eigvalsh(q)[0], c*(x+y-2*z))
    print("T10    24 two-site tensor checks, ell=0,...,7")


steps = tuple(tuple(sign * int(i == j) for i in range(3)) for j in range(3) for sign in (-1,1))
origin = (0, 0, 0)
def add(x, y):
    return tuple(a+b for a,b in zip(x, y))

def solve_box(r):
    n = 2*r+1
    k = np.arange(1,n+1)
    s = np.sqrt(2/(n+1))*np.sin(np.pi*np.outer(k,k)/(n+1))
    eigen = 2*(1-np.cos(np.pi*k/(n+1)))
    power = eigen[:,None,None]+eigen[None,:,None]+eigen[None,None,:]
    central = s[r,:]
    rhs = central[:,None,None]*central[None,:,None]*central[None,None,:]
    v = np.einsum('ia,jb,kc,abc->ijk',s,s,s,rhs/power,optimize=True)
    pot = {tuple(a-r for a in idx):v[idx] for idx in np.ndindex(v.shape)}
    edges = {}
    out = defaultdict(float)
    for x, vx in pot.items():
        div = 0
        for h in steps:
            y = add(x,h)
            current = vx - pot.get(y,0.)
            div += current
            if current > 1e-15:
                edges[x,y] = current
                if y not in pot:
                    out[y] += current
        near(div, float(x==origin))
    g = pot[origin]
    near(g,sum(c*c for c in edges.values()))
    near(sum(out.values()),1.)
    return g, edges, out


def random_su2():
    q = rng.normal(size=4)
    a,b,c,d = q/np.linalg.norm(q)
    return np.array([[a+1j*b,c+1j*d],[-c+1j*d,a-1j*b]])


def endpoint_derivative(g, edges, out):
    # Check both endpoints after gauge changes and arbitrary common transport.
    directed = defaultdict(list)
    for (x,y),f in edges.items():
        directed[x].append((y,f))
    def paths(v, probability, path):
        if v in out:
            yield probability, path
        else:
            mass = sum(f for _, f in directed[v])
            for w,f in directed[v]:
                yield from paths(w, probability*f/mass, path+[(v,w)])
    all_paths = list(paths(origin,1.,[]))
    near(sum(w for w,_ in all_paths),1.)
    sites = set(x for e in edges for x in e)
    h = .72
    target = h*random_su2()
    total_energy = 0.
    for side in (0,1):
        gauge = {x:random_su2() for x in sites}
        gauge[origin] = np.eye(2)
        du = defaultdict(lambda:np.zeros((2,2),dtype=complex))
        for w, path in all_paths:
            prod = np.eye(2)
            for edge in path:
                x,y = edge
                for i,j in enumerate(generators(1)):
                    body = prod @ j @ prod.conj().T
                    du[edge,i] += w*(body@target if side==0 else -target@body)
                prod = prod @ gauge[x].conj().T @ gauge[y]
            near(prod,gauge[path[-1][1]])
        total_energy += sum((np.abs(m)**2).sum()/2 for m in du.values())
    near(total_energy,2*h*h*3*g)
    print("T20   ",len(all_paths),"current paths, two-end variance",round(total_energy,12))


def early_occupancy(d):
    # The first scales on the starting side of the three-dimensional endpoint fan.
    count = defaultdict(float)
    for xyz in product(range(d//2,d),repeat=3):
        old = [0]*3
        k = 2
        while k<=d:
            for axis in range(3):
                limit = k*xyz[axis]//d
                while old[axis]<limit:
                    count[tuple(old),axis] += (2/d)**3
                    old[axis] += 1
            k *= 2
    return count


def box_checks():
    last_g = 0.
    last_max = 1.
    last_norm = 10.
    first = early_occupancy(4)
    for r in (1,2,4,8):
        g, edges, out = solve_box(r)
        if r==1:
            endpoint_derivative(g,edges,out)
        blurred = defaultdict(float)
        for u, prob in out.items():
            for (v,axis), f in first.items():
                blurred[add(u,v),axis] += prob*f
        norm = np.linalg.norm(list(blurred.values()))
        assert last_g<g and last_max>max(out.values()) and norm<last_norm
        print("T17   ",r,"g_r, max exit, convolution norm",*(round(z,9) for z in (g,max(out.values()),norm)))
        last_g, last_max, last_norm = g, max(out.values()), norm


if __name__ == "__main__":
    assert __debug__
    positive_features()
    spin_pair()
    box_checks()
