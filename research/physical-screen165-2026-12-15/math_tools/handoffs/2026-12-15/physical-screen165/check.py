"""SU arithmetic and noncommuting lattice tests. No thermal sampling."""
from collections import Counter
from itertools import combinations
from math import floor, sqrt
import numpy as np

rng = np.random.default_rng(16520261217)
counts = Counter()


def check(name, b):
    if not np.all(b):
        raise AssertionError(name)
    counts[name] += 1


def eq(name, x, y, tol=2.e-10):
    check(name, np.allclose(x, y, rtol=tol, atol=tol))


def sq(x):
    return (x*x).sum()


def inv(x):
    return x*np.array([1.,-1.,-1.,-1.])


def mul(a, b):
    s, u = a[..., :1], a[..., 1:]
    t, v = b[..., :1], b[..., 1:]
    return np.concatenate([s*t-(u*v).sum(-1, keepdims=True),
                           s*v+t*u+np.cross(u, v)], axis=-1)


def ex(v):
    r = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(r), np.sinc(r/np.pi)*v], axis=-1)


def ad(a, v):
    q = np.concatenate([np.zeros_like(v[..., :1]), v], axis=-1)
    return mul(mul(a, q), inv(a))[..., 1:]


def sh(v, i):
    return np.roll(v, -1, axis=i)


def lattice():
    axes = range(4)
    shape = (4,)*4
    for radius in (.002, .05, .33, 1.2):
        U = ex(radius*rng.normal(size=(4,)+shape+(3,)))

        def diff(i, v):
            return ad(U[i], sh(v, i))-v

        def adj(i, v):
            return np.roll(ad(inv(U[i]), v), 1, axis=i)-v

        def faces(u):
            return {(i,j):mul(mul(u[i], sh(u[j], i)),
                              inv(mul(u[j], sh(u[i], j))))
                    for i,j in combinations(axes, 2)}

        p = faces(U)
        y = {ij:v[..., 1:] for ij,v in p.items()}
        y.update({(j,i):-v for (i,j),v in list(y.items())})
        dy = []
        for i,j,k in combinations(axes, 3):
            val = diff(i, y[j,k])-diff(j, y[i,k])+diff(k, y[i,j])
            dy.append(val)

            def path(a,b,c):
                return mul(mul(U[a], sh(U[b],a)), sh(sh(U[c], b), a))

            circle = [path(*abc) for abc in
                      ((i,j,k),(j,i,k),(j,k,i),(k,j,i),(k,i,j),(i,k,j))]
            rings = [mul(a, inv(b)) for a,b in zip(circle, circle[1:]+circle[:1])]
            eq("SU6-rings", -val, sum(r[..., 1:] for r in rings))
            product = rings[0]
            for r in rings[1:]:
                product = mul(product, r)
            eq("SU6-unit", product, [1.,0.,0.,0.])
            check("SU6-remainder", np.linalg.norm(val,axis=-1)
                  <= 6*sum(1-r[...,0] for r in rings)+1.e-11)

        force = np.stack([sum(adj(i, y[i,j]) for i in axes if i!=j) for j in axes])
        v = rng.normal(size=force.shape)/5
        dv = rng.normal(size=(4,)+v.shape)
        start = (v*force).sum()
        h = 1.e-5
        true = sum((m[...,0]-a[...,0]).sum()
                   for m,a in zip(faces(mul(ex(-h*v),U)).values(),
                                  faces(mul(ex(h*v),U)).values()))/(2*h)
        eq("SU6-force", start, true, 8.e-8)
        grad = sum(sq(diff(k, a[..., 1:])) for a in p.values() for k in axes)
        curv = 0.
        for i in axes:
            for j in axes:
                if i == j:
                    continue
                for k in axes:
                    if k not in (i,j):
                        curv += (y[i,k]*(diff(i, adj(j,y[j,k]))
                                         -adj(j,diff(i,y[j,k])))).sum()
        eq("SU6-Weitzenbock", sum(map(sq, dy))+sq(force), grad+curv)
        # Divergence of the kinetic velocity in Haar coordinates vanishes
        # for this specific B. The full drift includes the Gibbs derivative.
        def velocity(u):
            return np.stack([sum(np.roll(ad(inv(u[i]), dv[i,j]), 1, axis=i)
                                  -dv[i,j] for i in axes) for j in axes])

        b = velocity(U)
        dual = np.array([[diff(i, v[j]) for j in axes] for i in axes])
        eq("SU38-adjoint", (b*v).sum(), (dual*dv).sum())
        cov = np.array([sum(adj(i, dual[i,j]) for i in axes) for j in axes])
        eq("SU38-covariance", (cov*v).sum(), sq(dual))
        # A centred one-site perturbation never feeds its own velocity row.
        for _ in range(8):
            idx = tuple(rng.integers(0, 4, size=5))
            u2 = U.copy()
            u2[idx] = ex(rng.normal(size=3))
            eq("SU38-Haar", b[idx], velocity(u2)[idx])
        beta = 5.
        acc = -np.sqrt(beta)*np.array([[diff(i,force[j]) for j in axes] for i in axes])
        eq("SU38-Gibbs", -np.sqrt(beta)*(force*b).sum()-(acc*dv).sum(), 0.)
        z = ex(rng.normal(size=shape+(3,)))
        u2 = np.stack([mul(mul(z,U[j]),inv(sh(z,j))) for j in axes])
        dv = ad(z, dv)
        eq("SU38-equivariance", ad(z, b), velocity(u2))
        # The same quadratic form is positive and kinetic on every label.
        clipped = rng.random((4,)+shape+(1,)) < .1
        check("SU35-positive", (cov*v).sum()+sq(v*clipped) >= 0.)

def scales():
    for m in range(8,46):
        # Use beta=16^(24m), check exponents exactly on an integer subsequence.
        beta = 16**(24*m)
        ell = 0
        while 4**ell < m:
            ell += 1
        for i in range(m,2*m+1):
            t = 16**(27*m+i)
            R = 4**(27*m+i-ell)
            check("SU15", R*R*16**ell == t and R >= 2*16**(13*m)*4**m
                  and R**3 <= beta**2 and beta**7 <= t**6 and t**24 <= beta**29)
            check("SU24", 16*m*m*R*R >= 16**(28*m))
            check("SU20a", R**48 <= beta**29 and R**8*beta**(1) <= beta**6)
    for n in (3,8,13,32,165):
        for _ in range(30):
            a = rng.random(n)
            u = np.array([np.prod(np.delete(1-a,j)) for j in range(n)])
            check("SU12", (u*u)@a <= 1+1.e-11)
            z = rng.normal(size=n)
            w = rng.normal(size=n)
            r = rng.random(n)
            # Exact gradient bound used in SU10, before changing C.
            v = r.min()
            check("SU10", (r*r-v*v)**2 <= 4*r*r*(r-v)**2+1.e-13)
            check("SU19", (z*z)@a <= 2*(w*z)@a+sq(z-w)+1.e-12)


def spectral():
    for n in (4,9,23,57):
        for _ in range(12):
            # Deliberately mix spectral subspaces with a noncommuting cutoff.
            O = np.linalg.qr(rng.normal(size=(2*n,2*n)))[0]
            y = 10.**rng.uniform(-4,1,size=2*n)
            z = np.linalg.qr(rng.normal(size=(2*n,n)))[0]
            D = O@((np.sqrt(y)*np.exp(-.5*y))[:,None]*z)
            G = D.T@D
            W = rng.random(2*n)**4
            W[rng.random(2*n)<.2] = 1.
            w = D.T@(W[:,None]*D)
            V = (1-W[:,None])*D
            q = V.T@V-G+2*w
            check("SU23", np.linalg.eigvalsh(q)[0] >= -1.e-13)
            check("SU25", np.linalg.eigvalsh(w-(V-D).T@(V-D))[0] >= -1.e-13)
            msk = W == 1.
            eq("SU13", V[msk], 0.)
            l, u = np.linalg.eigh(G)
            # Negative trace measured on a dependent subspace; no commutation.
            weights = np.exp(rng.normal(size=2*n))
            k = D.T@(weights[:,None]*D)
            a = 1.15
            values, basis = np.linalg.eigh(k-a*G)
            Q = basis[:,values<0]
            eq("SU41", -np.minimum(values,0.).sum(),
               a*sq(D@Q)-sq(np.sqrt(weights)[:,None]*(D@Q)))
            check("SU42", sq((D-V)@Q) <= np.trace(w)+1.e-12)
            for s in (.01,.7,1.,19.,500.):
                x = -np.expm1(-s*y)
                check("SU31", x <= -np.expm1(-y)+s*y*np.exp(-y)+1.e-13)
                # Loss on an orthogonal subspace and a perturbed observation.
                q = np.count_nonzero(l <= .035)
                H = np.linalg.qr(z+.025*rng.normal(size=z.shape))[0]
                p = rng.uniform(.8,1.2,size=n)/n
                P = p@np.sum(H*H*x[:,None],axis=0)
                bound = n-q+2*(np.sum((z@u[:,:q])**2*(-np.expm1(-y))[:,None])
                                  +s*l[:q].sum()+sq(H-z))
                check("SU33", P <= p.max()*bound+1.e-10)
                h = np.sqrt(np.sum(y[:,None]*z*z)+s*np.trace(G))
                check("SU45", P <= p.max()*(h+np.sqrt(sq(H-z)))**2+1.e-11)
                B = rng.normal(size=(4,3))
                B /= np.linalg.norm(B)
                a = rng.uniform(.5,1)
                mask = a + np.arange(4)/16384
                Bm = B*mask[:,None]
                Bm /= np.linalg.norm(Bm)
                s3 = lambda x: np.linalg.svd(x,compute_uv=False)[-1]
                check("SU47", abs(s3(B)-s3(Bm)) <= np.linalg.norm(B-Bm)+1.e-13
                      and np.linalg.norm(B-Bm)<=12/16384)


def powers():
    for n in (4,9,24):
        for _ in range(15):
            a = rng.exponential(size=(n,n))
            a += a.T.copy()
            p = a.sum(1)/a.sum()
            K = a/a.sum(1,keepdims=True)
            f = np.eye(3)[np.arange(n)%3]*rng.uniform(.4,1.,size=(n,1))
            mu = p@np.sum(f*f,axis=1)
            q = p@np.sum(f*(K@f),axis=1)
            # Direct path probability in the killed kernels, including odd k.
            for k in (1,2,5,8):
                P = 0.
                for i in range(3):
                    I = np.flatnonzero(f[:,i]>0)
                    P += p[I]@np.linalg.matrix_power(K[np.ix_(I,I)],k)@np.ones(len(I))
                check("SU37", P+1.e-14 >= mu*(q/mu)**k)
            G = a/a.sum()
            G = np.diag(G.sum(1))-G
            l,O = np.linalg.eigh(G)
            t = rng.random()*10
            ft = (O*np.exp(-l*t))@O.T@f
            check("SU34", sq(f-ft) <= t*np.trace(f.T@G@f)+1.e-12)
            check("plateau", ((ft>=.75).sum(1)<=1))


if __name__ == "__main__":
    lattice()
    scales()
    spectral()
    powers()
    for key, value in sorted(counts.items()):
        print(key, value)
    print("SU checks", sum(counts.values()))
