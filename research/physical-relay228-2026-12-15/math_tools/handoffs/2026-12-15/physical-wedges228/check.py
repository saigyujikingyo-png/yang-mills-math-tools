"""Offline, independent EXW checks. Requires NumPy; --lean uses cached Lean 4.32."""
from fractions import Fraction as F
import itertools
import math
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('VerifiedCore Mathlib cache required for --lean')
    file = here / 'Audit.lean'
    src = file.read_text()
    assert not re.search(r'\b(axiom|sorry|admit)\b', src)
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(file)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    out = re.findall(r"'Wedges228\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    out.extend((name, '') for name in re.findall(
        r"'Wedges228\.(\w+)' does not depend on any axioms", proc.stdout))
    expected = sorted(re.findall(r'^theorem (\w+)', src, re.M))
    assert len(expected) == 66
    assert sorted(name for name, _ in out) == expected
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in out)
    print('Lean 4.32.0', len(expected), 'standard axiom checks')


def close(x, y, tol=3.e-9):
    if not np.allclose(x, y, rtol=tol, atol=tol):
        raise AssertionError((np.shape(x), np.shape(y), np.max(np.abs(np.subtract(x, y)))))


def logdet(mat):
    s, d = np.linalg.slogdet(mat)
    assert s > 0
    return d


def info_gauss(mat, a, b):
    return .5*(logdet(mat[np.ix_(a, a)]) + logdet(mat[np.ix_(b, b)])
               - logdet(mat[np.ix_(a+b, a+b)]))


def condition(cov, controls):
    if not len(controls):
        return cov
    grad = controls @ cov
    return cov - grad.T @ np.linalg.solve(grad @ controls.T, grad)


def ingredients(n):
    v = n*n
    grid = np.arange(v).reshape(n, n)
    dx, dt = [np.eye(v)[np.roll(grid, -1, axis=i).ravel()] - np.eye(v) for i in (0, 1)]
    curl = np.hstack((-dt, dx))
    lap = dx.T @ dx + dt.T @ dt
    close(curl @ curl.T, lap)
    return dx, dt, curl, lap


def charts(n, h, a, b, m):
    v = n*n
    def pt(x, t):
        return (x % n)*n + t % n
    def rays(d):
        return [{pt(i, 0) for i in range(d)}, {v+pt(0, i) for i in range(d)}]
    def box(r):
        x = {pt(i, t) for i in range(-r, r) for t in (-r, r)}
        y = {v+pt(t, i) for i in range(-r, r) for t in (-r, r)}
        nodes = {pt(i, j) for i in range(-r, r+1) for j in range(-r, r+1)
                 if max(abs(i), abs(j)) == r}
        assert len(nodes) == len(x|y) == 8*r
        return nodes, x|y
    def private(i):
        return ({pt(i, t) for t in range(1, n//2)},
                {v+pt(i, t) for t in range(n//2)})
    def raw(u, bonds):
        return bonds | {v*d+j for j in u for d in (2, 3)}
    gap = {pt(0, t) for t in range(1, h)}
    jh = {v+pt(0, t) for t in range(h)}
    known = set.union(*rays(m-1)) - jh
    final = set.union(*rays(m)) - known - jh
    pins = {pt(t, 0) for t in range(m)} | {pt(0, t) for t in range(h, m)}
    w = raw(pins, known | final | jh)
    ka, kv = box(m)
    assert kv.isdisjoint(final)
    yield 'corner', (w, raw(gap, set()), raw(ka, kv)), (
          (pins, gap, ka), (known, jh, kv | final), jh)
    ua, uv = box(a)
    da, dv = box(b)
    yield 'radial', (w, raw(ua-pins, uv), raw(da-pins, dv)), (
          (pins, ua-pins, da-pins), (known, uv, dv), jh)
    for extra in (False, True):
        l = n//2
        k = n//4
        c = {pt(i, t) for i in range(l+1) for t in (0, l)}
        e = {pt(i, t) for i in range(l) for t in (0, l)}
        if extra:
            mm, me = private(k)
            c |= mm
            e |= me
        u, u0 = private(0)
        d, d0 = private(l)
        yield 'seam' if extra else 'private', (raw(c, e), raw(u, u0), raw(d, d0)), (
              (c, u, d), (e, u0, d0), set())

    def complete(i):
        return ({pt(i, t) for t in range(n) if t not in (0,n//2)},
                {v+pt(i, t) for t in range(n)})
    l = n//2
    for given in (False, True):
        c = {pt(i, t) for i in range(l+1) for t in (0,l)}
        e = {pt(i, t) for i in range(l) for t in (0,l)}
        if given:
            c |= {pt(3*n//4,t) for t in range(n)}
            e |= {v+pt(3*n//4,t) for t in range(n)}
        for full in (False,True):
            if not full and not given:
                continue
            pick = complete if full else private
            u, u0 = pick(0)
            d, d0 = pick(l)
            name = ('full' if full else 'half')+('_return' if given else '')
            yield name, (raw(c,e), raw(u,u0),raw(d,d0)), ((c,u,d),(e,u0,d0),set())


def raw_pair(n, dx, dt, lap, q, x, y, w):
    """Start with four unreduced potentials and all their null directions."""
    v = n*n
    gauge = np.vstack((dx, dt, math.sqrt(q)*np.eye(v), np.zeros_like(dx)))
    if q == 0:
        gauge = np.c_[gauge, np.kron(np.eye(4), np.ones((v, 1)))]
    # Invert after adding the gauge divergence square; on invariant rows
    # this has exactly the Maxwell covariance.
    scalar = np.linalg.inv(lap+q*np.eye(v)+(0. if q else np.ones((v, v))/v))
    rt = np.kron(np.eye(4), np.linalg.cholesky(scalar))
    cache = {}

    def obs(edges):
        key = tuple(sorted(edges))
        if key not in cache:
            u, s, _ = np.linalg.svd(gauge[list(key)], full_matrices=True)
            rows = u[:, (s > 1.e-9).sum():].T
            close(rows @ gauge[list(key)], 0.)
            cache[key] = rows @ rt[list(key)]
        return cache[key]

    z = obs(w)
    z0 = np.linalg.qr(z.T, mode='reduced')[0]

    def new(e):
        m = obs(w | e)
        m = m - m @ z0 @ z0.T
        _, s, vt = np.linalg.svd(m, full_matrices=False)
        return vt[s > 1.e-8]

    a, b = new(x), new(y)
    extra = len(obs(x | y | w))-len(z)-len(a)-len(b)
    rho = np.linalg.svd(a @ b.T, compute_uv=False)
    assert np.all(rho < 1)
    return -.5*np.log1p(-rho*rho).sum(), extra


def four_logs(a, xy):
    d, x, y = xy
    assert not (d & x or d & y or x & y)
    size = a.shape[0]
    e = set(range(size))-d
    def g(b):
        inds = sorted(e-b)
        return logdet(a[np.ix_(inds, inds)])
    return .5*(g(x) + g(y) - g(set()) - g(x | y))


def quotient():
    probed = duals = 0
    for n, h, a, b, m in ((12, 2, 3, 4, 5), (16, 2, 3, 5, 7)):
        dx, dt, curl, lap = ingredients(n)
        v = n*n
        for name, (w, x, y), (us, vs, jh) in charts(n, h, a, b, m):
            for q in (0., .03, .6, 4.25):
                raw, extra = raw_pair(n, dx, dt, lap, q, x, y, w)
                more = {'private':1, 'full':2, 'full_return':1, 'half_return':1}
                assert extra == (more.get(name,0) if q == 0. else 0)
                scalar = four_logs(lap+q*np.eye(v), us)
                assert scalar > -1e-10
                if q:
                    precision = q*np.eye(2*v)+curl.T@curl
                    cross = four_logs(precision, vs)
                    known, xx, yy = vs
                    def dlog(e):
                        ids = sorted(set(range(2*v)) - known - e)
                        r = curl[:, ids]
                        return logdet(q*np.eye(v)+r@r.T)
                    dual = .5*(dlog(xx)+dlog(yy)-dlog(set())-dlog(xx|yy))
                    close(cross, dual)
                    duals += 1
                    if jh:
                        j = np.zeros(2*v)
                        j[list(jh)] = 1.
                        mask = np.eye(2*v)
                        c = np.linalg.inv(precision)
                        c0 = condition(c, mask[sorted(known)])
                        c1 = condition(c0, mask[sorted(yy)])
                        corr = .5*math.log((j@c0@j)/(j@c1@j))
                        assert -1.e-10 < corr < cross + 1.e-10
                        cross -= corr
                        c2 = condition(c0, j[None, :])
                        sub = sorted(xx - ({min(jh)} if name == 'corner' else set()))
                        close(cross, info_gauss(c2, sub, sorted(yy)))
                    expected = scalar+cross
                else:
                    cross = 0.
                    if name == 'radial':
                        cross = (math.log(b*b/(b*b-a*a))
                                 + .5*math.log(1-4*a*a/v))
                    if name == 'seam':
                        cross = .5*math.log(49/48)
                    if name == 'full_return':
                        cross = .5*math.log(9/8)
                    expected = 2*scalar + cross
                close(raw, expected)
                probed += 1
    print('EXW full four-potential quotient', probed, 'dual determinants', duals)


def rational_areas():
    count = shifts = 0
    for k in range(1, 65):
        v = (4*k)**2
        y = (8*k)*(32*k)
        area = (2*k)**2
        assert y*(F(1, area)+F(1, v-area)) == F(256, 3)
        assert area*(1-F(area, v)) == 3*k*k
        assert -F(2*k*k, v-2*k*k) == -F(1,7)
        shifts += 1
        for a in range(1, k//2):
            for b in range(a+1, k//2+1):
                aa, bb = a*a, b*b
                # Exact sum and sector contrast of the two area integrals.
                def cov(r, s, p, q):
                    return min(r, s)*(p*p + 3*q*q)-F(r*s*(p+3*q)**2, v)
                for p, q in ((3,-1), (1,1)):
                    r = cov(aa,bb,p,q)**2/(cov(aa,aa,p,q)*cov(bb,bb,p,q))
                    assert r == F(aa,bb)*(1 if q == -1 else F(v-4*bb, v-4*aa))
                assert (1-F(aa,bb))*(1-r) == F(v*(bb-aa)**2, bb**2*(v-4*aa))
                count += 1
        if k%8 == 0:
            rho = F(k//8, (k//2-k//8))
            assert 2*rho/(1-rho) == 1
    print('EXW rational sector pairs', count, 'private flux geometries', shifts)


def lazy_heat():
    counts = 0
    worst = 0.
    for n, h, a, b, m in ((12,2,3,4,5), (16,2,3,5,7)):
        _, _, curl, lap = ingredients(n)
        v = n*n
        for _, _, (us, vs, _) in charts(n,h,a,b,m):
            for dual, (base, x, y) in enumerate((us, vs)):
                spectra = []
                for e in (set(), x, y, x|y):
                    ids = sorted(set(range(v*(1+dual)))-base-e)
                    if dual:
                        s = curl[:,ids]
                        op = s@s.T
                        close(op.sum(axis=1), 0)
                    else:
                        op = lap[np.ix_(ids,ids)]
                    P = np.eye(len(op))-op/8.
                    assert np.min(P) >= 0 and np.all(P.sum(1) <= 1)
                    spectra.append(np.linalg.eigvalsh(P))
                a1, b1, c1, d1 = spectra
                for q in (.6, 2., 4.25):
                    z = 8/(8+q)
                    def trace(s):
                        val = z*s
                        # 560-term log series, accumulated by reverse recurrence.
                        out = np.zeros_like(val)
                        for j in range(560, 0, -1):
                            out = val*(out+1./j)
                        return out.sum()
                    total = (trace(a1)-trace(b1)-trace(c1)+trace(d1))/2
                    expected = (four_logs(q*np.eye(2*v)+curl.T@curl, vs)
                                if dual else four_logs(lap+q*np.eye(v), us))
                    worst = max(worst, abs(total-expected))
                    close(total, expected)
                    counts += 1
    print('EXW killed and reflected heat sums', counts, 'max absolute residual', worst)


def crossing():
    # Independent 2x2 and 4x4 precision determinant checks of both exponents.
    count = pole = 0
    for j in range(1, 99):
        r = j/100.
        cov = np.array([[1.,r],[r,1.]])
        double = np.kron(np.eye(2),cov)
        pair = np.linalg.inv(cov)
        p = np.linalg.inv(double)
        switch = [0,3,2,1]
        switched = p[np.ix_(switch,switch)]
        close(math.exp(.5*(logdet(pair)-logdet(2*pair-np.eye(2))))/
              math.sqrt(1-r*r), 1/(1-r*r))
        for s in (-1., -.5, -.25, .001, .1, .5, 1., 2.):
            new = p+s*(p-switched)
            if abs(1+2*s)*r < 1-1.e-12:
                assert np.linalg.eigvalsh(new).min() > 0
                close(math.exp(.5*(logdet(p)-logdet(new))),
                      math.sqrt((1-r*r)/(1-(1+2*s)**2*r*r)))
            else:
                assert np.linalg.eigvalsh(new).min() < 1.e-10
                pole += 1
            count += 1
    print('EXW precision mgf tests',count,'nonintegrable tilts',pole)


def positive_chain():
    rng = np.random.default_rng(22816)
    mid = projection = fractional = 0
    for nx, nr, ny in ((2,3,4),(3,4,2),(4,5,3)):
        for _ in range(4):
            a = rng.integers(1,13,(nx,nr)).astype(float)
            b = rng.integers(1,13,(nr,ny)).astype(float)
            f = rng.integers(1,9,nx).astype(float)
            g = rng.integers(1,9,ny).astype(float)
            h = a@b
            p = f[:,None]*h*g[None,:]
            z = p.sum()
            p /= z
            px, py = p.sum(axis=1), p.sum(axis=0)
            pi = a[:,:,None]*b[None,:,:]/h[:,None,:]
            nu = np.einsum('ij,irj->r', p, pi)
            for s in (.125,.3,.6,1.):
                kernel = np.einsum('ij,kl->ilkj',h,h).reshape(nx*ny,nx*ny)
                q = (f[:,None]*g[None,:]/h**s).ravel()
                ratio = (q@(kernel**(1+s))@q)/(q@(np.diag(kernel)**((1+s)/2)))**2
                tilt = np.einsum('ij,kl,ikjl->', p,p, (
                    h[:,None,:,None]*h[None,:,None,:] /
                    (h[:,None,None,:]*h[None,:,:,None]))**s)
                close(ratio,tilt)
                assert ratio+1.e-12 >= np.sum(p*(p/np.outer(px,py))**s)
                fractional += 1
            for i,k,j,l in itertools.product(range(nx),range(nx),range(ny),range(ny)):
                u = pi[i,:,j]
                v = pi[k,:,l]
                swap = h[i,l]*h[k,j]/(h[i,j]*h[k,l])
                affinity = np.sqrt(u*v).sum()**2
                close(affinity,swap*np.sqrt(pi[i,:,l]*pi[k,:,j]).sum()**2)
                left = np.outer(a[i],a[k])
                right = np.outer(b[:,j], b[:,l])
                prob = np.outer(u,v)
                close(left*right/(left.T*right.T),prob/prob.T)
                close((prob*np.sqrt(left.T*right.T/(left*right))).sum(),affinity)
                mid += 1
            ell = rng.uniform(.1,1.,ny)
            ell /= ell@py
            pr = p[:,None,:]*pi
            envelope = (pr.sum(axis=0)@ell)/nu
            for i,j in itertools.product(range(nx),range(ny)):
                bridge = np.sqrt(pi[i,:,j]/nu)
                ratio = p[i,j]/px[i]/py[j]
                common = (p[i]@ell)/px[i]
                for _ in range(10):
                    d = int(rng.integers(1,nr+1))
                    basis = np.linalg.qr(rng.normal(size=(nr,d)))[0]/np.sqrt(nu[:,None])
                    m = np.max(np.sum(basis**2,axis=1)/envelope)
                    proj = np.linalg.norm((nu*bridge)@basis)**2
                    assert ratio*proj <= m*common + 1.e-12
                    assert ratio*(nu@(bridge*np.sqrt(envelope)))**2 <= common + 1.e-12
                    projection += 1
    print('EXW positive midpoint pairs',mid,'tempered ratios',fractional,
          'weighted projections',projection)


def flat_lines():
    # Direct finite periodic Green functions, including the tangential bond.
    counts = 0
    for n in (17, 28, 49, 90):
        p = 4*np.sin(np.pi*np.arange(n)/n)**2
        for q in (.002,.21,1.,5.5):
            for pt in (0.,.04,2.,3.99):
                kernel = 1./(q+pt+p)
                tangent = (1-p/(q+pt+p))/q
                mu = 2*np.arcsinh(np.sqrt(q+pt)/2.)
                for g in (1,2,4,7):
                    r = (np.exp(-g*mu)+np.exp(-(n-g)*mu))/(1+np.exp(-n*mu))
                    for k in (kernel,tangent):
                        real = np.fft.ifft(k).real
                        close(r,real[g]/real[0])
                        counts += 1
    # A separate high-order quadrature in rescaled continuum radial momentum.
    x,w = np.polynomial.legendre.leggauss(256)
    u = 12*(1+x)
    coeff = 3*12*np.dot(w,u*u*(-np.log1p(-np.exp(-2*u))))/(2*np.pi**2)
    close(coeff, np.pi**2/240, 1.e-11)
    print('EXW periodic flat correlations',counts,'continuum coefficient',coeff)


def covariant():
    # A small fully four-dimensional graph, no Fourier decomposition. The
    # edge rotations have nontrivial plaquette holonomy and vary in all axes.
    rng = np.random.default_rng(22825)
    shape = (4,4,3,3)
    sites = np.arange(math.prod(shape)).reshape(shape)
    n = sites.size
    x,t,_,_ = np.indices(shape).reshape(4,-1)
    pin = (t==0)&(x<=2)
    l = np.where((t==1)&(x==0))[0]
    r = np.where((t==2)&(x==2))[0]
    active = np.where(~pin)[0]
    def corr(precision,d):
        idx = lambda v: (d*v[:,None]+np.arange(d)).ravel()
        movable = idx(active)
        c = np.zeros_like(precision)
        c[np.ix_(movable,movable)] = np.linalg.inv(precision[np.ix_(movable,movable)])
        u,v = idx(l),idx(r)
        left = np.linalg.cholesky(c[np.ix_(u,u)])
        right = np.linalg.cholesky(c[np.ix_(v,v)])
        cross = np.linalg.solve(left,c[np.ix_(u,v)])
        return np.linalg.svd(np.linalg.solve(right,cross.T),compute_uv=False)
    def draw(d, tilt):
        mat = 8.*np.eye(n*d)
        for axis in range(4):
            nn = np.roll(sites,-1,axis=axis).ravel()
            for i,j in enumerate(nn):
                x = slice(d*i,d*(i+1))
                y = slice(d*j,d*(j+1))
                z = np.eye(d)
                if tilt:
                    g = rng.normal(size=(d,d))
                    v = tilt*(g-g.T)
                    z = np.linalg.solve(np.eye(d)-v,np.eye(d)+v)
                    mat[x,x] += tilt**2*(g@g.T)/20
                    close(z.T@z,np.eye(d))
                mat[x,y] -= z
                mat[y,x] -= z.T
        return mat
    r0 = corr(draw(1,0),1)
    tests = 0
    for d in (2,3,4):
        for tilt in (0.,.001,.05,.35,1.,2.):
            s = corr(draw(d, tilt),d)
            if tilt == 0.:
                close(s,np.repeat(r0,d))
            assert s.max() <= r0.max()+1.e-12
            for j in range(1,13):
                assert np.sum((s/r0.max())**(2*j)) <= d*np.sum((r0/r0.max())**(2*j))+1.e-11
                tests += 1
    print('EXW covariant trace powers',tests)


def geometry(k):
    """Trial construction only. Cell sides are checked independently below."""
    n=4*k
    a,b,h,m=k//8,3*k//8,k//16,k//2
    x,y=np.indices((n,n)).reshape(2,-1)-n//2
    grid=np.arange(n*n).reshape(n,n)
    shift=lambda i,j:np.roll(grid,(-i,-j),(0,1)).ravel()
    node=np.stack([shift(i,j) for i,j in [(0,0),(1,0),(1,1),(0,1)]],axis=1)
    nextnode=np.roll(node,-1,axis=1)
    norm=np.maximum(abs(x),abs(y))
    pin=((y==0)&(x>=0)&(x<=m))|((x==0)&(y>=h)&(y<=m))
    z=(norm==a).astype(int)-(norm==b).astype(int)
    edge=(z[node]* (z[node]==z[nextnode]))
    ray=(pin[node]&pin[nextnode])
    if h==1:
        ray=ray & ~((x[node]==0)&(x[nextnode]==0)&(np.minimum(y[node],y[nextnode])==0))
    cut=(edge!=0)|ray
    slots=np.arange(4*n*n).reshape(n*n,4)
    root=np.arange(4*n*n)
    def link(i,j):
        while i!=root[i]: i=root[i]
        while j!=root[j]: j=root[j]
        root[max(i,j)]=min(i,j)
    for e,dx,dy in [(0,0,-1),(1,1,0)]:
        for i,j in zip(*[l[~cut[:,e]] for l in (shift(0,0),shift(dx,dy))]):
            link(slots[i,e],slots[j,(e+3)%4])
            link(slots[i,(e+1)%4],slots[j,(e+2)%4])
    while np.any(root!=root[root]): root=root[root]
    _,inv=np.unique(root,return_inverse=True)
    dual=inv.reshape(-1,4)
    return node, dual, pin, edge



def witness():
    """Generate two integer fields. No convergence assumption on this iteration."""
    k=16
    node,dual,pin,edge=geometry(k)
    active=edge!=0
    j0=node[active]
    j1=np.roll(node,-1,axis=1)[active]
    l0=dual[active]
    l1=np.roll(dual,-1,axis=1)[active]
    sign=edge[active]
    def left(y):
        f=sign*(y[l1]-y[l0])
        out=np.zeros(pin.size,dtype=np.int64)
        np.add.at(out,j0,f)
        np.add.at(out,j1,f)
        return out
    def right(z):
        f=sign*(z[j0]+z[j1])
        out=np.zeros(dual.max()+1,dtype=np.int64)
        np.add.at(out,l1,f)
        np.add.at(out,l0,-f)
        return out
    def inv_op(nodes,mask,shift):
        n=nodes.max()+1
        i=np.r_[nodes.ravel(),nodes[:,:2].ravel()]
        j=np.r_[np.roll(nodes,-1,axis=1).ravel(),nodes[:,2:].ravel()]
        w=np.r_[np.ones(nodes.size,dtype=np.int64),2*np.ones(nodes.size//2,dtype=np.int64)]
        pairs=(np.concatenate((i,j))*n+np.concatenate((j,i)))
        ids,ip=np.unique(pairs,return_inverse=True)
        i,j=ids//n,ids%n
        wt=np.zeros(len(i),dtype=np.int64)
        np.add.at(wt,ip,np.tile(w,2))
        start=np.searchsorted(i,np.arange(n))
        diag=np.add.reduceat(wt,start)
        assert np.max(diag) <= 32
        def solve(b):
            assert np.max(abs(b)) <= 32*10**6
            old = np.zeros_like(b)
            z=old.copy()
            for _ in range(480):
                assert np.max(abs(z)) < 10**9
                s=diag*z-np.add.reduceat(wt*z[j],start)
                new=z+(74880*(z-old)+19200*b-3200*s-3*shift*z+38400)//76800
                new[mask]=0
                old,z=z,new
            assert 0 < np.max(abs(z)) < 10**9
            return (z*10**6)//np.max(abs(z))
        return solve
    iz=inv_op(node,pin,1)
    iy=inv_op(dual,np.zeros(dual.max()+1,dtype=bool),0)
    z=np.full(len(pin),10**6,dtype=np.int64)
    z[pin]=0
    for _ in range(5):
        y=iy(right(z))
        z=iz(left(y))
    return z,y


def certify():
    # Verify every side in physical coordinates. Do not use the cut flags
    # or the sparse stiffness operator from the integer-field generator.
    zvals, wvals = witness()
    cells, copies, _, _ = geometry(16)
    assert np.max(abs(zvals)) <= 10**6 and np.max(abs(wvals)) <= 10**6
    all_z, all_w = zvals[cells], wvals[copies]
    def pinned(x,y):
        return (y == 0 and 0 <= x <= 8) or (x == 0 and 1 <= y <= 8)
    def energy3(v):
        a,b,c,d = v
        # Squared bilinear gradient integrated in a square, times three.
        linear = lambda x,y: x*x+x*y+y*y
        return linear(b-a,c-d)+linear(d-a,c-b)
    ez = ew = t = mass = 0
    seen = {}
    corners = [(0,0),(1,0),(1,1),(0,1)]
    jumps = {2:0,6:0}
    for i,j in itertools.product(range(64),repeat=2):
        cell = 64*i+j
        z = list(map(int,all_z[cell]))
        w = list(map(int,all_w[cell]))
        mass += z[0]**2
        ez += energy3(z)
        ew += energy3(w)
        for h in range(4):
            v = (h+1)%4
            x,y = i-32+corners[h][0], j-32+corners[h][1]
            a,b = i-32+corners[v][0], j-32+corners[v][1]
            if pinned(x,y):
                assert z[h] == 0
            p,q = (x%64,y%64), (a%64,b%64)
            if (q,p) not in seen:
                seen[(p,q)] = z[h],z[v],w[v]-w[h]
                continue
            za,zb,f = seen.pop((q,p))
            assert za == z[v] and zb == z[h]
            jump = w[v]-w[h]+f
            radius = max(abs(x),abs(y))
            if radius in (2,6) and radius == max(abs(a),abs(b)):
                jumps[radius] += 1
                t += (1 if radius == 2 else -1)*jump*(za+zb)
            elif x==a==0 and min(y,b)>=1 and max(y,b)<=8:
                assert za==zb==0
            elif y==b==0 and min(x,a)>=0 and max(x,a)<=8:
                assert za==zb==0
            else:
                assert jump == 0
    assert not seen and jumps == {2:16,6:48}
    a,b,c = F(ez,3)+F(mass,6400), F(ew,3), F(t,2)
    assert a == F(34726650309270881,9600)
    assert b == F(3607628662081,3)
    assert c == 3646884266057
    rho = (c*c-a*b)/(c*c+a*b)
    assert rho > F(507,1000)
    print('EXW exact dual certificate',8192,'sides, lower bound',rho)


def angular_pole():
    assert 324*F(29,200)**3 < 1 < 65536*F(1,40)**3
    assert (F(29,200)-F(1,40))/(1-F(1,40)) == F(8,65) > F(7,20)**2
    lo = F(7,20)
    assert (32*(1+lo)-33*(1-lo))/(32*(1+lo)+33*(1-lo)) == F(145,431) > F(1,3)
    vals = []
    # Actual torus Green kernel, then condition on W. In the massless case
    # first take differences relative to the origin, removing the constant.
    for k in (32,40,48,64,80,128):
        n = 4*k
        a, b, h, m = k//8, 2*(k//4)-k//8, k//16, k//2
        pins = [(i,0) for i in range(1,m)] + [(0,i) for i in range(h,m)]
        def frame(r):
            return [(x,t) for x in range(-r,r+1) for t in range(-r,r+1)
                    if max(abs(x),abs(t)) == r and (x,t) not in pins]
        left = frame(a)
        right = frame(b)
        assert len(left)==8*a-2 and len(right)==8*b-2
        points = np.array(pins+left+right)
        disp = (points[:,None,:]-points[None,:,:])%n
        om = 4*np.sin(np.pi*np.arange(n)/n)**2
        pair = []
        for q in (0.,4*np.sin(np.pi/(32*k))**2):
            eig = om[:,None]+om[None,:]+q
            inv = np.divide(1.,eig,out=np.zeros_like(eig),where=eig!=0.)
            kernel = np.fft.ifft2(inv).real
            cov = kernel[disp[:,:,0],disp[:,:,1]]
            if q==0.:
                z = kernel[points[:,0],points[:,1]]
                cov += kernel[0,0]-z[:,None]-z[None,:]
            p = len(pins)
            lf = len(left)
            cp = cov[p:,p:]-cov[p:,:p]@np.linalg.solve(cov[:p,:p],cov[:p,p:])
            u = np.linalg.cholesky(cp[:lf,:lf])
            v = np.linalg.cholesky(cp[lf:,lf:])
            cross = np.linalg.solve(v,np.linalg.solve(u,cp[:lf,lf:]).T)
            largest = np.linalg.svd(cross,compute_uv=False)[0]
            assert 1./3 < largest < 1
            pair.append(largest)
        vals.append(pair)
    print('EXW true scalar frames',len(vals),'minima (zero, first)',
          np.round(np.min(vals,axis=0),8))


def angle_checks():
    # Exact integer Stokes tests in four dimensions. We also construct the
    # real periodic 1-form generating the least-energy angle displacement.
    rng = np.random.default_rng(22828)
    faces = beta_cases = 0
    for k in (1,2,3,4):
        n = 4*k
        l = 2*k
        shape = (n,n,8*k,32*k)
        diff = lambda v,d: np.roll(v,-1,axis=d)-v
        v = rng.integers(-11,12,size=(4,*shape))
        f = diff(v[1],0)-diff(v[0],1)
        s = f[:l,:l].sum(axis=(0,1))
        for d in (2,3):
            vx = diff(v[d],0)-diff(v[0],d)
            vt = diff(v[d],1)-diff(v[1],d)
            side = (vx[:l,l]-vx[:l,0]).sum(axis=0)-(vt[l,:l]-vt[0,:l]).sum(axis=0)
            assert np.array_equal(diff(s,d-2),side)
            faces += side.size
        dx, dt, curl, lap = ingredients(n)
        target = np.full((n,n),-1./(n*n-l*l))
        target[:l,:l] = 1./(l*l)
        alpha = curl.T@np.linalg.solve(lap+np.ones_like(lap)/(n*n),target.ravel())
        ax = alpha[:n*n].reshape(n,n)
        pot = np.zeros((n,n))
        for row in (0,l):
            pot[1:l+1,row] = -np.cumsum(ax[:l,row])
        alpha += np.r_[dx@pot.ravel(),dt@pot.ravel()]
        close(curl@alpha,target.ravel())
        close(alpha[:n*n].reshape(n,n)[:l,[0,l]],0.)
        tr = alpha[n*n:].reshape(n,n)
        close((tr[l,:l]-tr[0,:l]).sum(),1.)
        close(np.sum(target**2)*shape[2]*shape[3],256/3)
        # Both sign choices of the shift leave every return-wall edge fixed.
        def fix_return(tt):
            delta = curl.T@np.linalg.solve(lap+np.ones_like(lap)/(n*n),tt.ravel())
            ax, at = delta.reshape(2,n,n)
            at -= at[3*k].mean()
            gauge = np.zeros((n,n))
            for row in (0,l):
                gauge[1:l+1,row] = -np.cumsum(ax[:l,row])
            gauge[3*k,1:] = -np.cumsum(at[3*k,:-1])
            ax += diff(gauge,0)
            at += diff(gauge,1)
            close(ax[:l,[0,l]],0.)
            close(at[3*k],0.)
            close((at[l,:l]-at[0,:l]).sum(),1.)
            close(curl@delta,tt.ravel())
            return at
        fix_return(target)
        target[:] = 0.
        target[:l,:l] = 1./(l*l)
        target[:l,l:] = -1./(l*l)
        close(np.sum(target**2)*shape[2]*shape[3],128.)
        close(fix_return(target).sum(axis=1),0.)
    # One-dimensional positive densities with the curvature bound. They
    # check the rescaling and circle integration identities, not Wilson data.
    b = np.linspace(-np.pi,np.pi,16384,endpoint=False)
    for lam in (8.,22.,48.,103.,256.,1200.,4096.):
        for freq in (.0,.08,.33):
            centers = np.array([0.,1.,-1.])*freq/np.sqrt(lam)
            shifted = b[:,None]-centers[None,:]
            weights = np.exp(lam*(np.cos(shifted)-1))*np.array([.5,.25,.25])
            dens = np.sum(weights,axis=1)
            posterior = weights/dens[:,None] if lam <= 256 else None
            ok = dens > 1.e-200
            if posterior is None:
                posterior = np.zeros_like(weights)
                posterior[ok] = weights[ok]/dens[ok,None]
            score = -math.sqrt(lam)*np.sum(posterior*np.sin(shifted),axis=1)
            p = dens/dens.sum()
            assert p@score**2 <= 1+1.e-11
            u = math.sqrt(lam)*np.sin(b)
            close(p@(score+u)**2,p@score**2-2*(p@np.cos(b))+p@u**2)
            if freq == 0 and lam >= 256:
                cost = p[ok]@np.log(p[ok]*len(p))
                assert abs(cost-.5*math.log(2*math.pi*lam/math.e)) < 1/lam
            beta_cases += 1
    print('EXW integer side differences',faces,'periodic shifts 12, circle score cases',beta_cases)


if __name__ == '__main__':
    if sys.argv[1:] not in ([],['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    rational_areas()
    quotient()
    lazy_heat()
    crossing()
    positive_chain()
    flat_lines()
    covariant()
    angular_pole()
    certify()
    angle_checks()
    if '--lean' in sys.argv:
        lean()
