#!/usr/bin/env python3
"""Deterministic finite checks for round 91. These are not tests of a continuum limit.

Run python3 -B check.py. Requires Python >= 3.10 and NumPy. No network,
workspace mutation, SciPy, Lean installation, or GPU required.
"""
from __future__ import annotations
from functools import lru_cache
from itertools import combinations, product
from math import ceil, cos, erfc, exp, log, pi, sin, sqrt
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

rng = np.random.default_rng(0x9134A)
norm = np.linalg.norm


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def close(lhs, rhs, why, atol=1.e-10, rtol=1.e-10):
    if not np.allclose(lhs, rhs, rtol=rtol, atol=atol):
        raise AssertionError((why, lhs, rhs))


def tr(matrix, k=1):
    return np.trace(np.linalg.matrix_power(matrix, k)).real


def ld(matrix):
    sign, val = np.linalg.slogdet(matrix)
    close(sign, 1., "positive determinant")
    return val


def op(m):
    return float(norm(m, 2))


def clock():
    # Numeric shell identity in SUFFIX and positive shift of the reset gate.
    for b in (0, 1, 5, 17, 1024, 10**12):
        room = 18*(b + 10) + 8 + 2
        check(2*(4*room + 200 + 5) == 144*b + 1930, "shell")
    old = np.exp(np.linspace(5., 80., 60))
    new = old + np.exp(49)
    gate = lambda x: x**(-.1) * np.exp(-2*np.log(np.log(x))**2)
    check(np.all(gate(new) <= gate(old)), "reset cost is monotone")
    # Two successive plateaux. We fix a net before choosing the large targets.
    alpha, beta = 4*log(3), 3*log(5)
    net = np.arange(121, 30000)
    residues = np.sort((net * alpha) % beta)
    gap = np.max(np.diff(np.r_[residues, residues[0] + beta]))
    check(gap < .002, "irrational-rotation net")
    targets = np.r_[1.e7, rng.uniform(1.e7, 1.e8, 12)]
    errors = []
    for z in targets:
        second = np.rint((z - net*alpha)/beta)
        check(np.all(second > 20*net), "toy lower bound")
        errors.append(np.min(abs(net*alpha + beta*second - z)))
    check(max(errors) <= gap, "clock targeting error")
    # Homogeneous grid conversion and the sign of the offset, including anchors.
    c, gamma, h = 1.7, -.12, .43
    base = lambda t: (1.+.5*np.sin(t)) / (1.+t)**4
    p = lambda h, t: exp(-4*h/c)*base(t*exp(-h/c))
    for ratio in (.2, .7, 1., 2., 19.):
        direct = p(h + gamma-c*log(ratio), .31)
        close(direct, ratio**4*p(h+gamma, ratio*.31), "same-grid pressure")
    print(f"clock         max target error {max(errors):.3g}  net gap {gap:.3g}")


class Circle:
    def __init__(self, n=5):
        # Positive definite kernel, normalized largest eigenvalue exactly one.
        u = rng.normal(size=(n, 2))
        k = np.exp(-.45 * np.sum((u[:, None] - u[None, :])**2, axis=2)) + .2*np.eye(n)
        k = np.diag(rng.uniform(.7, 1.2, n)) @ k
        k = k @ k.T
        w, v = np.linalg.eigh(k)
        self.ev = w/w[-1]
        self.vec = v
        self.phi = np.abs(v[:, -1])
        self.stationary = self.phi**2
        self.n = n

    def K(self, t):
        return (self.vec * self.ev**t) @ self.vec.T

    def Q(self, t):
        return self.K(t)/np.outer(self.phi, self.phi)

    def Z(self, t):
        return np.sum(self.ev**t)

    def S(self, t):
        return log(self.Z(t))

    def arc(self, a):
        x, y = np.indices((self.n, self.n)).reshape(2, -1)
        mu = self.phi[x] * self.K(a)[x, y] * self.phi[y]
        close(np.sum(mu), 1., "stationary arc total")
        return x, y, mu


def raw_circle():
    small = []
    for rep in range(12):
        model = Circle(3+rep % 4)
        R, a, s, b = 32, 2, 9, 8
        K, Q, Z, S = model.K, model.Q, model.Z, model.S
        x, xp, mu = model.arc(a)
        prod_mu = np.outer(mu, mu)
        def joint(d):
            r = prod_mu * Q(d-a)[xp[:, None], x[None, :]] * Q(R-d-a)[xp[None, :], x[:, None]]
            close(r.sum(), Z(R), "arc partition")
            return r/Z(R)
        near, opp = joint(s), joint(R//2)
        g = R/2-a
        arc_norm = op(np.sqrt(opp))
        v4 = (1-2*a/(g-b)*S(2*b))/sqrt(Z(R))
        check(arc_norm >= v4-1.e-10, "V4")
        # Random observed slab channel with no time-reflection symmetry.
        tag = rng.uniform(.01, 1., size=(6, len(mu)))**2
        tag /= tag.sum(axis=0)
        p = tag @ opp @ tag.T
        check(op(np.sqrt(p)) >= arc_norm-1.e-10, "square-root coarse graining")
        d = R//2
        aop = np.array([K((d-a)/2) @ (K(a)*t.reshape(model.n, model.n)) @ K((d-a)/2) for t in tag])
        close(np.einsum("yij,zji->yz", aop, aop)/Z(R), p, "M6 pair density")
        close(aop.sum(axis=0), K(d), "M6 total")
        check(np.trace(np.sqrt(p))*sqrt(Z(R)) <= Z(d-a)+1.e-11, "J2")
        # C1 with a bounded positive definite test on the actual path readout.
        for _ in range(15):
            data = rng.normal(size=(len(mu), 5))
            f = data @ data.T
            eta = sqrt(max(0., Z(R-2*a)/Z(R)-1))
            lhs = Z(2*(s-a))/Z(R) * (np.sum(opp*f*f) + (2*eta+eta**2)*np.max(abs(f))**2)
            rhs = np.sum(near*f)**2
            check(lhs + 1.e-11 >= rhs, "C1")
            small.append(lhs-rhs)
        for k in (2, 3, 5):
            # I12 uses a non-symmetric inserted weighted arc.
            a0 = 2
            short = 4*a0
            f = rng.uniform(0., 1., (model.n, model.n))
            ins = K(a0)*f
            z_long = tr(ins @ K(k*short-a0))
            z_short = tr(ins @ K(short-a0))
            even = tr(ins.T@ins, 2*k)
            check(even <= z_long+1.e-11, "I12 pointwise domination")
            check(z_short <= z_long**(1/(4*k))*Z(short/2) + 1.e-11, "I12 transfer")
            # Generic J2 for k replicas; no positivity of the slab operator.
            mat = np.array([K(2) @ (K(a)*t.reshape(model.n, model.n)) @ K(2) for t in tag])
            check(sum(max(0., tr(t, k))**(1/k) for t in mat) <= Z(4)+1.e-10, "J2 k-fold")
        # Exact rank-one case for instantaneous information.
        step = 3
        h = np.sqrt(np.maximum(0., K(step)*K(step).T/Z(2*step)))
        for j in (2, 3, 4, 7):
            close(tr(h, j), Z(step*j)/Z(step*2)**(j/2), "M7 instantaneous moment")
    print(f"raw circle    12 finite kernels, 180 PSD tests  min C1 slack {min(small):.3g}")


def gaussian_collision():
    # White bivariate Gaussian comparison, C4 and C5.
    for rho in (0., .2, .8, .95):
        cov = np.array([[1., rho], [rho, 1.]])
        twice = 2*np.linalg.inv(cov)-np.eye(2)
        close(ld(twice), 0., "Gaussian likelihood determinant")
        integral = exp(-ld(cov)-ld(twice)/2)
        close(integral, 1/(1-rho*rho), "Gaussian collision coefficient")
    print("collision     Gaussian likelihood second moment verified")


def stable_compression():
    # Finite non-symmetric similarity of a positive, slowly evolving semigroup.
    # Column index is the next observed slab. Units have zero bulk coefficient.
    m = 5
    rates = rng.uniform(.03, .11, size=(m, m))
    rates += rates.T
    lap = np.diag(rates.sum(axis=1))-rates + np.diag(np.linspace(0., .3, m))
    w, v = np.linalg.eigh(lap)
    w = w-w[0]
    diag = np.exp(np.linspace(-.9, .8, m))
    def U(t):
        k = (v*np.exp(-t*w)) @ v.T
        return k*diag[None, :]/diag[:, None]
    def T(t):
        a = U(t)
        return np.sqrt(a*a.T)
    d = 1.
    base = np.trace(U(d))
    q = np.sqrt(np.diag(U(d))/base)
    gram = (T(d/2)@T(d/2))/(base*np.outer(q, q))
    close(np.diag(gram), 1., "unit Gram")
    check(np.min(np.linalg.eigvalsh(gram)) > -1.e-11, "Gram nonnegative")
    eps_slack = []
    for eta in (.1, .01, .0001):
        ti = T(eta)
        close(tr(ti @ T(d/2) @ T(d/2)), tr(U(d+eta)), "E6 time reversal")
        z = q @ ti @ q
        nu = np.outer(q,q)*ti/z
        margin = nu.sum(axis=1)
        close(np.sum(nu*gram), np.trace(U(d+eta))/(base*z), "E11 Gram mean")
        for k in (2, 3, 4, 5):
            indices = np.indices((m,)*k).reshape(k, -1)
            path = margin[indices[0]].copy()
            proposed = np.ones(indices.shape[1])
            true = np.ones_like(proposed)
            common = np.ones_like(proposed)
            gram_prod = np.ones_like(proposed)
            for i in range(k):
                a, b = indices[i], indices[(i+1)%k]
                if i+1<k:
                    path *= nu[a,b]/margin[a]
                proposed *= U(d)[a,b]
                true *= T(d)[a,b]
                common *= margin[a]
                gram_prod *= q[a]**2/margin[a]*gram[a,b]
            close(path.sum(), 1., "stationary path")
            close(proposed.sum(), np.trace(U(k*d)), "E8 exact observed partition")
            close(true, proposed, "gauge telescoping")
            test = path/common**(1/k)
            ratio = np.sum(test*proposed**(1/k))/base
            check(ratio <= 1.+1.e-10, "E9")
            check(ratio + 1.e-10 >= np.sum(path*gram_prod**(1/k)), "E10")
            if eta < .001:
                eps_slack.append(1-ratio)
                check(ratio >= .999, "small eta saturation")
    print(f"compression   k=2,3,4,5  max small-eta loss {max(eps_slack):.3g}")


def wiring():
    # Exact one-dimensional Gaussian corridor integration after fixing endpoints.
    # Its determinant factor is common. Only the mixed Schur coefficient matters.
    worst = 0.
    for ell in (1, 2, 8, 32):
        p = np.eye(ell)*3.5
        p -= np.eye(ell, k=1)+np.eye(ell, k=-1)
        g = np.linalg.inv(p)
        def free(x, y):
            b = np.zeros(ell)
            b[0] += x
            b[-1] += y
            return .5*b@g@b-.5*ld(p)
        for k in (2,3,7,11):
            s = rng.uniform(-1.,1.,k)
            u = rng.uniform(-1.,1.,k)
            gamma = 4*abs(g[0,-1])
            before = sum(free(x,y) for x,y in zip(s,u))
            after = sum(free(x,y) for x,y in zip(np.roll(s,-1),u))
            close(before-after, g[0,-1]*np.dot(s-np.roll(s,-1),u), "seam Schur cost")
            check(abs(before-after) <= k*gamma+1.e-11, "negative corridor permutation")
            worst = max(worst,abs(before-after)/(k*gamma+1.e-10))
    # Component-wise wiring with local factors and nonuniform lifted potentials.
    n, k = 6, 3
    p0 = rng.uniform(.05,2.,(k,n,2))
    pair = np.array([[1.5,.5],[.4,1.]])
    def long_log(labels, potential):
        return sum(log(potential[i,j,labels[i,j]])+log(pair[labels[i,j],labels[(i+(j==n-1))%k,(j+1)%n]]) for i in range(k) for j in range(n))
    local = np.broadcast_to(np.mean(np.log(p0),axis=0),p0.shape)
    for bits in product((0,1),repeat=n):
        repeated = np.broadcast_to(np.array(bits),(k,n))
        close(long_log(repeated,p0), long_log(repeated,np.exp(local)), "periodic averaging")
    # The k-way union condition needs no independence and implies injectivity
    # after lifting a small connected test to a previous circle.
    n, q, K, Q = 41, 3, 6, 14
    for _ in range(100):
        copies = rng.random((q,n))<.012
        for a in copies:
            if a.sum() >= Q/K:
                a[:] = False
        pasted = np.zeros(q*n, dtype=bool)
        for i in range(q):
            for t in range(n):
                pasted[(i*n+t)%(q*n)]=copies[(i+int(t>n*3//4))%q,t]
        for root in range(q*n):
            idx = np.arange(root,root+Q)%(q*n)
            check(len(np.unique(idx%n)) == Q, "projection injectivity")
            check(pasted[idx].sum() < q*Q/K, "projected union")
    print(f"wiring        determinant and union tests  max normalized cost {worst:.3g}")


def tree_and_forms():
    # Edge ordering is by site, then direction. The root tree has the same
    # coordinate ordering as DET. Use small sides to test the algebra exactly.
    shape = (2,2,2,4)
    n = int(np.prod(shape))
    coords = np.array(list(np.ndindex(shape)))
    directions = range(4)
    sites = np.arange(n)
    e = np.eye(n)
    edge_id = lambda site, axis: 4*site+axis
    parent_edges = []
    for x in coords[1:]:
        j = np.flatnonzero(x)[-1]
        p = x.copy()
        p[j] -= 1
        parent_edges.append(edge_id(np.ravel_multi_index(tuple(p),shape),j))
    wrap_edges = []
    for j in directions:
        p = np.zeros(4,dtype=int)
        p[j] = shape[j]-1
        wrap_edges.append(edge_id(np.ravel_multi_index(tuple(p),shape),j))
    s = sorted(set(range(4*n))-set(parent_edges)-set(wrap_edges))
    check(len(s)==3*n-3,"tree dimension")
    es,ew = np.eye(4*n)[:,s],np.eye(4*n)[:,wrap_edges]
    colors = ((0.,)*4,(.4,.8,-1.,2.),(1.e-10,-3.e-9,0.,0.),(pi,pi,pi,pi))
    for theta in colors:
        diffs = []
        for j in directions:
            nxt = coords.copy()
            nxt[:,j] = (nxt[:,j]+1)%shape[j]
            target = np.ravel_multi_index(nxt.T,shape)
            shift = np.zeros((n,n),dtype=complex)
            shift[sites,target]=np.exp(1j*theta[j]*(coords[:,j]==shape[j]-1))
            diffs.append(shift-e)
        grad = np.stack(diffs,axis=1).reshape(4*n,n)
        curl = np.zeros((6*n,4*n),dtype=complex)
        for h,(i,j) in enumerate(combinations(directions,2)):
            curl[h*n:(h+1)*n,j::4]=diffs[i]
            curl[h*n:(h+1)*n,i::4]=-diffs[j]
        close(curl@grad,0., "twisted curl of gradient")
        d0 = grad[:,1:]
        p = d0 @ np.linalg.pinv(d0)
        b = np.column_stack([es-p@es,d0,ew-p@ew])
        close(abs(np.linalg.det(b)),1., "tree determinant")
        lap = grad.conj().T@grad
        aop = curl.conj().T@curl+grad@grad.conj().T
        close(aop,np.kron(lap,np.eye(4)), "discrete form identity")
        f0 = np.exp(1j*np.sum(coords*(np.asarray(theta)/shape),axis=1))/sqrt(n)
        p0 = np.outer(f0,f0.conj())
        ker = (curl@es).conj().T@(curl@es)
        fg = d0.conj().T@d0
        comp = np.zeros((4*n,4*n),complex)
        comp[:len(s),:len(s)]=ker
        comp[len(s):-4,len(s):-4]=fg@fg
        comp[-4:,-4:]=np.eye(4)
        rank = np.linalg.matrix_rank(b.conj().T@(aop+np.kron(p0,np.eye(4)))@b-comp,tol=1.e-8)
        check(rank<=13, "DET projected rank")
        check(np.min(np.linalg.eigvalsh(ker)) > 1.e-6, "tree coercivity")
        if not any(theta):
            # J/sqrt(det K) in the harmonic complement equals det lap/sqrt(det A).
            v = np.linalg.eigvalsh(lap)[1:]
            sv = np.linalg.svd(curl,compute_uv=False)
            sv = sv[sv>1.e-7]
            check(len(sv)==3*(n-1),"transverse dimension")
            close(.5*np.sum(np.log(v))-np.sum(np.log(sv)), -np.sum(np.log(v)), "gauge cancellation")
    print("tree          4 twists including a small angle, curl and rank verified")


def temporal():
    errors = []
    for t in (4,11,80):
        for h in (0.,1.e-9,.003,.8,3.1):
            for theta in (0.,1.e-9,.41,pi):
                u=(2*pi*np.arange(t)+theta)/t
                delta=4*np.sinh(h/2)**2+4*np.sin(u/2)**2
                value = np.log(delta[1:]).sum()
                if h==0. and theta==0.:
                    match = 2*log(t)
                else:
                    comp=4*np.sinh(t*h/2)**2+4*sin(theta/2)**2
                    match = log(comp)-log(delta[0])
                errors.append(abs(value-match))
    check(max(errors) < 1.e-9,"temporal product with deleted joint zero")
    for n in (11,18,26):
        grid = np.arange(n)
        def s(theta):
            a=[4*np.sin((2*pi*grid+t)/(2*n))**2 for t in theta]
            z=a[0][:,None,None]+a[1][None,:,None]+a[2][None,None,:]
            return np.sum(2*np.arcsinh(.5*np.sqrt(z)))
        unshifted=s([0]*3)
        for _ in range(10):
            check(s(rng.uniform(-pi,pi,3)) >= unshifted-1.e-10, "twist sign")
    print(f"temporal      product max log error {max(errors):.3g}  vacuum sign verified")


@lru_cache(maxsize=None)
def integer_grid(m):
    j = np.arange(-m,m+1.)
    a = np.stack(np.meshgrid(j,j,j,indexing="ij"),axis=-1).reshape(-1,3)
    return a[np.any(a,axis=1)]


def casimir(a):
    # Independent Ewald integral using the Jacobi theta identity at s=1.
    # 1/pi^2 sum |a*l|^-4 = integral_0^infty s [theta_a(s)-1] ds.
    a = np.array(a)
    v = np.prod(a)
    j = integer_grid(8)
    x = pi * np.sum((a*j)**2,axis=1)
    direct = np.sum(np.exp(-x)*(1+x)/x**2)
    y = pi * np.sum((j/a)**2,axis=1)
    dual = sum(2*(exp(-z)-sqrt(pi*z)*erfc(sqrt(z))) for z in y if z<100)
    return -v*(2/v-.5+direct+dual/v)


def heat(r,a):
    j = integer_grid(25)
    e = np.exp(-2*pi*r*norm(j/np.asarray(a),axis=1))
    return -2*np.sum(np.log1p(-e))


def finite_part(r,a):
    return .5*log(np.prod(a))-1.5*log(r)+heat(r,a)-r*casimir(a)


def bulk_grid(n,a=(1.,1.,1.)):
    rates = []
    for w in a:
        s=int(round(n*w))
        close(s,n*w,"integer spatial side")
        rates.append(4*np.sin(pi*np.arange(s)/s)**2)
    u = rates[0][:,None,None]+rates[1][None,:,None]+rates[2][None,None,:]
    return 2*np.arcsinh(np.sqrt(u)/2)


def rectangular():
    c = casimir((1.,1.,1.))
    j = norm(integer_grid(18),axis=1)
    derivative = -4*pi*np.sum(j/np.expm1(2*pi*j))
    close(c,derivative-1.5,"E4 cubic identity")
    # Direct Fourier-grid differences eliminate the common ultraviolet density.
    a = (.75,1.,1.5)
    target = casimir(a)-np.prod(a)*c
    errs = []
    h_errs = []
    for n in (12,24,48,96):
        omega=bulk_grid(n,a)
        v=n*(np.sum(omega)-np.prod(a)*np.sum(bulk_grid(n)))
        errs.append(abs(v-target))
        F=-2*np.sum(np.log1p(-np.exp(-n*omega.ravel()[1:])))
        h_errs.append(abs(F-heat(1.,a)))
    check(errs[-1] < .002 and errs[-1]<errs[0]/32,"anisotropic vacuum convergence")
    check(h_errs[-1]<.001 and h_errs[-1]<h_errs[0]/32,"anisotropic thermal convergence")
    vals = []
    for shape in ((.75,1.,1.25,1.5), (2.,1.5,1.,1.),(.5,1.,1.,1.)):
        cur = []
        for axis in range(4):
            spatial=shape[:axis]+shape[axis+1:]
            cur.append(finite_part(shape[axis],spatial))
        vals.append(max(cur)-min(cur))
    check(max(vals)<1.e-9,"E1 four-axis symmetry")
    # Independently check the low-dimensional specialization, zeta(4).
    coefficient = 2/pi**2*np.sum(np.arange(1,50001,dtype=float)**(-4))
    close(coefficient,pi**2/45, "two-polarization thermal coefficient")
    print("rectangular   C_111 %.12f  axis spread %.3g" % (c,max(vals)))
    print("              C_n error", ", ".join("%.3g"%x for x in errs))
    print("              F_n error", ", ".join("%.3g"%x for x in h_errs))
    print("              Stefan factor per color %.12f" % coefficient)


def lie_volume():
    # Physical SU(2) color convention. The imaginary Pauli matrices have
    # -Re tr(X Y)/2=delta. Their bracket has length two.
    e = 1j*np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],dtype=complex)
    close(-.5*np.einsum("aij,bji->ab",e,e).real,np.eye(3),"SU(2) normalization")
    adj = np.zeros((3,3,3))
    for i,j,k in product(range(3),repeat=3):
        adj[i,j,k]=-.5*np.trace((e[i]@e[j]-e[j]@e[i])@e[k]).real
    lam=abs(adj[0,1,2])
    close(lam,2.,"bracket")
    close(-np.einsum("aij,aji->",adj,adj)/3,8.,"C_A")
    # Check angular normal derivative singular values directly at random
    # rank-one points and the independent Gaussian-Wishart prefactor.
    for _ in range(20):
        p,r = rng.normal(size=3),rng.normal(size=4)
        p,r=p/norm(p),r/norm(r)
        y = np.outer(r,p)
        jac = np.array([np.concatenate([np.cross(t[i],y[j])+np.cross(y[i],t[j]) for i,j in combinations(range(4),2)]) for t in np.eye(12).reshape(12,4,3)])
        sv = np.linalg.svd(lam*jac,compute_uv=False)
        close(sv[:6],np.full(6,lam),"six normal singular values")
        close(sv[6:],0.,"rank-one tangent")
    direct = .5*(4*pi**3)*(2*pi)**3/lam**6
    laguerre = 4*pi**6/(2*(lam**2/2)**3)
    close(direct,laguerre,"I3 Wishart coefficient")
    print(f"Lie volume    SU(2) I_3 {direct:.12f}  C_A=8 with trace/2 convention")



def seam_and_anchors():
    # Sparse row-transfer estimate in SEAM. Evenly spaced insertions over
    # one half of a longer circle, with a genuine gap of L-1 steps.
    tests = 0
    for q, l in product((2, 4, 6), (3, 5, 7)):
        model = Circle(4)
        k = model.K(1)
        short = q*l
        for _ in range(15):
            f = rng.uniform(.05, .98, k.shape)
            mat = k*(f+f.T)/2
            long = tr(mat, 2*short)/model.Z(2*short)
            tilted = tr(mat@model.K(l-1), q)/model.Z(short)
            check(tilted <= long**(1/(2*l))*model.Z(short/2)+1.e-12, "Z1 row transfer")
            tests += 1
    # Bin comparison for a finite, asymmetric, two-state local field.
    # Boundary values are matched exactly. Interior block values vary.
    n, k = 5, 4
    for _ in range(12):
        v = rng.uniform(.1, 2.5, (2,2))
        def field(word):
            return np.prod([v[a,b] for a,b in zip(word,word[1:]+word[:1])])
        z = tr(v,k*n)
        bins = {}
        for word in product((0,1), repeat=n):
            val = (field(word*k)/z)**(1/k)
            label = (word[0],word[-1])
            bins[label] = bins.get(label,0.)+val
        check(sum(v**k for v in bins.values()) <= 1.+1.e-11, "Z5 bin sum")
        check(sum(bins.values()) <= len(bins)**(1.-1./k)+1.e-11, "Z4 holder")
        for label in bins:
            a,b = label
            words = [(a,)+tuple(rng.integers(0,2,n-2))+(b,) for i in range(k)]
            close(field(sum(words, ())), np.prod([field(x) for x in words]), "Z5 exact")
    # Finite grid version of the diagonal counterexample.
    for k in (16, 64, 256):
        p = (np.ones((k,k))-np.eye(k))*k/(k-1)
        close(np.mean(p,axis=1),1.,"uniform margins")
        close(np.mean(abs(p-1.)),2./k,"diagonal L1")
        close(np.mean(np.sqrt(np.diag(p))),0.,"diagonal integral")
    # Representation scaling of the leading constant in CHECKPOINTS.
    c = 11/(3*pi*pi)
    lam = 2.
    xi = 16/(2*pi*pi)
    closed = (11./3)**1.5/(2**4.5*pi**3.5)
    for alpha in (.2, .7, 1., 7.):
        prefactor = (2*pi)**(-4.5)*(c/alpha**2)**1.5*.5
        value = prefactor * (xi/alpha**3) * 16*pi**6/(lam/alpha)**6
        close(value, closed, "SU2 metric cancellation")
    print(f"seam          {tests} sparse transfers, 12 bin systems, diagonal counterexample")
    print(f"Lie volume    SU(2) exp(Lambda) {closed:.12g}  log(Lambda factor) {log(closed):.12g}")


def run():
    for test in (clock,raw_circle,gaussian_collision,stable_compression,wiring,
                 tree_and_forms,temporal,rectangular,lie_volume,seam_and_anchors):
        test()
    print("PASS  Deterministic finite checks only. No continuum theorem is certified.")


if __name__ == "__main__":
    run()

