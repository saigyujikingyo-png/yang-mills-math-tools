"""Finite algebra and a three-class counterexample only. No Wilson simulation.
The last model checks the location of orbit flux, not a Wilson Fisher upper bound.
"""
import numpy as np

rng = np.random.default_rng(20261221)
norm = np.linalg.norm


def fisher_trial():
    # The eight group elements act on three copies of one free orbit.
    n, d = 24, 5
    perms = np.arange(n)[None, :] ^ np.arange(8)[:, None]
    avg = lambda a: a[perms].mean(axis=0)
    base = rng.normal(size=n)
    features = rng.normal(size=(n, d))

    def kernel(t):
        mass = np.exp(base + features@t)
        return mass/mass.sum()

    p = kernel(np.zeros(d))
    score = features - p@features
    dp = p[:, None]*score
    p0, dp0 = avg(p), avg(dp)
    score0 = dp0/p0[:, None]
    fisher = dp.T@score
    quotient = dp0.T@score0
    residual = score-score0
    noise = residual.T@(p[:, None]*residual)
    err = norm(fisher-quotient-noise)
    assert np.linalg.eigvalsh(fisher-quotient).min() >= -1e-12

    # Fixed readout (547). Test clipping and the two band inequalities.
    size = int(rng.choice([1,2,4,8]))
    # At least one orbit remains below clipping, even for size 1.
    read = rng.uniform(size=n)*np.repeat([.04,.5,1.],8)
    f = np.minimum(1, read[perms].sum(axis=0)/size)
    assert np.max(abs(f[perms]-f)) < 1e-14
    labels = rng.integers(0,2,size=8)
    values = read[perms]@p
    lower = values[np.arange(size)[:,None]^np.arange(8)].mean(axis=0)
    assert max(lower) <= p@f+1e-14 <= values.sum()/size+2e-14
    t = labels.sum()/size
    d1 = abs(labels-values).sum()/size
    d2 = np.sum(labels*abs(labels-labels[np.arange(size)[:,None]^np.arange(8)]))/size**2
    assert t*(1-p@f) <= d1+d2+1e-12
    assert t*(1-t) <= d2+1e-12
    assert p@f <= t+d1+1e-12
    zeta = p0@f
    grad = dp0.T@f
    var = p0@((f-zeta)**2)
    assert 0 < var <= zeta*(1-zeta)+1e-14
    assert np.linalg.eigvalsh(var*quotient-np.outer(grad,grad)).min() >= -1e-12
    z = 1e-20j
    dtheta = np.array([
        (2*np.arcsin(np.sqrt(kernel(z*e)@f))).imag/z.imag for e in np.eye(d)
    ])
    assert np.linalg.eigvalsh(quotient-np.outer(dtheta,dtheta)).min() >= -1e-12
    return max(err, abs(zeta-p@f), norm(grad-dp.T@f),
               norm(dtheta-grad/np.sqrt(zeta*(1-zeta))))


def overlap_trial(t, same):
    # Common nonnegative short kernel V. The permutation either preserves
    # each rank-one block or exchanges the two. Perturb both test vectors.
    n = 16
    perm = np.arange(n) ^ (1 if same else 8)
    w = np.repeat(rng.uniform(.2,1.,4),2)
    w /= norm(w)
    u0 = np.r_[w, np.zeros(8)]
    u1 = np.r_[np.zeros(8), w]
    V = np.outer(u0,u0)+np.outer(u1,u1)+t*np.ones((n,n))/n
    assert np.array_equal(V[np.ix_(perm,perm)], V)
    mask = (np.arange(n)<8)
    M = V*np.outer(mask,mask)
    N = M[np.ix_(perm,perm)]
    f = u0 + t*rng.uniform(size=n)/np.sqrt(n)
    f /= norm(f)
    g = f[perm]
    u = np.minimum(f,g)

    def check(x, A):
        assert np.all((V-A)@u <= (V-A)@x + 1e-14)
        eps = norm(V@x-x) + 2*norm(A-np.outer(x,x))
        assert norm(V@u-(x@u)*x) <= eps+1e-12
        return eps

    eps = check(f,M)+check(g,N)
    a,b,m = f@u,g@u,f@g
    assert abs(a+b-m-u@u)<1e-12
    assert m*np.sqrt(max(0.,1-m)/2) <= norm(a*f-b*g)+1e-12 <= eps+2e-12
    if m <= .5:
        assert not same and m <= 2*eps+1e-12
    else:
        assert same and 1-m <= 8*eps**2+1e-12
    return 1-m if same else m



def current_trial():
    # Group pushes mass and vector densities simultaneously. Test the
    # Jensen comparison of (556) in a finite direct sum of tangent fibres.
    d=4
    N=32
    perms=np.arange(8)[:,None]^np.arange(N)
    rng0=current_trial.rng
    sign=(-1.)**((np.arange(8)[:,None] >> np.arange(d)) & 1)
    sig=sign[np.arange(N)%8]
    q=rng0.normal(size=(4,d,d))
    q=q@q.transpose(0,2,1)
    metric=np.repeat(q,8,axis=0)*sig[:,:,None]*sig[:,None,:]
    v=rng0.normal(size=(N,d))
    mu=rng0.dirichlet(np.ones(N))
    bmu=mu[perms].mean(0)
    bv=((mu[:,None]*v)[perms]*sign[:,None,:]).mean(0)/bmu[:,None]
    energy=lambda a,b: np.einsum('n,ni,nij,nj->',a,b,metric,b)
    assert energy(bmu,bv) <= energy(mu,v)+1e-11
    grad=np.repeat(rng0.normal(size=(4,d)),8,axis=0)*sig
    assert abs(np.sum(grad*(mu[:,None]*v-bmu[:,None]*bv))) < 1e-11

current_trial.rng=np.random.default_rng(556)

def windows(bits):
    # n=2^bits, pi uniform. Exact multiplicities 1,7,n-8 are aggregated.
    ell = bits*np.log(2.)
    logs = np.array([0.,np.log(7.),ell+np.log1p(-8*np.exp(-ell))])
    cost = np.array([0.,ell**2,ell**4])
    mass = lambda s: logs - s*cost
    logz = lambda s: np.logaddexp.reduce(mass(s))
    psi = ell-logz(1)-cost
    assert np.array_equal(psi>=ell-1, [True,False,False])
    p = lambda s: np.exp(-logz(s))
    alpha = p(4/7)

    def root(level):
        lo,hi = 0.,4/7
        assert p(lo) < level < p(hi)
        for _ in range(100):
            mid = (lo+hi)/2
            if p(mid) < level:
                lo = mid
            else:
                hi = mid
        s = (lo+hi)/2
        assert abs(p(s)-level) < 1e-12
        return s

    s0,s1,sc = [root(alpha/k) for k in (64,4,2)]
    assert s0 < s1 < sc
    # Orbit indicator changes by the loss of mass outside the orbit. Keep
    # the later change logarithmic to avoid rounding two probabilities to 1.
    log_out = lambda s: mass(s)[2]-logz(s)
    early = np.exp(log_out(s0))-np.exp(log_out(s1))
    late_log = log_out(s1)+np.log1p(-np.exp(log_out(sc)-log_out(s1)))
    assert early > .85 and late_log < -30
    return early, late_log/np.log(10.)


if __name__ == '__main__':
    err = max(fisher_trial() for _ in range(128))
    assert err < 1e-11
    print(f'128 quotient Fisher / clipped orbit readout checks, max residual {err:.3g}')
    for same in (False,True):
        gap = max(overlap_trial(t,same)
                  for t in (1e-2,1e-3,1e-4,1e-5) for _ in range(32))
        print(f'128 min-overlap checks, same={same}, max branch discrepancy {gap:.4g}')
    for _ in range(128):
        current_trial()
    print("128 density-weighted orbit current and invariant pairing checks")
    for bits in (16,32,64,128,256):
        early, log10_late = windows(bits)
        print(f'2^{bits} abstract states: early orbit change {early:.8f}, '
              f'log10 late orbit change {log10_late:.3f}')
