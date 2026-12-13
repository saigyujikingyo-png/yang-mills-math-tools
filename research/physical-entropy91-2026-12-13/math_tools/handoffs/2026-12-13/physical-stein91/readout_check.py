"""Independent readings for (120)--(126), including deterministic tags."""
import numpy as np
from scipy.special import roots_legendre, expit, xlogy


def mi(p):
    base = np.outer(p.sum(1), p.sum(0))/p.sum()
    return np.sum(xlogy(p, p)-xlogy(p, base))


def exact(p, T):
    # The true finite bit string comprises the binary digits of the row number.
    b = p.shape[0].bit_length()-1
    assert 2**b == p.shape[0]
    out = 0.
    error = expit(-2*T)
    K = np.array([[1-error, error], [error, 1-error]])
    for i in range(b):
        a = p.reshape(2**i, 2, -1, p.shape[1]).sum(2)
        for group in a:
            if group.sum():
                out += mi(K @ group)
    assert -1e-11 <= mi(p)-out <= b*(-xlogy(error, error)-xlogy(1-error, 1-error))+1e-11
    return out


def table(p, T, n):
    parts = int(np.ceil(2*T))
    w = T/parts
    r, a = roots_legendre(n)
    r = (np.arange(parts)[:, None]+(r+1)/2).ravel()*w
    a = np.tile(.5*w*a, parts)
    wt = a*np.cosh(r)*np.sinh(T-r)/np.cosh(T)
    assert 0 < wt.sum() <= T
    b = p.shape[0].bit_length()-1
    value = 0.
    for i in range(b):
        t = p.reshape(2**i, 2, -1, p.shape[1]).sum(2)
        for row in t:
            q = row[:, row.sum(0) > 0]
            if not q.size:
                continue
            for z in (-1, 1):
                # The two factors are evaluated separately, avoiding cancellation
                # on zero and one priors.
                q0 = q[0]*expit(-2*z*r[:, None])
                q1 = q[1]*expit(2*z*r[:, None])
                g = (q1-q0)/(q1+q0)
                h = (q1-q0).sum(1)/(q1+q0).sum(1)
                value += wt @ np.sum((q1+q0)*(g-h[:, None])**2, axis=1)
    return value


def law_part(p):
    # Four conditional means in (126). Axes are public A, hidden F, C, D.
    values = []
    for axes in ((), (2,), (3,), (2, 3)):
        w = p.sum(axis=axes)
        t = w.sum(axis=1)
        h = np.diff(w, axis=1).squeeze(axis=1)
        values.append(np.sum(np.divide(h**2, t, out=np.zeros_like(t), where=t > 0)))
    acd, ad, ac, a0 = values
    return ac+ad-2*a0, acd-a0


def score(p, q, rng):
    # Independent check of (127). Both positive kernels are incomplete
    # posterior refreshes on the correct single-target condition.
    F = np.array([-1., 1.])[None, :, None, None]
    def pred(axes):
        m = p.sum(axis=axes, keepdims=True)
        z = (p*F).sum(axis=axes, keepdims=True)
        return np.divide(z, m, out=np.zeros_like(z), where=m > 0)
    def avg(f):
        return (p*f).sum()
    C, D, CD, m = (pred(a) for a in ((1, 3), (1, 2), (1,), (1, 2, 3)))
    h = rng.uniform(-1, 1, CD.shape)
    h0 = rng.uniform(-1, 1, m.shape)
    kc = .35*F+.65*C
    kd = .48*F+.52*D
    Z = kc**2+kd**2-(1+q)*(2*h*F-h**2)-(1-q)*(2*h0*F-h0**2)
    E = (kc-C)**2+(kd-D)**2+(1+q)*(h-CD)**2+(1-q)*(h0-m)**2
    a, j = law_part(p)
    assert abs(avg(Z)-a+(1+q)*j-avg(E)) < 2e-12
    assert -4 <= Z.min() and Z.max() <= 8
    optimal = np.clip(m+(C+D-2*m)/(1+q), -1, 1)
    cost = avg(kc**2+kd**2-(1+q)*(2*optimal*F-optimal**2)-(1-q)*(2*m*F-m**2))
    rhs = avg((kc-C)**2+(kd-D)**2)+((1-q)*a-avg((C-D)**2))/(1+q)
    assert cost <= rhs+2e-12


def thresholds(rng):
    # A planted almost common tag, with nonuniform public priors.
    N = 0
    for delta in (0., 1e-6, 1e-5):
        p = rng.uniform(.3, .7, 7)
        hi = np.arange(2)
        C = (1-2*delta)*np.eye(2)+delta
        tag = np.stack([1-p, p], -1)/len(p)
        j = np.einsum("ab,bc,bd->abcd", tag, C, C)
        a, w = law_part(j)
        theta = .25**2/256
        assert a-(2-theta)*w > 0
        vals = j.sum(3)
        mu = 2*p-1
        u = (vals[:, 1]-vals[:, 0])/vals.sum(1)-mu[:, None]
        best = 1.
        for t in np.unique(u):
            e = u > t
            q = np.sum(e*vals.sum(1), axis=1)*len(p)
            V = np.mean(q*(1-q))
            D = np.sum(j*(e[:, None, :, None] != e[:, None, None, :]))
            cov = np.sum(j*((2*hi-1)[None, :, None, None]-mu[:, None, None, None])
                         *e[:, None, :, None])
            if V >= w/128 and cov >= np.sqrt(w/128)*V:
                best = min(best, D/V)
        assert best < .25
        N += 1
    return N


def test():
    rng = np.random.default_rng(678912)
    maximum = 0.
    num = 0
    for T in (.25, 1., 3., 7., 12.):
        for b in range(1, 6):
            p = rng.gamma(.25, size=(2**b, 5))
            p[p < .01] = 0
            if b > 1:
                p[0] = 0.
            p /= p.sum()
            target = exact(p, T)
            for n in (6, 12, 18):
                observed = table(p, T, n)
                assert abs(observed-target) <= b*128*T*4**(-n)+2e-11
                if n == 18:
                    maximum = max(maximum, abs(observed-target))
                num += 1
    for i in range(200):
        p = rng.gamma(.2, size=(4, 2, 5, 5))
        p[p < .01] = 0
        p /= p.sum()
        q = rng.random()
        h = rng.uniform(0, 1, p.shape)
        h /= h.sum()
        trial = p+(h-p)*10.**(-rng.integers(1, 13))
        a, j = law_part(p)
        b, k = law_part(trial)
        score(p, q, rng)
        assert abs((a-b)-(1+q)*(j-k)) <= 12*abs(trial-p).sum()+1e-13
    print("Readout", num, "temperature rules, max 18-node error", maximum,
          "200 table perturbations and scores, threshold witnesses", thresholds(rng))


if __name__ == "__main__":
    test()

