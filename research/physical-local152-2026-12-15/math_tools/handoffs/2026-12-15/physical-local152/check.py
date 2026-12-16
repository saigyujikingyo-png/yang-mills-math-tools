"""Offline finite checks for local conditional information, common noise and robust means."""
import itertools
from math import exp, log, pi, sqrt
import numpy as np

rng = np.random.default_rng(152321)
tol = 5e-11


def norm(x, axis=-1):
    return np.linalg.norm(x, axis=axis)


def dist(shape, axis=-1):
    w = np.exp(rng.uniform(-4, 4, size=shape))
    return w / w.sum(axis=axis, keepdims=True)


def tv(p, q):
    return .5 * abs(p - q).sum(axis=-1)


def kl(p, q):
    return (p * np.log(p / q)).sum(axis=-1)


def gram_check():
    rows = 0
    for n, j, k in itertools.product((2, 5, 8), (2, 6), (1, 3, 7)):
        for _ in range(24):
            # One fixed value of the unchanged report. Random stationary coupling.
            w = dist((n*n,)).reshape(n, n)
            w = (w + w.T)/2
            p = w.sum(1)
            mu = dist((n, j))
            nu = p @ mu
            x = rng.normal(size=(n, j, k))
            x /= np.maximum(norm(x, -1), 1)[..., None]
            M = np.einsum('t,to,tok->ok', p, mu, x)/nu[:, None]
            f = np.einsum('to,tok->tk', mu, x)
            v = (mu * norm(x - f[:, None, :])**2).sum(1)
            l = (mu * norm(x - M)**2).sum(1)
            err, info = p @ l, p @ kl(mu, nu)
            z = np.sqrt(mu) @ np.sqrt(mu).T
            delta = np.maximum(1-z*z, 0.)
            df = norm(f[:, None, :] - f)
            assert (w * df**2).sum() <= 8*err + 16*info + tol
            assert (w * delta).sum() <= 4*info + tol
            uv = np.sqrt(v)
            ul = np.sqrt(l)
            assert np.all(z * df <= ul[:, None]+ul+np.sqrt(delta)*(uv[:, None]+uv)+tol)
            assert .5 * (w*z*z*df**2).sum() <= 4*(err + v @ (w * delta).sum(1)) + tol
            rows += n*n
    return rows


def huber(x, p, L):
    z = p @ x
    for _ in range(100):
        w = p / np.maximum(1, norm(x-z)/L)
        new = (w @ x)/w.sum()
        if norm(new-z) < 1e-14:
            break
        z = new
    assert norm((p/np.maximum(1, norm(x-new)/L)) @ (new-x)) < 1e-12
    return new


def robust():
    near = far = 0
    for n, k, a, amp in itertools.product((6, 18), (1, 3, 8), (.001, .03), (1, 6, 27)):
        for _ in range(8):
            weights = []
            samples, centers = [], []
            for i in range(2):
                b = i * amp * a * np.eye(k)[0]
                z = rng.normal(size=(n,k))
                z = a * z / norm(z)[:, None] * .45
                s = b+z
                s[-1] = (-1)**i * np.ones(k)/sqrt(k)
                samples.append(s)
                weights.append(dist((n,)))
                centers.append(b)
            base = np.array([.99/(n-1)]*(n-1)+[.01])
            p, q = .991 * base + .009*np.array(weights)
            assert max(tv(p, base), tv(q, base)) < .01
            x,y = samples
            r = huber(x,p,10*a)
            t = huber(y,q,10*a)
            assert max(norm(r - centers[0]), norm(t-centers[1])) <= 2*a
            d = norm(r-t)
            err = np.minimum(p,q) @ (norm(x-y)**2)
            h2 = norm(np.sqrt(p)-np.sqrt(q))**2
            if d >= 12*a:
                far += 1
                assert d*d*.94/4 <= err + tol
            else:
                near += 1
                assert .97*d/2 <= sqrt(err)+20*a*sqrt(h2)+tol
    return near, far


def inverse():
    # True samples of (T, far, near). Far auxiliary bins are defined without T.
    # The inverse seed density relative to the independent uniforms is a step function.
    count = 0
    for a,b,c in itertools.product((2, 5), (2, 3), (2, 4)):
        for _ in range(60):
            p = dist((a,))
            pf = dist((a,b))
            pn = dist((a,b,c))
            qf = dist((b,))
            qn = dist((a,b,c))
            fbar = p @ pf
            R = pf[:,:,None]*pn
            Q = qf[None,:,None]*qn
            lhs = p @ kl(R.reshape(a,-1), Q.reshape(a,-1))
            rhs = p @ kl(pf,qf)+np.sum(p[:,None]*pf*kl(pn,qn))
            assert abs(lhs-rhs)<tol
            total = p @ kl(pf,fbar)+np.sum(p[:,None]*pf*kl(pn,qn))
            assert abs(lhs-total-kl(fbar,qf))<tol
            # Common refinement of the inverse-uniform charts of the near node.
            full = np.zeros((a,a))
            for idx in range(b):
                edges = np.cumsum(qn[:,idx],axis=1)
                edges[:,-1] = 1
                knots = np.unique(np.r_[0.,edges.ravel()])
                pos = ((knots[:-1]+knots[1:])/2)[None,:]
                labels = np.sum(pos[:,None,:] >= edges[:,:,None],axis=1)
                density = np.take_along_axis(R[:,idx]/qn[:,idx],labels,axis=1)
                u = np.sqrt(density*np.diff(knots))
                full += u @ u.T
            assert np.max(np.abs(np.diag(full)-1)) < tol
            assert p @ (2-2*full) @ p <= 4*total + tol
            count += 1
    return count


def scale():
    n = 0
    for l,D_over_l,R_over_D in itertools.product(range(1,121), (0, .05, .125), (1,4,10)):
        lam = exp(-l)
        D = lam**D_over_l
        R = R_over_D * D
        u = exp(3*l)
        X = 1+l
        # Exact ratio on a model with the o(1) exponent set to 0.
        logerr = log(lam)-12*l
        logratio = 2*(log(D)-log(u))-.5*log(lam)-log(X)+4*log(R)+logerr-log(D)+log(X)-6*log(R/u)
        assert abs(logratio-(log(sqrt(lam)*D)-2*log(R))) < tol
        assert logratio <= log(sqrt(lam)/D)+tol
        n += 1
    C = 1+2*(2-1/sqrt(2))/(1-1/sqrt(2))+exp(-pi)
    assert 4*exp(-2.1)/(C*C) > .00502 > 1/200
    return n


if __name__ == "__main__":
    print("LU9-15 entries", gram_check())
    print("LU20,28 near/far", *robust())
    print("LU22-27 inverse charts", inverse())
    print("LU30-31 scaling, MH38 arithmetic", scale())
