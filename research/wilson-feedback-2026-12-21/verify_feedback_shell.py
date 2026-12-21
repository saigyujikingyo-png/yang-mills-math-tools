"""Finite identities for FSH2, FSH5-6 and FSH12. No Wilson sample or limit claim."""
from itertools import combinations, product
import numpy as np

rng = np.random.default_rng(202612214)
eye = np.eye(4)
sphere = np.array([(s*eye[i] + t*eye[j])/np.sqrt(2)
                   for i,j in combinations(range(4), 2)
                   for s,t in product((-1,1), repeat=2)])
assert np.allclose(sphere.T @ sphere/len(sphere), eye/4)
reflections = eye[None] - 2*sphere[:,:,None]*sphere[:,None,:]


def check_angle():
    c = rng.normal(size=4)
    c /= np.linalg.norm(c)
    w = rng.normal(size=(4,3))
    wc = c @ w
    D = (w[:,None,:]*c[None,:,None] + eye[:,:,None]*wc[None,None,:]
         - c[:,None,None]*w[None,:,:])
    H = np.einsum('jad,nak->njkd', D, reflections)
    def norm2(x):
        return (x*x).sum()
    source = 2*8*norm2(D)/(64*np.pi**2)
    curl2 = norm2(H-H.swapaxes(1,2))/2/len(sphere)
    grad_diff = (norm2(H) - norm2(np.einsum('njjd->nd', H)))/len(sphere)
    assert np.max(np.abs(np.einsum('jjd->d',D)-4*wc)) < 1e-12
    return max(abs(source - (norm2(w)+norm2(wc))/(2*np.pi**2)),
               abs(curl2 - grad_diff),
               abs(curl2/(4*np.pi**2)-(norm2(w)-norm2(wc))/(2*np.pi**2)))


def check_projection():
    # Correlated Gaussian with precision A. Y_i = (Ax)_i has zero conditional
    # mean given all x_j except x_i, though the different Y_i are correlated.
    B = rng.normal(size=(5,5))
    A = np.eye(5) + B.T@B
    S = np.linalg.inv(A)
    v = rng.normal(size=5)
    err = 0.
    for n in range(1,6):
        for indices in combinations(range(5), n):
            k = np.array(indices)
            others = np.setdiff1d(np.arange(5), k)
            conditional = S - S[:,others]@np.linalg.solve(S[np.ix_(others,others)],S[others])
            g = (A@S@v)[k]
            D = (A@S@A)[np.ix_(k,k)]
            optimum = g@np.linalg.solve(D,g)
            err = max(err, abs(optimum - v@conditional@v))
    return err


def mul(p,q):
    return np.r_[p[0]*q[0] - p[1:]@q[1:],
                 p[0]*q[1:] + q[0]*p[1:] + np.cross(p[1:],q[1:])]


def conj(q):
    return q*np.array([1,-1,-1,-1])


def exp(v):
    t = np.linalg.norm(v)
    return np.r_[np.cos(t), np.sinc(t/np.pi)*v]


def check_face():
    # Actual oriented product Q1 Q2 Q3^-1 Q4^-1 under signed gradient
    # perturbations. Compare its exact product-rule jet to FSH12.
    dirs = rng.normal(size=(4,3))
    dirs /= np.linalg.norm(dirs,axis=1)[:,None]
    v = rng.normal(size=3)
    v /= np.linalg.norm(v)
    heights = rng.normal(size=4)
    signed = heights - np.roll(heights,-1)
    signed /= np.linalg.norm(signed)
    maxerr, ratio = 0., 0.
    for a in (1e-2, 1e-3, 1e-4):
        P, dP, ddP = eye[0], np.zeros(4), np.zeros(4)
        colors = []
        for i,(d,b) in enumerate(zip(dirs,signed)):
            q = exp(a*d)
            speed = np.r_[0.,b*v]
            if i<2:
                dq = mul(speed,q)
                prefix = P
            else:
                q = conj(q)
                dq = mul(q,speed)
                prefix = mul(P,q)
            colors.append(mul(mul(prefix,speed),conj(prefix))[1:])
            ddP = mul(ddP,q) + 2*mul(dP,dq) - b*b*mul(P,q)
            dP = mul(dP,q) + mul(P,dq)
            P = mul(P,q)
        sumu = np.sum(colors,axis=0)
        brackets = 2*sum(np.cross(u,w) for u,w in combinations(colors,2))
        predicted = -(sumu@sumu)*P[0] - brackets@P[1:]
        maxerr = max(maxerr, abs(predicted - ddP[0]))
        ratio = max(ratio, abs(ddP[0])/a**2)
    return maxerr, ratio


if __name__ == '__main__':
    proj = max(check_projection() for _ in range(16))
    angular = max(check_angle() for _ in range(128))
    face,ratio = np.max([check_face() for _ in range(128)],axis=0)
    print(f'FSH2 16 x 31 correlated Gaussian subset checks, max error {proj:.3g}')
    print(f'FSH5-6 128 x 24 directions, max error {angular:.3g}')
    print(f'FSH12 128 x 3 SU(2) jets, max error {face:.3g}, max |jet|/angle^2 {ratio:.5g}')
    assert max(proj,angular,face) < 1e-11 and ratio < 256
