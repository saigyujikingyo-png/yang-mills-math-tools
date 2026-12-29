"""Optional NumPy search for the certificate. Verification is in check.py.

Maximize the common lower eigenvalue of the four Gram blocks, assuming
D_x = 1 and D_S(w) = lambda D_w for |w| <= 4. A negative dual objective
gives a candidate quadratic potential and four positive dual matrices.
Print a rounded candidate only. The floating search is not used in the proof.
"""

import numpy as np

CHAR = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
                 [1, 1, -1, -1], [1, -1, -1, 1]], dtype=float)
NUM, DEN = 133, 40


def inv(w):
    return tuple(-k for k in reversed(w))


def dist(g, h):
    while g and h and g[0] == h[0]:
        g, h = g[1:], h[1:]
    return inv(g) + h


def substitute(w):
    images = {-1: (-1, -2), -2: (1, 2), 1: (2, 1), 2: (-2, -1)}
    return sum((images[k] for k in w), ())


def orbit(w):
    sw = tuple(3-k if k > 0 else -3-k for k in w)
    return (w, sw, tuple(-k for k in w), tuple(-k for k in sw))


def representative(w):
    return min(orbit(w) + orbit(inv(w)))


def order(w):
    return (len(w), w)


def model():
    words = [()]
    for r in range(4):
        words += [w+(k,) for w in words if len(w) == r
                  for k in [1, 2, -1, -2] if not w or w[-1] != -k]
    pot = sorted({representative(w) for w in words[1:]}, key=order)
    images = [representative(substitute(w)) for w in pot]
    # Suffixes and inverted prefixes of the words in the potential
    # and their images suffice for the Gram support.
    gram = set()
    for w in pot + images:
        for h in [w, inv(w)]:
            gram.add(min(orbit(h[len(h)//2:])))
            gram.add(min(orbit(h[(len(h)+1)//2:])))
    gram = sorted(gram - {()}, key=order)
    labels = {representative(dist(g, kw)) for g in gram for w in gram for kw in orbit(w)}
    labels |= {representative(g) for g in gram}
    idx = {w: i for i, w in enumerate(sorted(labels - {()}, key=order))}
    n = len(gram)
    blocks = np.zeros((len(idx), 4, n, n))
    for i, g in enumerate(gram):
        for j, w in enumerate(gram):
            for k, kw in enumerate(orbit(w)):
                d = representative(dist(g, kw))
                if d:
                    blocks[idx[d], :, i, j] -= CHAR[:, k]
                blocks[idx[representative(g)], :, i, j] += CHAR[:, k]
                blocks[idx[representative(w)], :, i, j] += CHAR[:, k]
    assert np.array_equal(blocks, blocks.transpose(0, 1, 3, 2))
    pp = np.array([idx[k] for k in pot])
    ss = np.array([idx[k] for k in images])
    assert sorted(pp) == list(pp) and np.all(ss > pp)
    return blocks, pp, ss, pot, gram


def solve(blocks, pp, ss):
    lam = NUM / DEN
    mask = np.ones(len(blocks), dtype=bool)
    mask[ss] = False
    Y = blocks.copy()
    for i, j in reversed(list(zip(pp, ss))):
        Y[i] += lam * Y[j]
    Y = Y[mask]
    constant = Y[0].copy()
    size = constant.shape[1]
    Y[0] = -np.eye(size)

    def eig(x):
        return np.linalg.eigh(constant + np.einsum('i,ijkl->jkl', x, Y))

    n = len(Y)
    x = np.ones(n)
    x[0] = 0
    x[0] = eig(x)[0].min() - 2
    # Newton steps on x[0] + t * sum(log det(block)).
    for t in np.geomspace(4, 1e-7, 24):
        for _ in range(60):
            d, U = eig(x)
            assert d.min() > 0
            dual = ((U * (1/d)[:, None, :]) @ U.transpose(0, 2, 1)) * t
            grad = Y.reshape(n, -1) @ dual.ravel()
            grad[0] += 1
            L = U * (1/np.sqrt(d))[:, None, :]
            V = (L.transpose(0, 2, 1) @ Y @ L).reshape(n, -1)
            step = np.linalg.solve((V @ V.T) * t, grad)
            gain = step @ grad
            if gain < 1e-11*t:
                break
            a = 1.
            while a > 1e-10:
                d2, _ = eig(x + step*a)
                if d2.min() > 0 and step[0]*a + t*np.log(d2/d).sum() >= gain*a*.15:
                    break
                a *= .5
            x += step*a
        if x[0] + 4*size*t < 0:
            break
    c = blocks.reshape(len(blocks), -1) @ dual.ravel()
    p = np.zeros(len(blocks))
    for i, j in reversed(list(zip(pp, ss))):
        p[i] = -c[j]
        c[i] += lam*c[j]
        c[j] = 0
    return dual, p[pp]


def display(w):
    return ''.join({-2: 'y', -1: 'x', 1: 'X', 2: 'Y'}[k] for k in w)


if __name__ == '__main__':
    blocks, pp, ss, pot, gram = model()
    dual, coeff = solve(blocks, pp, ss)
    print(NUM, DEN)
    for w, z in zip(pot, np.round(coeff * 10**8).astype(int)):
        print(display(w), z)
    print()
    print(*map(display, gram))
    for matrix in np.round(dual * 10**8).astype(int):
        print()
        for i, row in enumerate(matrix):
            print(*row[:i+1])
