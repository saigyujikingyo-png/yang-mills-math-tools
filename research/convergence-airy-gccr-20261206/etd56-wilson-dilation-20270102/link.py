"""SU(2) one-face switches. Logarithms use independent exact draws in the ideal protocol."""
import math
import numpy as np


def loghaar(z):
    """log [2 I1(z)/z], stable sum including z=0."""
    if not (0.0 <= z <= 1000):
        raise ValueError("diagnostic supports 0 <= beta * staple norm <= 1000")
    if not z:
        return 0.0
    a = 2 * math.log(z/2)
    total = term = 0.0
    for k in range(1, 5000):
        term += a - math.log(k*(k+1))
        total = max(total, term) + math.log1p(math.exp(-abs(total-term)))
        if 2*k > z and term < total - 40:
            return total
    raise ArithmeticError("series tail")


def switch(beta, other, old, new):
    """Probability of the new routing, inputs are real 4-vectors in dot-product convention."""
    a, b, c = [np.asarray(x, float) for x in (other, old, new)]
    if not (math.isfinite(beta) and beta >= 0 and
            all(x.shape == (4,) and np.isfinite(x).all() for x in (a, b, c)) and
            np.linalg.norm(a) <= 5 + 1e-10 and
            max(abs(np.linalg.norm(x)-1) for x in (b, c)) < 1e-10):
        raise ValueError("bad beta or staples")
    h = loghaar(beta*np.linalg.norm(a+c)) - loghaar(beta*np.linalg.norm(a+b))
    if abs(h) > 2*beta + 1e-10 or abs(h) > 34:
        raise ValueError("log odds too large for this diagnostic")
    return 1/(1+math.exp(-h))


def masks(j, axis):
    """Yield (sheet, transverse 3-index, transverse axis). One stream for either seam."""
    if type(j) is not int or j < 4 or axis not in range(4):
        raise ValueError("bad edge or axis")
    for sheet in range(2):
        for pos in np.ndindex(*([2*j]*axis + [j]*(3-axis))):
            for nu in range(3):
                yield sheet, pos, nu


def minus_log(draw_probability, uniform):
    """draw_probability -> conditional label probability on each fresh exact draw."""
    value, k = 0.0, 0
    while True:
        p = draw_probability()
        if not 0 < p < 1:
            raise ValueError("invalid probability")
        if uniform() < p:
            return value
        k += 1
        value += 1/k


def diagnostic(j, axis, tables):
    """Direct plug-in from one row per face, or a square of four joint label means."""
    m = 6 * 2**axis * j**3
    rows = np.asarray(tables, float)
    if not (np.isfinite(rows).all() and np.all(rows > 0)
            and np.allclose(rows.sum(axis=-1), 1, rtol=0, atol=1e-10)):
        raise ValueError("invalid means")
    if rows.shape == (m, 2):
        terms = np.log(rows[:, 0])-np.log(rows[:, 1])
    elif rows.shape == (m, m, 4):
        terms = np.log(rows) @ np.array([.5, -.5, -.5, .5])
    else:
        raise ValueError("missing faces or cells")
    return 2**(3-axis) * math.fsum(terms.ravel())


def test():
    # Independent SU(2) radial integration with the semicircle weight.
    i = np.arange(1, 513)
    u = np.pi*i/513
    def quadrature(z):
        return np.sum(2*np.sin(u)**2 * np.exp(z*np.cos(u))/513)
    for z in [0, 1e-7, .1, 3, 14, 40, 180]:
        assert abs(loghaar(z) - math.log(quadrature(z))) < 1e-11
    rng = np.random.default_rng(56)
    def unit():
        v = rng.normal(size=4)
        return v/np.linalg.norm(v)
    for _ in range(64):
        a = sum(unit() for _ in range(5))
        b, c = unit(), unit()
        p = switch(2.3, a, b, c)
        x, y = [quadrature(2.3*np.linalg.norm(a+v)) for v in (b, c)]
        assert abs(p-y/(x+y)) < 1e-12
    for j in (4, 5):
        for k in range(4):
            assert len(set(masks(j,k))) == 6 * 2**k * j**3
    # Exact finite positive model. Two sheets, m=3 spins each, two seams.
    # Interior kernel is a simultaneous sheet-swap invariant interacting ring.
    m = 3
    x = 2*np.array(list(np.ndindex(*([2]*(2*m))))).reshape(-1, 2, m)-1
    y = np.roll(x, 1, axis=-1)
    base = np.exp(.17*(x*y).sum(axis=(1, 2)))
    x = x.reshape(-1, 2*m)
    w = base[:, None] * base[None, :]
    f = []
    for h in range(2*m+1):
        perm = [(a+m)%(2*m) if a<h else a for a in range(2*m)]
        f.append(np.exp(.4*x[:,perm] @ x.T))
    z = np.array([[(w*a*b).sum() for b in f] for a in f])
    assert abs(z[0,0]/z[-1,-1]-1) < 1e-12
    assert abs(z[-1,0]/z[0,-1]-1) < 1e-12
    total = linear = 0.
    for a in range(2*m):
        g = f[a+1]/(f[a]+f[a+1])
        law = w*(f[a]+f[a+1])*f[0]
        prob = (g*law).sum()/law.sum()
        linear += math.log((1-prob)/prob)
        for b in range(2*m):
            h = f[b+1]/(f[b]+f[b+1])
            law = w*(f[a]+f[a+1])*(f[b]+f[b+1])
            law /= law.sum()
            mat = np.array([[(law*s*t).sum() for t in (1-h,h)] for s in (1-g,g)])
            assert np.max(np.abs(mat-z[a:a+2,b:b+2]/z[a:a+2,b:b+2].sum())) < 1e-13
            assert abs(np.linalg.det(mat)-((law*g*h).sum()-(law*g).sum()*(law*h).sum())) < 1e-13
            total += .5*math.log(mat[0,0]*mat[1,1]/(mat[0,1]*mat[1,0]))
    ref = math.log(z[0,0]/z[0,-1])
    assert abs(total-ref) < 1e-12 and abs(linear-ref) < 1e-12
    # Waiting time moments checked by direct summation.
    seq = iter([.9, .8, .3])
    assert minus_log(lambda: .5, lambda: next(seq)) == 1.5
    for p in (.01, .2, .7):
        n = np.arange(1,10001)
        q = (1-p)**n
        hh = np.cumsum(1./n)
        assert abs(p*(q @ hh)+math.log(p)) < 1e-12
        assert abs(p*(q @ (hh**2))-math.log(p)**2-(q @ (1./n**2))) < 1e-11
    assert abs(diagnostic(4,0,np.tile([.5,.5],(384,1)))) < 1e-13
    print("SU2: 7 radial, 64 conditional. Routing: 8 mask counts, 36 positive toy cells.")
    print("Waiting time: 3 moment controls. No gauge ensemble sampled.")


if __name__ == "__main__":
    test()
