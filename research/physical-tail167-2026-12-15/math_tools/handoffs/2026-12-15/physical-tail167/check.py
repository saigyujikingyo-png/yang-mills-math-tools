"""Offline finite checks of TA/TI/TC. No field samples or claims about a physical mass."""
from fractions import Fraction
from itertools import product
from math import comb, pi
import numpy as np

rng = np.random.default_rng(1056167)
maximum = {}
counts = {}


def confirm(key, a, b, tol=3e-11):
    size = max(float(np.max(np.abs(b))), float(np.max(np.abs(a))), 1.)
    diff = float(np.max(np.abs(np.asarray(a) - b))) / size
    assert np.isfinite(diff) and diff < tol, (key, diff, tol)
    maximum[key] = max(maximum.get(key, 0), diff)
    counts[key] = counts.get(key, 0) + 1


def mul(x, y):
    a, b, c, d = x[..., 0:1], x[..., 1:], y[..., 0:1], y[..., 1:]
    return np.concatenate((a*c-(b*d).sum(-1, keepdims=True),
                           a*d+b*c+np.cross(b, d)), axis=-1)


def vec(x):
    return np.concatenate((np.zeros_like(x[..., :1]), x), -1)


def inv(x):
    return x * np.array([1., -1., -1., -1.])


def adj(g, x):
    return mul(mul(g, vec(x)), inv(g))[..., 1:]


def unit(q):
    return q / np.linalg.norm(q, axis=-1, keepdims=True)


def exp(v):
    r = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate((np.cos(r), np.sinc(r/pi)*v), -1)


def bracket(a, b):
    return 2*np.cross(a, b)


def dot(a, b):
    return float(np.vdot(a, b).real)


def shift(a, i, n=1):
    return np.roll(a, -n, axis=i)


def tr(u, i, x, back=False):
    q = u[..., i, :]
    if back:
        return shift(adj(inv(q), x), i, -1)
    return adj(q, shift(x, i))


def df(u, i, x, back=False):
    return tr(u, i, x, back)-x


def d0(u, v):
    return np.stack([-df(u, i, v) for i in range(4)], -2)


def d0star(u, v):
    return -sum(df(u, i, v[..., i, :], True) for i in range(4))


def lap(u, v):
    return np.stack([sum(df(u, i, df(u, i, v[..., j, :]), True)
                         for i in range(4)) for j in range(4)], -2)


def mapped(u, g):
    return np.stack([mul(mul(g, u[..., i, :]), inv(shift(g, i))) for i in range(4)], -2)


def force(u, vel=None, weights=None):
    # Four forward cyclic words as seen at positive edge starts. For a negative
    # occurrence differentiate the inverse cyclic word from the same vertex.
    g = np.zeros(u.shape[:-1]+(3,))
    h = g.copy()
    if vel is not None:
        du = mul(vec(vel), u)
    for i in range(4):
        for j in range(i+1, 4):
            def plaquette(w):
                return [w[..., i, :], shift(w[..., j, :], i),
                        inv(shift(w[..., i, :], j)), inv(w[..., j, :])]
            p = plaquette(u)
            dp = plaquette(du) if vel is not None else None
            for k, (direction, offset) in enumerate(((i, None), (j, i), (i, j), (j, None))):
                def cycle(a):
                    if k < 2:
                        return a[k:]+a[:k]
                    return [inv(a[(k-l) % 4]) for l in range(4)]
                q = cycle(p)
                if dp is not None:
                    dq = cycle(dp)
                    dval = dq[0]
                val = q[0]
                for l in range(1, 4):
                    if dp is not None:
                        dval = mul(dval, q[l])+mul(val, dq[l])
                    val = mul(val, q[l])
                def column(w):
                    res = w[..., 1:]
                    if weights is not None:
                        res = res*weights[i,j][..., None]
                    return res if offset is None else shift(res, offset, -1)
                g[..., direction, :] += column(val)
                if dp is not None:
                    h[..., direction, :] += column(dval)
    return g if vel is None else h-.5*bracket(vel, g)


def C(u, x):
    return force(u, x)+d0(u, d0star(u, x))


def J(u, v, w):
    return -.5*np.stack([bracket(v[..., i, :], w+tr(u, i, w)) for i in range(4)], -2)


def Jstar(u, v, z):
    a = .5*bracket(v, z)
    return sum(a[..., i, :]+tr(u, i, a[..., i, :], True) for i in range(4))


def dotB(u, v, z):
    # Independent covariant difference, parallel input and output.
    eps = 3e-5/max(1., float(np.max(np.abs(z))))
    def direction(t):
        half = exp(.5*t*z)
        return adj(inv(half), force(mul(exp(t*z), u), adj(half, v)))
    return (direction(eps)-direction(-eps))/(2*eps)


def V(u, v, z):
    return (J(u, v, d0star(u, z))-d0(u, Jstar(u, v, z))+dotB(u, v, z))/2


def M(u, v):
    return C(u, C(u, v))-V(u, v, force(u))


def operator_checks():
    for length, scale in ((3, 0.), (4, .14), (3, .9)):
        dims = (length,)*4
        f = dims+(4, 3)
        v, z, h = rng.normal(size=(3,)+f)
        u = exp(scale*v)
        x = rng.normal(size=dims+(3,))
        weights = {(i,j): rng.normal(size=dims) for i in range(4) for j in range(i+1, 4)}
        a = force(u, weights=weights)
        def H(z):
            return force(u, z, weights)
        def B(z):
            return force(u, z)
        confirm('Gauss', d0star(u, a), 0)
        confirm('sym', dot(h, H(z)), dot(z, H(h)))
        confirm('Gauss derivative', H(d0(u, x)), J(u, a, x))
        confirm('N transpose', dot(J(u, v, x), h), dot(x, Jstar(u, v, h)))
        confirm('C on horizontal', C(u, a), B(a))
        confirm('TA14 adjoint', d0star(u, H(z)), Jstar(u, a, z))
        if scale == 0:
            confirm('flat C', C(u, v), lap(u, v))
        eps = 1.e-5
        def deriv(fn, z=z):
            def step(t):
                return adj(exp(-.5*t*z), fn(mul(exp(t*z), u)))
            return (step(eps)-step(-eps))/(2*eps)
        confirm('Hessian', deriv(lambda w: force(w, weights=weights)), H(z), 4e-8)
        Ua = lambda w: C(w, force(w, weights=weights))
        Zz = C(u, H(z))+V(u, a, z)-J(u, a, d0star(u, z))
        confirm('TC5', deriv(Ua), Zz+V(u, a, z), 1e-7)
        if scale:
            g = unit(rng.normal(size=dims+(4,)))
            rotated = mapped(u, g)
            confirm('adjoint force', force(rotated), adj(g[..., None, :], force(u)))
            confirm('adjoint M', M(rotated, adj(g[..., None, :], v)), adj(g[..., None, :], M(u, v)), 2e-7)
            # Point-gauge equivariance of a finite local differential operator.
            gauge = exp(eps*x)
            ag = force(mapped(u, gauge), weights=weights)
            val = (M(mapped(u, gauge), ag)-M(u, a))/eps
            val -= .5*bracket(d0(u, x), M(u, a))
            confirm('TC8 vertical', val, J(u, M(u, a), x), 9e-5)
        H0 = H(z)
        def dotA(w):
            return lap(w, force(w, weights=weights))
        expression = lap(u, H0)-.5*lap(u, bracket(a,z))-.5*bracket(z,lap(u,a))
        for i in range(4):
            for j in range(4):
                b = a[..., j, :]
                # derivative of A_i=2I-T_i-T_i^*
                expression[..., j, :] += -bracket(z[..., i, :], tr(u,i,b))+tr(u,i,bracket(z[..., i, :], b),True)
        confirm('moving A', deriv(dotA), expression, 3e-7)
        for b in (a,v):
            lhs = rhs = 0.
            for c in range(4):
                f0 = b[..., c, :]
                def D(i, w, star=False):
                    return df(u, i, w, star)
                for i, j in product(range(4), repeat=2):
                    di, dj = D(i, f0), D(j, f0)
                    dij, dji = D(i, dj), D(j, di)
                    lhs += dot(dij,dij)
                    rhs += dot(dij, dij-dji)+dot(dj,D(i,D(j,di),True)-D(j,D(i,di,True)))
            value = lap(u,b)
            confirm('TA11', lhs, dot(value,value)+rhs)
    print('right moving frames, random weights, finite four-tori and noncommuting shifts OK')

def skew(v):
    x, y, z = v
    return 2*np.array([[0,-z,y], [z,0,-x], [-y,x,0]])


def symbols(theta, colors):
    si = 2*np.sin(theta/2)
    ai = np.cos(theta/2)
    r = np.dot(si, si)
    t = -1j*ai[:,None,None]*colors
    w = np.einsum('i,ijk->jk',si,t)
    K = np.kron(r*np.eye(4)-np.outer(si,si), np.eye(3))
    N = np.vstack([np.hstack([t[i]*si[j] for j in range(4)]) for i in range(4)])
    h = np.kron(np.eye(4),w)
    dK = 2*h-N-N.T.conj()
    V = h-N.T.conj()
    blocks = np.vstack([np.hstack([colors[i]*int(i==j) for j in range(4)]) for i in range(4)])
    W = -V-.5*blocks@K
    H = (N+N.T.conj()-h)/r
    return si, ai, r, K, N, dK, V, W, H


def symbol_checks():
    theta_bank = rng.uniform(-pi,pi,(320,4))
    drop_phase, drop_commutator = 0, 0
    for theta in theta_bank:
        colors = np.asarray([skew(x) for x in rng.normal(size=(4,3))])
        si, ai, r, K, N, dK, V0, W, H = symbols(theta, colors)
        along = np.kron(si[:,None],np.eye(3))
        t = -1j*ai[:,None,None]*colors
        w = np.einsum('i,ijk->jk',si,t)
        confirm('TI3', r*H+H@K, N.T.conj()-dK)
        confirm('Ward Fourier', H@along, np.vstack(t))
        confirm('B H + H B', K@H+H@K, -dK)
        confirm('TC3', V0@K, r*V0)
        confirm('TC5 flat', K@H+dK, V0)
        confirm('TA18 transversality', W@along, np.zeros((12,3)))
        c = sum(dot(b,b)*(a*a+(r-s*s)*.25) for b,a,s in zip(colors,ai,si))+2*dot(w,w)/r
        confirm('TA20', dot(W,W)/r, c)
        z = rng.normal(size=12)+1j*rng.normal(size=12)
        y = (H@z).reshape(4,3)
        z = z.reshape(4,3)
        G, bad = np.zeros_like(y), np.zeros_like(y)
        for i,j in product(range(4),repeat=2):
            yz = 1j*si[i]*y[j]
            correct = np.exp(-.5j*theta[j])*colors[j]@z[i]
            corner = .5j*si[i]*colors[j]@z[j]
            G[j] += -1j*si[i]*(yz-correct-corner)
            bad[j] += -1j*si[i]*(yz-ai[j]*colors[j]@z[i]-corner)
        confirm('TA18 phases', G.flatten(), W@z.flatten())
        drop_phase += int(np.max(np.abs(G-bad))>1e-4)
        drop_commutator += int(np.max(np.abs(K@H-N.T.conj()))>1e-4)
    assert drop_phase == drop_commutator == len(theta_bank)
    print('frequency-wise equations and failed omitted-phase or third-derivative tests:',drop_phase, drop_commutator)


def flat_check():
    # Check the symbol for dotB and V independently via actual Wilson derivatives.
    L = 4
    shape = (L,)*4
    u = exp(np.zeros(shape+(4,3)))
    v = rng.normal(size=(4,3))
    constant = np.broadcast_to(v,shape+(4,3))
    colors = np.asarray([skew(x) for x in v])
    seed = rng.normal(size=constant.shape)
    source = seed-np.mean(seed,axis=(0,1,2,3))
    hat = np.fft.fftn(source,axes=(0,1,2,3))
    sy = np.zeros_like(hat)
    sv = np.zeros_like(hat)
    for t in product(range(L),repeat=4):
        if not any(t):
            continue
        theta = 2*pi*np.array(t)/L
        _,_,_,_,_,dK,V0,_,_ = symbols(theta,colors)
        phases = np.exp(1j*.5*theta)[:,None]
        inp = (phases.conj()*hat[t]).ravel()
        sy[t] = phases*(dK@inp).reshape(4,3)
        sv[t] = phases*(V0@inp).reshape(4,3)
    for name, sym, val in [('flat third Hessian', sy, dotB(u,constant,source)),('flat corrector', sv, V(u,constant,source))]:
        rec = np.fft.ifftn(sym,axes=(0,1,2,3))
        confirm(name, rec, val, 1e-8)


def scalars():
    # Independent exact torus quadrature for TC14 via a Laurent polynomial.
    z = (0,0,0,0)
    def product_table(p,q):
        terms = {}
        for u,a in p.items():
            for v,b in q.items():
                i = tuple(x+y for x,y in zip(u,v))
                terms[i] = terms.get(i,0)+a*b
        return terms
    r = {z:8}
    for i in range(4):
        for direction in (1,-1):
            r[tuple(direction*int(i==j) for j in range(4))]=-1
    a2 = {z:Fraction(1,2), (1,0,0,0):Fraction(1,4), (-1,0,0,0):Fraction(1,4)}
    sin2 = {z:Fraction(1,2), (2,0,0,0):-Fraction(1,4), (-2,0,0,0):-Fraction(1,4)}
    r2 = product_table(r,r)
    assert r2[z] == 72
    assert product_table(r2,a2)[z] == 28
    assert product_table(r,sin2)[z] == 4
    assert 8*(28+2*4) == 288
    tr = 12*product_table(r2,r2)[z]
    tr6 = 12*product_table(product_table(r2,r2),r2)[z]
    print('12 int r^6 =',tr6)
    # Exact random walk interval for int sin^2(theta_1)/r. Residual
    # <= int (1-r/16)^m since sin^2(theta_1) <= r. Symmetry saves 4.
    m=80
    # coefficients of exp(8t) [z^0] exp(t*(z+z^-1))^4, times m!
    def expmul(a,b):
        return [sum(comb(i,j)*a[j]*b[i-j] for j in range(i+1)) for i in range(m+1)]
    walk = [comb(i,i//2) if i%2==0 else 0 for i in range(m+1)]
    value = [comb(i,i//2)-comb(i,i//2+1) if i%2==0 else 0 for i in range(m+1)]
    p = [8**j for j in range(m+1)]
    for _ in range(3):
        p = expmul(p,walk)
    a, b = expmul(p,walk), expmul(p,value)
    assert a[:3] == [1,8,72] and b[:3] == [1,8,71]
    lo = 16+sum(Fraction(b[j],2*16**j) for j in range(m))
    hi = lo+4*Fraction(a[m],16**m)
    assert 16 < lo <= hi < 20
    print('exact Laurent TC14 = 288; 12 int r^4 =',tr,'; outward TA15 at m=80:',lo*10**7//1, -((-hi)*10**7//1), 'in units of 1e-7')
    for n in range(1,2501):
        # Power constants in TC12-13 and TC8.  beta=n^60, h=n^-1
        h=Fraction(1,n)
        # |E| <= beta^-1/4.  h^15 * h^5 = h^20 = beta^-1/3.
        assert h**24<=h**20 and h**15*h**5==h**20
        assert h**10*h**2==h**12 and h**30<=h**20
    print('finite scalar powers:',n)


def cubic_localization():
    # Test the polynomial substitutions TC19-20 on noncommuting
    # diagonal perturbations of a cycle Laplacian. No field-law input.
    for dim in (11,29,43,61):
        eye = np.eye(dim)
        A = 2*eye - np.roll(eye,1,axis=0) - np.roll(eye,-1,axis=0)
        for j in range(45):
            sigma = 2.**(-1-j/6)
            bad = rng.random(dim) + .55
            bad[:10] = 0.
            C = A - np.diag(bad)
            barC = C + np.diag(np.maximum(0,bad-sigma))
            assert np.linalg.norm(C @ barC - barC @ C) > 1e-8
            Z = np.zeros((dim,3))
            Z[3:7] = rng.normal(size=(4,3))
            val,U=np.linalg.eigh(barC)
            assert min(val) >= -sigma-1e-12
            x = y = Z
            for k in range(3):
                x, y = C @ x, barC @ y
                confirm('TC19',x,y)
            norm2 = np.sum(abs(val[:,None])**3*(U.T @ Z)**2)
            assert np.sum(Z*x)+2*sigma**3*np.sum(Z**2)+1e-10 >= norm2
            assert np.linalg.norm(C@C@Z)**2 <= 4*norm2+1e-10
            confirm('TC20', np.sum(Z*x), np.sum(val[:,None]**3*(U.T@Z)**2))
    print('cubic localization: 180 noncommuting pairs')


def main():
    operator_checks()
    flat_check()
    symbol_checks()
    scalars()
    cubic_localization()
    print('residual checks:',sum(counts.values()),'classes:',len(counts))
    print('relative residual < 1e-4, derivative-free < 3e-11')
    print('OK')


if __name__ == '__main__':
    main()
