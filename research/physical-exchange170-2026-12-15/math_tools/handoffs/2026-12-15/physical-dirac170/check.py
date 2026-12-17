"""Deterministic finite algebra and Wilson patch checks for DK1–105.

No production samples, no network, no output files. Numerical diagnostics
exercise finite identities and do not certify the analytic estimates.
"""
import argparse
from itertools import combinations, product
from math import asinh, erf, exp, log, pi, sin, sqrt, tanh
import os
from pathlib import Path
import subprocess

os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261217170)
WORST = {}


def near(name, actual, expected, tol=4e-10):
    a, b = np.asarray(actual), np.asarray(expected)
    err = np.max(np.abs(a-b))/max(1., float(np.max(np.abs(b))))
    if not err <= tol:
        raise AssertionError((name, err, a, b))
    WORST[name] = max(WORST.get(name, 0.), float(err))


def orth(n):
    return np.linalg.qr(RNG.normal(size=(n, n)))[0]


def brackets():
    e = np.eye(3)
    skew = [np.cross(a, e).T for a in e]
    for j in range(60):
        c = 0. if j % 4 == 0 else RNG.uniform(-1., 1.)
        B = orth(3) @ np.diag([1., 1., c]) @ orth(3)
        C = np.stack([-A @ B @ D for A in skew for D in skew])
        near("DK6 determinant", abs(np.linalg.det(C.reshape(9, 9))), 2*abs(c)**3)
        if not c:
            assert np.linalg.matrix_rank(C.reshape(9, 9)) == 6
        x, y = RNG.normal(size=(2, 3))
        for k, (A, D) in enumerate(product(skew, repeat=2)):
            lhs = np.r_[-A @ B @ D @ y, D @ B.T @ A @ x]
            near("DK6 cross sign", lhs, np.r_[C[k] @ y, -C[k].T @ x])
        coeff = np.array([B[i, l]*e[k]-B[i, k]*e[l]
                          for i in range(3) for k, l in combinations(range(3), 2)])
        gram = coeff.T @ coeff
        near("DK5 propagation", gram, np.trace(B.T@B)*e - B.T@B)
        assert np.linalg.eigvalsh(gram)[0] >= 1-2e-12
    print("DK5–6  60 mixed blocks including 15 singular seeds")


def dual():
    # The field-space operator is diagonalized. D has a common component
    # in ker(A) on every site. Its other rows obey DK9 by construction.
    n, v = 10, 5
    A = np.r_[0., 0., np.geomspace(.001, 3., n-2)]
    lap = 2*np.eye(v)-np.roll(np.eye(v), 1, 1)-np.roll(np.eye(v), -1, 1)
    D = np.sqrt(A[:, None])*RNG.normal(size=(n, v))
    D[:2] = RNG.normal(size=(2, 1))
    D /= 4*np.linalg.norm(D)
    assert np.linalg.eigvalsh(np.diag(A)-D@lap@D.T)[0] > -1e-12
    q = RNG.normal(size=(n, v))
    sym = RNG.normal(size=(v, v))
    u = q + D@(sym+sym.T)
    R = q@D.T-D@q.T
    near("DK11 symmetric freedom", R, u@D.T-D@u.T)
    for m in (1, 71, 200000):
        den = A[:, None]+A[None, :]+1/m
        cost = np.sum(R**2/den)
        direct = 0.
        for x, y in product(range(v), repeat=2):
            direct += 2*np.sum((np.outer(q[:, x]*q[:, y], D[:, x]*D[:, y])
                                -np.outer(q[:, x]*D[:, y], D[:, x]*q[:, y]))/den)
        near("DK14 tensor integral", cost, direct)
        joint = sum(x @ np.linalg.solve(lap+(a+1/m)*np.eye(v), x)
                    for a, x in zip(A, q))
        old = sum(x @ np.linalg.solve(lap+np.eye(v)/m, x) for x in q)
        assert cost <= 4*joint <= 4*old

    # DK16–18. A finite path Laplacian with noncommuting conditional bins.
    n = 12
    grad = np.diff(np.eye(n), axis=0)*RNG.uniform(.5, 1.5, size=(n-1, 1))
    H = grad.T@grad
    h = np.eye(4)[np.arange(n) % 4]
    Y = np.eye(3)[np.arange(n)//4]
    for m in (1, 40, 10000):
        S = np.linalg.inv(np.eye(n)+m*H)
        R = np.eye(n)-S
        b = np.linalg.lstsq(Y[:, :-1].T@R@Y[:, :-1], Y[:, :-1].T@R@h, rcond=None)[0]
        r = h-Y[:, :-1]@b
        W = sqrt(m)*grad@S@r
        Q = np.sum(r*(R@r))
        near("DK17 optimality", Y.T@R@r, 0., 2e-9)
        near("DK17 pairing", np.sum(h*(R@r)), Q)
        near("DK17 split", np.sum(W**2)+m*np.sum((grad.T@W)**2), Q)
        assert Q <= np.sum(h*(R@h))+1e-10
    print("DK11–18  tensor contraction, kernel and energy regression")


def radial():
    # Lattice quadrature in z. Conditioning on exact sums uses convolution.
    h = 1/48
    masses = [.03, .09, .12, .31, .45]
    laws = []
    for a in (1/16, .5, 1., 4., 10.):
        z = h*(np.arange(round(2*a/h))+.5)
        p = np.exp(-z)*np.sqrt(z*(2*a-z))
        p /= p.sum()
        laws.append((p, z))
    lo = 1.
    for t in range(8):
        readings = []
        for i, (p, z) in enumerate(laws):
            options = [z, z*z, np.sin(5*z), np.where(z > 3, 1., 0.),
                       (-1.)**i*z, np.cos(z), np.sqrt(z), RNG.normal(size=len(z))]
            readings.append(options[t]-p@options[t])
        var = sum(w*(p@(f*f)) for (p, _), f, w in zip(laws, readings, masses))
        loss = 2*var
        for i, j in product(range(len(laws)), repeat=2):
            p, q = laws[i][0], laws[j][0]
            num = np.convolve(p*readings[i], q)-np.convolve(p, q*readings[j])
            loss -= masses[i]*masses[j]*np.sum(num*num/np.convolve(p, q))
        lo = min(lo, loss/(2*var))
        for l in (1, 3, 14, 48):
            w = mean = second = 0.
            pieces = []
            for mass, (p, _), F in zip(masses, laws, readings):
                r = mass*np.minimum(p[l:], p[:-l])
                d = F[l:]-F[:-l]
                w += r.sum()
                mean += r@d
                second += r@(d*d)
                pieces.append((r, d))
            # Direct enumeration on small differences, plus-sign check.
            if t in (0, 4) and l == 14:
                direct = sum(np.sum(np.outer(p, q)*(x[:, None]+y[None, :])**2)
                             for p, x in pieces for q, y in pieces)
                near("DK30 positive cross", direct, 2*w*second+2*mean**2)
            assert 2*w*second+2*mean**2 <= 4*loss+1e-10
    assert .1 < lo <= 1.
    print("DK29–32  signed radial quadratures, least observed loss fraction %.5f" % lo)


def projection():
    # Conditional two-coordinate ANOVA and exact pair-sum retention.
    states = np.array(list(product(range(2), range(3), range(3))))
    weights = RNG.uniform(.5, 2., size=(2, 2, 3))
    weights /= weights.sum(axis=2, keepdims=True)
    p = np.array([weights[i, 0, x]*weights[i, 1, y]/2 for i, x, y in states])
    h = RNG.normal(size=len(p))
    def project(prob, key):
        eq = np.all(key[:, None] == key[None, :], axis=2)
        return eq*prob[None, :]/(eq@prob)[:, None]
    I = np.eye(len(p))
    a = project(p, states[:, [0, 1]])
    b = project(p, states[:, [0, 2]])
    parts = np.array([u@v@h for u, v in product((a, I-a), (b, I-b))])
    near("DK33 decomposition", parts.sum(axis=0), h)
    i, j = np.indices((len(p), len(p))).reshape(2, -1)
    pp = p[i]*p[j]
    key = np.c_[states[i, 0], states[j, 0], states[i, 1:]+states[j, 1:]]
    P = project(pp, key)
    u = parts[:, i]-parts[:, j]
    loss = u-u@P.T
    G = (loss*pp)@loss.T
    near("DK33 orthogonal subsets", G, np.diag(G.diagonal()))
    assert np.min(G.diagonal()[1:]) > .05
    for m in (1, 100, 13000):
        A = orth(12)
        H = (A*np.geomspace(1e-5, 1., 12)) @ A.T
        B = H[4:, :4]
        D = H[:4, :4]-B.T@np.linalg.solve(H[4:, 4:]+np.eye(8)/m, B)
        true = np.eye(4)-np.linalg.inv(np.eye(12)+m*H)[:4, :4]
        near("DK36 Schur complement", true, np.eye(4)-np.linalg.inv(np.eye(4)+m*D))
    for n in (10, 100, 1000):
        x = 1/n
        v = np.sqrt([x, 1-x])
        H = x**3*np.eye(2)+(1-x**3)*np.outer(v, v)
        actual = 1-np.linalg.matrix_power(np.eye(2)-H, n)[0, 0]
        near("DK37 two clocks", actual, x+(1-x)*(1-(1-x**3)**n))
        assert 1-(1-H[0, 0])**n > .6 and actual < 2*x
    print("DK33–37  entire-color projection and noncommuting Schur correction")


def mul(a, b):
    s = a[..., :1]*b[..., :1]-np.sum(a[..., 1:]*b[..., 1:], axis=-1, keepdims=True)
    v = a[..., :1]*b[..., 1:]+a[..., 1:]*b[..., :1]+np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate([s, v], axis=-1)


def inv(a):
    return a*np.array([1., -1., -1., -1.])


def quat(v):
    a = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(a), np.sinc(a/pi)*v], axis=-1)


def rotate(q, v):
    b = 2*np.cross(q[..., 1:], v)
    return v+q[..., :1]*b+np.cross(q[..., 1:], b)


def shift(a, i):
    return np.roll(a, -1, axis=i)


def action_difference(U, W):
    # Subtract per plaquette, before summing the unchanged bulk.
    s = 0.
    for i, j in combinations(range(4), 2):
        p = mul(U[i], shift(U[j], i))-mul(U[j], shift(U[i], j))
        q = mul(W[i], shift(W[j], i))-mul(W[j], shift(W[i], j))
        s += .5*np.sum((p+q)*(p-q))
    return s


def six(U, i):
    s = np.zeros_like(U[i])
    for j in range(4):
        if i != j:
            s += mul(mul(U[j], shift(U[i], j)), inv(shift(U[j], i)))
            s += np.roll(mul(mul(inv(U[j]), U[i]), shift(U[j], i)), 1, axis=j)
    return s


def flat(w):
    out = np.zeros_like(w)
    for i, j in combinations(range(4), 2):
        d = w[i]+shift(w[j], i)-shift(w[i], j)-w[j]
        out[i] += d-np.roll(d, 1, axis=j)
        out[j] += np.roll(d, 1, axis=i)-d
    return out


def tree(U):
    # Paths first use axis 1, then 2, 3, 0. All start at the origin.
    n = U.shape[1]
    path = np.zeros_like(U[0])
    path[..., 0] = 1.
    filled = set()
    for i in (1, 2, 3, 0):
        for k in range(1, n):
            x = [slice(None) if a in filled else 0 for a in range(4)]
            x[i] = k-1
            prev = tuple(x)
            x[i] = k
            path[tuple(x)] = mul(path[prev], U[i][prev])
        filled.add(i)
    return path


def wilson():
    # Actual ordered SU(2) products on an 8^4 periodic grid.
    n, beta = 8, 13.
    t = sqrt(beta)
    shape = (n,)*4
    w = np.zeros((4,)+shape)
    w[(1,)+(slice(2, 6),)*4] = RNG.normal(size=(4,)*4)
    w /= sqrt(np.sum(flat(w)*w))
    flat_w = flat(w)
    near("DK43 curl normalization", np.sum(flat_w*w), 1.)
    def score(U, frozen=None):
        path = tree(U) if frozen is None else frozen
        g = t*mul(U[1], inv(six(U, 1)))[..., 1:]
        return (w[1][..., None]*rotate(path, g)).sum(axis=(0, 1, 2, 3))
    def moved(U, color, step):
        path = tree(U)
        v = w[1][..., None]*rotate(inv(path), color)
        W = U.copy()
        W[1] = mul(quat(step*v/t), U[1])
        near("DK44 independent tree", tree(W), path)
        return W
    def matrix(U):
        step = 2e-5
        return np.array([(score(moved(U, a, step))-score(moved(U, a, -step)))/(2*step)
                         for a in np.eye(3)])
    eye = quat(np.zeros((4,)+shape+(3,)))
    near("DK45 flat Hessian", matrix(eye), np.eye(3), 1e-9)
    tangent = RNG.normal(size=(4,)+shape+(3,))
    dx = 1.e-5
    ds = (score(quat(dx*tangent/t), tree(eye))-score(quat(-dx*tangent/t), tree(eye)))/(2*dx)
    near("DK45 all flat input edges", ds, np.sum(flat_w[..., None]*tangent, axis=(0,1,2,3,4)))
    U, W = (quat(.06*RNG.normal(size=(4,)+shape+(3,))) for _ in range(2))
    F, G = score(U), score(W)
    M, N = matrix(U), matrix(W)
    color = RNG.normal(size=3)
    dE = beta*action_difference(moved(U, color, dx), moved(U, color, -dx))/(2*dx)
    near("DK44 force sign", dE, F@color, 2e-7)
    gauge = quat(RNG.normal(size=shape+(3,)))
    T = np.stack([mul(mul(gauge, U[i]), inv(shift(gauge, i))) for i in range(4)])
    near("DK44 point gauge", score(T), rotate(gauge[(0,)*4], F))
    near("DK45 gauge trace", np.trace(M), np.trace(matrix(T)), 3e-8)
    # DK41: sum of the three same-link derivatives as computed from the staple.
    x = (2, 2, 2, 2)
    q, s = U[0][x], six(U, 0)[x]
    def force(v):
        return t*mul(mul(quat(v/t), q), inv(s))[1:]
    div = sum(a@(force(dx*a)-force(-dx*a))/(2*dx) for a in np.eye(3))
    near("DK41 factor three", div, 3*(q@s))
    # A single tree edge changes its descendants by a common rotation.
    X = U.copy()
    X[(1, 0, 2, 0, 0)] = quat(color)
    old, new = tree(U), tree(X)
    ratios = mul(new, inv(old))
    near("DK49 tree prefix", ratios[:, 3:], ratios[0, 3, 0, 0])
    near("DK49 earlier prefix", ratios[:, :3], np.array([1., 0., 0., 0.]))
    # DK50: cross-copy tangent and antisymmetric trace.
    f, g = F@F, G@G
    def both(step):
        return moved(U, g*F, step), moved(W, -f*G, step)
    plus, minus = both(dx), both(-dx)
    diff = lambda A, B: score(A)@score(A)-score(B)@score(B)
    near("DK50 tangent", beta*sum(action_difference(a, b) for a, b in zip(plus, minus))/(2*dx),
         0., 2.e-5)
    near("DK50 product derivative", (diff(*plus)-diff(*minus))/(2*dx),
         2*(g*(F@M@F)+f*(G@N@G)), 2e-7)
    def dual(a, b, C, D):
        return (a@a)*np.trace(D)-(b@b)*np.trace(C)
    near("DK50 exchange", dual(F, G, M, N), -dual(G, F, N, M))
    print("DK41–50  true Wilson 8^4 patch, gauge, flat derivative and shell tangency")

    # Move the center of the spatial test to slice zero at the tree root.
    w[1] = np.roll(w[1], -3, axis=0)
    def curl_on_slice(w):
        return {j: w[1, 0]-shift(w[1, 0], j-1) for j in (2, 3)}
    w /= sqrt(n*sum(np.sum(a*a) for a in curl_on_slice(w).values()))
    b = {j: n*a for j, a in curl_on_slice(w).items()}
    def slice_g(A):
        frame = tree(A)[0]
        result = np.zeros(3)
        for j, coeff in b.items():
            left = mul(A[1, 0], shift(A[j, 0], 0))
            right = mul(A[j, 0], shift(A[1, 0], j-1))
            flux = rotate(frame, mul(left, inv(right))[..., 1:])
            result += np.sum(coeff[..., None]*flux, axis=(0, 1, 2))
        return t*result
    S = slice_g(U)
    A = W.copy()
    A[1:, 0] = U[1:, 0]
    near("DK68 strict slice", slice_g(A), S)
    near("DK68 point gauge", slice_g(T), rotate(gauge[(0,)*4], S))
    N = [(slice_g(moved(eye, a, dx))-slice_g(moved(eye, a, -dx)))/(2*dx)
         for a in np.eye(3)]
    near("DK69 slice flat derivative", N, np.eye(3))
    J = np.zeros_like(w)
    for j, coeff in b.items():
        J[1, 0] += coeff-np.roll(coeff, 1, axis=j-1)
        J[j, 0] += np.roll(coeff, 1, axis=0)-coeff
    near("DK69 unit pairing", np.sum(w*J), 1.)
    near("DK73 divergence", sum(np.roll(J[i], 1, axis=i)-J[i] for i in range(4)), 0.)
    def lazy(A):
        return A/2+sum(np.roll(A, s, axis=i+1)
                       for i in range(4) for s in (-1, 1))/16
    pot, remainder = np.zeros_like(J), J.copy()
    for _ in range(91):
        pot += remainder/16
        remainder = lazy(remainder)
    near("DK74 exact heat remainder", flat(pot), J-remainder)
    assert np.sum(pot*flat(pot)) <= np.sum(pot*J)+1e-10
    near("DK75 flat compact identity", np.sum(J*tangent[..., 0]),
         np.sum(pot*flat(tangent[..., 0]))+np.sum(remainder*tangent[..., 0]))
    print("DK68–75  true spatial slice, time-edge independence and finite heat identity")
    # All 4*8^4 cubes on completely rough SU(2) fields, with exact signs.
    U = quat(RNG.normal(size=(4,)+shape+(3,)))
    faces = {(i, j): mul(mul(U[i], shift(U[j], i)), inv(mul(U[j], shift(U[i], j))))
             for i, j in combinations(range(4), 2)}
    def adj(i, j, k):
        return mul(mul(U[i], shift(faces[j, k], i)), inv(U[i]))
    for i, j, k in combinations(range(4), 3):
        left = mul(mul(faces[i, j], adj(j, i, k)), faces[j, k])
        right = mul(mul(adj(i, j, k), faces[i, k]), adj(k, i, j))
        near("DK92 nonabelian six-face identity", left, right)
    def exterior(A):
        p = len(next(iter(A)))
        return {I: sum((-1)**k*(shift(A[I[:k]+I[k+1:]], axis)-A[I[:k]+I[k+1:]])
                       for k, axis in enumerate(I)) for I in combinations(range(4), p+1)}
    def codifferential(A):
        p = len(next(iter(A)))
        out = {I: 0. for I in combinations(range(4), p-1)}
        for I, v in A.items():
            for k, axis in enumerate(I):
                out[I[:k]+I[k+1:]] += (-1)**k*(np.roll(v, 1, axis=axis)-v)
        return out
    b = {I: RNG.normal(size=shape) for I in faces}
    pot = {I: 0. for I in b}
    res = b.copy()
    for _ in range(9):
        for I in b:
            pot[I] += res[I]/16
            res[I] = lazy(res[I][None])[0]
    curl = exterior(codifferential(pot))
    closed = codifferential(exterior(pot))
    for I in b:
        near("DK93 two-form heat splitting", curl[I]+closed[I]+res[I], b[I])
    print("DK91–94  16384 nonabelian cubes and six-component heat splitting")


def overlap():
    # Third-order Gauss–Hermite rule for independent real standard normals.
    x = np.array([-sqrt(3.), 0., sqrt(3.)])
    p = np.array([1., 4., 1.])/6
    for a in np.linspace(-1., 1., 29):
        joint = np.outer(p, p)
        y = a*x[:, None]+sqrt(max(0., 1-a*a))*x[None, :]
        square = np.sum(joint*x[:, None]**2*y**2)
        two = 3*square + 6
        near("DK54 three colors", two, 9+6*a*a)
        near("DK54 two copies", 9*(2*two-18), 108*a*a)
    # For every axis ordering, verify the descendant crossing counts.
    for r in (4, 7):
        coords = list(product(range(r), repeat=4))
        for axis in range(4):
            for h in range(r-1):
                D = {x for x in coords if x[axis] > h and all(x[j] == 1 for j in range(axis))}
                boundary = sum(tuple(u+(i == j)*sign for j, u in enumerate(x)) not in D
                               for x in D for i in range(4) for sign in (-1, 1))
                assert boundary <= 8*r**3
    print("DK54–57  29 overlap angles, coefficient 108 and tree counts")


def phases():
    for k in (2, 17, 567):
        a, b = RNG.chisquare(3, (2, k))
        m, n = RNG.uniform(2., 4., size=(2, k))
        Z = (np.outer(a, n)-np.outer(m, b)).mean()
        near("DK65 two independent translations", Z,
             m.mean()*n.mean()*((a.mean()-m.mean())/m.mean()-(b.mean()-n.mean())/n.mean()))
        G = RNG.normal(size=(k, 3))*np.geomspace(.0001, 100., k)[:, None]
        psi = np.sqrt(1+(G*G).sum(axis=1))
        normal = G/psi[:, None]
        gram = np.einsum("ri,rj->rij", normal, normal)
        hessian = (np.eye(3)-gram)/psi[:, None, None]
        assert np.all(np.trace(hessian, axis1=1, axis2=2) >=
                      2*(1-(normal*normal).sum(axis=1))-1e-14)
        u, v = RNG.normal(size=(2, k))
        a = np.stack([np.cos(u), np.sin(u)])
        b = np.stack([np.cos(v), np.sin(v)])
        near("DK65 phase difference", ((a-b)**2).sum(axis=0), 2-2*np.cos(u-v))
        near("DK78 unit phase derivative", (-a[1])**2+a[0]**2, 1.)
    for a, b in RNG.uniform(-1, 1, (50, 2)):
        near("DK62 two overlap angles", 9*(9+6*a*a+9+6*b*b-18), 54*(a*a+b*b))
    print("DK62–78  two-position overlap, phase reduction and convex derivatives")


def hard_labels():
    # DK84. For F(x)=exp(-x^2/2), the primitive is a difference of
    # chi_3 CDFs with two scales. Check the signed radial equation.
    def density(x):
        return sqrt(2/pi)*x*x*exp(-x*x/2)
    def cdf(x):
        return erf(x/sqrt(2))-sqrt(2/pi)*x*exp(-x*x/2)
    def field(x):
        return (cdf(sqrt(2)*x)-cdf(x))/(sqrt(8)*density(x))
    for x in np.linspace(.15, 3., 37):
        h = 2.e-5
        d = (field(x+h)-field(x-h))/(2*h)
        near("DK84 radial sign", d+(2/x-x)*field(x), exp(-x*x/2)-1/sqrt(8), 2.e-9)
    # Exact integer subcells. Each prefix has 2*M last-coordinate cells.
    for M in list(range(2, 96))+[128, 177, 511, 667]:
        q = (M-1).bit_length()
        d = 2**(q-1)
        a = np.arange(2*d*M).reshape(d, 2*M)//(2*d)
        assert np.all(np.bincount(a.ravel()) == 2*d)
        assert np.all(np.count_nonzero(np.diff(a, axis=1), axis=1) <= 2)
        assert M <= 2*d and q**3 <= M*M*2
    # A swap of two different reports costs four in wedge coordinates.
    for M in range(2, 9):
        p = np.ones(M)/M
        states = list(product(range(M), repeat=2))
        table = np.zeros((len(states), M*(M-1)//2))
        for k, (i, j) in enumerate(combinations(range(M), 2)):
            table[M*i+j, k] = 1/sqrt(2*p[i]*p[j])
            table[M*j+i, k] = -table[M*i+j, k]
        near("DK87 hard Gram", table.T@table/M**2, np.eye(table.shape[1]))
        near("DK80 swap", table.reshape(M, M, -1).transpose(1, 0, 2).reshape(table.shape),
             -table)
    print("DK80–90  radial equation, hard columns, signed swap and 98 quantile alphabets")


def spatial_phase():
    # Finite weighted torus. Check the product derivative signs from DK101
    # and the uniform primitive bound for both single bins and unions.
    n = 140
    a = np.arange(n)/n
    rho = 1+.1*np.cos(2*pi*a[:, None])+.15*np.sin(2*pi*(a[:, None]-a[None, :]))
    forward = lambda X, axis: n*(np.roll(X, -1, axis=axis)-X)
    adjoint = lambda X, axis: n*(np.roll(X*rho, 1, axis=axis)-X*rho)/rho
    D = adjoint(np.ones_like(rho), 0)
    for M in (2, 4, 5, 7, 10, 14):
        for event in (a<1/M, (a*M)%1 < .08):
            p = np.mean(event)
            u = event-p
            G = np.r_[0., np.cumsum(u)[:-1]]/n
            assert np.max(abs(G)) <= 2*p
            near("DK101 phase primitive", forward(G, 0), u)
            ext = (a > .5)[None, :]
            near("DK101 exterior weight", np.sum(rho*u[:, None]*ext),
                 np.sum(rho*G[:, None]*ext*D))
            near("DK102 opposite adjoint", np.sum(rho*abs(D)*u[None, :]),
                 np.sum(rho*adjoint(abs(D), 1)*G[None, :]))
    print("DK97–105  shell-phase integration by parts, external events and cuts")


def controls():
    v, w = 1/tanh(pi/32), 1/tanh(3*pi/32)
    x = 4*v*w/(v+w)**2
    assert .759 < x < .760 and .437 < x**3 < .439
    for L in (128, 1024):
        for q in (1, 64):
            E = 2*L*asinh(sin(pi/(L*q)))
            assert abs(E-2*pi/q) <= 24/L**2
        for j in (1, L//4):
            k = 2*pi*j/L
            lam = 4*sin(k/2)**2
            u = np.sqrt(2/L)*np.stack([np.sin(k*np.arange(L)), np.cos(k*np.arange(L))])
            near("two real modes", u@u.T, np.eye(2))
            near("centered trace", lam*(u*u).sum(axis=0), np.full(L, 2*lam/L))
            if j == L//4:
                near("ultraviolet pair", 2*lam, 4.)
    L, beta = 1024, 16
    C = lambda t: (1-1/L**2)*exp(-t/beta)+exp(-t/L**2)/L**2
    assert log(C(0)/C(1)) > .0624 and log(C(512)/C(513)) < 1e-6
    assert 2-40/20 == 0 and 2**-20 < 1e-6
    K = lambda t: 1+3*exp(-t/2)
    assert K(1)*K(3) > K(2)**2
    print("physical controls  compact U(1), Maxwell, two modes, fake beta mass, matter, fixed Zc")


def lean():
    root = HERE.parents[3]/"VerifiedCore"
    libs = sorted((root/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("an existing read-only Mathlib cache is needed")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(str(p) for p in libs))
    subprocess.run(["elan", "run", "leanprover/lean4:v4.32.0", "lean", "-j2",
                    "-DwarningAsError=true", "Audit.lean"], cwd=HERE, env=env, check=True)
    print("Lean 4.32.0  finite algebra passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    options = parser.parse_args()
    if not __debug__:
        raise RuntimeError("run without -O")
    brackets()
    dual()
    radial()
    projection()
    wilson()
    overlap()
    phases()
    hard_labels()
    spatial_phase()
    controls()
    print("finite checks passed, maximum scaled residual %.3g (%s)" %
          (max(WORST.values()), max(WORST, key=WORST.get)))
    if options.lean:
        lean()
