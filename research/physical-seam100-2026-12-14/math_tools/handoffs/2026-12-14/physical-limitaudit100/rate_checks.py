"""Local algebra and numerical controls for RATE, RATEUP, RATEDOWN and ENDS."""
from itertools import product
from math import pi, log
import numpy as np
from scipy.integrate import quad
from scipy.special import i0e


def check_spectrum(c, facesizes, cov, q, close):
    """Compare free Hodge eigenvalues with the actual curl and boundary Hessian."""
    ci = c[facesizes == 4]
    matrix = ci.T @ ci
    numerical = np.linalg.eigvalsh(matrix)
    spectrum = []
    for k in product(range(q), repeat=4):
        lam = sum(2 - 2*np.cos(pi*j/q) for j in k)
        spectrum.extend([lam]*max(0, np.count_nonzero(k)-1))
    exact = np.sort(spectrum)
    positive = numerical[numerical > 1e-9]
    close(positive, exact)
    h, vecs = np.linalg.eigh(matrix)
    u = vecs[:, h > 1e-9]
    free = (u / exact) @ u.T
    assert np.linalg.eigvalsh(free - cov).min() > -3e-10
    # The two nonzero colour eigenvalues in SU(2) both equal four.
    t = .125
    free_log = np.log1p(8*t/exact).sum() / q**4
    close(np.linalg.slogdet(np.eye(len(cov)) + 8*t*free)[1]/q**4, free_log)
    clamped_log = np.linalg.slogdet(np.eye(len(cov)) + 8*t*cov)[1] / q**4
    assert 0 < clamped_log < free_log
    return dict(free_energy_density=round(8*free.trace()/q**4, 11),
                free_tilt=round(free_log, 11), conditional_tilt=round(clamped_log, 11))


def proper_rotation(rng):
    u, _ = np.linalg.qr(rng.normal(size=(3,3)))
    if np.linalg.det(u) < 0:
        u[:, 0] *= -1
    return u


def forest_order(close):
    """Noncommuting three-generation example of the gauge order in D6."""
    rng = np.random.default_rng(242)
    mismatch = 0.
    count = 0
    parent_end = None
    for level in range(12):
        root = np.eye(3) if parent_end is None else parent_end
        marks = [proper_rotation(rng) for _ in range(4)]
        residual = [np.eye(3)] + [proper_rotation(rng) for _ in range(3)]
        g = [l @ root @ h for l, h in zip(marks, residual)]
        if level:
            close(g[0], marks[0] @ parent_end)
        for x,y in [(0,1), (1,2), (0,3), (2,3), (1,3)]:
            unrotated = np.eye(3) if x*y == 0 else proper_rotation(rng)
            yedge = root.T @ unrotated @ root
            representative = residual[x].T @ yedge @ residual[y]
            lhs = g[x] @ representative @ g[y].T
            rhs = marks[x] @ unrotated @ marks[y].T
            close(lhs, rhs)
            # Reversing the root order breaks conjugation for a genuine nonabelian group.
            wrong = g[x] @ (residual[x].T @ unrotated @ residual[y]) @ g[y].T
            mismatch = max(mismatch, np.linalg.norm(wrong-rhs))
            count += 1
        parent_end = marks[3].T @ g[3]
    assert mismatch > 2.
    return dict(edges_in_nonabelian_test=count, reversed_order_error=round(mismatch, 10))


def interface_counts():
    """Check all D5 face incidences and the tree/non-tree pivot counts."""
    counts = []
    for shape, q in [((2,2,2,2),2), ((2,3,2,1),3), ((4,1,2,3),2)]:
        width = 4
        cubes = list(product(*(range(k) for k in shape)))
        n = len(cubes)
        def shift(x, i, k=1):
            return tuple(v+(k if j==i else 0) for j,v in enumerate(x))

        def edgekey(x, i):
            return (tuple(v//q for v in x), i)
        pairs = {(x,i) for x in cubes for i in range(width) if x[i]+1 < shape[i]}
        tree = {(shift(y, j, -1), j) for y in cubes if any(y)
                for j in [max(i for i in range(width) if y[i])]}
        assert tree <= pairs and len(tree) == n - 1
        two = set()
        four = set()
        def checked_face(base, a, b, expected):
            indices = [(base, a), (shift(base,a),b), (shift(base,b),a), (base,b)]
            crossing = [(x,i) for x,i in indices if x[i] % q == q-1]
            assert len(crossing) == expected and all(edgekey(*e) in pairs for e in crossing)
            return [edgekey(*e) for e in crossing]
        for x,i in pairs:
            for offset in product(*(range(1) if j==i else range(q) for j in range(4))):
                if not any(offset):
                    continue
                j = max(k for k in range(width) if offset[k])
                top = tuple(q*x[k]+(q-1 if k==i else offset[k]) for k in range(4))
                base = shift(top,j,-1)
                assert checked_face(base,i,j,2) == [(x,i), (x,i)]
                two.add((base, min(i,j), max(i,j)))
        for x,i in pairs-tree:
            j = max(k for k in range(width) if x[k])
            y = shift(x,j,-1)
            base = tuple(q*y[k]+(q-1 if k in (i,j) else 0) for k in range(width))
            keys = checked_face(base,i,j,4)
            assert keys[2] == (x,i) and keys[1] in tree and keys[3] in tree
            assert keys[0] == (y,i) and sum(y)<sum(x)
            four.add((base, min(i,j), max(i,j)))
        m = q**3 * len(pairs)
        assert not two & four and len(two)+len(four) == m-n+1
        counts.append([n,m,len(two),len(four)])
    return counts


def tilt_asymptotic(close):
    """Two Laplace formulae for B(t) and its small-t logarithmic loss."""
    def factor(u):
        return i0e(2*u)**4

    def B(t):
        return quad(lambda u: 3*(-np.expm1(-8*t*u))*factor(u)/u, 0, np.inf,
                    epsabs=1e-13, epsrel=2e-12)[0]

    def deriv(t):
        # t B'(t) uses the same lattice heat integral with an extra mass.
        return quad(lambda u: 24*np.exp(-8*t*u)*factor(u), 0, np.inf,
                    epsabs=1e-13, epsrel=2e-12)[0]

    t = .125
    step = 1.e-5
    close((B(t+step)-B(t-step))/(2*step),deriv(t),5.e-9)
    assert 0. < t*deriv(t) < B(t) < t*deriv(0)
    target = 6/pi**2
    def loss(t):
        # Integrate in log heat time to resolve the moving crossover without subtracting m t.
        def integrand(v):
            u = np.exp(v)
            s = 8*t*u
            diff = s+np.expm1(-s) if s>1.e-4 else s*s*(.5-s/6+s*s/24)
            return 3*factor(u)*diff/(t*t)
        return quad(integrand,-40,90,points=[0.,-log(t)],epsabs=1.e-10)[0]/log(1/t)
    observed = [loss(10.**(-k)) for k in (4, 8, 16, 24)]
    assert abs(observed[-1]-target) < abs(observed[0]-target)
    assert abs(observed[-1]-target) < .05
    return dict(tilt=round(B(t), 12), derivative=round(deriv(t),12),
                log_coefficient=round(target,12),
                numerical_log_ratios=[round(x,10) for x in observed])


def run(close):
    return dict(forest=forest_order(close), interface_counts=interface_counts(),
                bulk=tilt_asymptotic(close))
