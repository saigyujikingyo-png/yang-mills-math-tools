"""Deterministic affine, transverse, quadrature and shape checks."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from itertools import combinations, permutations, product
from math import fsum
import re
import numpy as np



SOURCE = {
    "YM/Lattice/Scale.lean":
        "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1",
    "YM/Wilson/Law.lean":
        "8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c",
    "YM/Gauge/MatrixGroup.lean":
        "6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8",
}
ROOT = Path(__file__).resolve().parent


def check_text(standalone):
    numbers = []
    targets = set()
    for name in sorted(ROOT.glob("*.md")):
        text = name.read_text()
        numbers += [int(s) for s in re.findall(r"\\tag\{([0-9]+)\}", text)]
        for lhs, rhs in ((r"\(", r"\)"), (r"\[", r"\]"), ("{", "}"),
                         (r"\begin{split}", r"\end{split}")):
            assert text.count(lhs) == text.count(rhs), (name, lhs, rhs)
        for ref in re.findall(r"\[[^\]\n]+\]\(([^()\n]+)\)", text):
            if ref.startswith(("https://", "http://")):
                continue
            if standalone and ref.startswith("../"):
                continue
            target = ROOT / ref.split("#")[0]
            assert target.is_file(), (name, target)
            targets.add(target)
    assert sorted(numbers) == list(range(1474, 1546)), sorted(numbers)
    print("equations", len(numbers), "local links", len(targets))


PI = np.pi
ANGLE = np.array([PI, PI, 0.0])
KERNEL = np.zeros((6, 6))
KERNEL[4, 5], KERNEL[5, 4] = -1, 1
A = np.array([np.diag(s) for s in ((-1, -1, 1, 1, 1, 1),
                                    (1, -1, -1, 1, 1, 1),
                                    (1, 1, 1, 1, 1, 1))], float)
ZETA = np.array([-1., -1., 1.])
PERM = np.eye(6)[[2, 3, 0, 1, 4, 5]]
NORM = np.diag([1, 1, 1, -1, -1, 1]) @ PERM


def transpose(x):
    return x.swapaxes(-1, -2)


def rotation(x):
    x = np.asarray(x)
    r = np.broadcast_to(np.eye(6), x.shape + (6, 6)).copy()
    r[..., 4, 4] = r[..., 5, 5] = np.cos(x)
    r[..., 4, 5], r[..., 5, 4] = -np.sin(x), np.sin(x)
    return r


def wedge(q):
    a, b = np.array(list(combinations(range(6), 2))).T
    return (q[..., a[:, None], a] * q[..., b[:, None], b]
            - q[..., a[:, None], b] * q[..., b[:, None], a])


def field(L, x):
    sites = np.indices(tuple(L)).reshape(3, -1).T
    forward = np.stack([np.ravel_multi_index(((sites + e) % L).T, L)
                        for e in np.eye(3, dtype=int)], axis=1)
    end = sites == L - 1
    y = rotation(x / L) @ np.where(end[..., None, None], A, np.eye(6))
    return sites, forward, end, y


def frequencies(L):
    return np.indices(tuple(L)).reshape(3, -1).T * (2*PI / L)


def omega(p):
    return 2*np.arcsinh(np.sqrt(np.sum(np.sin(p/2)**2, axis=-1)))


def color_potential(L, x):
    p = frequencies(L)
    e = np.vstack([PI * (np.diagonal(A, axis1=1, axis2=2)[:, :4] < 0).T,
                   x, -x])
    phases = np.array([e[i] + e[j] for i, j in combinations(range(6), 2)])
    return np.sum(omega(p[None, :, :] + phases[:, None, :]/L) - omega(p))


def check_affine():
    # The first four defining characters have odd multiplicities.  The
    # two extra entries with trivial character leave the rotation circle.
    L = np.array([4, 4, 4])
    x = np.array([.5, 1.2, -.93])
    sites, forward, end, y = field(L, x)
    V = len(sites)
    assert np.linalg.det(NORM) == 1
    assert np.allclose(NORM @ KERNEL @ NORM.T, -KERNEL)
    assert np.allclose(NORM @ (ZETA[:, None, None]*A) @ NORM.T, A@rotation(ANGLE))
    for normalizer, sign in ((NORM, -1), (PERM, 1)):
        assert np.linalg.det(normalizer) == 1
        assert np.allclose(normalizer @ KERNEL @ normalizer.T, sign*KERNEL)
        for gamma in (np.zeros(3), 2*PI*np.array([2, -1, 1])):
            shift = ANGLE + gamma
            g = rotation(-(sites/L)@shift) @ normalizer
            target = field(L, sign*x+shift)[3]
            image = g[:, None] @ y @ transpose(g[forward])
            image *= np.where(end, ZETA, 1.)[..., None, None]
            assert np.max(abs(image-target)) < 2e-14
    for i, j in combinations(range(3), 2):
        assert np.max(abs(y[:, i] @ y[forward[:, i], j]
                          - y[:, j] @ y[forward[:, j], i])) < 2e-14
    for i in range(3):
        w = np.eye(6)
        vertices = np.arange(V)
        for _ in range(L[i]):
            w = w @ y[vertices, i]
            vertices = forward[vertices, i]
        assert np.max(abs(w - A[i] @ rotation(x[i]))) < 1e-14
    rng = np.random.default_rng(8101)
    z = rng.normal(size=(V, 6, 6))
    z = z-transpose(z)
    vertical = z[:, None] - y @ z[forward] @ transpose(y)
    u = rng.normal(size=3)
    velocity = KERNEL * (u/L)[:, None, None]
    assert abs(np.sum(vertical*velocity)) < 1e-12
    assert abs(V*np.sum(velocity**2)/2 - V*np.sum((u/L)**2)) < 1e-12
    # Real adjoint Laplacian on the full edge field versus joint phases.
    lap = np.eye(V*15)*6
    a = wedge(y)
    for v, i in product(range(V), range(3)):
        w = forward[v, i]
        r, c = slice(15*v, 15*v+15), slice(15*w, 15*w+15)
        lap[r, c] -= a[v, i]
        lap[c, r] -= a[v, i].T
    eig = np.linalg.eigvalsh(lap)
    assert eig.min() > -3e-13 and np.count_nonzero(eig < 1e-11) == 1
    actual = 2*np.arcsinh(np.sqrt(eig[eig > 1e-11])/2).sum()
    actual -= 15*omega(frequencies(L)).sum()
    want = color_potential(L, x)
    assert abs(actual-want) < 2e-10 and want > 0
    assert abs(color_potential(L, ANGLE-x)-want) < 1e-11
    print("SO(6) non-toral, Laplacian and affine lift", f"{want:.12f}",
          "trace error", f"{abs(actual-want):.3g}")


def check_stabilizers():
    u = np.zeros((6, 6))
    u[3, 4], u[4, 3] = -1., 1.
    g = np.eye(6) + np.sin(.91)*u + (1-np.cos(.91))*u@u
    v = np.array([.3, -.7, 1.1])
    w = np.array([1., -2., .5])
    for j in range(1, 22):
        x = v * 2**(-j)
        B = A @ rotation(x)
        C = g @ B @ g.T
        b = (w*np.sin(x))[:, None, None]*KERNEL
        gradient = b @ B
        s = np.linalg.norm(B-C)
        assert s > 1e-9
        assert np.linalg.norm(g @ gradient @ g.T - gradient) <= 10*s
        assert abs(np.sum(gradient * (C-B))) <= 10*s*s
        assert np.linalg.norm(u @ b - b @ u) <= 10*np.linalg.norm(u @ B - B @ u)
    for rank in range(1, 5):
        normal = np.eye(rank)[::-1]
        values = []
        for p in permutations(range(rank)):
            for signs in product((-1, 1), repeat=rank):
                a = np.eye(rank)[list(p)] * np.array(signs)
                values.append(round(np.linalg.det(np.eye(rank)-a@normal)))
        assert sum(values) == len(values)
    print("stabilizer, first jets and exterior-power average passed")


def check_jet():
    sigma = .35
    p = 3.
    k = 512*p/sigma
    y = np.array([-2., -.8, -.1, .05, .2, .5, 1., 1.9])
    f, b = np.sin(y), np.cos(y)
    q, j = y + b/(2*k), f+b*b/(4*k)

    def support(w):
        r = abs(w-q)
        return j + b*(w-q) + 64*p*r*r/(sigma+r)

    def extend(z):
        lo, hi = z-65*p/k, z+65*p/k
        for _ in range(65):
            w = (lo+hi)/2
            index = np.argmin(support(w))
            r = w-q[index]
            derivative = (b[index] + 64*p*np.sign(r)
                          * (1-(sigma/(sigma+abs(r)))**2) - 2*k*(w-z))
            if derivative > 0:
                lo = w
            else:
                hi = w
        return np.min(support(w))-k*(w-z)**2, 2*k*(w-z)

    for yi, fi, bi, qi, ji in zip(y, f, b, q, j):
        assert abs(min(support(qi))-ji) < 1e-12
        value, gradient = extend(yi)
        assert abs(value-fi) < 2e-12 and abs(gradient-bi) < 2e-10
    grid = np.linspace(-2.2, 2.3, 501)
    values, gradients = np.array([extend(t) for t in grid]).T
    assert max(abs(gradients)) <= 65*p
    assert max(abs(np.diff(gradients)/np.diff(grid))) <= 6*k
    assert max(abs(np.diff(values)/np.diff(grid))) <= 65*p
    for z in np.linspace(-1.7, 2.1, 21):
        step = 1e-6
        slope = (extend(z+step)[0]-extend(z-step)[0])/(2*step)
        assert abs(extend(z)[1]-slope) < 1e-6
    print("translated jets and envelope gradient passed")


def check_quadrature():
    L = np.array([4, 5, 6])
    V = int(np.prod(L))
    alpha = np.array([.27, -.22, .36])
    eta = np.array([.4, .25, -.18])
    T = 4.3
    exact = V*PI**2/(4*T)*np.sum((alpha**2+eta**2)/L**2)
    errors = []
    for n in (12, 24, 48, 96):
        phase = PI*np.arange(n+1)[:, None]/n
        x = ANGLE/2 + np.cos(phase)*alpha + np.sin(phase)*eta
        assert np.allclose(x[-1], ANGLE-x[0])
        dx = np.diff(x, axis=0)
        kinetic = n*V/(2*T)*np.sum((dx/L)**2)
        chord = 2*n*V/T*np.sum(np.sin(dx/(2*L))**2)
        assert 0 < chord < kinetic < exact
        # The polygon kinetic factor is exact for a sinusoid with these ends.
        assert abs(kinetic-exact*np.sinc(1/(2*n))**2) < 1e-12
        errors.append([exact-kinetic, exact-chord])
    errors = np.array(errors)
    assert np.max(abs(errors[1:]/errors[:-1]-.25)) < .002
    # A one-piece collision arrives with zero velocity and quadratic opening.
    # The associated affine reflection can then be used to change the lift.
    t = np.linspace(-1, 1, 65)
    for j in (-1., 1.):
        a = np.where(t <= 0, 1., j)
        x = a*t*t/2
        dx = a*t
        assert np.max(abs(np.diff(dx)/np.diff(t))) <= 1
        assert max(abs(dx**2/2-abs(x))) < 2e-15
    print("half-period polygon and chord errors", errors[-1])


def shape_integral(r, angle):
    # Independent infinite-volume integral for (1532) and its leading part.
    nodes, weights = np.polynomial.legendre.leggauss(174)
    z = (nodes+1)*64**.25/2
    t = z**4
    dt = 4*z**3*weights*64**.25/(2*PI)
    b = np.indices((27, 27)).reshape(2, -1).T - 13
    previous = np.zeros(3)
    result = np.zeros(2)
    for i in range(3):
        j = [k for k in range(3) if k != i]
        transverse = (2*PI*b+previous[j])/r[j]
        norm2 = t**2 + (transverse**2).sum(axis=1)[:, None]
        norm = np.sqrt(norm2)
        a = r[i]*norm
        factor = np.sin(angle[i]/2)**2
        # The leading logarithm is stable also for zero transverse momentum.
        lead = np.log1p(factor / np.sinh(a/2)**2)
        q = np.exp(-a)
        series = (1/np.expm1(a)
                  - (q*np.cos(angle[i])-q*q)/(1-2*q*np.cos(angle[i])+q*q))
        term = norm2**2 + t**4 + (transverse**4).sum(axis=1)[:, None]
        correction = r[i]*term*series/(12*norm)
        result += [np.sum(lead*dt), np.sum(correction*dt)]
        previous[i] = angle[i]
    return result


def check_shape():
    r = np.array([1., 1.25, 1.75])
    angle = np.array([.8, -.63, 1.71])
    leading, second = shape_integral(r, angle)
    assert leading > 0 and second > 0
    estimates = []
    for M in (12, 16, 24, 32, 48):
        L = (r*M).astype(int)
        p = frequencies(L)
        raw = M*fsum(omega(p+angle/L)-omega(p))
        estimates.append(M**2*(raw-leading))
    errors = abs(np.array(estimates) - second)
    assert np.all(np.diff(errors) < 0) and errors[-1] < .03*second
    # Cancel the O(1/M^2) term in the coefficient on the 24 and 48 grids.
    extrapolated = (4*estimates[-1]-estimates[2])/3
    assert abs(extrapolated-second) < .002*second
    print("shape", leading, second, "actual lattice coefficients", estimates)


def check_switch():
    # Two independent families illustrate the M-dependent minimum (1538).
    # F_0(x)=x^2, F_1(x)=x^2+epsilon/2, J_0=3+(x-1)^2, J_1=1+x^2.
    for M in (8, 16, 32):
        epsilon = M**-2
        first = epsilon*(3+1/(1+epsilon))
        second = 1.5*epsilon
        assert min(first, second)/epsilon == 1.5
        assert first/epsilon > 3.9
    print("near-tie bookkeeping passed")



def main():
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("--source-root", type=Path)
    parser.add_argument("--standalone", action="store_true")
    args = parser.parse_args()
    check_text(args.standalone)
    if args.source_root:
        for name,expected in SOURCE.items():
            actual = sha256((args.source_root/name).read_bytes()).hexdigest()
            assert actual==expected, (name,actual)
        print("checked OpenAI-YM source files",len(SOURCE))
    check_affine()
    check_stabilizers()
    check_jet()
    check_quadrature()
    check_shape()
    check_switch()
    print("small-shape81 checks passed")


if __name__ == "__main__":
    main()
