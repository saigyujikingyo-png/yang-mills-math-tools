"""Centre twists, winding estimates, exact root tables and Spin signs."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
from itertools import combinations, product
from collections import Counter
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
    assert sorted(numbers) == list(range(1546, 1636)), sorted(numbers)
    print("equations", len(numbers), "local links", len(targets))


def root_table(rank):
    links = [(1, 3), (2, 4)] + [(i, i+1) for i in range(3, rank)]
    A = 2*np.eye(rank, dtype=int)
    for i, j in links:
        A[i-1, j-1] = A[j-1, i-1] = -1
    seen = set()
    todo = [tuple(v) for v in np.eye(rank, dtype=int)]
    while todo:
        v = todo.pop()
        if v in seen:
            continue
        seen.add(v)
        a = np.array(v)
        assert a @ A @ a == 2
        for j, n in enumerate(A @ a):
            if n:
                b = list(v)
                b[j] -= n
                todo.append(tuple(b))
    roots = np.array(sorted(v for v in seen if min(v) >= 0), dtype=int)
    m = roots.max(axis=0)
    assert tuple(m) in seen and len(seen) == 2*len(roots)
    return roots, m


def exceptional():
    """Exact coefficients in Z[exp(2pi i/3)] after substitution of lambda_0."""
    for rank, marks, count, ncentre, delta, maximum in (
        (6, [1, 2, 2, 3, 2, 1], 36, 24, 80, 72),
        (7, [2, 2, 3, 4, 3, 2, 1], 63, 27, 128, 108),
    ):
        roots, m = root_table(rank)
        assert len(roots) == count and m.tolist() == marks
        if rank == 7:
            assert sum((-1)**int(k) for k in roots[:, 5]) == -1
            formula = (ROOT / "EXCEPTION.md").read_text()
            assert r"\cos(\pi(\lambda_2+\lambda_4+2\lambda_6))" in formula
            assert r"\cos(\pi(\lambda_2+\lambda_4+\lambda_6))" not in formula
        phases = roots[:, m == 1].sum(axis=1)
        assert np.count_nonzero(phases) == ncentre
        assert (3 if rank == 6 else 4)*ncentre == maximum
        best = 2*count+20
        for p in (2, 3):
            cols = np.flatnonzero(m % p == 0)
            assert m[cols[0]] == p
            z = (0,)*(len(cols)-1)
            left, right = Counter(), Counter()
            for row in roots:
                phase = int(row[cols[0]])
                v = tuple(F(int(row[j]), marks[j])-F(phase, p) for j in cols[1:])
                if v < z:
                    v, phase = tuple(-a for a in v), -phase
                if p == 2:
                    a, b = (-1)**(phase % p), 0
                else:
                    a, b = [(1, 0), (0, 1), (-1, -1)][phase % p]
                left[v] += a
                right[v] += b
            real = F(left[z])-F(right[z], 2)
            assert real == (-4 if p == 2 else F(-9, 2))
            modes = {v: (left[v], right[v]) for v in left
                     if v != z and (left[v] or right[v])}
            expected = {}
            if (rank, p) == (7, 2):
                expected = {(F(1, 2),)*k+(0,)*(3-k): (1, 0) for k in (1, 2)}
                expected[(F(1, 2), F(1, 2), 1)] = (1, 0)
            assert modes == expected, modes
            best = min(best, 2*(count-real-len(expected)))
        assert best == delta
        margin = F(181, 200)*delta-maximum
        assert margin == (F(2, 5) if rank == 6 else F(196, 25))
        print(f"E{rank} roots {count} loss {delta} static {maximum} margin {margin}")


def sqrt_bounds(value):
    scale = 10**12
    m0 = isqrt(value.numerator*scale**2//value.denominator)
    lo, hi = F(m0, scale), F(m0+1, scale)
    assert lo*lo <= value < hi*hi
    return lo, hi


def sieve():
    """Rational left and right bounds only, including the alias tail."""
    s = [(F(2, 3),)*2,
         tuple((2*t-4)/3 for t in sqrt_bounds(F(10))),
         (F(0),)*2]
    caps = [F(37, 1000), F(9, 1000), F(3, 1000)]
    for j, (lo, hi) in enumerate(s, 1):
        up = sum(sqrt_bounds(hi+j+k)[1] for k in (0, 1))
        down = sum(sqrt_bounds(lo+2*j+k)[0] for k in (0, 4))/2
        assert up**8 < caps[j-1]*down**16
    tail = 98*4**8*F(5, 12)**24/(1-3*F(5, 12)**16)
    assert tail < F(6, 1000)
    f2, f3 = F(115, 100), F(137, 100)
    assert 1+sum(x*y for x, y in zip(caps, (3, 3, 1))) < f2
    assert 1+sum(x*y for x, y in zip(caps, (6, 12, 8)))+tail < f3
    nonprim = f2/16+f3*(F(1, 81)+F(1, 625)+F(1, 375))
    assert nonprim < F(19, 200)
    print("alias remainder", float(tail), "nonprimitive upper", nonprim)


def dot(u, v):
    return (u & v).bit_count() % 2


def sign_sets():
    """Exhaust the real one-dimensional characters and Spin terminal corrections."""
    full = set(range(8))
    lifts = set()
    ortho = 0
    for mask in range(256):
        U = {a for a in full if mask >> a & 1}
        if any(sum(dot(a, i) for a in U) % 2 for i in (1, 2, 4)):
            continue
        if all(sum(dot(a, i)*dot(a, j) for a in U) % 2 == 0
               for i, j in combinations((1, 2, 4), 2)):
            lifts.add(tuple(sorted(U)))
        if len(U) % 2 or not U:
            continue
        assert len(U) in (4, 8)
        for u in full:
            if U != {x ^ u for x in U}:
                continue
            b = next(b for b in full if not dot(b, u) and
                     2*sum(dot(b, x) for x in U) == len(U))
            parts = [{x for x in U if dot(b, x) == i} for i in (0, 1)]
            for e in full:
                vals = [2*sum((-1)**dot(e, x) for x in part) for part in parts]
                assert sum(vals) == 2*sum((-1)**dot(e, x) for x in U)
                if e == b:
                    assert vals == [len(U), -len(U)]
            ortho += 1
    assert lifts == {(), (0,), tuple(range(8)), tuple(range(1, 8))}
    for z, u, s in product(range(8), range(8), (0, 1)):
        k = next(k for k in range(1, 8) if not dot(k, z) and not dot(k, u))
        plane = {a for a in full if not dot(k, a)}
        neg = {z} if s else ({0, z} if z else set())
        assert neg <= plane and (s+len(neg)) % 2 == 0
        assert plane == {a ^ u for a in plane}
        for i in (1, 2, 4):
            signs = sum(dot(a ^ u, i)-(-1)**(a in neg)*dot(a, i)-dot(u, i)
                        for a in plane)
            assert signs % 4 == 2*dot(z, i)
        for b in full:
            assert sum((-1)**dot(b, a) for a in plane) == 4*(b in (0, k))
    # Real zero-weight block multiplicities from (1584)-(1585).
    rows = set()
    for mask in range(64):
        choices = {(a, b, c) for j, (a, b, c) in enumerate(product(
            (0, 1), (0, 1), (0, 1))) if (a, b) != (1, 1) and (mask >> j) & 1}
        if len(choices) % 2:
            continue
        if any(sum(f(a, b)*(c if spin else 1) for a, b, c in choices) % 2
               for f in (lambda a,b: 1-a, lambda a,b: 1-b)
               for spin in (False, True)):
            continue
        rows.add(len(choices))
    assert rows == {0, 6}
    print("SO sign choices", ortho, "Spin lifts", len(lifts),
          "Spin twists", 128, "half-spin real blocks", sorted(rows))


def close(a, b, tol=3e-10):
    err = np.max(np.abs(np.asarray(a)-np.asarray(b)))
    assert err <= tol, err
    return float(err)


def prod_matrix(items):
    first, *rest = list(items)
    for m in rest:
        first = first @ m
    return first


def gamma_system(n):
    X = np.array([[0, 1], [1, 0]], complex)
    Y = np.array([[0, -1j], [1j, 0]], complex)
    Z = np.diag([1, -1])
    result = []
    for j in range(n//2):
        for a in (X, Y):
            mat = np.eye(1, dtype=complex)
            for b in [Z]*j + [a] + [np.eye(2)]*(n//2-j-1):
                mat = np.kron(mat, b)
            result.append(1j*mat)
    return result


def clifford():
    """Both hands in Spin(12). Test original lifts and the same target in (1590)."""
    generators = gamma_system(12)
    I = np.eye(64)
    standard = prod_matrix(generators)
    x = np.array([[0.19, -0.86, 1.33], [0.49, 0.54, 0.57], [2.57, -0.61, 4.32]])
    err = 0.
    cases = 0
    for hand in (1, -1):
        e = [hand*generators[0]] + generators[1:]
        Omega = hand*standard
        close(Omega @ Omega, I)
        omega = -Omega
        P = prod_matrix(e[j+2] @ e[j+3] for j in range(0, 12, 4))
        Q = prod_matrix((e[j]-e[j+2]) @ (e[j+1]-e[j+3])/2 for j in range(0, 12, 4))
        close(P @ Q, omega @ Q @ P)
        circles = [a @ b for a, b in zip(e[::2], e[1::2])]

        def torus(t):
            return prod_matrix(np.cos(q/2)*I+np.sin(q/2)*m for q, m in zip(t, circles))

        def paired(t):
            return torus(np.repeat(t, 2))

        n = prod_matrix([(e[i]-e[i+8])/np.sqrt(2) for i in range(4)] + e[1::2])
        close(n @ n.conj().T, I)
        for u1, u2 in product(range(2), repeat=2):
            u, z = np.array([u1, u2, 1]), np.array([1-u1, 1-u2, 1])
            y = np.pi*u[:, None]-x[:, ::-1]
            old = [paired(t) @ op for t, op in zip(x, [P, Q, I])]
            end = [paired(t) @ op for t, op in zip(y, [P, Q, I])]
            close(old[0] @ old[1], omega @ old[1] @ old[0])
            for k in (0, 1):
                close(old[k] @ old[2], old[2] @ old[k])
            for i in range(3):
                twist = (-1)**z[i]*(omega if u[i] else I)
                err = max(err, close(end[i], twist @ n @ old[i] @ n.conj().T))
                fold = lambda t: np.sort(np.abs((t+np.pi) % (2*np.pi)-np.pi))
                if i == 2:
                    start2 = paired(fold(x[i]))
                    end2 = paired(fold(y[i]))
                else:
                    start2 = torus(np.pi*z[i]*np.eye(6)[2])
                    end2 = start2
                twist2 = (-1)**z[i]*(omega if i == 2 else I)
                err = max(err, close(end2, twist2 @ n @ start2 @ n.conj().T))
                cases += 1
    print("Clifford Spin(12) paired lifts and toral endpoints", cases,
          "max error", f"{err:.3g}")


def realify(op):
    return np.block([[op.real, -op.imag], [op.imag, op.real]])


def wedge2(op):
    n = len(op)
    a, b = np.triu_indices(n, k=1)
    return op[a[:, None], a]*op[b[:, None], b]-op[a[:, None], b]*op[b[:, None], a]


def joint_angles(ops, rng):
    """Diagonalise a Hermitian element and verify all original operators after it."""
    w = sum(x*(U+U.conj().T)+1j*y*(U-U.conj().T)
            for x, y, U in zip(rng.normal(size=3), rng.normal(size=3), ops))
    _, v = np.linalg.eigh(w)
    phases = []
    for U in ops:
        d = v.conj().T @ U @ v
        close(d, np.diag(np.diag(d)), 2e-8)
        phases.append(np.angle(np.diag(d)))
    return np.asarray(phases).T


def spectrum(angles, sizes):
    """Actual finite spatial grid. All complex colour eigenvectors are counted."""
    sizes = np.asarray(sizes)
    grid = np.array(list(product(*(range(a) for a in sizes))))*2*np.pi

    def omega(x):
        return 2*np.arcsinh(np.linalg.norm(np.sin(x/(2*sizes)), axis=-1))

    return omega(grid[None, :, :]+angles[:, None, :]).sum()-len(angles)*omega(grid).sum()


def finite_so(rot, sizes, rng):
    return spectrum(joint_angles([wedge2(a) for a in rot], rng), sizes)


def torus_so(theta):
    return [realify(np.diag(np.exp(1j*t))) for t in np.asarray(theta).T]


def spin_potential():
    rng = np.random.default_rng(720086)
    minimum = np.inf
    for r, sizes in [(3, (4, 5, 6)), (3, (8, 6, 4)), (5, (7, 4, 5))]:
        for _ in range(2):
            x = rng.uniform(-np.pi, np.pi, (3, r))
            pauli = [np.diag([1, -1]), np.eye(2)[::-1, :], np.eye(2)]
            ops = [realify(np.kron(np.diag(np.exp(1j*t)), a)) for t, a in zip(x, pauli)]
            close(ops[0] @ ops[1], -ops[1] @ ops[0])
            D0 = finite_so(ops, sizes, rng)
            for u, v in product((0, 1), repeat=2):
                theta = np.zeros((2*r, 3))
                theta[:, 2] = np.repeat(np.sort(abs(x[2])), 2)
                theta[r-1, :2] = np.pi*np.array([u, v])
                D1 = finite_so(torus_so(theta), sizes, rng)
                minimum = min(minimum, D0-D1)
    assert minimum > 0
    print("half-spin paired finite-grid minimum tested descent", f"{minimum:.8f}")

    minimum = np.inf
    signs = np.array(list(product((0, 1), repeat=3)))
    for sizes, s, u, k in [((4, 5, 7), 1, 3, 7), ((9, 6, 4), 3, 5, 2),
                            ((5, 5, 6), 4, 7, 6), ((6, 6, 9), 0, 1, 4)]:
        coords = np.arange(3)
        active = (u >> coords) & 1
        H = signs[(signs @ ((k >> coords) & 1)) % 2 == 0]
        assert not dot(u, k)
        x = rng.uniform(-np.pi, np.pi, (s, 3))

        def extra(y):
            return [np.block([[np.diag((-1)**a), np.zeros((8, 2*s))],
                              [np.zeros((2*s, 8)), b]]) for a, b in zip(signs.T, torus_so(y))]

        D0 = finite_so(extra(x), sizes, rng)
        y = np.abs(x)*active
        D1 = finite_so(extra(y), sizes, rng)
        assert D1 <= D0+2e-8
        candidates = []
        for b in product(*[range(a+1) for a in active]):
            t = np.where(b, np.pi-y, y)
            D2 = finite_so(extra(t), sizes, rng)
            close(D1, D2, 2e-8)
            candidates.append(finite_so(torus_so(np.vstack([t, np.pi*H])), sizes, rng))
        minimum = min(minimum, D1-np.mean(candidates))
    assert minimum > 0
    print("Spin folded finite-grid minimum tested mean descent", f"{minimum:.8f}")

    # AUDIT section 3. The rank-one static competitor may lose at the initial slice.
    pair = [np.diag([1, -1]), np.eye(2)[::-1, :], np.eye(2)]
    ops = [realify(np.kron(np.eye(3), a)) for a in pair]
    theta = np.zeros((6, 3))
    theta[0, 2] = np.pi
    a0 = joint_angles([wedge2(x) for x in ops], rng)
    a1 = joint_angles([wedge2(x) for x in torus_so(theta)], rng)
    losses = [(spectrum(a0, (K, K, 4)), spectrum(a1, (K, K, 4))) for K in (8, 16)]
    assert losses[1][0] < losses[0][0] and losses[1][1] > losses[0][1]
    assert losses[1][1] > losses[1][0]
    print("half-spin anisotropic initial and static costs", np.round(losses, 6).tolist())


def type_a():
    rng = np.random.default_rng(824233)
    for p, sizes in [(2, (4, 5, 9)), (3, (6, 5, 4)), (4, (4, 4, 4))]:
        n = p*p
        W = [np.diag(np.exp(2j*np.pi*np.arange(p)/p)),
             np.roll(np.eye(p), 1, axis=0), np.eye(p)]
        close(W[0] @ W[1], np.exp(2j*np.pi/p)*W[1] @ W[0])
        D = np.array(list(product(range(p), range(p), [0])))
        shifts = rng.integers(p, size=(p, 3))
        shifts[:, 2] = 0
        shifts[-1] = [-1, 0, 0]-shifts[:-1].sum(axis=0)
        S = [np.array([[a, 0, 0] for a in range(p)])]
        for shift in shifts[:-1]:
            S.append((S[-1]+shift) % p)
        assert set(map(tuple, (S[-1]+shifts[-1]) % p)) == set(map(tuple, S[0]))
        S = 2*np.pi/p*np.asarray(S)
        z = np.array([2*np.pi/n, 0., 0.])
        alpha = rng.uniform(-2., 2., (p, 3))
        alpha -= alpha.mean(axis=0)
        end = np.roll(alpha, -1, axis=0)+z+2*np.pi/p*shifts
        close(end.sum(axis=0), 0.)
        eta = -(alpha[:, None, :]+S).mean(axis=(0, 1))

        def diagonal(x):
            angles = (x[:, None, :]+S+eta).reshape(n, 3)
            close(np.exp(1j*angles.sum(axis=0)), 1.)
            return angles

        X0, XT = diagonal(alpha), diagonal(end)
        for row in XT:
            assert np.min(np.linalg.norm(np.exp(1j*(X0+z-row))-1, axis=-1)) < 1e-10
        t = .31
        mid = alpha*(1-t)+end*t
        original = [np.kron(np.diag(np.exp(1j*x)), a) for x, a in zip(mid.T, W)]
        close([np.linalg.det(U) for U in original], 1.)
        original_ad = [np.kron(U, np.conj(U)) for U in original]
        initial = spectrum(joint_angles(original_ad, rng), sizes)
        pred = (mid[:, None, None, :]-mid[None, :, None, :]+D*2*np.pi/p).reshape(-1, 3)
        close(initial, spectrum(pred, sizes), 2e-8)
        angles = diagonal(mid)
        after = spectrum((angles[:, None]-angles[None, :]).reshape(-1, 3), sizes)
        assert initial > after
        print(f"SU({n}) projective order {p} finite-grid descent {initial-after:.8f}")

    # The unreconnected cycle in ATOM section 3 has no nonradical Fourier gain at t=0.
    S = np.pi*np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]])
    b = np.array([v for v in product(range(5), repeat=3) if v[0] % 2 or v[1] % 2])
    close(np.exp(1j*b @ S.T).sum(axis=1), 0.)
    sets = [S[[0, 2]], S[[0, 3]]]
    gain = sum(abs(np.exp(1j*b @ sub.T).sum(axis=1))**2 for sub in sets)
    assert gain.max() >= 4


def physical_cusp():
    """Compare the analytic symmetric gradient of (1625) and its radial jump."""
    for sizes in [(4, 4, 4), (4, 5, 50), (4, 28, 32)]:
        q = np.array(list(product(*(range(a) for a in sizes))))*2*np.pi/np.array(sizes)
        q = np.mod(q+np.pi, 2*np.pi)-np.pi
        D = np.pi*np.array(list(product((0, 1), (0, 1), [0])))/sizes
        unit = np.array([.3, -.7, 1.])
        unit /= np.linalg.norm(unit)
        m, M, L = sorted(sizes)
        r = 1.e-5/(L*(M/m+np.log(L/m)))

        def gradient(w):
            x = q[:, None, :]+D+w
            s = (4*np.sin(x/2)**2).sum(axis=-1)
            coeff = 2/np.sqrt(s*(s+4))
            return (np.sin(x)*coeff[..., None]).sum(axis=(0, 1))

        g = gradient(r*unit)-gradient(-r*unit)
        assert 1.99 < g @ unit < 2.01 and np.linalg.norm(g) < 2.1
        print("one pair", sizes, "symmetric radial jump", f"{unit @ g:.9f}")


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
    sieve()
    exceptional()
    sign_sets()
    clifford()
    spin_potential()
    type_a()
    physical_cusp()
    print("small-shape82 checks passed")


if __name__ == "__main__":
    main()
