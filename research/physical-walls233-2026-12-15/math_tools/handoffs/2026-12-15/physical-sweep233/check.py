"""SWD. Deterministic finite checks only. No physical Monte Carlo input."""
import collections
from fractions import Fraction as F
import itertools
import math
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
from scipy import linalg, special


def lean():
    here = Path(__file__).resolve().parent
    root = Path(os.environ.get("VERIFIED_CORE", here / "../../../../VerifiedCore")).resolve()
    release = (root / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((root / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Prebuilt Lean libraries required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    proofs = re.findall(r"'Sweep233\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    proofs += [(n, "") for n in re.findall(
        r"'Sweep233\.(\w+)' does not depend on any axioms", proc.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(proofs) == len(names) == 42
    assert sorted(names) == sorted(n for n, _ in proofs)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in proofs)
    print("Verified Lean declarations", len(names))


counts = collections.Counter()
errors = collections.defaultdict(float)


def close(name, x, y=0., tol=4e-10):
    e = float(np.max(np.abs(np.asarray(x)-np.asarray(y))))
    assert e < tol, (name, e)
    counts[name] += 1
    errors[name] = max(errors[name], e)


def positive(name, x):
    close(name, min(0., np.linalg.eigvalsh((x+x.T)/2)[0]))


def field_geometry():
    # All oriented plaquettes. A private edge has a unique shifted partner.
    for k in (1, 2):
        dims = (4*k, 4*k, 8*k, 32*k)
        n = math.prod(dims)
        sites = np.arange(n).reshape(dims)
        z = np.array(np.unravel_index(sites.ravel(), dims))
        shift = np.array([np.roll(sites, -1, axis=i).ravel() for i in range(4)])
        colors = np.zeros((4, n), dtype=int)
        pinned = np.zeros_like(colors, dtype=bool)
        partner = np.zeros_like(colors)
        slots = np.arange(4*n).reshape(4, n)
        for i in range(4):
            colors[i] = (0, 2, 3, 1)[i]
            for j in range(4):
                colors[i] ^= (z[j] % 2)*(i ^ j)
            if i:
                pinned[i] = ((z[0] % (2*k)) == 0) & (z[1] < 2*k + (i != 1))
            partner[i] = slots[i, shift[3 if i == 2 else 2]]
        private = ~pinned.ravel()
        assert np.array_equal(np.sort(partner.ravel()[private]), np.flatnonzero(private))
        degree = np.zeros((4*n, 4), dtype=int)
        hits = np.zeros(4*n, dtype=int)
        for i, j in itertools.combinations(range(4), 2):
            edges = np.stack((slots[i], slots[j, shift[i]], slots[i, shift[j]], slots[j]))
            c = colors.ravel()[edges]
            assert np.all(np.sort(c, axis=0) == np.arange(4)[:, None])
            for l in range(4):
                for r in range(4):
                    if l == r:
                        continue
                    u, v = edges[l], edges[r]
                    both = private[u] & private[v]
                    degree[u[both], c[r, both]] += 1
                    hits[u] += (partner.ravel()[u] == v)
            counts["SWD1 plaquettes"] += n
        assert np.all(hits[private] == 1)
        assert degree.max() == 6 and np.all(degree[np.arange(4*n), colors.ravel()] == 0)
        counts["SWD9 private pairs per copy"] += int(private.sum())


def unit(z, d=7):
    # Rational stereographic points on S^3.
    q = sum(x*x for x in z)
    return tuple(F(x, d*d+q) for x in [d*d-q, *(2*d*x for x in z)])


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def combine(x, y, t=1):
    return tuple(a+t*b for a, b in zip(x, y))


def pair_jet():
    # Differentiate the two vector fields along each of their own trajectories,
    # evaluating the raw Hessian of F instead of its reduced trace.
    rng = np.random.default_rng(84233)

    def point():
        return unit(rng.integers(-13, 14, size=3).tolist())

    for n in range(256):
        u, v = point(), point()
        r = (F(0), F(1, 630), F(1, 21), F(1, 20), F(5), F(10), F(12), F(1, 2))[n % 8]
        a = combine(tuple(-z for z in v), point(), r)
        b = tuple(5*x for x in point())
        su, sv = combine(a, v), combine(b, u)
        assert dot(su, su) == r*r and dot(u, u) == dot(v, v) == 1
        d2 = 0
        for i in range(4):
            e = tuple(int(i == l) for l in range(4))
            du = combine(e, u, -u[i])
            dv = tuple(q/9 for q in combine(e, v, -v[i]))
            ddu = tuple(-du[i]*x-u[i]*y for x, y in zip(u, du))
            ddv = tuple((-dv[i]*x-v[i]*y)/9 for x, y in zip(v, dv))
            d2 += dot(su, ddu)+2*dot(du, dv)+dot(sv, ddv)
        assert d2 == -3*dot(u, su)-dot(v, sv)/27+F(2, 9)*(2+dot(u, v)**2)
        assert d2 >= F(2, 9)-3*r
        if r <= F(1, 21):
            assert d2 >= F(5, 63)
            counts["SWD14 weak rational jets"] += 1
        else:
            counts["SWD14 other rational jets"] += 1


def rational_certificates():
    # No floating-point constants enter the cutoff certificate.
    q = sum(F(10**j, math.factorial(j)) for j in range(15))
    assert 1/q < F(1, 20000)
    assert F(10, 7)**2 > 2
    assert F(10, 9)+F(70, 3)*512*F(10, 7)/20000 == F(442, 225) < 2
    assert F(20, 71)**2 < F(5, 63)
    assert F(7, 31)**2*12288 > 25**2
    assert F(20, 71)-F(7, 31) > F(1, 18)
    assert 1-F(1, 3)+F(1, 18)-F(1, 162)-1/q > F(7, 10)
    assert (F(360, 7))**2+1260 == F(191340, 49) < 4096 == 12288//3
    counts["SWD15-17 rational cutoff checks"] += 8
    for aa, bb, cc in itertools.product(range(-5, 6), repeat=3):
        a, b, c = F(aa, 7), F(bb, 7), F(cc, 7)
        x = a*a+2*b*b+3*c*c
        y = 3*(2*(a+b+c)**2+(2*b+c)**2+(3*c)**2)
        assert y <= 18*x
        assert (y == 18*x) == (a == b == c)
        counts["SWD7 rational rows"] += 1
    # Exact words of rank-one contractions with four distinct eigendirections.
    steps = [(F(i), F(j), F(m, 5)) for i, j, m in
             [(1, 0, 5), (2, 1, 3), (-1, 1, 1), (1, -3, 5)]]
    for word in itertools.product(steps, repeat=5):
        f = (F(3, 7), -F(8, 11))
        h, p = f, 0
        for x, y, s in word:
            v = (x, y)
            w = dot(v, v)
            h = tuple(a*s*dot(v, h)/w for a in v)
            p += dot(f, f)-2*s/(1+s)*dot(f, v)**2/w
            delta = dot(f, f)-dot(h, h)
            diff = combine(f, h, -1)
            d2 = dot(diff, diff)
            assert 0 <= d2 <= p and 0 <= delta <= 4*p
            assert (d2+delta)**2 <= 4*p*delta
            assert 3*d2+18*delta <= 72*p
            counts["SWD4,18 rational prefixes"] += 1
    for j, n in itertools.product(range(41), range(31)):
        t, x = F(j, 9), F(n, 7)
        s = t/72
        assert 1/(1+s*x/(1+x)) == (1+s/(1+(1+s)*x))/(1+s)
        counts["SWD19 rational corrections"] += 1
    # Tiny atoms at zero and at scales much smaller than k^-2 are retained.
    for k in (4, 16, 64):
        for a, u in itertools.product((F(1, 3), F(1), F(2)), repeat=2):
            masses = [(F(0), F(1, 9)), (F(1, k**3), F(2, 9)), (a/k**2, F(1, 3)),
                      (F(1), F(1, 3))]
            low = sum(m for x, m in masses if x < a/k**2)
            val = sum(m/(1+u*k**2*x) for x, m in masses)
            assert low/(1+u*a) <= val <= low+1/(1+u*a)
            counts["SWD20 strict windows"] += 1


def sphere_integrals():
    # z is a coordinate on S^3. Scaled Bessel ratios are computed independently.
    z, w = special.roots_chebyu(768)
    for t in (0., .03, .8, 2., 5., 20., 70., 256., 768., 2048.):
        p = w*np.exp(t*(z-1))
        p /= p.sum()
        m = p@z
        if t:
            close("SWD10 Bessel ratio", m, special.ive(2, t)/special.ive(1, t))
            assert 1/(4+t) <= m/t <= min(.25, 1/t)
            assert p@((z-m)**2) <= m/t+5e-14
        close("SWD10 sphere integration by parts", t*(p@(1-z*z)), 3*m)
        for d in (0, 1):
            c = (1+d)/5-z/10
            q = 3+(1+d-5*c)*t*z+(-.1*t+c*(1-c)*t*t)*(1-z*z)
            assert np.min(q) >= 2+t/2-1e-12
            counts["SWD10 radial tests"] += len(z)
    # Collinear external fields. The remaining relative S^2 cosine has uniform law.
    x, w = special.roots_chebyu(36)
    r, wr = special.roots_legendre(30)
    z, y, t = np.meshgrid(x, x, r, indexing="ij")
    base = w[:, None, None]*w[None, :, None]*wr[None, None, :]
    o = np.zeros_like(z)
    u = np.stack([z, np.sqrt(1-z*z), o, o], axis=-1)
    v = np.stack([y, np.sqrt(1-y*y)*t, np.sqrt((1-y*y)*(1-t*t)), o], axis=-1)
    e0 = np.array([1., 0., 0., 0.])
    sq = lambda a: np.sum(a*a, axis=-1)
    inner = lambda a, b: np.sum(a*b, axis=-1)
    project = lambda a, b: b-inner(a, b)[..., None]*a
    c = inner(u, v)
    h = 1+.2*z-.31*y+.17*c*c+.1*z*y
    hu = project(u, (.2+.1*y)[..., None]*e0+.34*c[..., None]*v)
    hv = project(v, (-.31+.1*z)[..., None]*e0+.34*c[..., None]*u)
    Zh = hu+hv/9
    first = Zh-1.5*(u+v/9)*h[..., None]
    omitted = []
    growth = []
    for a, b, beta in [(0, 0, .05), (0, 0, 2.), (1, -2, .5), (-1, 3, 3.),
                       (5, 5, 2.), (-11, 4, 1.5), (.98, -5., 4.)]:
        action = a*z+b*y+c
        p = base*np.exp(beta*(action-action.max()))
        p /= p.sum()
        dF = project(u, a*e0+v)+project(v, b*e0+u)/9
        d2 = -3*(a*z+c)-(b*y+c)/27+2*(2+c*c)/9
        w = beta*h[..., None]*dF
        rhs = np.sum(p*(sq(first)-beta*h*h*d2))
        close("SWD14 integrated drift square", np.sum(p*sq(first+w)), rhs)
        omitted.append(abs(np.sum(p*(sq(Zh+w)-sq(Zh)+beta*h*h*d2))))
        cond = (p*h).sum(axis=(0, 2))/p.sum(axis=(0, 2))
        pre = np.sum(p*(h-cond[None, :, None])**2)
        den = np.sum(p*(sq(hu)+sq(hv)))
        growth.append(beta*pre/den)
        assert 0 < beta*pre <= 4096*den
        counts["SWD17 conditional variance"] += 1
    assert min(omitted) > 1e-5
    print("SWD14 missing divergence, smallest residual", min(omitted))
    print("SWD17 largest sampled scaled ratio", max(growth))


def projection(weights, states):
    _, ix = np.unique(states, axis=0, return_inverse=True)
    ix = ix.ravel()
    z = np.eye(ix.max()+1)[ix]
    basis = np.sqrt(weights)[:, None]*z/np.sqrt(weights@z)
    return basis@basis.T


def noncommuting_tables():
    # Five binary sites. A four-color pass has a genuinely simultaneous pair
    # in its first color. Each single-site auxiliary generator has its own rate.
    bits = np.array(list(itertools.product(range(2), repeat=5)))
    s = 2*bits-1
    N = len(bits)
    I = np.eye(N)
    rng = np.random.default_rng(233207)
    eig = np.linalg.eigvalsh
    comm = []
    for trial in range(6):
        energy = (s @ rng.uniform(-.5, .5, 5) +
                  (s[:, :-1]*s[:, 1:])@rng.uniform(-.7, .7, 4))
        p = np.exp(energy)
        p /= p.sum()
        singles = [projection(p, np.delete(bits, i, axis=1)) for i in range(5)]
        q = [I-u for u in singles]
        blocks = [(0, 4), (1,), (2,), (3,)]
        pc = [projection(p, np.delete(bits, c, axis=1)) for c in blocks]
        close("SWD2 same-color product", pc[0], singles[0]@singles[4])
        E = sum(I-u for u in pc)
        E1 = sum(q)
        positive("SWD2 whole color tensorization", E1-E)
        coeff = rng.uniform(.8, 5., 5)
        L = [sum(coeff[j]*q[j] for j in c) for c in blocks]
        H = sum(L)
        positive("SWD2 finite surrogate rates", H-E1/4096)
        T = I
        for i in range(4):
            K = pc[0] if i == 0 else linalg.expm(-L[i]/(6*i))
            T = K@T
            positive("SWD4 all-source prefixes", E-(I-T).T@(I-T))
        positive("SWD7 smoothed energy", 72*E-T.T@H@T)
        # First integrate bit zero. Swap the last two bits on each outside
        # orbit, then project onto the subspace of odd functions there.
        ext = bits[:, 1:]@np.array([8, 4, 2, 1])
        tau = bits[:, [1, 2, 4, 3]]@np.array([8, 4, 2, 1])
        w = np.bincount(ext, weights=p)
        odd = np.eye(16)[ext]-np.eye(16)[tau]
        cols = [j for j in range(16) if j % 4 == 1]
        basis = np.sqrt(p)[:, None]*odd[:, cols]
        U = basis@np.linalg.solve(basis.T@basis, basis.T)
        cond = np.eye(16)[ext].T*p[None, :]/w[:, None]
        r = (w[tau]/w[ext])[:, None]
        formula = (cond[ext]-r*cond[tau])/(1+r)
        close("SWD3 signed projection", U, np.sqrt(p[:, None]/p[None, :])*formula)
        assert np.min(U) < -.001
        D = I-U
        A, G = E+D, H+D
        comm.append(np.linalg.norm(A@G-G@A))
        assert eig(A)[0] > 0 and eig(G)[0] > 0
        B = G@np.linalg.solve(I+G, I)
        positive("SWD18 attached upper form", 72*A-B)
        positive("SWD18 explicit competitor",
                 (I-T).T@(I-T)+T.T@G@T-B)
        for t in (0., 1e-4, .01, .2, 1, 5, 100., 5000.):
            u = t/72
            Rt = np.linalg.solve(I+t*A, I)
            edge = np.linalg.solve(I+t*(E1+D), I)
            lo = np.linalg.solve(I+4096*t*G, I)
            hi = (I+u*np.linalg.solve(I+(1+u)*G, I))/(1+u)
            positive("SWD19 lower operator", edge-lo)
            positive("SWD19 intermediate edge cost", Rt-edge)
            positive("SWD19 upper operator", hi-Rt)
            close("SWD19 operator correction", hi, np.linalg.solve(I+u*B, I))
        for _ in range(10):
            kernels = pc+[U, linalg.expm(-H*float(rng.uniform(0, 2)))]
            word = [kernels[i] for i in rng.integers(0, len(kernels), 20)]
            x, y = rng.normal(size=(2, N))
            ptotal = 0.
            V = I
            for K in word:
                ptotal += x@(I-K)@np.linalg.solve(I+K, x)
                V = K@V
                close("SWD22 reverse word budget",
                      max(0., np.linalg.norm(V.T@x-x)**2-ptotal))
                bound = 2*(x@y)-x@x-2*np.linalg.norm(y)*math.sqrt(ptotal)
                close("SWD22 palindrome", max(0., bound-np.linalg.norm(V@y)**2))
    assert min(comm) > .1
    print("SWD19 smallest commutator norm", min(comm))
    # Unbounded high frequencies force the correction even in one dimension.
    assert 1/(1+1) > 1/(1+1e8/72)
    # A different example makes dropping the correction impossible for every
    # time dilation shared by a family of growing frequencies.
    assert all(1/(1+1) > 1/(1+d*d/d) for d in (10, 100, 1000))


def support():
    # A positive Ising ring. Since the observable is separable between copies,
    # a four-color sweep can be enumerated on one copy. Use the expansion
    # basis of spin monomials so no point outside its actual support is read.
    k, m = 12, 3
    length = 4*k

    def step(t, col, decay):
        # For neighbors l,r in {-1,1}, E[spin_i|l,r] = a*(l+r).
        a = F(2, 7)
        result = collections.defaultdict(F)
        for S, coeff in t.items():
            terms = {S: coeff}
            for i in sorted(x for x in S if x % 4 == col):
                new = collections.defaultdict(F)
                for J, alpha in terms.items():
                    new[J] += decay*alpha
                    for j in ((i-1) % length, (i+1) % length):
                        new[(J-{i}) ^ {j}] += (1-decay)*a*alpha
                terms = new
            for J, alpha in terms.items():
                result[J] += alpha
        return {S: p for S, p in result.items() if p}

    def rotate(x):
        return min((x-k) % length, (k-x) % length, (x-3*k) % length, (3*k-x) % length)

    def sweep(i):
        t = {frozenset([i]): F(1)}
        for col in range(4):
            t = step(t, col, F(col, 4))
        return t

    def swap(t):
        final = collections.defaultdict(F)
        for (l, r), coeff in t.items():
            inside = frozenset(range(k, 3*k))
            final[((l-inside) | (r & inside), (r-inside) | (l & inside))] += coeff
        return final

    bad = 0
    for i in range(k, 3*k):
        h = sweep(i)
        support_i = set().union(*h)
        assert all(min((j-i) % length, (i-j) % length) <= 4 for j in support_i)
        assert sum(map(abs, h.values())) <= 1
        t = {}
        for S, p in h.items():
            t[S, frozenset()] = p
            t[frozenset(), S] = -p
        swapped = swap(t)
        same = all(swapped[x] == -p for x, p in t.items())
        if rotate(i) > m+5:
            assert same and min(map(rotate, support_i)) > m
            counts["SWD8 protected odd supports"] += 1
        elif not same:
            bad += 1
    assert bad > 0
    print("SWD8 unprotected supports breaking oddness", bad)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to keep all assertions active")
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    field_geometry()
    rational_certificates()
    pair_jet()
    sphere_integrals()
    noncommuting_tables()
    support()
    for key in sorted(counts):
        print(key, counts[key], ("error %.3g" % errors[key]) if key in errors else "ok")
    print("Maximum residual or positive overshoot", max(errors.values()))
    if "--lean" in sys.argv:
        lean()


if __name__ == "__main__":
    main()
