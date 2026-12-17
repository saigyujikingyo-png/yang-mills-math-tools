"""Deterministic checks of the DMM estimates. No trajectories or output files."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import asinh, ceil, exp, log, log1p, pi, sin, sqrt
import os
from pathlib import Path
import re
import subprocess

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RESIDUAL = Counter()


def close(name, x, y, tol=1.e-9):
    x, y = np.asarray(x), np.asarray(y)
    e = float(np.max(np.abs(x-y))/max(1., np.max(np.abs(y))))
    assert e <= tol, (name, e, np.max(np.abs(x-y)))
    RESIDUAL[name] = max(RESIDUAL[name], e)


def le(x, y, tol=1.e-10):
    assert np.all(np.asarray(x) <= np.asarray(y)+tol*(1+np.abs(y))), (x, y)


def metadata():
    doc = (HERE/"README.md").read_text()
    tags = list(map(int, re.findall(r"\\tag\{DMM(\d+)\}", doc)))
    assert tags == list(range(1, 127)), tags
    for end in ("]", ")"):
        start = {"]": "[", ")": "("}[end]
        left, right = "\\"+start, "\\"+end
        assert doc.count(left) == doc.count(right)
        for m in re.finditer(re.escape(left)+"(.*?)"+re.escape(right), doc, re.S):
            text = m.group(1)
            assert text.count("{") == text.count("}"), m
    for section in set(re.findall(r"\\begin\{(\w+)\}", doc)):
        assert doc.count(r"\begin{"+section+"}") == doc.count(r"\end{"+section+"}")
    links = re.findall(r"\]\(([^ #)]+\.(?:md|py|lean))(?:#[^)]*)?\)", doc)
    for name in links:
        assert (HERE/name).is_file(), name
    assert not re.search(r"[\x00-\x09\x0b-\x1f]", doc)
    assert doc.count("~~~") % 2 == 0
    print(f"Text        {len(tags)} ordered tags, {len(links)} links, delimiters")


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    tc = (core/"lean-toolchain").read_text().strip()
    assert tc == "leanprover/lean4:v4.32.0"
    cache = sorted((core/".lake/packages").glob("*/.lake/build/lib/lean"))
    assert cache
    path = HERE/"Audit.lean"
    source = path.read_text()
    assert not re.search(r"\b(?:admit|sorry|sorryAx|unsafe|axiom|set_option)\b", source)
    names = sorted(re.findall(r"^theorem (\w+)", source, re.M))
    assert len(set(names)) == len(names) == 160
    result = subprocess.run(
        ["elan", "run", tc, "lean", "-j2", "-DwarningAsError=true", str(path)],
        cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    used = re.findall(r"'Moment185\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    used += [(n, "") for n in re.findall(
        r"'Moment185\.(\w+)' does not depend on any axioms", result.stdout)]
    assert names == sorted(n for n, _ in used), result.stdout
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in used)
    print(f"Lean        {len(names)} theorems, cached 4.32.0, standard axioms only")


def adjoint(u):
    return np.swapaxes(u.conj(), -1, -2)


def gauge_field(L):
    # SU(2) in the defining two-dimensional representation.
    i = np.arange(16*L**4, dtype=float).reshape((L,)*4+(4, 4))+1
    q = np.sin(i**1.05/7)+np.cos(.076*i+.5)
    q /= np.linalg.norm(q, axis=-1, keepdims=True)
    a = q[..., 0]+1j*q[..., 1]
    b = q[..., 2]+1j*q[..., 3]
    field = np.stack([a, b, -b.conj(), a.conj()], axis=-1).reshape(a.shape+(2, 2))
    close("unit determinant", np.linalg.det(field), 1.)
    return field


def faces(field):
    total = {}
    for i, j in combinations(range(4), 2):
        u, v = field[..., i, :, :], field[..., j, :, :]
        prod = u @ np.roll(v, -1, axis=i) @ adjoint(np.roll(u, -1, axis=j)) @ adjoint(v)
        tr = np.trace(prod, axis1=-2, axis2=-1)/2
        close("half trace", tr.imag, 0.)
        total[i, j] = 1-tr.real
    return total


def layers(plaquettes, axis):
    d = next(iter(plaquettes.values())).shape[0]
    y = np.zeros(d)
    for pair, z in plaquettes.items():
        w = z.sum(axis=tuple(a for a in range(4) if a != axis))
        y += w if axis in pair else (w+np.roll(w, -1))/2
    return y



def geometry():
    # Field routines and Lean loader follow physical-action184. Include the
    # four-cell weights here to compare two definitions on every time axis.
    L = 8
    x = np.arange(L)
    field = gauge_field(L)
    plaquettes = faces(field)
    cells = np.zeros((L,)*4)
    for pair, value in plaquettes.items():
        a, b = (i for i in range(4) if i not in pair)
        cells += (value+np.roll(value, -1, a)+np.roll(value, -1, b)
                  +np.roll(value, (-1, -1), (a, b)))/4
    close("all cells", cells.sum(), sum(v.sum() for v in plaquettes.values()))
    for axis in range(4):
        y = layers(plaquettes, axis)
        close("axis layers", cells.sum(axis=tuple(i for i in range(4) if i != axis)), y)
        for cut in range(L//2):
            rev = np.take(field, (2*cut-x) % L, axis=axis)
            rev[..., axis, :, :] = adjoint(np.roll(rev[..., axis, :, :], -1, axis=axis))
            yr = layers(faces(rev), axis)
            close("half action reflection", yr, y[(2*cut-x-1) % L])
            for b in (1, 2, 3):
                idx = np.arange(b)
                slope = 1-(idx+.5)/b
                for z in range(L):
                    r = y[(z+idx) % L] @ slope
                    l = y[(z+b-1-idx) % L] @ slope
                    close("opposite ramps", r+l, y[(z+idx) % L].sum())
            close("tangent slice under reflection",
                  np.take(rev, [cut, cut+L//2], axis=axis)[..., np.arange(4) != axis, :, :],
                  np.take(field, [cut, cut+L//2], axis=axis)[..., np.arange(4) != axis, :, :])
        for m in (2, 3):
            b = L//(2*m)
            centres = np.arange(2*m)*L/(2*m)
            dist = np.abs(x[:, None]+.5-centres)
            hats = np.maximum(0, 1-np.minimum(dist, L-dist)*(2*m)/L)
            close("real-centre partition", hats.sum(1), 1.)
            dist0 = np.minimum(x+.5, L-x-.5)
            time = np.maximum(0, 1-dist0/b)
            time -= np.roll(time, L//2)
            a = np.moveaxis(cells, axis, 0)
            parts = np.einsum("ijkl,i,ju,kv,lw->uvw", a, time, hats, hats, hats,
                              optimize=True)
            close("tent reconstruction", parts.sum(), y @ time)
    layouts = 0
    for m in range(3, 150):
        N = m//2
        assert m <= 3*N
        for extra in range(0, 4*m, 4):
            L = 8*m*m+2*extra
            b, r = divmod(L//2, m)
            assert 2*r < b and 4*m*(b-r) >= L
            assert (m-1)*b+b+r == L//2 and r < m
            d = ceil(2*log(m))
            if 4*d < m:
                assert 2*d-1+1+(m-2*d) == m
                assert m*4.**(-d) <= m**(1-2*log(4))
            layouts += 1
    print(f"Geometry    {6*8**4} SU(2) faces, 16 reflections, 8 partitions, "
          f"{layouts} remainders")


def vectorlaw(n):
    p = np.arange(1, n+1, dtype=float)**1.5
    p /= p.sum()
    vec = np.sqrt(p)
    I = np.eye(n)
    R = np.outer(vec, vec)
    K = .19*I+.81*R
    P = K*vec[None, :]/vec[:, None]
    close("row normalization", P.sum(1), 1.)
    close("stationary law", p @ P, p)
    close("adjoint balance", p[:, None]*P, P.T*p)
    return p, vec, K, P


def restrictions():
    n = 8
    p, u, K, P = vectorlaw(n)
    sq = np.sqrt
    for e in (1.e-2, 1.e-4, 1.e-6):
        f = u.copy()
        # A nonnegative symmetric defect with a negative eigenvalue.
        A = np.zeros_like(K)
        A[0, -1] = A[-1, 0] = e
        A[-2, -1] = A[-1, -2] = sq(e)/2
        assert np.linalg.eigvalsh(A).min() < 0
        use = A @ f <= sq(e)*f
        le(np.linalg.norm(A[np.ix_(use, use)], 2), sq(e))
        le(e*p[~use].sum(), np.linalg.norm(A @ f)**2)
        # Whole-ring denominator and exact total variation for a projection.
        for m in (4, 8, 16):
            Kp = np.linalg.matrix_power(K, m-1)
            E = K+e*np.diag(np.linspace(.12, .81, n))
            d = Kp @ E
            z = np.trace(d @ d)
            le(abs(z-(u @ E @ u)**2), n*.19**(m-1)*3)
            c = np.linalg.matrix_power(K, m-1-m//2) @ E
            seen = np.linalg.matrix_power(K, m//2)
            actual = np.einsum("ij,jk,kl,li->ijkl", seen, c, seen, c)/z
            marginal = np.outer(u, u)*seen
            ideal = np.einsum("ij,kl->ijkl", marginal, marginal)
            close("restricted ring", actual.sum(), 1.)
            close("two stationary arcs", ideal.sum(), 1.)
            tv = abs(actual-ideal).sum()/2
            le(tv, 3*np.linalg.norm(c-np.outer(u, u), "fro"))
    for n0 in (3, 6, 9):
        p, u, K, _ = vectorlaw(n0)
        for mask in range(1, 2**n0):
            i = np.array([k for k in range(n0) if mask & (1 << k)])
            R = K[np.ix_(i, i)]
            eig = np.linalg.eigvalsh(R)
            for l in (3, 8, 11, 16):
                q = l//2
                le(np.sum(eig[:-1]**l), .25**q*np.trace(np.linalg.matrix_power(K, l-q)))
        for frac in (.01, .2, .27, .9):
            a = np.arange(n0)+1.
            a = a/np.linalg.norm(a)
            le(a @ (.19**frac*np.eye(n0)+(1-.19**frac)*np.outer(u, u)) @ a,
               (a @ K @ a)**frac)
    print("Projection  weighted Schur bound, compression powers, two-arc variation")


def markov():
    total = 0
    for n in (2, 3, 5, 9):
        p, u, K, P = vectorlaw(n)
        a, b = np.indices((n, n))
        U = np.stack([.7*(a+b)+.11*a*b, 3.3+abs(a-b)**2], axis=-1)
        prob = (1+(a+b) % 5)/8
        cond = np.stack([prob, 1-prob], axis=-1)
        prob = p[:, None, None]*P[..., None]*cond
        close("symmetric marks", prob, np.swapaxes(prob, 0, 1))
        close("edge mass", prob.sum(), 1.)
        for t in np.r_[np.linspace(-6, 6, 61), .001, pi, 1.e4]:
            z = np.exp(1j*t*U)
            C = P*np.sum(cond*z, axis=-1)
            C2 = C @ C
            Csim = u[:, None]*C2/u[None, :]
            _, sing, w = np.linalg.svd(Csim)
            psi = 1-abs((prob*z**2).sum())**2
            for v in (w[0].conj()/u, np.ones(n), np.eye(n)[-1]/u[-1]):
                norm = lambda x: p @ abs(x)**2
                close("test norm", norm(v), 1.)
                g = C @ v
                k = C @ g
                eps = 1-norm(k)
                err = lambda x: np.sum(prob*abs(x)**2)
                close("first conditional square", err(z*v[None, :, None]-g[:, None, None]),
                      1-norm(g))
                close("reverse conditional square", err(z*g[:, None, None]-k[None, :, None]),
                      norm(g)-norm(k))
                le(err(z*z*v[None, :, None]-k[None, :, None]), 2*eps)
                le(norm(abs(v)-1), 32*eps/15)
                phase = np.exp(1j*np.angle(v))
                H = k*phase.conj()
                le(err(z*z-H[None, :, None]), 10*eps)
                le(err(H[None, :, None]-H[:, None, None]), 40*eps)
                le(norm(H-p @ H), 40*eps)
                le(psi, 100*eps)
            le(sing[0], exp(-psi/200))
            for m in (8, 25, 71):
                A = np.linalg.matrix_power(C, m)
                Z = np.trace(np.linalg.matrix_power(P, 2*m))
                for s in (A, A.conj()):
                    le(abs(np.trace(A @ s))/Z, n*exp(-m*psi/2000))
            total += 1
        # Exact expectation and covariance via the tensor Markov transfer.
        N = 11
        m = 2*N+1
        P2 = np.kron(P, P)
        p2 = np.kron(p, p)
        U1 = U[:, None, :, None, :, None]
        U2 = U[None, :, None, :, None, :]
        diff = U1-U2
        mark = cond[:, None, :, None, :, None]*cond[None, :, None, :, None, :]
        for h, s in ((1, 1), (2, 4), (7, 12), (50, 60)):
            Fh = np.minimum(1., (diff/s)**2)*(abs(diff) > h)
            A = P2*np.sum(mark*Fh, axis=(-2, -1)).reshape(n*n, n*n)
            A2 = P2*np.sum(mark*Fh**2, axis=(-2, -1)).reshape(n*n, n*n)
            mu = np.sum(p2 @ A)
            V = N*mu
            J2 = N*np.sum(p2 @ A2)
            left, right = p2 @ A, A.sum(1)
            for k in range(1, N):
                joint = left @ np.linalg.matrix_power(P2, k-1) @ right
                le(abs(joint-mu**2), .25**(k-1)*mu)
                J2 += 2*(N-k)*joint
            le(J2, V**2+4*V)
            le(min(1., m*mu), 16*V/(5+V))
            d = U.ravel()
            q = prob.ravel()
            idx = np.argsort(d)
            med = d[idx][np.argmax(np.cumsum(q[idx]) >= .5)]
            clip = np.clip(d, med-s, med+s)
            r2 = m*np.sum(np.outer(q, q)*np.where(
                abs(d[:, None]-d) <= h, (d[:, None]-d)**2, 0.))
            le(m*np.sum(q[abs(d-med) > s]), 2*m*mu)
            le(m*(q @ (clip-q @ clip)**2), 2*r2+2*s*s*m*mu)
    P = np.ones((2, 2))*.5
    A = np.eye(2)-P
    close("parity norm", np.linalg.norm(A @ A, 2), 1.)
    close("ordinary frequency", A.sum()/2, 0.)
    close("double frequency", (2*A**2).sum()/2, 1.)
    print(f"Phase       {total} twists, singular and nonextremal vectors, "
          "tensor variance, parity")


def remainder():
    cases = 0
    for n in (2, 4, 8):
        p, u, K, P = vectorlaw(n)
        weight, U = np.linalg.eigh(K)
        for v in (1, 2, 3):
            L = 56
            b = 8
            for t in (.01, .2, .8, 4, 7):
                a, d = np.indices((n, n))
                J = K*np.exp(1j*t*((a+d)+a*d/7))
                I = np.linalg.matrix_power(J, v)
                A = U.T @ I @ U
                eig = lambda z: np.sum(abs(A)**2*weight[:, None]**(z-v)
                                        *weight[None, :]**(L-z-v))
                tr = lambda z: np.trace(I @ np.linalg.matrix_power(K, z-v)
                                         @ I.conj().T @ np.linalg.matrix_power(K, L-z-v))
                C = [tr(z) for z in range(v, L//2+1)]
                close("positive spectral expansion", C, [eig(z) for z in range(v, L//2+1)])
                le(np.diff(np.real(C)), 0.)
                for z, val in enumerate(C, v):
                    gaps = weight[None, :]/weight[:, None]
                    delta = np.tril(abs(A)**2*weight[:, None]**(L-2*v)
                                    *(1-gaps**(z-v))*(1-gaps**(L-z-v)), -1).sum()
                    close("two nonnegative factors", C[0]-val, delta)
                ev = lambda h, l: np.trace(np.linalg.matrix_power(J, h)
                                            @ np.linalg.matrix_power(K, l-h)
                                            @ np.linalg.matrix_power(J.conj(), h)
                                            @ np.linalg.matrix_power(K, L-l-h))
                Z = np.trace(np.linalg.matrix_power(K, L))
                # Overlapping increments use the r-by-b identity before comparison.
                y = 2*(Z-ev(v, b).real)
                w = 2*(Z-ev(b, L//2).real)
                le(y, 4*w)
                le(2*(Z-ev(b+v, L//2).real), 2*w+4*(Z-ev(v, L//2).real))
                cases += len(C)
    z = np.logspace(-4, 4, 200)
    q = np.minimum(1, z*z)
    v = 2-2*np.sinc(z/pi)
    le(.2*q, v)
    le(v, 4*q)
    print(f"Remainder   {cases} trace differences, opposite segments, sinc cap")


def exact_paths():
    # Enumerate all pairs of two-state stationary paths. Retain dependence
    # inside a column and integrate the capped sum directly.
    N, m = 4, 9
    paths = []
    for path in product(range(2), repeat=N+1):
        mass = F(1, 2)
        Q = []
        for x, y in zip(path, path[1:]):
            mass *= F(5 if x == y else 3, 8)
            Q.append(2*(x+y)+5*x*y)
        paths.append((Q, mass))
    assert sum(q for _, q in paths) == 1
    trials = 0
    for h in (1, 3, 7, 11):
        for s in (1, 4, 17):
            B = v = v2 = expectation = F(0)
            for (A, a), (G, g) in product(paths, repeat=2):
                vals = [min(1, F((x-y)**2, s*s))*(abs(x-y) > h) for x, y in zip(A, G)]
                J = sum(vals)
                v += a*g*J
                v2 += a*g*J**2
                B += a*g*min(1, J)
                expectation += a*g*vals[0]
                trials += 1
            assert v == N*expectation
            assert v2 <= v*v+4*v
            assert v/(5+v) <= B <= min(1, v)
            assert min(1, m*expectation) <= 16*B
    print(f"Capped sum  {trials} weighted path pairs with exact rational masses")


def analytic():
    for h in (1., 2., 11., 40.):
        nodes, wt = np.polynomial.legendre.leggauss(120)
        t = (nodes+1)/(8*h)
        w = wt/(8*h)
        for v in (0., 1., 2*h, 7*h, 18*h, 210*h):
            value = (w @ (np.cos(t*v)*(1-4*h*t)))/pi
            close("triangle inversion", value, np.sinc(v/(8*h*pi))**2/(8*h*pi))
        z = np.linspace(-h, h, 103)
        for u in t:
            le((z*u)**2, 1-np.cos(2*z*u))
        for d in (3, 9, 17):
            cutoff = 8*h*d
            denominator = np.sinc(1/(2*d*pi))**(2*d)
            le(.8, denominator)
            tail = cutoff*(2*d*h/cutoff)**(2*d)/(2*d-1)
            le(tail/(denominator*h), 20*exp(-d))
    # Check the scalar interpolation inequality for a normalized Gaussian.
    for R in (1, 2, 4):
        for d in (2, 5, 9, 15):
            a = np.linspace(-R, R, d)
            g = lambda x: np.exp(-x*x/2)/sqrt(2*pi)
            coeff = g(a)
            for i in range(d):
                coeff[i] /= np.prod(a[i]-np.delete(a, i))
            for x in np.linspace(-R, R, 31):
                poly = sum(coeff[i]*np.prod(x-np.delete(a, i)) for i in range(d))
                fac = np.prod(np.arange(1, d+1, dtype=float))
                le(abs(poly-g(x)), (sqrt(d))**d*(2*R)**d/fac)
    counts = 0
    for w, A, R0 in product((1, 2, 13, 87), (1, 7, 11), (1, 2, 3)):
        H = 4*R0+4
        tau = F(1, 8*H)
        R = 4*H+2*R0
        for r in [F(w, 3*H), F(w, H), F(w, H)+F(w, H**2), F(w), H*w, H*w+1]:
            for c in [-R0*r, 0, F(w, 2), w, w+R0*r]:
                if r*H < w:
                    assert -2*w <= c-H*r and c+H*r <= 3*w
                    assert (2*H-tau)*r >= H*r
                elif r <= H*w:
                    assert c-R*r <= 0 and c+R*r >= w and tau*r < F(w, 4)
                else:
                    assert F(A, r)*w <= F(A, H)
                counts += 1
    print(f"Analysis    triangle kernel, positive band cutoff, interpolation, "
          f"{counts} interval classes")


def angular():
    # Independent covariance input, tested as a Gram and a spectral projection.
    xs = np.array(list(product(range(3), repeat=4)))
    N = len(xs)
    d = np.max(abs(xs[:, None]-xs), axis=2)
    G = np.exp(-8*d)
    rows = abs(G-np.eye(N)).sum(1)
    le(rows, 1/4)
    eig, U = np.linalg.eigh(G)
    le(.75, eig)
    le(eig, 1.25)
    W = np.vstack([U @ np.diag(np.sqrt(eig-.075)) @ U.T, sqrt(.075)*np.eye(N)])
    close("Gram matrix", W.T @ W, G)
    for L, m, s in ((512, 13, 2), (1024, 17, 1), (4096, 31, 8)):
        b = L//(2*m)
        E = m*m/(s*s*L**2)
        en = np.r_[np.full(N, .01*E), np.full(N, 1.01*E)]
        le(np.linalg.eigvalsh(W.T @ np.diag(en) @ W), E/8)
        le(.5, np.linalg.eigvalsh(W.T @ np.diag((en > 0) & (en <= E)) @ W))
        for n in (1, 4, 19, 500, 12345):
            le(.5*exp(-2*n*E), np.linalg.eigvalsh(W.T @ np.diag((1-en)**n) @ W))
        # Maximum support on the torus, including all stars, for nonintegral centres.
        coord = np.arange(L)+.5
        width = L/(2*m)
        for t in (0., width, width*7):
            d0 = abs(coord-t)
            w = np.maximum(0, 1-np.minimum(d0, L-d0)/width)
            le(abs(np.roll(w, 1)-w), 1/b)
            assert np.count_nonzero(w) <= 2*b+2
            assert not np.any(w*np.roll(w, 7*b))
    print(f"Angular     {N} columns, small positive projection and retained powers")


def overlap(a, b, k=1):
    return np.minimum(a, k*b).sum()


def exchange():
    trials = 0
    for n in (2, 3, 5):
        x = np.arange(n)
        p = (x+1.)/(n*(n+1)/2)
        for eps in (0., .05, .3, .8):
            # The latent label is common to three independent conditional halves.
            A = (1-eps)*np.eye(n)+eps/n
            pair = np.einsum("i,ij,ik->ijk", p, A, A)
            decoder = np.zeros(2*n-1, dtype=int)
            for w in range(2*n-1):
                decoder[w] = np.argmax(pair[:, x[:, None]+x == w].sum(1))
            l = decoder[x[:, None]+x]
            q = np.array([np.outer(a, a)[l != i].sum() for i, a in enumerate(A)])
            delta = p @ q
            B = np.einsum("j,ji,jk,jl->ikl", p, A, A, A)
            C = np.einsum("abc,def->abcdef", B, B)
            close("triple probability", C.sum(), 1.)
            g = np.array([B[l == j].sum(0) for j in x])
            law = p[:, None]*A
            le(abs(g-law).sum()/2, 3*delta)
            projected = np.einsum("ij,kl->ijkl", g, g)
            true = np.einsum("ij,kl->ijkl", law, law)
            affinity = np.sqrt(A) @ np.sqrt(A).T
            off = x[:, None] != x
            le(affinity[off]**2, (np.sqrt(q[:, None])+np.sqrt(q))[off])
            for k in (1, 2, 4, 9):
                H = overlap(C, C.swapaxes(2, 5), k)
                H0 = overlap(projected, projected.swapaxes(1, 3), k)
                H1 = overlap(true, true.swapaxes(1, 3), k)
                le(H, H0)
                le(H0, H1+6*(1+k)*delta)
                le(H1, p @ p+sqrt(k)*(np.outer(p, p)*(affinity**2))[off].sum())
                le(H1, p @ p+2*sqrt(k*delta))
                trials += 1
    for m in (31, 113, 299, 1000):
        d = ceil(2*log(m))
        for H in (1., 3., 10.):
            D = np.r_[np.logspace(-5, 6, 250), H, m*H, H*sqrt(m/d)]
            psi = lambda s: np.minimum(1., (D/s)**2)
            cost = d*psi(H)+m*psi(m*H)
            le(cost, (d+1/m)*(D/H)**2)
            le(cost, 2*m*psi(H*sqrt(m/d)))
        # DMM85, two retained long pieces joined by buffers of 2d-1 steps.
        p, u, K, P = vectorlaw(5)
        A = np.outer(u, u)
        E = K+.00001*np.diag(np.linspace(.05, .2, 5))
        gap = np.linalg.matrix_power(K, d-1) @ E @ np.linalg.matrix_power(K, d)
        le(np.linalg.norm(gap-A, 2), 4.**(-d)+2.e-6)
        X = np.linalg.matrix_power(K, m-2*d)
        for t in (.001, .25, 2., 9.):
            i, j = np.indices((5, 5))
            Y = np.linalg.matrix_power(K*np.exp(1j*t*(i+j+abs(i-j)**2)), m-2*d)
            Z = np.trace(X @ gap @ X @ gap)
            joint = np.trace(Y @ gap @ Y @ gap)/Z
            single = np.trace(Y @ gap @ X @ gap)/Z
            le(abs(joint-single**2), 20*(4.**(-d)+2.e-6))
            close("rank-one separation", np.trace(Y @ A @ Y @ A), (u @ Y @ u)**2)
    print(f"Exchange    {trials} six-coordinate tables, overlap and trimmed transfer")


def gf_mul(x, y, d, modulus):
    out = 0
    for _ in range(d):
        if y & 1:
            out ^= x
        y >>= 1
        x <<= 1
        if x >= 1 << d:
            x ^= modulus
    assert 0 <= out < 1 << d
    return out


def labels():
    total = 0
    for d, poly in enumerate((3, 7, 11, 19, 37), 1):
        M = 1 << d
        Q = M**9
        H = M**4
        L = 8*2**(d**3+8*d)
        eps = F(1, M**10)
        assert L % 8 == 0 and L >= M**4
        assert 3*M**2+2*H*M**2 < Q
        field = range(M)
        codes = [[x+M*gf_mul(j, x, d, poly) for x in field] for j in field]
        labels = {}
        for j, V in enumerate(codes):
            assert len(set(V)) == M and V[0] == 0
            for v, w in product(V, repeat=2):
                assert v ^ w in V
            for v in V[1:]:
                assert v not in labels
                labels[v] = j
            for root in range(M*M):
                for v in V:
                    assert root ^ (root ^ v) == v
                    if v:
                        assert labels[root ^ (root ^ v)] == j
                total += 1
        assert len(labels) == M*(M-1)
        # Explicit digit encoding along a closed path, ordinary addition
        # before reducing the low digits modulo two.
        for j, V in enumerate(codes):
            for flag in (0, 1, 3):
                w = 0
                path = [0, M+1, M*M-2, 1, 0]
                for step, (y, z) in enumerate(zip(path, path[1:])):
                    a = int(step < flag)
                    xi = V[1] if step == 2 else 0
                    eta = (j*3+step) % (M*M) if a else 0
                    w += Q**(2*d)*a*(1+Q*j)
                    for i in range(2*d):
                        digit = (i+13*step+3) % H
                        w += Q**i*(((y ^ z) >> i & 1)+(xi >> i & 1)
                                   +(eta >> i & 1)+2*digit)
                low = sum(2**i*((w//Q**i % Q) % 2) for i in range(2*d))
                count = w//Q**(2*d) % Q
                assert count == flag
                if count:
                    assert w//Q**(2*d+1) == j*count
                else:
                    assert labels[low] == j
        # Exact TV between independent uniform fillers and their translations.
        delta = F(3*M*M, 2*H)
        assert 1-(1-delta)**(2*d) <= 2*d*delta
        # Fast factor of the thermal trace at a rounded positive time.
        t = min(1., .8/log(M)**(1/3))
        fast = exp(2*L*t*log1p(-M/L))
        slow = exp(2*L*t*log1p(-float(eps)/L))
        le(fast, exp(-2*t*M))
        le(1-slow, 2*t*float(eps))
        p = 1-exp(L*log1p(-log(3)/L))
        le(abs(p-2/3), 4/L)
    assert (F(2, 3)**2*F(1, 3))**2 == F(16, 729)
    # Exact hidden-variable count for M=2,4. Given first and second
    # reveals, the third parity vector and the two masked parities are uniform.
    for d, mod in ((1, 3), (2, 7)):
        M = 2**d
        for j in range(M):
            V = [x+M*gf_mul(j, x, d, mod) for x in range(M)]
            U = range(M**2)
            single = Counter(mask ^ slope for mask, slope in product(U, V))
            assert set(single.values()) == {M}
            law = Counter((mask ^ a, mask ^ b, mask ^ c)
                          for mask, a, b, c in product(U, U, U, V))
            assert len(law) == M**6 and set(law.values()) == {M}
    # Real tilted microstep, transposed partner, and a small full trace.
    M = 2
    L = 8*2**9
    a = lambda l, r: (1-r)*np.eye(l)+r/l
    C = np.kron(a(M, M**-10/L), a(M*M, M/L))
    y, z = np.indices(C.shape)
    W = (y ^ z)+2*(y//4)+z
    for s in (-.02, 0., .01, .03):
        J = C*((1-M/L)*np.exp(-s*W)+(M/L)*np.exp(-s*(W+1)))
        T = J @ J.T
        assert np.min(T) > 0 and np.linalg.eigvalsh(T).min() > 0
        close("tilt reversal", T, T.T)
        close("positive gluing", np.trace(np.linalg.matrix_power(T, 4)),
              np.linalg.norm(T @ T, "fro")**2)
    close("calibrated trace", np.trace(np.linalg.matrix_power(C @ C.T, L)),
          (1+(M-1)*(1-M**-10/L)**(2*L))*(1+(M**2-1)*(1-M/L)**(2*L)))
    print(f"One axis    {total} field-mask cases, integer digits, real tilt, "
          "exact 16/729 sublaw")


def controls():
    L = 8
    n = np.arange(4*L**4).reshape((L,)*4+(4,))
    angles = .3*np.cos(.091*n)+.4*np.sin(.01*n)

    def loop(a, i, j):
        x, y = a[..., i], a[..., j]
        return np.exp(1j*(x+np.roll(y, -1, axis=i)-np.roll(x, -1, axis=j)-y))

    for i in range(4):
        a = angles.copy()
        a[..., i] += .153
        for u, v in combinations(range(4), 2):
            close("U(1) faces", loop(a, u, v), loop(angles, u, v))
        close("U(1) holonomy", np.exp(1j*(a[..., i]-angles[..., i]).sum(axis=i)),
              np.exp(1j*L*.153))
    cases = 0
    for nc in (1, 3):
        for x in (4, 16, 64, 256, 1024, 4096):
            for Y in (4, x):
                for steps in (16, 64, 512, 4096):
                    a = 4/steps
                    E = 2*asinh(sin(pi*a/x))/a
                    le(abs(Y*E-2*pi*Y/x), 25*(Y/x)*(a/x)**2)
                    le(abs((x/a)**2*8*sin(pi*a/x)**2-8*pi*pi), 300*(a/x)**2)
                    V = int(x/a)*int(Y/a)*steps**2
                    assert 0 < F(3*nc*(V-1), 2*V) < F(3*nc, 2)
                    cases += 1
    for k in (2*pi/128, pi/2):
        u = k*np.arange(128)
        close("paired waves", np.cos(u)**2+np.sin(u)**2, 1.)
    close("UV", 8*sin(pi/4)**2, 4.)
    for L in (64, 128, 1024, 4096):
        assert 4*sin(pi/L)**2*log(L) < 1/10
    t = exp(-.5)
    close("conformal", (1+3*t)*(1+3*t**3)-(1+3*t*t)**2, 3*t*(1-t)**2)
    assert F(4, 3)**3 == F(64, 27) and 2-40*F(1, 20) == 0
    assert all(F(7, 2**i) > F(7, 2**(i+1)) for i in range(40))
    print(f"Controls    4 flat directions, {cases} Maxwell cases, "
          "conformal determinant, fixed heat width, UV pair")


def seams():
    # Two long arcs and two actual seams. Verify (105) and (106) by
    # independent block multiplication and by the scalar rank-one sums.
    cases = 0
    for nstate in (2, 3, 7):
        p, u, _, _ = vectorlaw(nstate)
        I = np.eye(nstate)
        P = np.outer(u, u)
        Q = I-P
        i, j = np.indices(P.shape)
        for nu in (1/2, 1, 2):
            A = 4.**(1/nu)
            rho = .25/A
            q = rho/16
            K = P+q*Q
            B = 8/rho
            W = ((i+j+2)*(i+j+2)/nstate**2)*1.e-6
            v = np.sum((K*P)*abs(W)**nu)
            a = min(1., 1/nu)
            le(5*q+4/B, rho)
            close("cutoff factor", 2/A**nu, .5)
            S = K+q/2*np.diag(np.linspace(.1, .8, nstate))
            S /= u @ S @ u
            E = Q @ S @ Q
            S0 = P+E
            le(np.linalg.norm(S-S0, 2), 2*np.linalg.norm(S @ u-u))
            for t in (0., -.3, .1, .5, 1.):
                C = K*np.exp(1j*t*W)
                D = Q @ C @ Q
                le(np.linalg.norm(D, 2), min(rho, 5*q+4/B+2*B**2*v**a))
                le(np.linalg.norm(Q @ C @ u)**2, 4*v)
                power = lambda z, k: np.linalg.matrix_power(z, k)
                for n in (1, 2, 3, 5, 9):
                    T = power(C, n)
                    c = np.array([u @ power(C, k) @ u for k in range(n+1)])
                    left = [power(D, k) @ Q @ C @ u for k in range(n)]
                    right = [u @ C @ Q @ power(D, k) for k in range(n)]
                    close("first hit left", Q @ T @ u,
                          sum(left[k]*c[n-1-k] for k in range(n)))
                    close("first hit right", u @ T @ Q,
                          sum(right[k]*c[n-1-k] for k in range(n)))
                    indices = [(i, j) for i in range(n) for j in range(n) if i+j+2 <= n]
                    R = sum((np.outer(left[i], right[j])*c[n-i-j-2] for i, j in indices),
                            np.zeros_like(T))
                    Dn = power(D, n)
                    close("two first hits", Q @ T @ Q, Dn+R)
                    J = np.array(right) @ E @ np.array(left).T
                    for i in range(n):
                        for j in range(n):
                            le(abs(J[j, i]), 8*v*rho**(i+j))
                    h1 = sum(c[n-j-1]*J[j, i]*c[n-i-1] for i, j in product(range(n), repeat=2))
                    h2 = sum(c[n-i-j-2]*c[n-k-l-2]*J[j, k]*J[l, i]
                             for (i, j), (k, l) in product(indices, repeat=2))
                    close("one seam", h1, u @ T @ E @ T @ u)
                    close("two seams", h2, np.trace(R @ E @ R @ E))
                    error = np.trace(Dn @ E @ Dn @ E)+2*np.trace(Dn @ E @ R @ E)
                    close("closed trace reduction", np.trace(T @ S0 @ T @ S0),
                          c[n]**2+2*h1+h2+error)
                    cases += 1
    # Repeat nonperturbatively with a large mark and a nondiagonal partner.
    nstate = 4
    p, u, K, _ = vectorlaw(nstate)
    P = np.outer(u, u)
    Q = np.eye(nstate)-P
    S = K+.03*np.diag(np.arange(nstate))
    S /= u @ S @ u
    E = Q @ S @ Q
    i, j = np.indices(K.shape)
    W = 2*i*j-i-j
    for t in (.2, .53, 1.3):
        C = K*np.exp(1j*t*W)
        D = Q @ C @ Q
        for n in (2, 3, 4, 7):
            T = power(C, n)
            c = np.array([u @ power(C, k) @ u for k in range(n+1)])
            left = [power(D, k) @ Q @ C @ u for k in range(n)]
            right = [u @ C @ Q @ power(D, k) for k in range(n)]
            indices = [(i, j) for i in range(n) for j in range(n) if i+j+2 <= n]
            J = np.array(right) @ E @ np.array(left).T
            h1 = sum(c[n-j-1]*J[j, i]*c[n-i-1] for i, j in product(range(n), repeat=2))
            h2 = sum(c[n-i-j-2]*c[n-k-l-2]*J[j, k]*J[l, i]
                     for (i, j), (k, l) in product(indices, repeat=2))
            R = Q @ T @ Q-power(D, n)
            close("large mark one seam", h1, u @ T @ E @ T @ u)
            close("large mark two seams", h2, np.trace(R @ E @ R @ E))
            cases += 1
    print(f"Seams       {cases} marked products, first-hit sums and closed traces")


def signed_measures():
    # Exact dyadic two-state model. Choose a normalized symmetric step S
    # with nonconstant row sums. Expand each Q as I-P and track the
    # frequency of every positive term before restoring the signs.
    I = [[F(1), F(0)], [F(0), F(1)]]
    P = [[F(1, 2)]*2 for _ in range(2)]
    K = [[F(65, 128), F(63, 128)], [F(63, 128), F(65, 128)]]
    S = [[F(69, 128), F(62, 128)], [F(62, 128), F(63, 128)]]
    marks = [[-2, 1], [1, 3]]
    frequencies = [np.exp(1j*t) for t in (-.51, .9)]
    matrices = lambda a: np.array(a, dtype=float)
    u = np.full(2, sqrt(.5))
    Q = matrices(I)-matrices(P)
    total = 0
    for a, b in product(range(1, 4), repeat=2):
        l = a+b
        terms = defaultdict(F)
        for switches in product((0, 1), repeat=l):
            # Product of l marked matrices and one S, with l interfaces.
            paths = {(j, 0): F(1, 2) for j in range(2)}
            for index in range(l+1):
                C = S if index == a else K
                edges = defaultdict(F)
                for (state, z), w in paths.items():
                    for nxt in range(2):
                        inc = 0 if index == a else marks[state][nxt]
                        edges[nxt, z+inc] += w*C[state][nxt]
                if index < l:
                    reset = P if switches[index] else I
                    paths = defaultdict(F)
                    for (state, z), w in edges.items():
                        for nxt in range(2):
                            paths[nxt, z] += w*reset[state][nxt]
                else:
                    paths = edges
            assert sum(paths.values()) == 1
            for (state, z), w in paths.items():
                assert w >= 0
                terms[z] += (-1)**sum(switches)*w
            total += 1
        assert sum(terms.values()) == 0
        for nu in (1, 2):
            v = sum(K[i][j]*abs(marks[i][j])**nu/2 for i, j in product(range(2), repeat=2))
            delta = max(abs(sum(row)-1) for row in S)
            assert sum(abs(vv)*abs(z)**nu for z, vv in terms.items()) <= (
                2**l*l**2*(v+3**nu*delta))
        for freq in frequencies:
            C = matrices(K)*freq**np.asarray(marks)
            D = Q @ C @ Q
            right = u @ C @ Q @ np.linalg.matrix_power(D, a-1)
            left = np.linalg.matrix_power(D, b-1) @ Q @ C @ u
            close("signed local increment", right @ matrices(S) @ left,
                  sum(freq**z*float(vv) for z, vv in terms.items()))
    for nu in (.25, .5, 1, 1.5, 2):
        A = 4**(1/nu)
        rho = .25/A
        for l in range(2, 21):
            close("core geometric rate", (A*rho)**l, 4.**-l)
            close("tail geometric rate", (2./A**nu)**l, 2.**-l)
            assert 3*min(1., nu) >= nu
        for m in (8, 31, 117):
            for h in (.01, 1., 10.):
                y = np.r_[np.logspace(-4, 4, 80), h, h*m**(1/nu)]
                x = y/h
                V = np.minimum(m, x**nu)
                le(np.minimum(1., x*x), V)
                z = np.minimum(m, x*x)
                le(V.mean(), z.mean()**(nu/2)+z.mean())
                for small in (1.e-4, .01, .51, .97):
                    a = small**(1/(6+nu))
                    close("optimized smoothing", a**3, (small/a**nu)**.5)
    print(f"Local laws  {total} exact signed expansions, five fractional exponents")


def reverse_direction():
    checks = 0
    for n in (2, 4):
        p, u, _, _ = vectorlaw(n)
        P = np.outer(u, u)
        K = .02*np.eye(n)+.98*P
        i, j = np.indices(P.shape)
        U = ((i+j+1.)**2-2*i*j)+.3*np.maximum(i, j)
        prob = P*K
        delta = U.ravel()[:, None]-U.ravel()
        mass = np.outer(prob.ravel(), prob.ravel())
        for m in (16, 31):
            normalizer = np.trace(np.linalg.matrix_power(K, 2*m))
            grid, wt = np.polynomial.legendre.leggauss(160)
            for s in (1., 10., 100., 1000.):
                z0 = m*np.sum(mass*np.minimum(1., (delta/s)**2))
                hz = hd = hx = 0.
                for t, w in zip((grid+1)/(2*s), wt/2):
                    phase = np.exp(1j*t*U)
                    z = m*(1-abs(np.sum(prob*phase**2))**2)
                    le(z, 2*z0)
                    arc = np.linalg.matrix_power(K*phase, m-1) @ K
                    phi = np.trace(arc @ arc.conj())/normalizer
                    shifted = np.trace(arc @ arc)*np.exp(-1j*t*13.75)/normalizer
                    for value in (phi, shifted):
                        le(abs(value), exp(-z/2000)+4*.02**(m//4))
                    hz += w*z
                    hd += w*(1-phi.real)
                    hx += w*(1-shifted.real)
                    checks += 1
                le(.1*z0, hz)
                le(1.e-5*min(1., z0), min(hd, hx)+4*.02**(m//4))
    for m in (5, 12, 41):
        N = m//2
        for nu in (.25, .5, 1, 1.5, 2):
            for scale in (.005, .1, 1, 3, 5000):
                values = scale*(np.arange(N)+.3)**1.25/m
                b = min(1., (values**2).sum()/m)
                v = min(1., (values**nu).sum()/m)
                le(v, b**(nu/2))
                le(np.minimum(1., values**2).sum()/m, v)
                close("path cap order", v, min(1., np.minimum(1., values**nu/m).sum()))
    print(f"Reversal    {checks} conditional-frequency comparisons and pathwise caps")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    metadata()
    geometry()
    restrictions()
    markov()
    remainder()
    exact_paths()
    analytic()
    angular()
    exchange()
    seams()
    signed_measures()
    reverse_direction()
    labels()
    controls()
    print("Largest relative residual", max(RESIDUAL.values()),
          max(RESIDUAL, key=RESIDUAL.get))
    if args.lean:
        lean()


if __name__ == "__main__":
    main()

