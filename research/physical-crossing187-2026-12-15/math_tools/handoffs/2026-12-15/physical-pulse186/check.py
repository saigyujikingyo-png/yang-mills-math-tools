"""Recheck DPL on deterministic finite inputs, without chain or file output."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import asinh, comb, exp, log, log1p, pi, sin, sqrt
import os
from pathlib import Path
import re
import subprocess

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
ERROR = Counter()


def close(label, actual, target, tol=3.e-10):
    actual, target = np.asarray(actual), np.asarray(target)
    err = float(np.max(np.abs(actual-target))/max(1., np.max(np.abs(target))))
    assert err <= tol, (label, err)
    ERROR[label] = max(ERROR[label], err)


def le(left, right, tol=1.e-10):
    a, b = np.asarray(left), np.asarray(right)
    assert np.all(a <= b+tol*(1+np.abs(b))), float(np.max(a-b))


def ratio(a, b):
    a, b = np.broadcast_arrays(a, b)
    return np.divide(a, b, out=np.zeros_like(a, dtype=float), where=b != 0)


def text_check():
    txt = (HERE/"README.md").read_text()
    labels = list(map(int, re.findall(r"\\tag\{DPL(\d+)\}", txt)))
    assert labels == list(range(1, 71)), labels
    assert not re.search(r"[\x00-\x09\x0b-\x1f]", txt)
    for start, end in (("\\[", "\\]"), ("\\(", "\\)")):
        assert txt.count(start) == txt.count(end)
        for m in re.finditer(re.escape(start)+"(.*?)"+re.escape(end), txt, re.S):
            block = m.group(1)
            assert block.count("{") == block.count("}"), m
    for env in set(re.findall(r"\\begin\{(\w+)\}", txt)):
        assert txt.count(r"\begin{"+env+"}") == txt.count(r"\end{"+env+"}")
    links = re.findall(r"\]\(([^ #)]+\.(?:md|py|lean))(?:#[^)]*)?\)", txt)
    assert txt.count("~~~") % 2 == 0
    for link in links:
        assert (HERE/link).is_file(), link
    print(f"Text        {len(labels)} DPL labels, {len(links)} links, balanced delimiters")


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    toolchain = (core/"lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    cache = sorted((core/".lake/packages").glob("*/.lake/build/lib/lean"))
    assert cache
    file = HERE/"Audit.lean"
    src = file.read_text()
    assert not re.search(r"\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b", src)
    names = sorted(re.findall(r"^theorem (\w+)", src, re.M))
    assert len(names) == len(set(names)) == 103
    result = subprocess.run(
        ["elan", "run", toolchain, "lean", "-j2", "-DwarningAsError=true", str(file)],
        cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    axioms = re.findall(r"'Pulse186\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    axioms += [(n, "") for n in re.findall(
        r"'Pulse186\.(\w+)' does not depend on any axioms", result.stdout)]
    assert names == sorted(n for n, _ in axioms), result.stdout
    for n, used in axioms:
        assert not used or set(used.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, n
    print(f"Lean        {len(names)} theorems, cached 4.32.0, standard axioms only")


def star(u):
    return np.swapaxes(u.conj(), -1, -2)


def su2(q):
    q = q/np.linalg.norm(q, axis=-1, keepdims=True)
    a, b = q[..., 0]+1j*q[..., 1], q[..., 2]+1j*q[..., 3]
    return np.stack((a, b, -b.conj(), a.conj()), axis=-1).reshape(a.shape+(2, 2))


def plaquettes(field):
    terms = {}
    for a, b in combinations(range(4), 2):
        u, v = field[..., a, :, :], field[..., b, :, :]
        loop = u @ np.roll(v, -1, a) @ star(np.roll(u, -1, b)) @ star(v)
        tr = np.trace(loop, axis1=-2, axis2=-1)/2
        close("SU(2) half trace", tr.imag, 0.)
        terms[a, b] = 1-tr.real
    return terms


def layers(faces, direction):
    y = np.zeros(next(iter(faces.values())).shape[0])
    other = tuple(i for i in range(4) if i != direction)
    for pair, arr in faces.items():
        u = arr.sum(axis=other)
        y += u if direction in pair else (u+np.roll(u, -1))/2
    return y


def geometry():
    # A specific SU(2) configuration, not a sample from a claimed law.
    L, beta = 8, 3.75
    t = np.arange(16*L**4).reshape((L,)*4+(4, 4))+1.
    field = su2(np.sin(t**1.19/.91)+np.cos(t*.073))
    close("unit determinant", np.linalg.det(field), 1.)
    faces = plaquettes(field)
    scale = beta/L**2
    total = scale*sum(x.sum() for x in faces.values())
    counts = 0
    for axis in range(4):
        y = scale*layers(faces, axis)
        close("action by layers", y.sum(), total)
        for cut in range(L):
            u = np.take(field, (2*cut-np.arange(L)) % L, axis=axis)
            u[..., axis, :, :] = star(np.roll(u[..., axis, :, :], -1, axis=axis))
            reflected = scale*layers(plaquettes(u), axis)
            close("reflection", reflected, y[(2*cut-1-np.arange(L)) % L])
            ix = [cut, (cut+L//2) % L]
            other = np.arange(4) != axis
            close("retained tangent slices",
                  np.take(field, ix, axis=axis)[..., other, :, :],
                  np.take(u, ix, axis=axis)[..., other, :, :])
            half = np.roll(y, -cut).reshape(2, L//2)
            U = 2*half.sum(axis=1)
            for n in range(1, L//2+1):
                split = np.array_split(half, n, axis=1)
                D = [block[0].sum()-block[1].sum() for block in split]
                close("opposite integer segments", U[0], U[1]+2*sum(D))
                counts += 1
        # Six incident faces change linearly in the four coordinates of one edge.
        edge = (1, 1, 1, 1, axis)
        def change(q):
            v = field.copy()
            v[edge] = su2(q)
            z = layers(plaquettes(v), axis)*scale
            return np.array([z.sum(), 2*z[:L//2].sum(), 2*z[L//2:].sum()])
        pos, neg = np.array([[change(sign*e) for e in np.eye(4)] for sign in (1, -1)])
        c, B = (pos+neg)/2, (neg-pos)/2
        close("six faces midpoint", c, c[0])
        close("double half coefficient", B[:, 1], 2*B[:, 0])
        close("disjoint half", B[:, 2], 0.)
        le(np.linalg.norm(B[:, 0]), 6*scale)
        for point in ((1., -1., 2., -2.), (-.5, .8, -1., 0.)):
            q = np.asarray(point)/np.linalg.norm(point)
            close("staple on edge", change(q), c[0]-q@B)
    for n in range(1, 35):
        for L in range(max(1, (2*n+7)//8)*8, 2049, 8):
            b, r = divmod(L//2, n)
            assert (b+1)*r+b*(n-r) == (n-1)*b+b+r == L//2
            counts += 1
    print(f"Wilson      8^4 field, four axes, 32 reflections, {counts} integer partitions")


def tilts():
    # One-edge integrals in w=a(1-cos theta). Use an independent density
    # calculation in the rescaled variable a*(1-lambda).
    z, wt = np.polynomial.legendre.leggauss(180)
    theta = pi*(1+z)/2
    haar = wt*np.sin(theta)**2
    close("Haar", haar.sum(), 1.)
    n = 0
    for a in (.3, 2., 6., 18., 100., 400.):
        w = a*(1-np.cos(theta))
        for shift in (-.24, -.1, 0., .12, .23):
            d = 1-shift
            base = np.exp(-d*w)*haar
            base /= base.sum()
            alt_w = 2*a*d*np.sin(theta/2)**2
            alt = np.exp(-alt_w)*haar
            alt /= alt.sum()
            close("tilted moments", [base@w**j for j in range(4)],
                  [alt@(alt_w/d)**j for j in range(4)])
            for y in (.25*a, .7*a, 1.43*a):
                x = np.array([y-.18*a, y, y+.18*a])
                p = .5*np.log(x*(2*a-x))-x
                q = .5*np.log(d*x*(2*d*a-d*x))-d*x
                close("opposite tilt ratio", p[0]+p[2]-2*p[1], q[0]+q[2]-2*q[1])
                n += 1
            if a >= 6:
                le(.5, base@(w-base@w)**2)
                le(base@w**2, 9.)
    for T in (0., 3., 19., 127., 5000.):
        h = .01/sqrt(1+T)
        R = 2*sqrt(1+T)
        le(h*(R+h), .0201)
        for shift in np.linspace(-2*h, 2*h, 21):
            le(abs(shift)*(R+abs(shift)), 4*h*(R+h))
    print(f"Tilts       {n} one-edge ratios, rescaled moments, central shifts")


def reset(guess, mass, prior):
    # Maximal coupling followed by the conditional kernel on observed guesses.
    p = np.bincount(guess, weights=mass, minlength=len(prior))
    diag = np.minimum(p, prior)
    left, right = p-diag, prior-diag
    R = np.diag(diag)
    if left.sum() > 1.e-14:
        R += np.outer(left, right)/left.sum()
    R = ratio(R, p[:, None])
    R[p == 0] = prior
    close("reset prior", p@R, prior)
    close("reset variation", 1-(p*R.diagonal()).sum(), np.abs(p-prior).sum()/2)
    return R[guess]


def bridge_law(M, trial):
    # The hidden coordinate W contains two variants of each label.
    n = 2*M+1
    i, j = np.indices((2*M, n))
    W = np.arange(2*M)
    pw = (1+W % 2)/(3.*M)
    mu = ((2*i+7*j+i*j+trial) % 9+1.)**2
    if trial == 0:
        mu *= (j % M == i//2) | (j == n-1)
    else:
        mu += (j == i)*(9+trial)**2
    mu /= mu.sum(axis=1, keepdims=True)
    ticket = np.eye(M)[W//2] if trial != 2 else .85*np.eye(M)[W//2]+.15/M
    p = pw@ticket
    ii, jj = np.indices((n, n))
    sq = ii+jj
    pair = (mu[:, :, None]*mu[:, None, :]).reshape(2*M, n*n)
    y_given = np.array([np.bincount(sq.ravel(), weights=row, minlength=2*n-1)
                        for row in pair])
    mass = (ticket.T*pw)@y_given
    l = mass.argmax(axis=0)
    delta = 1-mass.max(axis=0).sum()
    Q = 1-ratio((mass**2).sum(axis=0), mass.sum(axis=0)).sum()
    le(delta, Q)
    le(Q, 2*delta)
    # Joint true law of (Z,Y) and lifted label J.
    J = np.einsum('w,wj,wi,wy->jiy', pw, ticket, pair, mu)
    F0 = J.sum(axis=0)
    P = F0.sum(axis=1)
    f = ratio(F0, P[:, None])
    d = F0.sum(axis=0)
    close("triple law", d, pw@mu)
    guess = l[sq.ravel()]
    stochastic = reset(guess, P, p)
    prior_error = 1-np.einsum('jiy,ij->', J, stochastic)
    le(prior_error, 2*delta)
    trim = mu*(1-(i+2*j+trial) % 5/58)
    le(trim**2, y_given[:, ::2])
    return (pw, ticket, mu, p, pair, sq, l, delta, Q, J, F0, P, f,
            d, stochastic, prior_error, trim)


def kernels(data, zeta, k, q):
    (pw, ticket, mu, p, pair, sq, l, delta, Q, J, F0, P, f, d, R, prior_err, trim) = data
    n, M = len(d), len(p)
    le(zeta, F0)
    le(zeta, k*P[:, None]*q)
    # Retain only the rebalanced guesses and remove the single diagonal label.
    keep = np.einsum('jiy,ij,iy->jy', J, R, ratio(zeta, F0))
    le(zeta.sum()-keep.sum(), prior_err)
    le(keep, k*p[:, None]*q)
    diag = l[::2]
    le(keep[diag, np.arange(n)].sum(), k*p.max())
    keep[diag, np.arange(n)] = 0.
    a0 = (ticket.T*pw)@trim
    weight = ratio(np.minimum(keep, a0), a0)
    m = weight[None, :, :]*trim[:, None, :]
    H = pw[:, None]*ticket
    a_j = np.einsum('wj,wjy->jy', H, m)
    le(a_j, k*p.max()*q)
    a = a_j.sum(axis=0)
    b = 1-(pw@trim).sum()
    le(zeta.sum()-a.sum(), prior_err+k*p.max()+b)
    alpha = m.sum(axis=2)
    collision = np.einsum('wj,wjy->', H, m**2)
    le(collision, delta)
    u = ratio(H, np.sqrt(alpha))
    K = np.einsum('wj,wjv,wjy->jvy', u, m, m)
    bound = np.einsum('wj,wjv,wjy->jvy', ratio(H, alpha), m, m**2)
    le(K**2, k*p.max()*q[None, :, None]*bound)
    close("mass cancellation", bound.sum(), collision)
    I, Y = np.indices((n, n))
    sel = K[l[sq], I, Y]
    D = sel.sum(axis=0)
    le(D@D, ratio(sel**2, q[:, None]).sum())
    le(ratio(sel**2, q[:, None]).sum(), k*p.max()*collision)
    mask = np.arange(M)[:, None, None] == l[sq]
    g = ratio(np.einsum('wjv,jvy->wjy', m, mask), alpha[:, :, None])
    c1 = np.einsum('wj,wjy->y', H, m*g)
    c2 = np.einsum('wj,wjy->y', ratio(H, alpha), m*g)
    close("selected arms", D, np.einsum('wj,wjy->y', H*np.sqrt(alpha), m*g))
    e = alpha*(m*(1-g)).sum(axis=2)
    le(e, alpha**2)
    le((H*e).sum(), delta)
    le((a-c1).sum()**2, delta)
    le(c1**3, D**2*c2)
    le(c2.sum(), 1.)
    le((c1**1.5).sum()**2, k*p.max()*collision)
    Z = ratio(zeta, P[:, None])
    residual = Z*ratio(c1, zeta.sum(axis=0))
    price = prior_err+k*p.max()+b+sqrt(delta)
    le(zeta.sum()-np.sum(P@residual), price)
    close("conditional marginal", P@residual, c1)
    le(residual, k*q)
    norm = np.sum(P@(residual**(4/3)))**3
    le(norm, k**2*p.max()*collision)
    for S in (f, np.ones_like(f)/n, np.roll(f, 1, axis=1)):
        w = np.minimum(1., M*S)
        le((P@w**4).sum(), M)
        le(np.sum((P[:, None]*residual)*w)**4, norm*(P@w**4).sum())
        le(max(0., (zeta*w).sum()-price)**4, k**2*p.max()*delta*M)
    # Plancherel on a padded finite cyclic group, no wrap in the convolution.
    size = 4*n+1
    tr = abs(np.fft.fft(residual, n=size))
    conv = np.array([np.convolve(row, row) for row in residual])
    close("fourth Plancherel", (tr**4).mean(axis=1), (conv**2).sum(axis=1))
    le((tr**4).mean(axis=1), (residual**(4/3)).sum(axis=1)**3)
    af = P@abs(np.fft.fft(f, n=size))
    az = P@abs(np.fft.fft(Z, n=size))
    le(af-1+zeta.sum(), az)
    le(az-price, P@tr)
    le(np.mean((P@tr)**4), norm)
    phi = pw@abs(np.fft.fft(mu, n=size))**2
    le(phi, af)
    return price, collision


def four_cells(F0, M):
    # Xi is stored with axes row, y, second row, y'.
    P, d = F0.sum(axis=1), F0.sum(axis=0)
    f = ratio(F0, P[:, None])
    J = np.sum(P[:, None]*f*d/(f+d+1/M))
    le(J, .5)
    b = f/(f+d+1/M)
    close("compact score", J, P@b@d)
    w0 = np.maximum(f, d)/(f+d+1/M)
    close("score as common weight", J, np.sum(P[:, None]*np.minimum(f, d)*w0))
    le((P@w0).sum(), 2*M)
    tau = J/2
    assert tau > 0.
    gate = b*(b >= tau)
    graph = (gate*d)@gate.T
    graph4 = P@(graph**2)@P
    le(tau**4, (P@gate@d)**4)
    le((P@gate@d)**4, graph4)
    event = f >= tau/M
    le(event.sum(axis=1), M/tau)
    direct = F0[:, :, None, None]*F0[None, None, :, :]
    cross = direct.swapaxes(1, 3)
    both = event[:, :, None, None] & event[None, None, :, :]
    xi = np.minimum(direct, cross)
    le(graph4, xi[both & both.swapaxes(1, 3)].sum())
    return J, direct


def tables():
    count, n_pred, n_tails = 0, 0, 0
    nonempty = False
    for M, trial in product((2, 3, 4), (0, 1, 2)):
        data = bridge_law(M, trial)
        pw, ticket, mu, p, pair, sq, l, delta, Q, J, F0, P, f, d, R, err, trim = data
        n = len(d)
        J0, direct = four_cells(F0, M)
        rows = np.arange(F0.shape[0])
        i = rows//n
        X = np.zeros((2*n-1, n))
        np.add.at(X, sq.ravel(), F0)
        JE, _ = four_cells(X, M)
        le(J0, JE)
        half = F0.reshape(n, n, n).sum(axis=1)
        half2 = half[:, :, None, None]*half[None, None, :, :]
        for k in (1., 1.3, 3.):
            swap = direct.swapaxes(1, 3)
            xi = np.minimum(direct, k*swap)
            close("true/swap weights", xi, direct*np.minimum(
                1., k*ratio(swap, direct)))
            le(xi.sum(), np.minimum(half2, k*half2.swapaxes(1, 3)).sum())
            z = xi.sum(axis=(2, 3))
            close("two projections", z, xi.sum(axis=(0, 1)))
            price, col = kernels(data, z, k, d)
            nonempty |= col > .001
            count += 1
            # DPL24 and DPL25 before optimization. Use both other numbers and Y'.
            Y = np.arange(n)
            for cutoff in (.014, .13, .24, .41, .77, 1.1):
                good = f <= cutoff
                good2 = good[:, :, None, None] & good[None, None, :, :]
                tail = price+(k*k*p.max()*delta/cutoff)**.25
                le(z[~good].sum(), tail)
                le(xi[~good2].sum(), 2*tail)
                le(xi*good2, cutoff**2*P[:, None, None, None]*P[None, None, :, None])
                n_tails += 1
            for radius in (0, 1, 3):
                residual = ((Y[None, :]-i[:, None])[:, :, None, None]
                            +(Y[None, :]-i[:, None])[None, None, :, :])
                w = (abs(residual) <= radius)
                hit = float(xi[w].sum())
                R1 = np.einsum('i,jy,ivjy->', P, F0, w)
                R2 = np.einsum('i,j,ivjy->', P, P, w)
                le(max(0., hit-price)**5, 32*k*k*p.max()*delta*R1)
                le(max(0., hit-2*price)**9, 2048*(k*k*p.max()*delta)**2*R2)
                n_pred += 2
            for q in (d, np.ones(n)/n, (np.arange(n)+trial)/(n*(n-1)/2+n*trial)):
                a = np.minimum(F0, k*P[:, None]*q)
                kernels(data, a, k, q)
                count += 1
                for w in (np.minimum(1., M*f), abs(Y[None, :]-i[:, None]) <= 1,
                          np.sqrt(f)):
                    h, length = (a*w).sum(), np.sum(P@w)
                    le(h**3, k*(1+h+length/M)*J0)
                    if q is d:
                        le(h**2, (k+h+k*length/M)*J0)
                    if h > 0.:
                        S = P@w >= h/(2*k)
                        le(h/2, a[:, S].sum())
                        le(S.sum(), 2*k*length/h)
                    n_pred += 1
    assert nonempty
    # Nondegenerate signal, noise and outside the collision threshold.
    flat = np.full((3, 12), 1/36)
    J, _ = four_cells(flat, 12)
    close("independent flat score", J, 1/3)
    assert J > 1/12
    print(f"Tables      {count} common measures, {n_pred} predictions, {n_tails} cuts")


def score_exact(A, M):
    P = [sum(row) for row in A]
    q = [sum(c) for c in zip(*A)]
    assert sum(P) == sum(q) == 1
    return sum(x*p*d/(x+p*(d+F(1, M))) for row, p in zip(A, P)
               for x, d in zip(row, q) if x)


def rational_tables():
    n = 0
    for values in product(range(4), repeat=4):
        if sum(values) == 0:
            continue
        p = [F(x, sum(values)) for x in values]
        rows = [p[:2], p[2:]]
        P, mu = list(map(sum, rows)), list(map(sum, zip(*rows)))
        for M in (2, 7, 13):
            I = score_exact(rows, M)
            assert 0 < I <= F(1, 2)
            after = score_exact([mu], M)
            assert after >= I
            alt = [r[::-1] for r in rows]
            new = [[(4*x+y)/5 for x, y in zip(r, a)] for r, a in zip(rows, alt)]
            error = sum(abs(x-y) for r, s in zip(rows, new) for x, y in zip(r, s))
            assert abs(I-score_exact(new, M)) <= 3*error
            b = [[x/(x+p0*(d+F(1, M))) if x else F(0)
                  for x, d in zip(r, mu)] for r, p0 in zip(rows, P)]
            edge = {(i, j): b[i][j] if b[i][j] >= I/2 else F(0)
                    for i, j in product(range(2), repeat=2)}
            xi = c4 = F(0)
            for i, k, j, l in product(range(2), repeat=4):
                c = edge[i, j]*edge[i, l]*edge[k, j]*edge[k, l]
                c4 += c*P[i]*P[k]*mu[j]*mu[l]
                if c:
                    xi += min(rows[i][j]*rows[k][l], rows[i][l]*rows[k][j])
            assert xi >= c4 >= (I/2)**4
            for u in (F(0), F(1, 3), F(4, 5), F(1)):
                h = length = F(0)
                for i, j in product(range(2), repeat=2):
                    a = min(rows[i][j], 2*P[i]*(u if j == 0 else 1-u))
                    w = F(1+3*i+j, 5)
                    length += P[i]*w
                    h += w*a
                assert h**3 <= 2*(1+h+length/M)*I
                n += 1
    print(f"Rationals   {n} exact reported scores, zero rows/columns, square events")


def marked_paths(M, U, steps):
    # Coefficients of the symmetric half-step kernel to the specified power.
    n = len(M)
    B = np.eye(n)[:, :, None]
    for _ in range(steps):
        new = np.zeros((n, n, B.shape[2]+U.max()))
        for i, j in product(range(n), repeat=2):
            new[:, j, U[i, j]:U[i, j]+B.shape[2]] += B[:, i, :]*M[i, j]
        B = new
    return B


def pulse(t):
    return 3/(8*pi)*np.sinc(t/(4*pi))**4


def pulse_hat(t):
    u = np.abs(t)
    return np.where(u <= .5, 1-6*u*u+6*u**3, 2*np.maximum(0, 1-u)**3)


def transfer():
    n_test = n_freq = 0
    grid, gw = np.polynomial.legendre.leggauss(28)
    unit = np.concatenate([(grid+2*k+1)/4 for k in (-2, -1, 0, 1)])
    wt = np.tile(gw/4, 4)*pulse_hat(unit)/(2*pi)
    close("compact normalization", wt.sum(), pulse(0.))
    for n in (2, 3):
        p = np.arange(1, n+1, dtype=float)
        p /= p.sum()
        C = .28*np.eye(n)+.72*np.outer(np.sqrt(p), np.sqrt(p))
        i, j = np.indices(C.shape)
        U = (i+j+2*i*j+1) % 4
        for steps in (2, 4):
            coeff = marked_paths(C, U, steps)
            B = np.linalg.matrix_power(C, steps)
            close("positive half kernel", coeff.sum(axis=2), B)
            Z = np.trace(np.linalg.matrix_power(C, 2*steps))
            close("root law", (B*B).sum(), Z)
            W = B*B/Z
            u = np.arange(coeff.shape[2])
            L = 2*len(u)-1
            q = coeff/B[:, :, None]
            x = np.zeros((n, n, L))
            for a, b in product(range(n), repeat=2):
                x[a, b] = np.convolve(q[a, b], q[a, b])
            # The last half and the first sum are conditionally independent given W.
            F0 = np.einsum('ij,ijx,ijy->xy', W, x, q)
            close("path normalization", F0.sum(), 1.)
            for r in (-.2, -.07, 0., .04, .17):
                D = C*np.exp(r*U)
                T = D@D.T
                le(-1.e-11, np.linalg.eigvalsh(T).min())
                full = np.trace(np.linalg.matrix_power(T, steps))
                close("uniform real tilt", full/Z, F0.sum(axis=1)@np.exp(r*np.arange(L)))
            for s, t in product((-.31, -.11, 0., .45, 1.), repeat=2):
                def K(freq):
                    R = C*np.exp(2j*freq*U)
                    return np.linalg.matrix_power(R@R.T, steps//2)
                direct = np.exp(1j*s*np.arange(L))@F0@np.exp(2j*t*u)
                psi = np.sum(K(s/2)**2*K(t)/B)/Z
                close("shared slice denominator", psi, direct)
                phi = np.linalg.norm(K(t))**2/Z
                close("conjugate tilt", phi, np.sum(W*abs(q@np.exp(2j*t*u))**2))
                n_freq += 1
            for nu in (.18, .65, 1.1):
                t = nu*unit
                X = np.exp(1j*np.outer(t, np.arange(L)))
                Y = np.exp(2j*np.outer(t, u))
                psi = X@F0@Y.T
                A = np.einsum('ijx,sx->sij', coeff, np.exp(1j*np.outer(t, u)))
                D = np.einsum('ijx,sx->sij', coeff, Y)
                alt = np.einsum('sij,tij,ij->st', A**2, D, 1/B)/Z
                close("all compact modes", psi, alt)
                zz = np.linspace(-7., L+3., 9)
                yy = np.linspace(-4., 2*len(u)+2., 11)
                inv_z = np.exp(-1j*np.outer(zz, t))*(nu*wt)
                inv_y = np.exp(-1j*np.outer(yy, t))*(nu*wt)
                inferred = inv_z@alt@inv_y.T
                direct = (nu*pulse(nu*(zz[:, None]-np.arange(L))))@F0
                direct = direct@(nu*pulse(nu*(yy[:, None]-2*u))).T
                close("compact inversion", inferred, direct)
                n_test += inferred.size
    print(f"Transfer    {n_freq} two-tilt identities, {n_test} window inversions")


def wedge(A, degree):
    """Matrix of exterior power in the ordered basis of minors."""
    subsets = np.array(list(combinations(range(len(A)), degree)))
    index = A[subsets[:, None, :, None], subsets[None, :, None, :]]
    return np.linalg.det(index)


def svd_cut(A, r):
    U, s, V = np.linalg.svd(A, full_matrices=False)
    return (U[:, :r]*s[:r])@V[:r]


def integrand(args):
    denom = np.max(abs(args), axis=0)
    top = args[0]**2*args[1]
    result = np.divide(top, denom, out=np.zeros_like(top), where=denom > 0.)
    return denom, result


def singular_values():
    singular_tests = wedge_tests = point_tests = 0
    for n in (3, 4, 6, 9):
        i, j = np.indices((n, n))
        # All entries are positive, but the rare state can have very small weight.
        v = np.exp(-1.4*np.arange(n))
        v /= np.linalg.norm(v)
        U = .61*np.eye(n)+.39*np.outer(v, v)
        for m in (2, 3, 5, 8):
            steps = np.array_split(np.arange(2*m+1), m)
            X = np.linalg.matrix_power(U, 2*m+1)
            t = np.linalg.norm(X)
            close("trace denominator", t**2, np.trace(np.linalg.matrix_power(U, 4*m+2)))
            tilted = []
            for w in (.075, -.8, 1.72):
                blocks = []
                D = 0.
                for s in steps:
                    B = np.eye(n, dtype=complex)
                    for k in s:
                        phase = w*(np.sin((k+1)*(i-j))+np.cos(i+j+k)+i*j)
                        B = B@(U*np.exp(1j*phase))
                    real = np.linalg.matrix_power(U, len(s))
                    le(abs(B), real)
                    D = max(D, np.sum(real**2))
                    blocks.append(B)
                whole = np.linalg.multi_dot(blocks)
                tilted.append(whole/t)
                sig = np.linalg.svd(whole, compute_uv=False)
                local = np.linalg.svd(np.stack(blocks), compute_uv=False)
                for degree in range(1, n+1):
                    left = np.prod(sig[:degree])
                    right = np.prod(local[:, :degree])
                    le(sig[degree-1]**degree, left)
                    le(left, right)
                    le(right, (D/degree)**(m*degree/2))
                    le((sig[degree:]**2).sum(), D**m*degree**(1-m)/(m-1))
                    singular_tests += 1
                    if n < 7:
                        comp = np.linalg.multi_dot([wedge(C, degree) for C in blocks])
                        close("exterior product", comp, wedge(whole, degree))
                        close("singular product", np.linalg.norm(comp, 2), left)
                        wedge_tests += 1
            for a, b in combinations(tilted, 2):
                raw = np.array([a, b, X/t])
                N, base = integrand(raw)
                close("max denominator", N, X/t)
                for r in range(n+1):
                    approx = np.array([svd_cut(A, r) for A in raw])
                    N2, alt = integrand(approx)
                    e = np.max(abs(raw-approx), axis=0)
                    E = np.linalg.norm(e)
                    le(abs(base-alt), 4*np.maximum(N, N2)*e)
                    le(abs((base-alt).sum()), 4*(1+E)*E)
                    point_tests += 1
    print(f"Rank        {singular_tests} tails, {wedge_tests} exterior powers, "
          f"{point_tests} denominator checks")




def multiply(x, y, degree):
    polynomial = (0, 3, 7, 11, 19, 37)[degree]
    result = 0
    while x:
        if x & 1:
            result ^= y
        x >>= 1
        y <<= 1
        if y >= 2**degree:
            y ^= polynomial
    return result


def labels():
    pairs = 0
    for dim in range(1, 6):
        M = 2**dim
        H, radix = M**8, M**16
        assert (2*H+3)*M**4 < radix
        slopes = [[x+M*multiply(x, j, dim) for x in range(M)] for j in range(M)]
        table = {y: j for j in range(M) for y in slopes[j] if y}
        assert len(table) == M*(M-1)
        for j, V in enumerate(slopes):
            count = 0
            for a, b in product(range(M), repeat=2):
                z = V[a] ^ V[b]
                assert z == V[a ^ b]
                if not z:
                    count += 1
                else:
                    assert table[z] == j
                pairs += 1
            assert count == M
            # Encoded ordinary integer addition and even fillers. No observations
            # of the separate summands enter the decoder.
            for reveal in (0, 1, M):
                low = [((k+3*j+1) % M**4)*2+((V[-1] >> k) & 1)
                       for k in range(2*dim)]
                filler = [2*((k+1)*M**3 % H) for k in range(2*dim)]
                code = M*sum((a+b)*radix**k for k, (a, b) in enumerate(zip(low, filler)))
                code += M*reveal*radix**(2*dim)*(1+radix*j)
                units = code//M
                top = units//radix**(2*dim)
                if top:
                    assert top//radix//(top % radix) == j
                else:
                    read = sum((units//radix**k % radix % 2) << k for k in range(2*dim))
                    assert table[read] == j
        L = 8*2**(dim**3+8*dim)
        V = L**4
        assert 2*M < V and 8*V*F(M, L)*F(M, L**3) == 8*M*M
        q = 2*log(3)/V
        half_no = exp(((L//2-1)*L**3)*log1p(-q))
        block_no = exp((L//2-1)**4*log1p(-q))
        le(abs(half_no-1/3), 3/L)
        le(abs(block_no-3**(-1/8)), 3/L)
    for dim in (16, 18, 21, 32):
        M = 2**dim
        log_L = (3+dim**3+8*dim)*log(2)
        # Log of the residual bound on L^3 closed lines at shortest t.
        excess = 3*log_L+2*log(M)-2*M/log(M)**(1/3)
        assert excess < -10*log(M)
    assert (F(2, 3)**2/3)**2 == F(16, 729)
    p_star = (1-3**(-1/8))**5/3**4
    assert p_star*p_star > 0
    # Enumerate all binary incidence matrices independently of the count
    # by the 30 affine hyperplanes and their intersections.
    spans = Counter()
    for mask in range(1 << 16):
        basis = [0]*5
        for j in range(16):
            if mask & (1 << j):
                v = j+16
                while v:
                    pos = v.bit_length()-1
                    if not basis[pos]:
                        basis[pos] = v
                        break
                    v ^= basis[pos]
        if all(basis):
            spans[mask.bit_count()] += 1
    assert spans == {j: comb(16, j)-30*comb(8, j) for j in range(5, 17)}
    q = 3**(-1/8)
    p_span = sum(v*(1-q)**j*q**(16-j) for j, v in spans.items())/81
    assert p_span > p_star and 1.46e-7 < p_span**2 < 1.47e-7
    print(f"Labels      {pairs} exact pairs, 65536 subsets, four-axis bound {p_span**2:.5g}")


def four_directions():
    # Positive steps, including singular but nonnegative directions in the
    # spectator coordinate. Compare explicitly with the integrated trace.
    trials = 0
    for M, r, p in product((2, 4), (.06, .64), (.02, .57)):
        n = M*M
        u = np.full(n, p/n)
        u[0] += 1-p
        v = np.sqrt(u)
        pi0 = np.outer(v, v)
        C = (1-r)*np.eye(n)+r*pi0
        mark = np.bitwise_xor.outer(np.arange(n), np.arange(n))
        J = .965*np.eye(M)+.035/M
        # A normalized point marker with label-dependent law.
        prob = np.linspace(.1, .85, M)
        diag = np.sqrt(np.repeat(np.c_[prob, 1-prob][:, None, :], n, axis=1).ravel())
        for s in (-.08, -.025, 0., .08):
            D = C*np.exp(s*mark)
            witness = np.kron(np.kron(J, D@D.T), np.ones((2, 2)))
            weights = diag*np.exp(s*(np.arange(2*M*n) % 2))
            witnessed = witness*np.outer(weights, weights)
            le(0., witnessed.min())
            le(-1.e-8, np.linalg.eigvalsh(witnessed).min())
            if s == 0.:
                for steps in (2, 3, 6):
                    truth = np.trace(np.linalg.matrix_power(J, steps))*(1+(n-1)*(1-r)**(2*steps))
                    close("integrated trace", np.trace(np.linalg.matrix_power(witnessed, steps)),
                          truth)
            trials += 1
        for L in (4, 8, 32):
            B = np.linalg.matrix_power(C, L)
            close("two endpoint formula", B, pi0+(1-r)**L*(np.eye(n)-pi0))
            Z = np.trace(np.linalg.matrix_power(C, 2*L))
            two = B*B/Z
            close("endpoint trace", two.sum(), 1.)
            le(abs(two-np.outer(u, u)).sum()/2, 3*n*(1-r)**L)
            joint = C*np.linalg.matrix_power(C, 2*L-1).T/Z
            cost = joint.sum()-np.trace(joint)
            le(cost, r*(1-u@u))
            le(r*(1-u@u), 2*r*p)
    # Closed transverse lines cancel while longitudinal lines leave endpoints.
    L = 6
    coords = np.indices((L,)*4)
    for axis in range(4):
        y = (coords[axis]**2+3*coords[(axis+1) % 4]+coords[(axis-1) % 4]**2) % 16
        w = (y*11+3*coords[(axis+2) % 4]+1) % 16
        jump = (y ^ w) ^ (w ^ np.roll(y, -1, axis=axis))
        assert not np.any(np.bitwise_xor.reduce(jump, axis=axis))
        for cut in range(L):
            first = np.take(jump, np.arange(cut, cut+L//2) % L, axis=axis)
            value = np.bitwise_xor.reduce(first, axis=axis)
            diff = np.take(y, cut, axis=axis) ^ np.take(y, (cut+L//2) % L, axis=axis)
            assert np.array_equal(value, diff)
    blocks = np.array(list(product(range(2), repeat=4)), dtype=int)
    matrix = np.vstack([np.ones(16, dtype=int), blocks.T])
    cols = matrix[:, [0, 8, 4, 2, 1]]
    inv = np.eye(5, dtype=int)
    inv[0, 1:] = -1
    assert np.array_equal(cols@inv, np.eye(5))
    for j in range(96):
        raw = ((np.arange(45).reshape(9, 5)+j+3)**3) % 231
        change = (raw-raw % 2)//2
        move = np.vstack([inv@change[:5], change[5:]])
        assert abs(move).max() <= 5*abs(change).max()
        filler = ((np.arange(100).reshape(20, 5)+j)**2) % 701
        baseline = np.vstack([matrix@filler[:16], filler[16:]])
        modified = filler.copy()
        modified[[0, 8, 4, 2, 1, 16, 17, 18, 19]] += move
        comparison = np.vstack([matrix@modified[:16], modified[16:]])
        assert np.array_equal(raw+2*baseline, raw % 2+2*comparison)
    # Exhaust all nine binary uniform inputs for each pair of shifts.
    seeds = np.array(list(product(range(2), repeat=9)), dtype=int)
    observed = np.c_[seeds[:, :5]@cols.T, seeds[:, 5:]]
    observed[:, 1:5] += seeds[:, 5:]
    for offset in range(32):
        a = (offset >> np.arange(5)) % 2
        shift = np.r_[a, a[1:] ^ a[0]]
        code = ((observed+shift) % 2)@(2**np.arange(9))
        assert np.array_equal(np.sort(code), np.arange(512))
    for H in (3, 8):
        cube = set(product(range(H), repeat=2))
        for a, b in product(range(-H-1, H+1), repeat=2):
            alt = {(i+a, j+b) for i, j in cube}
            tv = 1-F(len(cube & alt), H*H)
            assert tv <= F(abs(a)+abs(b), H)
    print(f"Four axes   {trials} real steps, 96 joint fillings, {len(seeds)*32} binary outputs")


def moment_scales():
    positive = negative = 0
    for m in (6, 9, 19, 38):
        n = m//2
        x = (np.arange(3*m)+.25)**1.9
        for scale in (.004, .5, 50., 8000.):
            v = abs(x/scale)
            b = np.mean(np.minimum(1., np.array([
                np.minimum(1., np.roll(v, t)[:n]**2).sum() for t in range(len(x))])))
            for alpha in (.1, .25, .5, 1., 1.8, 2.):
                le(b, n*np.mean(v**alpha))
                positive += 1
    # Integrate the extremal CDF min(mass, A*t^b) by the substitution
    # u=w^32 in its inverse. Compare to the two pieces of the layer cake.
    points, weights = np.polynomial.legendre.leggauss(36)
    w, weights = (points+1)/2, weights/2
    for b, mass, A in product((.25, 1.), (.03, .25, 1.), (.01, 1., 39.)):
        cutoff = (mass/A)**(1/b)
        for theta in (1/32, 1/16, 1/8, 3/16, 7/32):
            low = theta*A*cutoff**(b-theta)/(b-theta)
            high = mass*cutoff**(-theta)
            integral = 32*mass*cutoff**(-theta)*(weights@w**(31-32*theta/b))
            close("negative Mellin moment", integral, low+high)
            close("negative scaling", integral, b/(b-theta)*A**(theta/b)*mass**(1-theta/b))
            negative += 1
    for t in (.25, .5, .75, 1.):
        for v in (.0001, .1, .8):
            # Integrate min(1,1/|x|^(4t)) on [-1/v,1/v].
            power = 4*t
            radius = 1/v
            if power == 1:
                close("borderline length", 2*(1+log(radius)), 2*(1-log(v)))
            else:
                finite = 2*(1+(1-radius**(1-power))/(power-1))
                le(finite, 8*t/(power-1))
    print(f"Moments     {positive} positive caps, {negative} Mellin layer integrals")


def controls():
    # Compact U(1) flat shifts, and the two inequivalent Maxwell sequences.
    L = 8
    a = np.sin(np.arange(L**4*4).reshape((L,)*4+(4,))**1.1)
    def curls(A):
        return np.array([A[..., i]+np.roll(A[..., j], -1, axis=i)
                         -np.roll(A[..., i], -1, axis=j)-A[..., j]
                         for i, j in combinations(range(4), 2)])
    for d in range(4):
        b = a.copy()
        b[..., d] += .219
        close("compact faces", np.exp(1j*curls(b)), np.exp(1j*curls(a)))
        close("winding", np.exp(1j*(b[..., d]-a[..., d]).sum(axis=d)),
              np.exp(.219j*L))
    for nc in (1, 3):
        for L in (16, 32, 48, 128):
            free = 3*nc*(L**4-1)
            assert F(free, 2*L**4) < F(3*nc, 2)
            # Momentum in one direction of the abelian 4d curl operator.
            derivative = np.array([np.exp(2j*pi/L)-1, 0., 0., 0.])
            curl = np.array([derivative[i]*np.eye(4)[j]-derivative[j]*np.eye(4)[i]
                             for i, j in combinations(range(4), 2)])
            root = np.linalg.eigvalsh(star(curl)@curl)
            close("Maxwell rank", root, np.array([0., 1., 1., 1.])*4*sin(pi/L)**2)
        for x in (1., 4., 16., 128.):
            spacing = x/2**18
            E = 2*asinh(sin(pi*spacing/x))/spacing
            close("square limit", x*E, 2*pi)
            close("fixed width", E, 2*pi/x)
        assert E < .05
    assert F(2**6, 3**3) == F(64, 27)
    z = exp(-.5)
    close("conformal determinant", (1+3*z)*(1+3*z**3)-(1+3*z*z)**2, 3*z*(1-z)**2)
    assert 2-40*F(1, 20) == 0
    spin = np.array([1, 1, 1, -1])
    for axis in range(4):
        order = [0, 1, 2, 3]
        order[axis], order[3] = order[3], order[axis]
        moved = spin[order]
        assert moved[axis] == -1 and np.count_nonzero(moved == -1) == 1
    for t in (.1, 1., 10.):
        boltzmann = np.exp(-t*np.array([.5, .5]))
        assert boltzmann@np.array([1, -1]) == 0 and boltzmann.sum() > 0
    # Fixing thermal thickness and fixing an integer time extent have
    # different continuum limits, neither is a fixed-aspect sequence.
    thickness = F(3, 4)
    for j in range(1, 20):
        u = 2**j
        spacing = F(1, 16*u)
        nt = thickness/spacing
        assert nt.denominator == 1 and nt*spacing == thickness
        assert 8*spacing == F(1, 2*u)
        assert (thickness/u)/(thickness/(u//2)) == F(1, 2)
        assert (16*u/spacing)*spacing/u == 16
    ratios = []
    for L in (16, 64, 1024, 8192):
        for k in (2*pi/L, pi/2):
            x = k*np.arange(L)
            close("mode norms", np.sin(x)**2+np.cos(x)**2, 1.)
        close("UV two-mode root", 8*sin(pi/4)**2, 4.)
        ratios.append(4*sin(pi/L)**2*log(L))
    assert all(x > y for x, y in zip(ratios, ratios[1:])) and ratios[-1] < .00001
    print("Controls    U(1), Maxwell orders, fluxes, spin, critical width, UV identities")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    text_check()
    geometry()
    tilts()
    tables()
    rational_tables()
    transfer()
    singular_values()
    labels()
    four_directions()
    moment_scales()
    controls()
    print("Largest normalized identity residual", max(ERROR.values()), max(ERROR, key=ERROR.get))
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
