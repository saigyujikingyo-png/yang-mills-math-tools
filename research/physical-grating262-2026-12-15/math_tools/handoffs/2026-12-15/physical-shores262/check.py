"""SHO finite table tests and Lean audit. No Wilson samples."""
from itertools import combinations, permutations, product
from math import comb
from fractions import Fraction as Fr
from pathlib import Path
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Mathlib cache required for --lean')
    path = here / 'Audit.lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Shores262\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Shores262\.(\w+)' does not depend on any axioms", proc.stdout))
    expected = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    assert len(expected) == len(set(expected)) == 47
    assert sorted(name for name, _ in results) == sorted(expected)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('SHO Lean declarations', len(expected))


def close(a, b, atol=3e-12):
    np.testing.assert_allclose(a, b, rtol=1.e-11, atol=atol)


def require_le(a, b, tol=3e-12):
    assert np.all(np.asarray(a) <= np.asarray(b) + tol), (a, b)



def prob(A, axis=None):
    return A / A.sum(axis=axis, keepdims=True)


def psd(A):
    close(A, A.T)
    require_le(0, np.linalg.eigvalsh(A))


def normalized(P):
    return P / np.sqrt(np.outer(P.sum(axis=1), P.sum(axis=0)))


def projection(weights, group):
    # Projection onto functions of a coarser negative record in counting l2.
    G = np.eye(max(group) + 1)[group]
    basis = np.sqrt(weights[:, None] / (weights @ G)) * G
    close(basis.T @ basis, np.eye(G.shape[1]))
    return basis @ basis.T


def channels():
    """SHO4–5 and SHO14–19. Use hidden Z and independently drawn mirror arms."""
    rng = np.random.default_rng(2620405)
    counts = [0]*7
    for bits in range(1, 5):
        q = 2**bits
        F = np.array(list(product((-1., 1.), repeat=bits))) / np.sqrt(bits)
        for nz in (2, 5, 13):
            for _ in range(6):
                pri = prob(rng.uniform(.01, 1., nz))
                # Arm data (x, extra known j2, extra hidden j1).
                J = prob(rng.uniform(.01, 1., (nz, q, 3, 2))**3, (1, 2, 3))
                A = J.sum(axis=(2, 3))
                m = pri @ A
                joint = A.T @ (pri[:, None]*A)
                T = normalized(joint)
                D = T - T@T
                psd(T)
                psd(D)
                require_le(np.linalg.eigvalsh(D), .25)
                # f is the column of scaled signs, V is its operator in counting l2.
                V = np.sqrt(m[:, None])*F
                u = A @ F
                h = (joint @ F)/m[:, None]
                N = V.T @ (np.eye(q)-T) @ V
                M = V.T @ D @ V
                psd(M)
                psd(N-M)
                close(N, F.T @ (m[:, None]*F) - u.T @ (pri[:, None]*u))
                close(np.trace(M), np.einsum('s,sx,sxi->', pri, A,
                                            (u[:, None, :]-h[None, :, :])**2))
                # Conditional second moment of the self-pair, before any trial test.
                C = F @ F.T
                var = np.einsum('s,sx,sy,xy->', pri, A, A, C*C)
                var -= pri @ ((u*u).sum(axis=1)**2)
                cov = np.einsum('sx,xi,xj->sij', A, F, F)-np.einsum('si,sj->sij', u, u)
                require_le(np.sum(N*N), np.einsum('s,sij->', pri, cov**2))
                require_le(np.einsum('s,sij->', pri, cov**2), var)
                counts[0] += 1
                a = np.trace(M)
                if a > 1.e-10:
                    roots = np.linalg.eigvalsh(T)
                    mid = ((roots >= a/2) & (roots <= 1-a/2)).sum()
                    require_le((a/2)**2, mid*np.sum(N*N))
                    c2 = bits*np.sum(N*N)
                    eig = bits*np.linalg.eigvalsh(M)
                    inside = ((eig >= a/4) & (eig <= 4*c2/a)).sum()
                    require_le(bits*a*a, 8*inside*c2)
                    counts[1] += 1
                # Include Z among negative data, leading to equality in SHO5.
                true = np.einsum('z,zx,za->xaz', pri, A, A)
                cond = true.sum(axis=0)
                reassembled = joint[:, :, None]*cond[None, :, :]/m[None, :, None]
                residual = true - reassembled
                base = m[:, None, None]*cond[None, :, :]
                R = (residual/np.sqrt(base)).reshape(q, -1)
                close(R@R.T, D)
                close(residual.sum(axis=2), 0.)
                close(residual.sum(axis=0), 0.)
                counts[2] += 1
                for p in (.05, .3, .65, .95):
                    W = np.broadcast_to((rng.random((q, q)) < p)[:, :, None], true.shape)
                    selected = rng.random(nz) < .7
                    weighted = pri*selected
                    mw = np.einsum('z,za,zai->', weighted, A, (u[:, None, :]-h)**2)
                    L = abs(residual[W]).sum()
                    bad = (true*(~W)*selected[None, None, :]).sum()
                    require_le(L**2, np.trace(D)*base[W].sum())
                    require_le(mw, 4*(L+bad))
                    counts[3] += 1
                # H has a genuine extra channel, the projector keeps one part only.
                P = A.T @ (pri[:, None]*J.reshape(nz, -1))
                H = normalized(P)
                psd(T-H@H.T)
                Pa = projection(P.sum(axis=0), np.arange(q*6)//6)
                Paj = projection(P.sum(axis=0), np.arange(q*6)//2)
                close(H@Pa@H.T, T@T)
                S = H-H@Paj
                psd(D-S@S.T)
                psd(H@Paj@H.T-T@T)
                raw = P.reshape(q, q, 3, 2)
                prod = np.outer(m, P.sum(axis=0))
                centered = raw-raw.sum(axis=3, keepdims=True)*prob(raw.sum(axis=0), -1)
                close(centered.reshape(P.shape), S*np.sqrt(prod))
                counts[4] += 1
                # Reorder by D, then test each rank. The rows may have either sign.
                ev, vec = np.linalg.eigh(D)
                for rank in range(q+1):
                    cut = vec[:, q-rank:]
                    B = (cut@(cut.T@S))*np.sqrt(prod)
                    err = centered.reshape(P.shape)-B
                    tail = ev[:q-rank].sum()
                    require_le(np.sum(err*err/prod), tail)
                    counts[5] += 1
                    for density in (.1, .8):
                        W = rng.random(P.shape) < density
                        require_le(abs(err[W]).sum()**2, tail*prod[W].sum())
                        counts[6] += 1
    return counts


def insertions_and_tilt():
    """Nonsymmetric insertions, posterior trimming, and finite return comparisons."""
    rng = np.random.default_rng(2620713)
    counts = [0]*3
    for d in range(2, 10):
        for gamma in (.03, .31, .64, .96):
            xi = np.sqrt(prob(rng.random(d)))
            S = gamma*np.eye(d) + (1-gamma)*np.outer(xi, xi)
            score = rng.uniform(-1, 1, (d, d))
            mean = xi @ (S*score) @ xi
            for s in (-1., -.8, -.3, .1, .7, 1.):
                t = (1-gamma)*s/8
                V = S*np.exp(t*(score-mean))
                require_le(np.linalg.norm(V, 2), 1+(4+32/(1-gamma))*t*t)
                counts[0] += 1
            for time, gap in product((1, 4, 10), (1, 2)):
                Sd = np.linalg.matrix_power(S, time)
                Sh = np.linalg.matrix_power(S, gap)
                K = Sd*rng.random((d, d))
                low = Sh/np.outer(xi, xi)
                for threshold in (.01, .1, .7, .99):
                    discarded = np.sum((low < threshold)*Sd*np.outer(xi, xi))
                    require_le(xi@K@xi, np.sum(K*Sh)/threshold+discarded)
                    counts[1] += 1
            P = prob(rng.random((d, 4, 4)))
            selected = P*rng.uniform(0., 1., P.shape)**6
            mass = selected.sum()
            Pstar = prob(selected)
            def independent(Z):
                return Z.sum(axis=1, keepdims=True)*Z.sum(axis=2, keepdims=True)/Z.sum(
                    axis=(1, 2), keepdims=True)
            Q = independent(P)
            Qstar = independent(Pstar)
            A = Pstar.sum(axis=1, keepdims=True)/P.sum(axis=1, keepdims=True)
            B = Pstar.sum(axis=2, keepdims=True)/P.sum(axis=2, keepdims=True)
            for cutoff in (.04, .2, .55):
                keep = (A >= cutoff) & (B >= cutoff)
                require_le(mass*cutoff**2*Q[keep], Qstar[keep])
                require_le(Pstar[~keep].sum(), 2*cutoff)
                counts[2] += 1
    return counts


def residual(P):
    # P[z,x,j] -> P-P[z,x]P[j|z].
    return P - P.sum(axis=2, keepdims=True)*prob(P.sum(axis=1, keepdims=True), 2)


def residual_first(P):
    # P[z,x,j,w,x2]; retain all of w incl. negative data j2.
    cond = prob(P.sum(axis=(1, 4), keepdims=True), 2)
    return P-P.sum(axis=2, keepdims=True)*cond


def residual_mixture():
    """Explicit matched marginals, noisy second-window reports, and signed cuts."""
    rng = np.random.default_rng(2622028)
    counts = [0]*6
    for size in (2, 3, 4):
        nz, nx, nj = 4, size, 3
        for _ in range(8):
            base = prob(rng.uniform(.1, 1., (nz, nx, nj)))
            delta = rng.uniform(-1., 1., base.shape)
            delta = delta-delta.mean(axis=1, keepdims=True)
            delta = delta-delta.mean(axis=2, keepdims=True)
            delta *= .8*np.min(base/abs(delta))
            laws = np.stack([base+delta, base-delta, prob(rng.random(base.shape)),
                             prob(rng.random(base.shape))])
            r = np.array([residual(P) for P in laws])
            close(r[0]-r[1], laws[0]-laws[1])
            close(r.sum(axis=2), 0.)
            close(r.sum(axis=3), 0.)
            for i, j in product(range(4), repeat=2):
                require_le(np.sum(abs(r[i]-r[j])), 4*np.sum(abs(laws[i]-laws[j])))
                counts[0] += 1
            # A deliberately coarser report w cannot distinguish columns 0,1.
            negative_class = np.array([0, 0, 1, 2])
            markers = np.array([0, 1, 0, 1])
            for noise in (1.e-7, .01, .04, .15):
                wlaw = (1-noise)*np.eye(3)[negative_class]+noise/3
                xlaw = (1-noise)*np.eye(2)[markers]+noise/2
                L = np.einsum('lw,lb->lwb', wlaw, xlaw)
                Q = np.einsum('lzxj,lwb->zxjwb', laws, L)/len(laws)
                predicted = np.einsum('lzxj,lwb->zxjwb', r, L)/len(laws)
                e = np.max(1-wlaw[np.arange(4), negative_class])
                eprime = np.max(1-L[np.arange(4), negative_class, markers])
                V = residual_first(Q)
                require_le(abs(V-predicted).sum(), 4*e)
                # With w left out of the projection this need not tend to zero.
                wrong = Q-Q.sum(axis=2, keepdims=True)*prob(
                    Q.sum(axis=(1, 3, 4), keepdims=True), 2)
                if noise < 1.e-6:
                    assert abs(wrong-predicted).sum() > 1.e-3
                    counts[1] += 1
                perturb = prob(rng.random(Q.shape))
                P = (1-noise)*Q+noise*perturb
                change = abs(P-Q).sum()
                R = residual_first(P)
                require_le(abs(R-V).sum(), 4*change)
                require_le(abs(R-predicted).sum(), 4*(change+e))
                counts[2] += 1
                # The shared y is one binary coordinate of z. The other is a.
                for ell in (0, 1):
                    w, b = negative_class[ell], markers[ell]
                    section = R[:, :, :, w, b]
                    target = r[ell]*L[ell, w, b]/4
                    require_le(abs(section-target).sum(), 4*(e+change)+2*eprime)
                    counts[3] += 1
                    # SVD tails lower-bound rank distances in the full l1 norm.
                    for rank in (0, 1, 2):
                        A = section.reshape(2, 2, nx, nj).transpose(0, 2, 1, 3)
                        A = A.reshape(2, nx, -1)
                        target0 = r[ell].reshape(2, 2, nx, nj).transpose(0, 2, 1, 3)
                        target0 = target0.reshape(2, nx, -1)
                        loss = 0.
                        svlower = 0.
                        for row, goal in zip(A, target0):
                            U, s, Vt = np.linalg.svd(row, full_matrices=False)
                            approximation = (U[:, :rank]*s[:rank])@Vt[:rank]
                            loss += abs(row-approximation).sum()
                            svlower += np.linalg.norm(np.linalg.svd(goal, compute_uv=False)[rank:])
                            counts[4] += 1
                        require_le(svlower/4-4*(change+e+eprime), loss)
                        counts[5] += 1
    return counts


def tensor_checks():
    """Middle and small roots have different costs, even for Bernoulli data."""
    sizes = [0, 0, 0]
    for lam in (.1, .28, .5, .75, .91):
        for n in range(1, 13):
            roots = np.array([lam**i for i in range(n+1)])
            mult = np.array([comb(n, i) for i in range(n+1)])
            defect = roots*(1-roots)
            close(mult@defect, (1+lam)**n-(1+lam**2)**n)
            require_le(n*lam*(1-lam), mult@defect)
            sizes[0] += 1
            if n <= 6:
                single = .5*np.array([[1+lam, 1-lam], [1-lam, 1+lam]])
                T = np.ones((1, 1))
                for _ in range(n):
                    T = np.kron(T, single)
                V = np.array(list(product((-1., 1.), repeat=n)))/np.sqrt(n*2**n)
                M = V.T@(T-T@T)@V
                close(n*M, lam*(1-lam)*np.eye(n))
                sizes[1] += 1
    for m in (4, 16, 64, 256, 4096):
        t = Fr(1, 4*m)
        assert m*t*(1-t) == Fr(1, 4)-Fr(1, 16*m)
        assert m*(t*(1-t))**2 <= Fr(1, 16*m)
        sizes[2] += 1
    return sizes


def partial_injections():
    """SHO33–35. Exact size bias, independent sign tables, and the growing alphabet."""
    counts = [0]*4
    m = 4
    maps = [dict(zip(domain, image))
            for domain in combinations(range(m), m//2)
            for image in permutations(range(m), m//2)]
    hist = [0]*(m+1)
    for l, r in product(maps, repeat=2):
        composition = {i: r[j] for i, j in l.items() if j in r}
        assert len(set(composition.values())) == len(composition)
        hist[len(composition)] += 1
        counts[0] += 1
    for m in (2, 4, 6, 8, 12, 16, 24, 32):
        law = [Fr(i == m) for i in range(m+1)]
        half = m//2
        for f in range(1, 8):
            new = [Fr(0)]*(m+1)
            for present, mass in enumerate(law):
                if mass:
                    for nxt in range(max(0, half+present-m), min(present, half)+1):
                        new[nxt] += mass*Fr(comb(present, nxt)*comb(m-present, half-nxt),
                                            comb(m, half))
            law = new
            assert sum(law) == 1
            if m == 4 and f == 2:
                assert law == [Fr(z, len(maps)**2) for z in hist]
            mean = Fr(m, 2**f)
            true = [v*i/mean for i, v in enumerate(law)]
            assert sum(true) == 1 and not true[0]
            assert sum(true[i]/i for i in range(1, m+1)) <= 1/mean
            for B in range(m+1):
                assert sum(true[:B+1]) <= B/mean
                counts[1] += 1
            # Condition on N viable inputs. Count the frequency of one fixed output,
            # a binomial variable; all K outputs have identical marginals.
            for alphabet in (2, 4, 8, 16):
                err = Fr(0)
                for N in range(1, m+1):
                    if not true[N]:
                        continue
                    table_err = alphabet*sum(
                        Fr(comb(N, s)*(alphabet-1)**(N-s), alphabet**N)
                        * abs(Fr(s, N)-Fr(1, alphabet)) for s in range(N+1))
                    assert table_err**2 <= Fr(alphabet, N)
                    err += true[N]*table_err
                    counts[2] += 1
                assert err**2 <= alphabet/mean
                counts[3] += 1
    return counts



def weighted_and_masked():
    """SHO11,28a: best common predictor and removal of whole Y fibres."""
    rng = np.random.default_rng(2621128)
    counts = [0]*4
    for _ in range(20):
        n, m, k = 6, 5, 4
        zy = prob(rng.uniform(.1, 1., (n, k)))
        # Arms emit (x,j2,j1) independently given y,z.
        kernel = prob(rng.random((n,k,m,2,3))**2, (2, 3, 4))
        event = rng.random((n, k)) < .6
        f = rng.choice((-1., 1.), size=(m, 4))/2
        tails = []
        wmass = []
        umass = []
        losses = []
        rlosses = []
        for y in range(n):
            pi = prob(zy[y])
            S = kernel[y]
            A = S.sum(axis=(2, 3))
            u = A @ f
            weight = pi*event[y]
            raw = S.reshape(k, -1)
            marginal = weight @ raw
            mean = np.divide(raw.T@(weight[:, None]*u), marginal[:, None],
                             out=np.zeros((raw.shape[1], 4)), where=marginal[:, None] > 0)
            def mse(z):
                return np.einsum('i,ij,ijv->', weight, raw, (u[:, None, :]-z[None, :, :])**2)
            for group in (np.arange(m*6)//6, np.arange(m*6)//3, np.arange(m*6)):
                G = np.eye(max(group)+1)[group]
                coarse = raw @ G
                naive = G @ (coarse.T@(pi[:, None]*u)/(pi@coarse)[:, None])
                close(mse(naive), mse(mean) + (marginal[:, None]*(naive-mean)**2).sum())
                counts[0] += 1
            joint = A.T @ (pi[:, None]*raw)
            T = normalized(A.T @ (pi[:, None]*A))
            D = T - T@T
            H = normalized(joint)
            projection_group = np.arange(m*6)//3
            R = H@(np.eye(m*6) - projection(joint.sum(axis=0), projection_group))
            prod = np.outer(joint.sum(axis=1), joint.sum(axis=0))
            root = np.sqrt(prod)
            W = (rng.random((m,m*2)) < .45)[:, projection_group]
            require_le(abs((R*root)[W]).sum(), 2*joint[W].sum())
            counts[1] += 1
            eig, vec = np.linalg.eigh(D)
            rank = 1
            tail = eig[:-rank].sum()
            trunc = vec[:, -rank:]
            loss = abs(((R-trunc@(trunc.T@R))*root)[W]).sum()
            require_le(loss**2, tail*prod[W].sum())
            tails.append(tail)
            wmass.append(joint[W].sum())
            umass.append(prod[W].sum())
            losses.append(loss)
            rlosses.append(abs((R*root)[W]).sum())
            counts[2] += 1
        wy = zy.sum(axis=1)
        for cutoff in np.quantile(tails, [0., .25, .5, .9, 1.]):
            large = np.asarray(tails) > cutoff
            error = wy @ np.where(large, rlosses, losses)
            require_le(error, 2*(wy*large)@wmass + np.sqrt(cutoff*(wy@umass)))
            counts[3] += 1
    return counts


def nested_crossings():
    """SHO36–43 on noncommuting conditioned chains, with a separate mirror copy."""
    counts = [0]*8
    rng = np.random.default_rng(2623843)
    for n, dim, noise in product((5, 8), (4, 6, 9), (.00001, .004, .08)):
        # The unobserved slice Z has three possible values.
        pi = prob(rng.random(3))
        initial = prob(rng.random((3, dim))**3., 1)
        forward = [initial]
        mass = [pi@initial]
        trans = []
        for _ in range(n):
            P = np.eye(dim)[rng.permutation(dim)]*(1-noise)+noise*prob(
                rng.random((dim, dim)), 1)
            trans.append(P)
            forward.append(forward[-1]@P)
            mass.append(pi@forward[-1])
        bits = rng.choice((-1., 1.), size=(dim, n))/np.sqrt(n)
        flag = rng.random(dim) < .75
        f = [None]*n+[bits]
        g = [None]*n+[bits*flag[:, None]]
        for j in reversed(range(n)):
            f[j] = trans[j] @ f[j+1]
            g[j] = trans[j] @ g[j+1]
        T = [normalized(B.T@(pi[:, None]*B)) for B in forward]
        F = [q*np.sqrt(m[:, None]) for q, m in zip(f, mass)]
        G = [q*np.sqrt(m[:, None]) for q, m in zip(g, mass)]
        fixed = F[-1].T @ T[-1] @ F[-1]
        N = F[-1].T @ F[-1] - fixed
        for j in range(n+1):
            close(F[j].T@T[j]@F[j], fixed)
            D = T[j] - T[j] @ T[j]
            M = F[j].T@D@F[j]
            psd(M)
            psd(N-M)
            counts[0] += 1
        for h in range(1, n//2+1):
            cost = []
            for j in range(n-h+1):
                step = np.eye(dim)
                for U in trans[j:j+h]:
                    step = step@U
                joint = mass[j][:, None]*step
                K = normalized(joint)
                close(T[j+h], K.T@T[j]@K)
                close(F[j], K@F[j+h])
                close(G[j], K@G[j+h])
                B = K@K.T
                W = np.eye(dim)-B
                dual = T[j]-T[j]@T[j]
                # Insert every possible intermediate cut. Its reflection defect
                # dominates the transported outer one, with an exact PSD remainder.
                partial = np.eye(dim)
                for mid in range(j+1, j+h+1):
                    partial = partial @ trans[mid-1]
                    L = normalized(mass[j][:, None]*partial)
                    psd(L@L.T - B)
                    intermediate = T[mid]-T[mid]@T[mid]
                    added = L.T@T[j]@(np.eye(dim)-L@L.T)@T[j]@L
                    close(intermediate, L.T@dual@L+added)
                    psd(added)
                    counts[7] += 1
                singular, vectors = np.linalg.eigh(B)
                diff = 0.
                for vectors0, maps in [(f,F), (g,G)]:
                    d2 = np.sum((vectors0[j][:,None,:]-vectors0[j+h][None,:,:])**2, axis=2)
                    change = np.sum(maps[j+h]**2)-np.sum(maps[j]**2)
                    close(change, np.sum(joint*d2))
                    require_le(np.trace(maps[j].T@W@maps[j]), change)
                    diff += change
                cost.append(diff)
                counts[1] += 1
                a = np.trace(F[j].T@dual@F[j])
                for eps in (.0002, .03, .37):
                    top = vectors[:, singular >= 1-eps]
                    P = top@top.T
                    remain = np.eye(dim)-P
                    require_le(eps*np.sum((remain@F[j])**2), diff)
                    vals, eig = np.linalg.eigh(P@dual@P)
                    threshold = max(a/16, 1.e-10)
                    qvec = eig[:, vals >= threshold]
                    Q = qvec@qvec.T
                    psd(P-Q)
                    residual = (np.eye(dim)-Q)@F[j]
                    dist2 = np.trace(residual.T@dual@residual)
                    require_le(dist2, (.5*np.linalg.norm(remain@F[j])+np.sqrt(threshold))**2)
                    if dist2 <= a/4:
                        require_le((3*a/4)**2, qvec.shape[1]*np.sum(N*N))
                        counts[2] += 1
                    counts[3] += 1
                    tau, s = .4, .68
                    R = 3.2
                    def kernel(U,V):
                        def gate(x):
                            return np.clip(8*(np.linalg.norm(x,axis=1)-s+tau/4)/tau,0.,1.)
                        d2 = np.sum((U[:,None,:]-V[None,:,:])**2,axis=2)
                        return np.outer(gate(U),gate(V))*np.exp(-R*d2)
                    gram = kernel(g[j],g[j])
                    gram2 = kernel(g[j+h],g[j+h])
                    cross = kernel(g[j],g[j+h])
                    A = np.sqrt(np.outer(mass[j],mass[j]))*gram
                    psd(A)
                    feature_loss = np.trace(A)+mass[j+h]@np.diag(gram2)-2*np.sum(cross*joint)
                    require_le(eps*np.trace(remain@A), np.trace(W@A))
                    require_le(np.trace(W@A), feature_loss)
                    require_le(feature_loss,(64/tau**2+2*R)*diff)
                    require_le(np.trace(P@A)**2,top.shape[1]*np.sum(A*A))
                    active = np.linalg.norm(g[j],axis=1)>s-tau/4
                    if active.any():
                        prob_rows = g[j][active]
                        directions = prob_rows/np.linalg.norm(prob_rows,axis=1,keepdims=True)
                        caps = ((directions@g[j].T)>=s-tau/2) @ mass[j]
                        require_le(np.sum(A*A), caps.max()+np.exp(-R*tau*tau/8))
                        counts[4] += 1
                    counts[5] += 1
            require_le(sum(cost),2*h)
            require_le(len(cost)/2, np.sum(np.array(cost)<=8*h/n))
            counts[6] += 1
    return counts


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    print('SHO4,5,14–19 conditional projections and spectral cutoffs', channels())
    print('SHO7,10,13 nonsymmetric insertions, return, trimming', insertions_and_tilt())
    print('SHO20–28 matched laws, lost conditioning, signed sections', residual_mixture())
    print('SHO19,30,35 binary products and diffuse roots', tensor_checks())
    print('SHO33–34 injection pairs, tails, counts, sign laws', partial_injections())
    print('SHO11,28a best common predictor, signed residual on masked Y', weighted_and_masked())
    print('SHO36–44 markers, chains, common subspaces, Gaussian features, intermediate cuts', nested_crossings())
    if sys.argv[1:]:
        lean()
