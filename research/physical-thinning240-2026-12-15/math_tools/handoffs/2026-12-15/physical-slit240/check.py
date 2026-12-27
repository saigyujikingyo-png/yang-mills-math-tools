"""Offline checks of the TSL finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Slit240\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Slit240\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 47
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


rng = np.random.default_rng(240239)
errors = []


def close(x, y, tol=2.e-10):
    residual = np.max(np.abs(np.asarray(x) - np.asarray(y)))
    errors.append(residual)
    assert residual < tol, (residual, tol)


def check_le(x, y, tol=2.e-10):
    diff = np.max(np.asarray(x) - np.asarray(y))
    assert diff <= tol, diff


def prob(x, axis=None):
    return x/x.sum(axis=axis, keepdims=True)


def white(p):
    return p/np.sqrt(p.sum(axis=0)[None, :]*p.sum(axis=1)[:, None])


def real_sqrt(a):
    x, v = np.linalg.eigh(a)
    check_le(0., x)
    return (v*np.sqrt(np.maximum(x, 0)))@v.T


def transferred(m, rep, k):
    # Cyclic orbits with an additional two-state coordinate.
    n = 2*m
    z = rng.random((n, n))/n
    A = (z+z.T)/2
    H = np.diag(A.sum(axis=1)+rng.random(n))-A
    H = sum(np.roll(H, (2*j, 2*j), axis=(0, 1)) for j in range(m))/m
    H += np.eye(n) - (np.roll(np.eye(n), 2, 0)+np.roll(np.eye(n), -2, 0))/2
    eig, V = np.linalg.eigh(H)
    eig = (eig-eig[0])*10**(-2+.18*rep)
    S = (V*np.exp(-eig/k))@V.T
    assert S.min() > 0
    return S


def heat_pair(S, k, j):
    N = 4*k
    heat = np.linalg.matrix_power
    raw = heat(S, N)
    K = np.trace(raw)
    V = heat(S, N//2)
    n = V / np.linalg.norm(V, axis=1)[:, None]
    pi = np.diag(raw)/K
    close(n.T@(pi[:, None]*n), raw/K)
    short, back = heat(S, j), heat(S, N-j)
    d = np.sqrt(np.diag(back))
    P = short*back/K
    Q = short*np.outer(d, d)/K
    delta = np.trace(back)/K-1
    check_le(P, Q)
    check_le(Q.sum()-1, delta)
    close(P.sum(axis=1), pi)
    close(abs(Q-P).sum(), Q.sum()-1)
    dist2 = np.maximum(0., 2-2*(n@n.T))
    check_le(np.sum(P*dist2), 4*(1-np.trace(raw@short)/K))
    return P, Q, pi, n, delta


def feature(pi, v, b, half, cutoff):
    # Keep the feature matrix through its Gram matrix, even for high powers.
    eigen, V = np.linalg.eigh(v.T@(pi[:, None]*v))
    eigen = np.maximum(eigen, 0.)
    y = v@V[:, eigen <= cutoff]
    alpha = np.linalg.norm(v-v[half], axis=1)/2
    t = (y*y).sum(axis=1)
    c = (y@y.T)**2@pi
    check_le(c, cutoff*t)
    gate = np.clip(8*(t-.75), 0., 1.)*np.clip(4*(alpha-.25), 0., 1.)
    overlap = v@v.T
    dist2 = np.maximum(0., 2-2*overlap)
    close(t@pi, eigen[eigen <= cutoff].sum())
    m = math.ceil(b*b)
    gram = (y@y.T)**2 * np.outer(gate, gate)*overlap**m
    Fv = real_sqrt(gram)
    close(Fv@Fv.T, gram)
    check_le(0., gram)
    check_le(gram, 1.)
    check_le(1.-pi@np.diag(gram), 8*(1.-pi@t)+pi@(alpha < .5))
    changes = np.diag(gram)[None, :]+np.diag(gram)[:, None]-2*gram
    check_le(changes, 576*b*b*dist2, tol=1.e-8)
    near = dist2 <= .25
    p = near@pi
    check_le(p*(gate > 0), 16*c)
    check_le(np.linalg.eigvalsh(Fv.T@(pi[:, None]*Fv))[-1], max(gram@pi))
    check_le((gram*(~near))@pi, 2*c/b)
    return gram, Fv, p, c, dist2, alpha, gate


def rank_projection(J, x, y, theta):
    # J is the conditional joint, x and y have a common feature space.
    p, q = J.sum(axis=1), J.sum(axis=0)
    data = np.sqrt(p[:, None])*x
    U, sigma, _ = np.linalg.svd(white(J), full_matrices=False)
    keep = sigma**2 >= 1.-theta
    A = U[:, keep]
    coeff = A.T@data
    # The projector below depends on both marginals, as in the proof.
    _, z, W = np.linalg.svd(coeff, full_matrices=False)
    B = W[z > 1.e-13]
    proj = B.T@B
    err = np.square(data-data@proj).sum()
    spectral = np.square(data-A@coeff).sum()
    check_le(err, spectral)
    prediction = (J.T@x)/q[:, None]
    conditional = np.square(data).sum()-np.sum(q[:, None]*prediction**2)
    chord = (p@(x*x).sum(axis=1)+q@(y*y).sum(axis=1)
             - 2.*np.sum((J@y)*x))
    check_le(theta*spectral, conditional)
    check_le(conditional, chord)
    return keep.sum(), proj


def kernels():
    trials = filtered = masks = 0
    for m in (2, 4, 8, 16, 32):
        for rep in range(14):
            k = 3+rep % 5
            S = transferred(m, rep, k)
            for lag in (1, 2, k):
                P, Q, pi, v, delta = heat_pair(S, k, lag)
                half = (np.arange(2*m)+m) % (2*m)
                for b in (1., 2.25, 7., 24.):
                    cut = (1., 1.2/(2*m), 4./(2*m))[rep % 3]
                    gram, f, p, c, ds, alpha, gate = feature(pi, v, b, half, cut)
                    # Finite orbit correction 1/m is retained.
                    gauss = np.exp(-.5*b*b*ds)*(ds <= .25)
                    check_le(gauss@(pi*alpha), 1./m+5*math.sqrt(2*math.pi)*p/b)
                    check_le((gram*(ds <= .25))@pi, 4./m+60*p/b)
                    check_le(gram@pi, 4./m+1000*cut/b)
                    check_le(np.sum(Q*(1-gram)), np.sum(P*(1-gram))+delta)
                    trials += 1
                    if b not in (1., 7.) or m > 16:
                        continue
                    corrected = np.zeros_like(P)
                    for a in range(2):
                        for z in range(3):
                            i = np.arange(2*m) % 2 == a
                            j = np.arange(2*m) % 3 == z
                            cell = np.ix_(i, j)
                            J = prob(Q[cell])
                            corrected[cell] = J*P[cell].sum()
                            for theta in (.001, .1, .8):
                                rank, L = rank_projection(J, f[i], f[j], theta)
                                check_le(np.trace(L), rank)
                                filtered += 1
                            masks += 1
                    close(corrected.sum(), 1.)
                    check_le(corrected, Q)
                    check_le(abs(corrected-P).sum(), 2*delta)
    print("TSL majorant and Schur tests", trials, "masks", masks,
          "conditional eigenspaces", filtered)


def masked_heat():
    # The slow cycle is the sum of two letters. Give different letters at
    # different times. This model has exact erasure but no spatial action.
    pairs = 0
    for m in (4, 8, 16):
        a, g = np.array(list(product(range(m), repeat=2))).T
        label = (a+g) % m
        for tempo in (.005, .08, .7):
            W = np.roll(np.eye(m), 1, axis=0)
            e, V = np.linalg.eigh(np.eye(m)-(W+W.T)/2)
            k = 32
            slow = (V*np.exp(-tempo*e/k))@V.T
            S = slow[label[:, None], label[None, :]]/m
            for lag in (1, 4, 8):
                P, Q, pi, v, _ = heat_pair(S, k, lag)
                # Index h of the half turn corresponds to shifting g.
                half = a*m+(g+m//2) % m
                gram, _, *_ = feature(pi, v, 2., half, 1.)
                # Factor the distinct rows only. A large null space of a
                # repeated Gram matrix would amplify sqrt-roundoff.
                f = real_sqrt(gram[:m, :m])[label]
                close(f@f.T, gram)
                C = f.T@(pi[:, None]*f)
                bound = np.linalg.eigvalsh(C)[-1]
                for i in range(m):
                    x = a == i
                    for j in range(m):
                        y = g == j
                        cell = np.ix_(x, y)
                        pp, qq = prob(P[cell]), prob(Q[cell])
                        close(P[cell].sum(), 1./m**2)
                        close(pp.sum(axis=1), 1./m)
                        close(pp.sum(axis=0), 1./m)
                        close(f[x].T@f[x]/m, C)
                        order = np.argsort(label[x])
                        other = np.argsort(label[y])
                        close(qq[order][:, other]*m, np.linalg.matrix_power(slow, lag))
                        for theta in (.001, .05):
                            rank, L = rank_projection(qq, f[x], f[y], theta)
                            check_le(np.trace(C@L), bound*rank)
                        pairs += 1
    print("TSL staggered openings with exact erasure", pairs)


def endpoint_tv(P, candidate, x, y, threshold):
    # The candidate need only be a nonnegative ordinary low-rank matrix.
    M = candidate@y
    _, z, V = np.linalg.svd(M, full_matrices=False)
    V = V[z > 1.e-13]
    s = np.linalg.norm(x@V.T, axis=1)
    assert len(V) <= np.linalg.matrix_rank(candidate, tol=1.e-11)
    gram = x@y.T
    check_le(0., gram)
    check_le(gram, 1.)
    check_le((candidate*gram).sum(axis=1), s*candidate.sum(axis=1))
    bound = np.sum(P*(1-gram))+threshold+P[s > threshold].sum()
    check_le(np.minimum(P, candidate).sum(), bound)


def rectangle():
    # Site reflection on an ordinary Ising circle, two real steps in a short
    # band and a return of N-2 steps. All configurations of the band occur.
    L = 6
    bits = np.array(list(product((0, 1), repeat=L)))
    row = 2*bits-1
    m = len(row)
    cut1 = np.eye(4)[2*bits[:, 1]+bits[:, 5]]
    cut2 = np.eye(4)[2*bits[:, 2]+bits[:, 4]]
    walls = np.einsum("ia,ib->iab", cut1, cut2)
    spin = np.array([-1., 1.])
    cells = reflection = enumerated = replacements = 0
    positive_dependence = positive_defect = 0.
    for k, beta in ((2, .24), (3, .52), (3, .82)):
        mag = np.sum(row*np.roll(row, 1, axis=1), axis=1)
        S = np.exp(beta*(row@row.T+.5*(mag[:, None]+mag[None, :])))
        S /= np.linalg.eigvalsh(S)[-1]
        N = 4*k
        ret = np.linalg.matrix_power(S, N-2)
        K = np.trace(S@S@ret)
        D = np.sqrt(np.diag(ret))
        base = S[:, :, None]*S.T[None, :, :]/K
        P = base*ret[:, None, :]
        Q = base*np.outer(D, D)[:, None, :]
        close(P.sum(), 1.)
        check_le(P, Q)
        enumerated += m**3
        # K(l,r) = A(l,z) A(r,z) summed over a two-state label z.
        local = np.exp(beta*np.outer(spin, spin))
        A = real_sqrt(local)
        assert A.min() > 0.
        label = np.einsum('iz,jz->ijz', A, A)/local[:, :, None]
        close(label.sum(axis=2), 1.)
        forward = label[bits[:, 1], bits[:, 2]]
        backward = label[bits[:, 5], bits[:, 4]]
        pair = np.einsum('ij,ik->ijk', forward, backward).reshape(m, 4)
        prior = prob(.1+rng.random((16, 2)), 1)

        def bottom(i, j):
            return 8*bits[:, i, None]+4*bits[:, j, None]+2*bits[None, :, i]+bits[None, :, j]

        plus = prior[bottom(1, 2)]
        minus = prior[bottom(5, 4)]
        for level in (.12, .5, 1., 1.6, 2.3, 3.7, 16.):
            x = np.sum(forward[None, :, None, :]*(
                forward[None, :, None, :] <= level*plus[:, None, :, :]), axis=3)
            y = np.sum(backward[None, :, None, :]*(
                backward[None, :, None, :] <= level*minus[:, None, :, :]), axis=3)
            close(np.sum(P*x), np.sum(P*y))
            gap = np.sum(P*x*y)-np.sum(P*x)**2
            check_le(0., gap)
            positive_dependence = max(positive_dependence, gap)
            reflection += 1
        hat = np.zeros_like(P)
        ids = np.arange(m)
        for l in ids[bits[:, 0] == 0]:
            for r in ids[bits[:, 3] == 0]:
                a = [l, l+32]
                b = [r, r+4]
                cell = np.ix_(a, ids, b)
                p, q = prob(P[cell]), prob(Q[cell])
                hat[cell] = P[cell].sum()*q
                J = np.einsum("gih,iab->gabh", q, walls)
                gh = J.sum(axis=(1, 2))
                gu = J.sum(axis=(2, 3))
                uv = J.sum(axis=(0, 3))
                vh = J.sum(axis=(0, 1))
                left = prob(gu, 0)
                right = prob(vh, 1)
                close(gh, left@uv@right)
                close(white(gh), white(gu)@white(uv)@white(vh))
                spectrum = lambda x: np.linalg.svd(white(x), compute_uv=False)
                for stage in (gu, uv, vh):
                    check_le(spectrum(gh), spectrum(stage)[:2])
                alt = prob(rng.random((4, 2))@rng.random((2, 4)))
                check_le(np.minimum(uv, alt).sum(),
                         np.minimum(gh, left@alt@right).sum())
                # The label breaks communication under Q. Check on every
                # pair of actual openings, without renormalizing the P sample.
                q_joint = np.einsum('gih,iz->gzh', q, pair)
                p_joint = np.einsum('gih,iz->gzh', p, pair)
                def glue(w):
                    return np.einsum('gz,zh->gzh', w.sum(axis=2),
                                     prob(w.sum(axis=0), 1))
                close(q_joint, glue(q_joint))
                # Selecting one column on each wall replaces both K by
                # rank-one kernels. Rank remains one for the endpoint pair.
                assert np.linalg.matrix_rank(q_joint[:, 0, :], tol=1.e-12) == 1
                positive_defect = max(positive_defect, abs(p_joint-glue(p_joint)).max())
                fv = np.eye(2)
                prediction = prob(q_joint.sum(axis=0), 1)@fv
                t = fv@prediction.T
                close(np.sum(q_joint*t[:, :, None]), np.trace(gh))
                rho = np.outer(plus[l, r], minus[l, r]).reshape(4)
                mode = .7+1.2*rng.random()
                low = pair <= mode*rho[None, :]
                num = np.einsum('gih,iz->gz', p, pair*low)
                capped = np.minimum(1., mode*((t*t)@rho))
                check_le(np.sum(num*t*t), p.sum(axis=(1, 2))@capped)
                check_le(num.sum(), 1-np.sum(p_joint*t[:, :, None]**2)
                         + p.sum(axis=(1, 2))@capped)
                cells += 1
        close(hat.sum(), 1.)
        check_le(hat, Q)
        delta = Q.sum()-1.
        for scale in (.1, 1., 2., 4., 13., 100.):
            x = scale*forward[None, :, 0, None]
            y = scale*backward[None, :, 0, None]
            v = np.sum(P*np.minimum(1., x))
            w = x*y
            mass = np.sum(hat*w)
            check_le(v*v, delta+np.sum(hat*np.minimum(1., w)))
            check_le((v*v-delta)/max(1., mass),
                     np.minimum(hat, hat*w/mass).sum())
            check_le(mass**2, np.sum(Q*x*x)*np.sum(Q*y*y))
            replacements += 1
    assert positive_dependence > 1.e-6 and positive_defect > 1.e-6
    print("TSL Ising band configurations", enumerated, "conditional cells", cells,
          "mirror tests", reflection, "replacements", replacements)


def rank_tv_channels():
    rank_tests = channels = 0
    for n, d in product((4, 7, 13, 31), (2, 5)):
        for _ in range(28):
            x = rng.random((n, d))
            x /= np.linalg.norm(x, axis=1)[:, None]
            p = prob(np.exp(40*(x@x.T-1))*rng.random((n, n)))
            for r in (1, 2, 3):
                # Signed rank-one terms, positive sum.
                a = rng.uniform(-1, 1, (n, r-1))
                b = rng.uniform(-1, 1, (n, r-1))
                candidate = prob(1.+.4*a@b.T)
                endpoint_tv(p, candidate, x, x, rng.uniform(.1, .9))
                rank_tests += 1
    # Use different public, endpoint, and label marginals at every trial.
    for m, d, r in product((2, 5), (3, 8, 17), (2, 4, 8)):
        for j in range(32):
            p = np.exp(rng.normal(size=(m, d, d)))
            p += (4.*d)*np.eye(d)[None, :, :]
            p = prob(p)
            pe = p.sum(axis=2, keepdims=True)
            pz_f = prob(p.sum(axis=1, keepdims=True), 2)
            info = p/(pe*pz_f)
            cand_f = prob(rng.random((m, 1, 1)))
            cand_e = prob(rng.random((m, d, 1)), 1)
            kernel = prob(rng.random((m, d, r))**3, 2)
            rho = prob(rng.random((m, 1, r)), 2)
            if j % 3 == 0:
                rho.fill(1./r)
            if j % 3 == 1:
                rho[:, :, -1] = 0.
                rho = prob(rho, 2)
            decoder = prob(.02+rng.random((m, r, d))**4, 2)
            q = cand_f*cand_e*(kernel@decoder)
            close(q.sum(), 1.)
            high = rng.uniform(.6, d)
            R = rng.uniform(.1, 1.2*r)
            low = kernel <= R*rho
            lo = cand_f*cand_e*((kernel*low)@decoder)
            post = rho@decoder
            check_le(lo, R*cand_f*cand_e*post)
            fee = np.sqrt(cand_f*cand_e*post/(pe*pz_f))
            check_le(np.sum(fee*p), 1.)
            mask = info > high
            if mask.any():
                check_le(np.minimum(lo, p)[mask], (np.sqrt(R/high)*fee*p)[mask])
            check_le(np.minimum(q, p).sum(),
                     p[~mask].sum()+1.-lo.sum()+np.sqrt(R/high))
            channels += 1
    print("TSL ordinary signed expansions", rank_tests, "arbitrary label channels", channels)


def density_tests():
    svd_tests = changes = 0
    for m, d, h in product((2, 4), (4, 9, 21), (3, 7, 14)):
        for j in range(16):
            p = prob(np.exp(rng.normal(size=(m, d, h))*2.2))
            pe = p.sum(axis=2, keepdims=True)
            pz = prob(p.sum(axis=1, keepdims=True), 2)
            info = p/(pe*pz)
            g = prob(np.exp(rng.normal(size=(m, d, h))*1.6))
            if j == 0:
                g = p.copy()
            total = 0.
            for row in g:
                cond = prob(row)
                a, b = cond.sum(axis=1), cond.sum(axis=0)
                U, sig, V = np.linalg.svd(white(cond), full_matrices=False)
                u = np.sqrt((U**2@sig)/a)
                v = np.sqrt((sig@V**2)/b)
                close(a@(u*u), sig.sum())
                close(b@(v*v), sig.sum())
                check_le((a@u)*(b@v), sig.sum())
                check_le(cond, np.outer(a*u, b*v))
                total += row.sum()*sig.sum()
            # Selection is allowed to depend on all three coordinates.
            keep = rng.random(p.shape)**.8
            if j % 2:
                keep[:, ::2, ::2] = 0.
            mass = np.sum(keep*p)
            q = keep*p/mass
            check_le(q, p/mass)
            qzfe = prob(q, 2)
            rho = prob(q.sum(axis=1, keepdims=True), 2)
            support = q > 0
            check_le(np.sum(q[support]*(p/pe)[support]/qzfe[support]), 1.)
            for B in (.6, 2., 6., 12., 40.):
                check_le(np.minimum(p, g).sum(), p[info <= B].sum()+np.sqrt(total/B))
                svd_tests += 1
                for e in (.9, .4, .06, .01):
                    check_le(q[qzfe <= B*e*rho].sum(),
                             p[p/pe <= B*rho].sum()/mass+e)
                    changes += 1
    print("TSL trace norm bounds", svd_tests, "selected-law bounds", changes)


def double_shift():
    orbit = schur = 0
    for m in (2, 4, 8, 16):
        idx = np.arange(m*m).reshape(m, m)
        hs = [np.roll(idx, (i, j), axis=(0, 1)).ravel()
              for i, j in ((m//2, 0), (0, m//2), (m//2, m//2))]
        pi = np.full(m*m, 1./m**2)
        for strength in (.05, .5, 4., 60.):
            a = np.arange(m)*2.*np.pi/m
            one = np.exp(strength*(np.cos(a[:, None]-a[None, :])-1.))
            v = np.kron(one, one)
            v /= np.linalg.norm(v, axis=1)[:, None]
            alpha = .5*np.min([np.linalg.norm(v-v[g], axis=1) for g in hs], axis=0)
            gate = np.clip(4*(alpha-.25), 0., 1.)
            check_le(gate, 4*alpha**2)
            ov = v@v.T
            ds = np.maximum(0., 2-2*ov)
            near = ds <= .25
            p = near@pi
            for z in 2.**np.arange(-12., 1.):
                check_le(((ds <= z*z) & near)@(pi*alpha**2), 1./m+1024*z*z*p)
                orbit += 1
            e, V = np.linalg.eigh(v.T@(pi[:, None]*v))
            for cut in (1., 1.5/m**2, 6./m**2):
                y = v@V[:, e <= cut]
                Y = y@y.T
                c = (Y*Y)@pi
                t = np.diag(Y)
                g = gate*np.clip(8*(t-.75), 0., 1.)
                check_le(p*(g > 0), 16*c)
                check_le(c, cut*t)
                for b in (1., 1.7, 7., 30.):
                    G = np.outer(g, g)*Y**2*ov**math.ceil(b*b)
                    check_le((G*near)@pi, 4./m+8192*p/b**2)
                    check_le((G*(~near))@pi, 3*c/b**2)
                    eigen = np.linalg.eigvalsh(G/(m*m))
                    check_le(0., eigen)
                    check_le(eigen[-1], max(G@pi))
                    check_le(G@pi, 4./m+131075*cut/b**2)
                    if m*cut >= b*b:
                        check_le(G@pi, 132000*cut/b**2)
                    schur += 1
    # Non-transitive actions. One orbit sees x only, one sees z only,
    # another sees both individually but misses the diagonal half-turn.
    # The last sees all three. Thus separate one-coordinate tests fail.
    mixed = 0
    for m in (2, 4, 8):
        idx = np.arange(m*m).reshape(m, m)
        shifts = [np.roll(idx, (i, j), axis=(0, 1)).ravel()
                  for i, j in ((m//2, 0), (0, m//2), (m//2, m//2))]
        X, Z = np.indices((m, m))
        start = np.stack([X == 0, Z == 0, (X+Z) % m == 0, idx == 0])
        for perturb in (0., .004, .1):
            seed = start+perturb*rng.random(start.shape)
            seed /= np.linalg.norm(seed, axis=(1, 2))[:, None, None]
            v = np.stack([np.roll(a, ij, axis=(0, 1)).ravel()
                          for a in seed for ij in np.ndindex((m, m))])
            pi = np.repeat(prob(1.+rng.random(len(seed)))/m**2, m*m)
            half_dist = .5*np.stack([np.linalg.norm(v-v[:, g], axis=1) for g in shifts])
            alpha = half_dist.min(axis=0)
            if perturb == 0.:
                close(alpha[:3*m*m], 0.)
                close(alpha[3*m*m:], 1./math.sqrt(2.))
                check_le(.5, half_dist[:2, 2*m*m:3*m*m])
            ov = v@v.T
            ds = np.maximum(0., 2-2*ov)
            check_le((alpha[:, None]-alpha[None, :])**2, ds)
            g = np.clip(4*(alpha-.25), 0., 1.)
            check_le(g, 4*alpha**2)
            near = ds <= .25
            p = near@pi
            for z in 2.**np.arange(-12., 1.):
                check_le(((ds <= z*z) & near)@(pi*alpha**2), 1./m+1024*z*z*p)
                mixed += 1
            for b in (1., 3., 11.):
                G = np.outer(g, g)*ov**(2+math.ceil(b*b))
                diff = np.diag(G)[:, None]+np.diag(G)[None, :]-2*G
                check_le(diff, 576*b*b*ds)
                check_le((G*near)@pi, 4./m+8192*p/b**2)
                check_le((G*(~near))@pi, 3*(ov**2@pi)/b**2)
    # An explicit isometric orbit of two circles with a common constant
    # component. All rows are translates, so one row suffices for large m.
    for m in (64, 128, 256, 512):
        a = np.cos(np.arange(m)*2.*np.pi/m)
        ds = 2.-(2.+a[None, :]+a[:, None])/2.
        near = ds <= .25
        for z in 2.**np.arange(-12., 1.):
            check_le(.25*np.mean(near & (ds <= z*z)), 1./m+1024*z*z*near.mean())
            orbit += 1
    print("TSL double shifts", orbit, "double Schur bounds", schur, "mixed orbits", mixed)


def rational():
    exact = 0
    for m in range(1, 48):
        for j in range(m+1):
            u = F(j, m)
            for n in range(1, 26):
                assert 1-u**n <= n*(1-u)
                assert 1-u*u <= 2*(1-u)
                exact += 1
    # Binary noise has large information but no second singular value near 1.
    for m in range(1, 9):
        base = np.array([[3., 1.], [1., 3.]])/8
        p = np.ones((1, 1))
        for _ in range(m):
            p = np.kron(p, base)
        eig = np.linalg.eigvalsh(white(p))
        close(eig[-2], .5)
        close((p*np.log(p*4**m)).sum(), m*np.sum(base*np.log(base*4)))
    print("TSL rational powers", exact, "noisy-product contrasts", 8)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    kernels()
    masked_heat()
    rectangle()
    rank_tv_channels()
    rational()
    density_tests()
    double_shift()
    print("TSL maximum residual %.5g" % max(errors))
    if "--lean" in sys.argv[1:]:
        lean()
