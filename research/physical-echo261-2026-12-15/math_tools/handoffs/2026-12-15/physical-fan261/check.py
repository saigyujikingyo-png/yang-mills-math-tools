"""FAN finite table tests and Lean audit. No Wilson samples."""
from itertools import product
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
    results = re.findall(r"'Fan261\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Fan261\.(\w+)' does not depend on any axioms", proc.stdout))
    expected = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    assert len(expected) == len(set(expected)) == 33
    assert sorted(name for name, _ in results) == sorted(expected)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('FAN Lean declarations', len(expected))


def close(a, b, atol=3e-12):
    np.testing.assert_allclose(a, b, rtol=1.e-11, atol=atol)


def require_le(a, b, tol=3e-12):
    assert np.all(np.asarray(a) <= np.asarray(b) + tol), (a, b)


def prob(raw):
    return raw / raw.sum(axis=-1, keepdims=True)


def kron_power(P, n):
    result = np.ones((1, 1))
    for _ in range(n):
        result = np.kron(result, P)
    return result


def positive_tables():
    """FAN2–6 and the common-sign example; compute every pairing from its law."""
    L, R = np.array(list(product((-1., 1.), repeat=2))).T
    F, G = (L+R)/2, (L-R)/2
    base = [(x[:, None] == x[None, :]).astype(float) / 8 for x in (L, R)]
    counts = [0, 0, 0]
    for n in range(1, 4):
        ix = np.array(list(product(range(4), repeat=n)))
        f, g = F[ix]/np.sqrt(n), G[ix]/np.sqrt(n)
        ff, fg = f @ f.T, f @ g.T
        joint = [kron_power(A, n) for A in base]
        for Q, m in zip(joint, (0.25, -0.25)):
            require_le(0., np.linalg.eigvalsh(Q))
            close(Q.sum(axis=1), np.full(4**n, 4.**(-n)))
            close((Q * ff).sum(), .25)
            close((Q * fg).sum(), m)
            u, s = .25, .5
            eta, tau = u*u/128, u*u/256
            w = Q[(np.abs(ff-.25)>eta) | (np.abs(fg-m)>eta)].sum()
            for vv in product((-1., 0., 1.), repeat=n):
                if not any(vv):
                    continue
                v = np.array(vv)/np.linalg.norm(vv)
                cap = f @ v >= s-tau
                counts[0] += 1
                for eps in (-1, 1):
                    hit = (cap & (eps*(m-s*g@v) >= u)).astype(float)
                    if hit.sum() == 0:
                        continue
                    counts[1] += 1
                    H = (f-s*v)*hit[:, None]
                    K = g*hit[:, None]
                    q = lambda h, k: np.sum(Q * (h @ k.T))
                    b, p = hit @ Q @ hit, Q.sum(axis=0) @ hit
                    a, c, x = q(H, H), q(K, K), q(H, K)
                    require_le(p*p, b)
                    require_le(x*x, a*c)
                    require_le(a, (eta+2*s*tau)*b+2*w)
                    require_le(c, b)
                    require_le((u-eta)*b-2*w, eps*x)
                    require_le(u*u*p*p, 128*w)
        _, inv = np.unique(f, axis=0, return_inverse=True)
        push = np.eye(int(inv.max())+1)[inv.reshape(-1)]
        close(push.T @ joint[0] @ push, push.T @ joint[1] @ push)
        counts[2] += 1
    assert min(counts) > 0
    return tuple(counts)


def long_segment():
    """FAN8 on nonsymmetric events under a positive self-adjoint semigroup."""
    rng = np.random.default_rng(261100)
    cases = 0
    for d in range(2, 10):
        U = np.ones((d, d))/d
        for a in (.3, .7, .95):
            for length, gap in product((4, 16, 64), (1, 2, 7)):
                A, B = (U + a**n*(np.eye(d)-U) for n in (length, gap))
                for _ in range(12):
                    K = A*rng.random((d, d))
                    require_le(np.trace(K@B), np.linalg.norm(K)*np.linalg.norm(B))
                    require_le(np.sum(K*K), np.sum(A*K))
                    require_le(np.sum(A*K),
                               np.sum(U*K)+np.linalg.norm(A-U)*np.linalg.norm(A))
                    cases += 1
    return cases


def omitted_direction():
    """FAN10–12. Both branches, including a failed comparison if the norm is dropped."""
    rng = np.random.default_rng(261001)
    hits = [0, 0, 0, 0]
    for s in (.25, .5, .8, .95):
        tau = s/4
        m = int(2/(s*tau))+2
        for scale in (.99*s, s, (1+s)/2, 1.):
            for _ in range(25):
                X = np.array([1., 0., 0.])
                W = rng.normal(size=(m, 3))
                W /= np.linalg.norm(W, axis=1, keepdims=True)
                W = scale*(.01*W+.99*X)
                assert np.min(W@X) >= s*s-s*tau/2
                S = W.sum(axis=0)
                if np.linalg.norm(S) <= m*s:
                    require_le(s-tau/2, X@S/np.linalg.norm(S))
                    hits[0] += 1
                else:
                    j = int(np.argmax(W@S))
                    V = S-W[j]
                    require_le(s-tau, W[j]@V/np.linalg.norm(V))
                    hits[1] += 1
    for z in np.linspace(-1., 1., 101):
        for alpha in (.4, .15, .025, .01):
            x = np.array([1., 0.])
            y = np.array([z, np.sqrt(max(0., 1-z*z))])
            U = np.r_[np.sqrt(alpha)*x, np.sqrt(1-alpha), 0.]
            V = np.r_[np.sqrt(alpha)*y, 0., np.sqrt(1-alpha)]
            close(U @ U, 1.)
            close(V @ V, 1.)
            theta = np.arccos(U @ V)
            est = (1-2*theta/np.pi)*np.pi/(2*alpha)
            close(est, np.arcsin(alpha*z)/alpha)
            require_le(abs(est-z), 2*alpha**2)
            hits[2] += 1
            bad = V[[0, 1, 3, 2]]
            if abs(U@bad-alpha*z) > .1:
                hits[3] += 1
    assert min(hits) > 0
    return tuple(hits)


def finite_information():
    """FAN13–16. Y, Z, B+, B- in this order. The auxiliary report sees both arms."""
    rng = np.random.default_rng(261016)
    cases = [0, 0, 0]
    for size in (2, 3, 5, 7):
        for _ in range(32):
            yz = rng.uniform(.01, 1., (3, 4))
            yz /= yz.sum()
            a = prob(rng.uniform(.02, 1., (3, 4, size)))
            b = prob(rng.uniform(.02, 1., (3, 4, size+1)))
            p = yz[:, :, None, None]*a[:, :, :, None]*b[:, :, None, :]
            joint = p.sum(axis=1)
            report = rng.uniform(.1, .9, p.shape)
            report[rng.random(p.shape)<.1] = 0.
            pr = (report*p).sum()
            q = (p*report).sum(axis=1)/pr

            def marginals(law):
                return (law.sum(axis=(1, 2), keepdims=True),
                        law.sum(axis=2, keepdims=True), law.sum(axis=1, keepdims=True))

            def product_law(law):
                y, l, r = marginals(law)
                return l*r/y

            y, l, r = marginals(joint)
            yq, lq, rq = marginals(q)
            p0, q0 = product_law(joint), product_law(q)
            ok = q>0
            i = np.log(joint/p0)
            iq = np.log(q[ok]/q0[ok])
            rhs = (q/joint)*(yq/y)/((lq/l)*(rq/r))
            close(iq-i[ok], np.log(rhs[ok]))
            require_le(q/joint, 1/pr)
            require_le(yq/y, 1/pr)
            for key, value in ((lq, l), (rq, r)):
                for t in (0., .1, .6, 1., 2.):
                    require_le(key[key/value < np.exp(-t)].sum(), np.exp(-t))
                    cases[0] += 1
            for t in (.001, .02, .1, .5):
                certificate = i > t
                actual = q[ok & certificate & (q <= q0*np.exp(t/2))].sum()
                require_le(actual, np.exp(t/2)*q0[certificate].sum())
                cases[1] += 1
            for likelihood in (a[:, :, :, None]/(l/y)[:, None],
                               b[:, :, None, :]/(r/y)[:, None]):
                close(np.sum(p*np.exp(i)[:, None]/likelihood), 1.)
                cases[2] += 1

    # If Z is not a separator, the exponential moment may exceed one.
    broken = np.eye(8)/8
    close(np.sum(broken*(64*broken)), 8.)
    return tuple(cases)


def signed_mass():
    """FAN17 using explicit low-rank signed tables and product envelopes."""
    rng = np.random.default_rng(261017)
    count = 0
    for size in (16, 81, 256):
        p = np.eye(size)/size
        for rank in range(1, int(size**.25)+1):
            for _ in range(6):
                left = rng.standard_normal((size, rank))
                right = rng.standard_normal((rank, size))
                right /= np.linalg.norm(right, ord=1, axis=1)[:, None]
                left /= np.abs(left).sum()
                table = left @ right
                u, v = abs(left).sum(axis=1), abs(right).mean(axis=0)
                require_le(abs(table), rank*np.outer(u, v))
                a = size**.25
                good = (u <= a/size) & (v <= a/size)
                require_le((~good).mean(), 3/a)
                require_le(np.abs(np.diag(table)[good]).sum(), 1/a)
                require_le(1-4/a, abs(table-p).sum())
                count += 1
    return count


def two_window():
    """FAN19–23 with explicit disintegration, merging two window variables."""
    rng = np.random.default_rng(261019)
    cases = [0, 0, 0]
    for count, na, nj in product((2, 4, 7), (2, 3, 5), (2, 3, 4)):
        for _ in range(4):
            # Each latent atom represents a completion of both slices.
            w = prob(rng.uniform(.1, 1., count))
            u = prob(rng.uniform(.01, 1., (count, na**2)))
            v = prob(rng.uniform(.01, 1., (count, nj**2)))
            a, j = w@u, w@v
            T = (u.T*w)@u/np.sqrt(np.outer(a, a))
            H = (u.T*w)@v/np.sqrt(np.outer(a, j))
            DA = np.sqrt(w[:, None]/a)*u
            DJ = np.sqrt(w[:, None]/j)*v
            close(T, DA.T@DA)
            close(H, DA.T@DJ)
            require_le(0., np.linalg.eigvalsh(T-H@H.T))
            lam, V = np.linalg.eigh(T)
            require_le(0., lam)
            close(lam[-1], 1.)
            cases[0] += 1
            for n in range(1, len(lam)+1):
                proj = V[:, -n:]@V[:, -n:].T
                tail = lam[:-n].sum()
                err = H-proj@H
                require_le(np.sum(err**2), tail)
                require_le(np.abs(err*np.sqrt(np.outer(a, j))).sum()**2, tail)
                reduced = (proj@H*np.sqrt(np.outer(a, j))).reshape(na, na, nj, nj)
                for aa, jj in product(range(na), range(nj)):
                    assert np.linalg.matrix_rank(reduced[:, aa, :, jj], tol=1.e-10) <= n
                    cases[1] += 1
            # The two-window posterior identity used in the signed approximation proof.
            row = prob(rng.random((count, na*nj)))
            signed = rng.uniform(-1, 1, na*nj)
            mix = row.T@row/count
            direct = (row@signed)@(row@signed)
            close(direct, count*signed@mix@signed)
            cases[2] += 1
    return tuple(cases)


def diffuse():
    """All one-arm laws agree and the narrow mirror is unchanged in both tables."""
    cases = [0, 0, 0]
    W = np.array([[1.]])
    for _ in range(5):
        N = len(W)
        m = 2*N
        R = np.kron(W, np.array([[1., -1.], [-1., 1.]]))
        close(R.sum(axis=1), 0.)
        close(R.sum(axis=0), 0.)
        cond = (1+(R[:, :, None]+R[:, None, :])/2)/m  # A | L, R0
        close(cond.sum(axis=0), 1.)
        private = cond/(m*m)
        marg = private.sum(axis=(1, 2))
        close(marg, 1/m)
        AB = []
        for axis in (2, 1):
            channel = cond.mean(axis=axis)
            close(channel, (1+R/2)/m)
            T = channel @ channel.T
            close(T, np.ones((m, m))/m+R@R.T/(4*m*m))
            spectrum = np.linalg.eigvalsh(T)
            close(spectrum[-1], 1.)
            close(spectrum[-N-1:-1], .25/N)
            close(spectrum[:-N-1], 0.)
            pair = np.outer(np.maximum(spectrum, 0.), np.maximum(spectrum, 0.)).ravel()
            close(pair.sum()-1, 9/16)
            close((pair**2).sum()-1, (1+1/(16*N))**2-1)
            if axis == 2:
                kernel = channel[:, None, :, None]
            else:
                kernel = channel[:, None, None, :]
            joint = kernel*private[None, :, :, :]
            close(joint.sum(axis=0), private)
            close(joint.sum(axis=(1, 2, 3)), marg)
            close(joint.sum(axis=(2, 3))*m, T)
            AB.append(joint)
            cases[0] += 1
        diff = AB[0]-AB[1]
        close(abs(diff).sum(), .5)
        active = private>0
        M = diff[:, active]/np.sqrt(marg[:, None]*private[active][None])
        singular = np.linalg.svd(M, compute_uv=False)
        close(singular[:N], 1/np.sqrt(2*N))
        close(singular[N:], 0.)
        cases[1] += N
        cases[2] += int(active.sum())
        W = np.block([[W, W], [W, -W]])
    return tuple(cases)


def growth():
    """FAN24–30 on finite positive kernels. No use of a factorized true law."""
    rng = np.random.default_rng(261024)
    counts = [0, 0, 0, 0, 0, 0]

    def cond_product(P):
        # Densities need not have total mass one.
        y = P.sum(axis=(1, 2), keepdims=True)
        return P.sum(axis=2, keepdims=True)*P.sum(axis=1, keepdims=True)/y

    for d in (2, 3, 4):
        for _ in range(12):
            # Symmetric, positive, strictly positive entries. Its top eigenvector
            # is not generally uniform, and the column envelopes are not constant.
            W = rng.random((d, d))
            eigen, vec = np.linalg.eigh(W@W.T)
            S = (W@W.T)/eigen[-1]
            xi = np.abs(vec[:, -1])
            close(S@xi, xi)
            for gap in (1, 2, 3):
                G = np.linalg.matrix_power(S, gap)
                b = np.maximum(xi, np.sqrt(np.diag(G)))
                require_le(G, np.outer(b, b))
                require_le(b@b, np.trace(G))
                z = b@S@b
                exact_block = np.outer(xi, xi)*S
                envelope = np.outer(b, b)*S/z
                require_le(abs(exact_block-envelope).sum(), 2*(z-1))
                # Compare every three-window path separately.
                data = np.einsum('i,ij,jk,kl,lm,mn,n->ijklmn', xi, S, G, S, G, S, xi)
                close(data.sum(), 1.)
                upper = z**3*np.einsum('ij,kl,mn->ijklmn', envelope, envelope, envelope)
                require_le(data, upper)
                counts[0] += data.size
            # Condition on both windows in the true posterior and bound by all triples.
            laws = rng.uniform(.01, 1., (d, 2, 2, 3))
            laws /= laws.sum(axis=(1, 2, 3), keepdims=True)
            second = laws[::-1]
            joint = np.einsum('iyaj,ixbk->iyxabjk', laws, second).reshape(d, 4, 4, 9)
            M = joint.mean(axis=0)
            py = joint.sum(axis=(2, 3))
            pa = joint.sum(axis=3)/py[:, :, None]
            pj = joint.sum(axis=2)/py[:, :, None]
            triples = np.zeros_like(M)
            for h, k, l in product(range(d), repeat=3):
                triples += np.einsum('y,ya,yb->yab', py[h], pa[k], pj[l])/d
                counts[1] += 1
            close(triples.sum(), d*d)
            require_le(cond_product(M), triples)
            # Domination may fail after conditioning unless small denominators are trimmed.
            D = M*rng.uniform(.2, 1., M.shape)
            D[0] *= .01
            D /= D.sum()
            factor = np.max(D/M)
            for cut in (.01, .1, .5):
                bad = D.sum(axis=(1, 2)) < cut*M.sum(axis=(1, 2))
                require_le(D[bad].sum(), cut)
                require_le(cond_product(D)[~bad],
                           factor**2/cut*cond_product(M)[~bad])
                counts[2] += 1
            for strength in (.02, .2, 1.):
                R = D*rng.uniform(.01, strength, D.shape)
                require_le(np.abs(cond_product(R)-cond_product(D)).sum(),
                           5*np.abs(R-D).sum())
                counts[3] += 1
            prod = cond_product(M)
            for _ in range(4):
                W = rng.random(M.shape) > .8
                B = prod*rng.standard_normal(prod.shape)
                trace_error = (((M-B)**2)/prod).sum()
                require_le(abs(M-B)[W].sum()**2, trace_error*prod[W].sum())
                counts[4] += 1
    # A tiny entrance illustrates exponential trace-tail growth in the diffuse table.
    # The eigenvalues are 1 and N equal nonconstant entries 1/(4N).
    for n in range(1, 10):
        for N in (4, 8, 16, 32, 64):
            for rank in (1, 2, 3):
                top = 1+(rank-1)/(4*N)
                tail = (1+N/(4*N))**(n+1)-top
                require_le(.25*1.25**n, tail)
                counts[5] += 1
    return tuple(counts)


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    print('FAN2–6 sign laws, directional events, mirror tables', positive_tables())
    print('FAN8 heat-kernel bounds', long_segment())
    print('FAN10–12 projections and angle controls', omitted_direction())
    print('FAN13–16 likelihood tests', finite_information())
    print('FAN17 signed mass tests', signed_mass())
    print('FAN19–23 positive contractions, fixed slices, posterior tests', two_window())
    print('FAN diffuse tables, nonzero singular values, support', diffuse())
    print('FAN24–30 domination, triples, trimming, errors, events, diffuse tails', growth())
    if sys.argv[1:]:
        lean()
