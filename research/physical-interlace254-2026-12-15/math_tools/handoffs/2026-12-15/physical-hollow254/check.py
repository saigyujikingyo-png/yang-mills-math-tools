"""HLO. Offline finite tests. No production data or mutable Lean workspace."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import os
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(1020254)
WORST = 0.


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Read-only Mathlib cache required")
    src = HERE / 'Audit.lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(src)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Hollow254\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Hollow254\.(\w+)' does not depend on any axioms", proc.stdout))
    expected = re.findall(r'^theorem (\w+)', src.read_text(), flags=re.MULTILINE)
    assert sorted(n for n, _ in results) == sorted(expected) and len(expected) == 42
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in results)
    print("Lean checked", len(results))


def eq(a, b):
    global WORST
    e = np.max(np.abs(a - b))
    assert e < 1.e-8, e
    WORST = max(WORST, e)


def le(a, b):
    eq(np.maximum(a-b, 0.), 0.)


def root(a):
    val, vec = np.linalg.eigh(a)
    le(0., val)
    return (vec * np.sqrt(np.maximum(val, 0.))[..., None, :]) @ vec.swapaxes(-1, -2)


def transfer(k):
    z, _, _, n, _ = k.shape
    return np.einsum('ijwab,ijwAB->iaAjbB', k, k).reshape(z*n*n, z*n*n)


def rectangle():
    """Two corner sectors. Keep nonsymmetric segment kernels and skew modes."""
    block = fibres = sing = energy = skew = 0
    for n, rep in product((2, 3), range(4)):
        z, r = 2, 2
        labels = list(product(range(z), repeat=2))
        # G is an arbitrary first half. T = T(G) T(G)^* is PSD.
        a = RNG.uniform(0.01, 1., (z, r, n, n))**3
        k = np.einsum('ipad,jqbd->ijpqab', a, a).reshape(z, z, r*r, n, n)
        k /= np.sqrt(np.linalg.eigvalsh(transfer(k))[-1])
        t = transfer(k)
        le(0., np.linalg.eigvalsh(t))
        k2 = np.einsum('ivpab,vjqbc->ijvpqac', k, k).reshape(z, z, -1, n, n)
        eq(transfer(k2), t @ t)
        for d, h in ((1, 1), (2, 1), (1, 2)):
            kd, kh = (k, k2)[d-1], (k, k2)[h-1]
            td, th = transfer(kd), transfer(kh)
            zh = np.trace(th)
            val, vec = np.linalg.eigh(th)
            le(0., val)
            # Independent of eigenvector choices within degeneracies.
            def reduce_state(g):
                return root(np.einsum('zabzcb->zac', g.reshape(z, n, n, z, n, n)))
            om = reduce_state(th)
            eq(np.sum(om**2), zh)
            half = root(om)
            ff = np.einsum('iab,ijwbc,jcd->ijwad', half, kd, half)
            sv = np.linalg.svd(ff, compute_uv=False)
            c = np.sum(sv**2)
            eq(c, om.ravel() @ td @ om.ravel())
            le(c, zh)
            for limit in (1, 2, 5):
                # Positive cutoff may pass through a degenerate eigenspace.
                cut = np.sort(val)[-limit] - 1.e-10
                tm = (vec*np.where(val > cut, val, 0.)) @ vec.T
                oe = reduce_state(tm)
                he = root(oe)
                fe = np.einsum('iab,ijwbc,jcd->ijwad', he, kd, he)
                se = np.linalg.svd(fe, compute_uv=False)
                ce = np.sum(se**2)
                le(se, sv)
                tail = max(0., zh-np.trace(tm))
                le(c-ce, 2*np.sqrt(zh*tail))
                for b in range(1, n):
                    le(c*c-np.sum(sv[..., :b]**2)**2,
                       ce*ce-np.sum(se[..., :b]**2)**2+4*zh**1.5*np.sqrt(tail))
                    energy += 1
            # HLO4 is checked directly, without diagonalising each K.
            bb, dd = {}, {}
            for i, j in labels:
                b = kh[i, j].reshape(-1, n*n)
                g = b.T @ b
                gram = th.reshape(z, n, n, z, n, n)[i, :, :, j]
                eq(g, gram.transpose(0, 2, 1, 3).reshape(n*n, n*n))
                u = np.kron(om[i] @ om[i], np.eye(n))
                v = np.kron(np.eye(n), om[j] @ om[j])
                le(0., np.linalg.eigvalsh(np.block([[u, g], [g, v]])))
                le(0., np.linalg.eigvalsh(np.kron(om[i], om[j])-g))
                scale = np.kron(half[i], half[j])
                D = np.linalg.solve(scale.T, b.T).T
                eq(D @ scale, b)
                le(np.linalg.norm(D, 2), 1.)
                bb[i, j], dd[i, j] = b, D
                skew += int(np.linalg.norm(kh[i, j, 0]-kh[i, j, 0].T) > 1.e-5)
                block += 1
            sums = np.zeros(n+1)
            for i, j, m, l in product(range(z), repeat=4):
                # X corresponds to (b,c) and Y to (e,a).
                a0 = np.einsum('pab,xbc,qce,yea->pqxy',
                               kd[i, j], kh[j, m], kd[m, l], kh[l, i], optimize=True)
                a1 = np.einsum('xbc,pab,qce,yea->pqxy',
                               dd[j, m].reshape(-1, n, n), ff[i, j], ff[m, l],
                               dd[l, i].reshape(-1, n, n), optimize=True)
                eq(a0, a1)
                s = np.linalg.svd(a0, compute_uv=False)
                tprod = np.einsum('pi,qj->pqij', sv[i, j], sv[m, l])
                tprod = np.sort(tprod.reshape(*s.shape[:2], n*n))[..., ::-1]
                w = min(n*n, s.shape[-1])
                le(s[..., :w], tprod[..., :w])
                if w < s.shape[-1]:
                    le(s[..., w:], 0.)
                for b in range(n+1):
                    sums[b] += np.sum(s[..., b*b:]**2)
                fibres += np.prod(s.shape[:-1])
                sing += s.size
            zz = np.trace(td @ th @ td @ th)
            eq(sums[0], zz)
            for b in range(n+1):
                le(sums[b], c*c-np.sum(sv[..., :b]**2)**2)
    assert skew > 0
    return block, int(fibres), sing, energy, skew


def walls():
    """Check the actual density, its finite sampling, and the high-score test."""
    trials = tail = spectral = 0
    for n, b, j in product((2, 3, 4), (1, 2), range(12)):
        ns, size = 2, 2*n*n
        z = RNG.uniform(.01, 1., (size, size))**10
        H = z @ z.T
        H /= np.linalg.norm(H)
        p = H*H
        pq = p.sum(1)
        rho = np.diag(H)/np.trace(H)
        lam = np.trace(H)**2
        le(p, lam*np.outer(rho, rho))
        a = H.T.reshape(size, ns, n, n)
        u, s, v = np.linalg.svd(a)
        ab = ((u[..., :b*b] * s[..., None, :b*b]) @ v[..., :b*b, :])
        Hb = ab.reshape(size, size).T
        eps = np.sum((H-Hb)**2)
        eq(eps, np.sum(s[..., b*b:]**2))
        pp = a*a
        def info(f):
            return np.log(f*f.sum((-1, -2), keepdims=True) /
                          (f.sum(-1, keepdims=True)*f.sum(-2, keepdims=True)))
        ip = info(pp)
        i = info(pp.sum(0))
        # Elementary identity for all four projections, checked pointwise.
        def jj(g):
            return np.log(g/(g.sum(0, keepdims=True)*g.sum((1,2,3), keepdims=True)))
        eq(i[None], ip-jj(pp)-jj(pp.sum((2, 3), keepdims=True))
                     + jj(pp.sum(2, keepdims=True))+jj(pp.sum(3, keepdims=True)))
        for level in (0., 1., 2., 4.):
            high = ip > level
            ee = np.linalg.svd(np.where(high, a, 0.), compute_uv=False)[..., 0]
            le(ee, np.exp(-level/2)*np.sqrt(pp.sum((2,3))))
            le(pp[high].sum(), eps+2*b*np.exp(-level/2))
            tail += int(ee.size)
        sd = (p*p/rho).sum(1)-pq*pq
        le(np.sqrt(np.maximum(sd, 0.)).sum(), np.sqrt(lam))
        le(np.abs(Hb*Hb-p).sum(), 2*np.sqrt(eps))
        for N in (1, 3, 9):
            rows = RNG.choice(size, N, p=rho)
            approximate = ((Hb[:, rows]**2)/rho[rows]).mean(1).reshape(ns,n,n)
            le(np.linalg.matrix_rank(approximate), N*b*b*(b*b+1)/2)
            mass = pq.reshape(ns,n,n)
            ren = approximate * (mass.sum((1,2))/approximate.sum((1,2)))[:,None,None]
            le(np.abs(ren-mass).sum()/2, np.abs(approximate-mass).sum())
            trials += 1
        vectors = np.linalg.qr(RNG.normal(size=(size, n)))[0]
        le(np.linalg.norm((H-Hb)@vectors)**2, eps)
        for x in vectors.T:
            spectra = np.linalg.svd((Hb@x).reshape(ns,n,n), compute_uv=False)
            le(np.sum(spectra.sum(1)**2), b*b*np.sum(Hb**2))
            spectral += 1
    return trials, tail, spectral

def moments():
    """Exact rational occupancy and finite spectral tails, including zero roots."""
    tests = 0
    for d in range(2, 6):
        for tup in product(range(4), repeat=d):
            if not sum(tup):
                continue
            x = sorted([Q(t, sum(tup)) for t in tup], reverse=True)
            for p in (1, 2, 6, 11):
                residual = sum(t*(1-t)**p for t in x)
                for b in range(1, d+1):
                    assert sum(x[b:])-Q(p, b+1) <= residual <= sum(x[b:])+Q(b, p+1)
                    tests += 1
    # Uniform spectra escape every fixed cutoff.
    for n in (2**8, 2**12, 2**64):
        for p in (1, 2, 17):
            q = (1-Q(1, n))**p
            assert 1-Q(p, n) <= q <= 1
    return tests


def swaps():
    """Two independent completions of a fixed shell with four repeated slots."""
    total = negative = 0
    states = np.array(list(product(range(2), repeat=4)))
    for trial in range(24):
        W = RNG.uniform(.02, 1., (2, 2))**2
        left = RNG.uniform(.01, 1., 5)[states.sum(1)]
        right = RNG.uniform(.01, 1., 5)[states.sum(1)]
        theta = W[states[:,None,:], states[None,:,:]]
        mu = (left[:,None]*right[None,:])*theta.prod(2)
        mu /= mu.sum()
        prod = np.outer(mu.sum(1), mu.sum(0))
        raw = np.einsum("ab,cd->abcd", mu, mu)
        swap = raw.transpose(0, 3, 2, 1)
        logk = np.log(theta)
        # The fourth table must take (c,b), not (b,c).
        J = (logk[:,:,None,None,:]+logk[None,None,:,:,:]
             -logk[:,None,None,:,:]-logk.transpose(1,0,2)[None,:,:,None,:])
        eq(J.sum(-1), np.log(raw/swap))
        mean = np.einsum('abcd,abcde->e', raw, J)
        eq(4*mean, 2*np.sum((mu-prod)*np.log(mu/prod)))
        # X and Y read only one slot, and the joint information only decreases.
        reduced = np.zeros((2, 2))
        np.add.at(reduced, (states[:,0,None], states[None,:,0]), mu)
        ir = np.log(reduced/np.outer(reduced.sum(1), reduced.sum(0)))
        le(np.sum(reduced*ir), np.sum(mu*np.log(mu/prod)))
        for v in (.1, .3, 1.):
            bad = (J>v)
            t = 4*v+.9
            cond = ir[states[:,0,None], states[None,:,0]]>t
            le(np.sum(swap[cond]), np.exp(-t))
            le(np.sum(raw[cond]), 4*np.sum(raw*bad[...,0])+np.exp(4*v-t))
            total += 1
        negative += int(np.sum(J[...,0] < -1.e-10))
    assert negative > 0
    return total, negative


def walls_only():
    """One finite circle. Keep all hidden endpoints and every emission."""
    gram = tests = entropy = 0
    for rep in range(32):
        n = 3
        v = RNG.uniform(.1, 1., (n, n))**3
        t = v @ v.T
        t /= np.linalg.eigvalsh(t)[-1]
        t3, t4 = np.linalg.matrix_power(t, 3), np.linalg.matrix_power(t, 4)
        z = np.trace(t4)
        f = np.sqrt(np.diag(t4)/z)
        weights = RNG.uniform(.01, 1., (3, n, n))**4
        weights = weights + weights.transpose(0, 2, 1)
        k = t*(weights/weights.sum(0))
        px = k*t3/z
        c = px.sum((1, 2), keepdims=True)
        la = px.sum(2, keepdims=True)
        lb = px.sum(1, keepdims=True)
        D = la*lb/c/(f[:,None]*f[None,:])
        J = np.log(px*c/(la*lb))
        eta = np.log(z*f[:,None]*f[None,:]/t3)
        eq(np.log(k/D), J+eta)
        eq((px*np.exp(eta)).sum(), f@t@f)
        eq(D.sum(0)@f, f)
        eq(np.linalg.norm(D.sum(0), 2), 1.)
        gram += 1
        # w1,x,w2,y,a,b,c,d. Retain all four hidden states.
        def joint(M):
            return np.einsum('pab,xbc,qcd,yda->pqxyabcd', M,k,M,k)/z
        P, Q0 = joint(k), joint(D)
        eq(P.sum(), 1.)
        base = Q0.sum()
        eq(base, np.trace(D.sum(0)@t@D.sum(0)@t)/z)
        le(base, np.trace(t@t)/z)
        pq = P.sum((4,5,6,7))
        qq = Q0.sum((4,5,6,7))
        def independent(q):
            return q.sum(3,keepdims=True)*q.sum(2,keepdims=True)/q.sum((2,3),keepdims=True)
        eq(qq, independent(qq))
        ii = np.log(pq/independent(pq))
        le((pq*ii).sum(), (P*np.log(P*base/Q0)).sum())
        le((P*np.log(P*base/Q0)).sum(), 2*(px*J).sum()+np.log(base))
        entropy += 2
        # Reflection through the centres of the two open gaps can be
        # implemented here by first revealing their reflection planes.
        # For direct edge labels test the covariance using PSD of t.
        for M in (-.2, 0., .2, .9):
            low1 = (J <= M)[:,None,None,None,:,:,None,None]
            low2 = (J <= M)[None,:,None,None,None,None,:,:]
            le((P*low1).sum()**2, (P*low1*low2).sum())
            for a, b in ((.08,.19),(.3,.4),(.62,.6)):
                good = (low1 & low2 & (eta <= a)[None,None,None,None,:,:,None,None]
                        & (eta <= a)[None,None,None,None,None,None,:,:])
                high = (ii > 2*M+2*a+b)[...,None,None,None,None]
                le(np.sum(P*good*high), np.sqrt(base)*np.exp(-b/2))
                le(np.sum(P*low1*low2*high), 2*np.exp(-a)+np.sqrt(base)*np.exp(-b/2))
                tests += 1
    return gram, tests, entropy


def short_ends():
    """Remote endpoint pieces must not be counted twice in the new cut."""
    count = entropy = opened = 0
    for trial in range(30):
        n = 4
        v = RNG.uniform(.1, 1., (n,n))**3
        t = v@v.T
        t /= np.linalg.eigvalsh(t)[-1]
        t3, t4 = np.linalg.matrix_power(t,3), np.linalg.matrix_power(t,4)
        z = np.trace(t4)
        f = np.sqrt(np.diag(t4)/z)
        weights = RNG.uniform(.01,1., (2,n,n))**4
        weights += weights.copy().transpose(0,2,1)
        k = t*weights/weights.sum(0)
        p = (k*t3/z).reshape(2,2,2,2,2)
        la, lb = p.sum(4,keepdims=True), p.sum(2,keepdims=True)
        den = p.sum((2,4),keepdims=True)
        dec = (la*lb/den).reshape(2,n,n)
        D = dec/(f[:,None]*f[None,:])
        J = np.log(p*den/(la*lb))
        eta = np.log(z*f[:,None]*f[None,:]/t3)
        eq(np.log(k/D), J.reshape(2,n,n)+eta)
        eq(np.linalg.norm(D.sum(0),2), 1.)
        for sigma in (1,2,3):
            diag = np.diag(np.linalg.matrix_power(t,sigma))
            h = np.sqrt(diag/diag.sum())
            nu = (k*h[:,None]*h[None,:]).reshape(p.shape)
            gamma = nu.sum()
            R = diag.sum()/z
            eq(gamma, h@t@h)
            le(gamma, 1.)
            le(p, R*nu)
            ua = nu.sum(4, keepdims=True)
            ub = nu.sum(2, keepdims=True)
            uc = nu.sum((2,4), keepdims=True)
            jo = np.log(nu*uc/(ua*ub))
            eq(J-jo, np.log(p/nu)+np.log(den/uc)-np.log(la/ua)-np.log(lb/ub))
            sv = np.linalg.svd(np.sqrt(nu).swapaxes(2,3), compute_uv=False)
            eq((sv**2).sum(), gamma)
            uu, ev, vv = np.linalg.svd(nu.swapaxes(2,3))
            for rank in (1,2):
                ev1 = ev[..., :rank].copy()
                if rank == 2:
                    ev1[..., -1] *= -1.2
                B = ((uu[..., :rank]*ev1[..., None, :])@vv[..., :rank, :]).swapaxes(2,3)
                U = np.abs(nu-B).sum()
                W = (sv[...,rank:]**2).sum()
                for M in (.1,1.,3.,6.):
                    a = .6
                    raised = J > M+2*np.log(R)+2*a
                    le(p[raised].sum(), 2*np.exp(-a)+R*nu[jo>M].sum())
                    le(nu[jo>M].sum(), W+2*gamma*np.sqrt(rank)*np.exp(-M/2))
                    le(nu[jo>M].sum(), U+rank*np.exp(-M/2)*np.sqrt(gamma*(gamma+U)))
                    opened += 1
        MI = np.sum(p*J)
        def report(M):
            full = np.einsum("pab,xbc,qcd,yda->pqxyabcd", M,k,M,k)/z
            return full.reshape(*([2]*12)).sum((5,7,9,11)).reshape(2,2,2,2,16)
        P, Q0 = report(k), report(D)
        base = Q0.sum()
        def info(p):
            return np.log(p*p.sum((2,3),keepdims=True) /
                          (p.sum(2,keepdims=True)*p.sum(3,keepdims=True)))
        eq(info(Q0), 0.)
        i = info(P.sum(4,keepdims=True))
        ip = info(P)
        def jj(g):
            return np.log(g/g.sum(4,keepdims=True)/g.sum((0,1,2,3),keepdims=True))
        eq(ip-jj(P)-jj(P.sum((2,3),keepdims=True))
            +jj(P.sum(2,keepdims=True))+jj(P.sum(3,keepdims=True)), i)
        jb = jj(P)
        le((P*ip).sum(), 2*MI+np.log(base))
        le((P*i).sum(), (P*(ip+jb)).sum())
        entropy += 2
        for g in (P,P.sum(2,keepdims=True),P.sum(3,keepdims=True)):
            le((g*jj(g)).sum(), 2*np.log((g*np.exp(jj(g)/2)).sum()))
            count += 1
    return count, entropy, opened


def links():
    doc = (HERE/'README.md').read_text()
    assert [int(x) for x in re.findall(r'\\tag\{HLO(\d+)\}', doc)] == list(range(1, 39))
    for name in re.findall(r'\]\(([^)]+)\)', doc):
        assert (HERE/name).is_file(), name


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    links()
    print('HLO2-8,16-17 block Grams, fibres, singular comparisons, cutoff, asymmetric',
          rectangle())
    print('HLO9-15 sampling, tail, vector', walls())
    print('HLO18-19 exact moment checks', moments())
    print('HLO20-23 swaps, negative local values', swaps())
    print('HLO24-28 contractions, tail, entropy', walls_only())
    print('HLO29-37 remote projections, entropy, open arcs', short_ends())
    print('Largest identity residual or excess', WORST)
    if '--lean' in sys.argv:
        lean()
