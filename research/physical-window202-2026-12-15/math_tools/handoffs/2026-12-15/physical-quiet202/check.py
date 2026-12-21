"""Deterministic finite checks of QA. No original Wilson chain is simulated."""
from fractions import Fraction as Fr
from itertools import product, permutations
from pathlib import Path
import math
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
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Quiet202\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Quiet202\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 48
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def close(a, b, tol=2e-10):
    assert np.allclose(a, b, atol=tol, rtol=tol), (a, b)


def normalized(a):
    return a / a.sum()


def relative(p, q):
    pos = p > 0
    assert (q[pos] > 0).all()
    return (p[pos]*np.log(p[pos]/q[pos])).sum()


def tv(p, q):
    return abs(p-q).sum()/2


def allocations(rng):
    """QA3--10, including a nontrivial cutoff, true Y marginal and tensorization."""
    count = hits = 0
    for k, r in product(range(2, 9), (1, 2, 3, 4)):
        words = np.array(list(product(range(2), repeat=k)))
        enc = np.eye(2)[words]
        for trial in range(3):
            p = rng.uniform(.04, .90, size=r)
            base = np.stack((p, 1-p), axis=1)
            model = np.array([row[words].prod(axis=1) for row in base])
            q = model.mean(axis=0)
            eps = (.01, .04, .15)[trial]
            switched = np.zeros(len(q))
            switched[q.argmin()] = 1.
            short = (1-eps)*q + eps*switched
            x = normalized(short * (.01+rng.random(len(q))**3))
            chan = rng.lognormal(size=(len(x), 5))
            chan /= chan.sum(axis=1, keepdims=True)
            joint = x[:, None]*chan
            y = joint.sum(axis=0)
            info = relative(joint, x[:, None]*y)
            B = math.sqrt((x*x/short).sum())
            M = B/(2*math.sqrt(eps))
            keep = np.minimum(x, M*q)
            loss = x-keep
            hits += int(loss.sum() > 1e-9)
            assert loss.sum() <= B*math.sqrt(eps)+1e-11
            tagged = model*keep[None, :]/(r*q[None, :])
            mass = tagged.sum(axis=1)
            rhs = info+sum(m*math.log(M/(r*m)) for m in mass)
            cost = 0.
            marginal = np.zeros(k)
            pred = base[0, :, None]*(loss@chan)
            for i, weight in enumerate(mass):
                pj = tagged[i, :, None]*chan/weight
                py = pj.sum(axis=0)
                pred += weight*base[i, :, None]*py
                cost += weight*relative(pj, model[i, :, None]*py)
                for j in range(k):
                    marginal[j] += weight*relative(enc[:, j].T @ pj, base[i, :, None]*py)
            close(pred.sum(axis=0), y)
            assert marginal.sum() <= cost+1e-10 and cost <= rhs+1e-10
            err = [tv(enc[:, j].T @ joint, pred) for j in range(k)]
            assert min(err) <= loss.sum()+math.sqrt(max(0., rhs)/(2*k))+1e-10
            count += 1
    assert hits > 32
    return count, hits


def compression(joint):
    a = joint.sum(axis=1)
    b = joint.sum(axis=0)
    M = joint / np.sqrt(a[:, None]*b)
    return M @ M.T


def thermal_fibres(rng):
    """QA11--25 on a strictly positive transfer with a nonconstant ground."""
    trials = events = 0
    for na, ng, step in product((2, 3), (4, 7), (1, 2, 3)):
        n = na*ng
        N = 16
        raw = rng.uniform(.01, 1, size=(n, n))
        B = raw@raw.T/n**2 + np.diag(rng.uniform(.92, 1.02, size=n))
        B /= np.linalg.eigvalsh(B).max()
        H = [np.linalg.matrix_power(B, k) for k in range(N+1)]
        K = np.trace(H[N])
        R = np.trace(H[N//2])/K
        diag = np.diag(H[N])
        pi = diag/K
        F = H[N//2]/np.sqrt(diag[:, None])
        close((F**2).sum(axis=1), 1)
        full = H[N//2]**2/K
        close(full.sum(axis=0), pi)
        L = math.log(K)
        im = np.log(full/(pi[:, None]*pi))
        assert (full*im).sum() >= L-1e-10
        assert (full*np.exp(-.5*im)).sum() <= 1/math.sqrt(K)+1e-10
        two = H[step]*H[N-step]/K
        three = np.einsum("ij,jk,ki->ijk", H[step], H[N-2*step], H[step])/K
        close(three.sum(axis=2), two)
        moved = (two*(2-2*F@F.T)).sum()
        assert moved <= 12*(np.trace(H[N-step])/K-1)+1e-10
        assert np.trace(H[N-step])/K <= R**(2*step/N)+1e-10
        total_loss = 0.
        for i in range(na):
            sl = slice(i*ng, (i+1)*ng)
            prob = pi[sl].sum()
            pa = pi[sl]/prob
            pgv = full[sl]/prob
            pv = pgv.sum(axis=0)
            cim = np.log(pgv/(pa[:, None]*pv))
            close(im[sl], cim+np.log(pv/pi))
            M = np.sqrt(pa[:, None])*F[sl]
            close(M, np.sqrt(pgv))
            top = np.linalg.eigvalsh(M@M.T)[::-1].cumsum()
            D = compression(two[sl]/prob)
            D2 = compression(three[sl].reshape(ng, n*n)/prob)
            assert np.linalg.eigvalsh(D2-D).min() >= -1e-10
            close(D@np.sqrt(pa), np.sqrt(pa))
            loss = np.trace(M.T@(np.eye(ng)-D)@M)
            err = (two[sl]*(2-2*F[sl]@F.T)).sum()/prob
            assert loss <= err+1e-10
            total_loss += prob*loss
            spectrum = np.linalg.eigvalsh(D)
            for rank in range(1,ng):
                for b in np.linspace(0.05, 5, 25):
                    miss = pgv[cim < b].sum()
                    upper = (math.sqrt(miss)+math.sqrt(rank*math.exp(-b)))**2
                    assert top[rank-1] <= upper+1e-10
                    events += 1
                for theta in (.001, .01, .12, .25, .49):
                    if (spectrum >= 1-theta).sum() < rank:
                        assert loss >= theta*(1-top[rank-1])-1e-10
                    else:
                        assert np.trace(np.linalg.matrix_power(D, 8)) >= rank*math.exp(-16*theta)-1e-10
            trials += 1
        assert total_loss <= moved+1e-10
    return trials, events


def algebraic_cycle():
    """A positive t kernel with a global staggered label and no punctured information."""
    n = 6
    total = 0
    for p in (3, 5, 7):
        for width in (3,4,5,6,7,8):
            # Integer determinant of I + cyclic shift. Odd length is invertible
            # over the chosen fields, even length has the staggered nullvector.
            B = np.eye(width) + np.roll(np.eye(width),1,axis=1)
            assert round(np.linalg.det(B)) == 1-(-1)**width
            assert round(np.linalg.det(B[:-1,:-1])) == 1
            if width%2 == 0:
                close(B @ ((-1.)**np.arange(width)),0.)
            else:
                assert round(np.linalg.det(B))%p
        c = Fr(7, 8)
        # Aggregate by label. Rows and columns have equal size for every label.
        K = 1+(p-1)*c**2
        J = [[(c*int(i == j)+(1-c)/p)**2/K for j in range(p)] for i in range(p)]
        amp = [[c*int(i == j)+(1-c)/p for j in range(p)] for i in range(p)]
        for j in range(p):
            assert sum(J[i][j] for i in range(p)) == Fr(1, p)
        for hole, s, j in product(range(n), range(p), range(p)):
            # s is the staggered sum on the observed coordinates.
            assert sum(J[(s+(-1)**hole*t)%p][j] for t in range(p)) == Fr(1,p)
            total += 1
        affinity = sum(amp[i][j]*amp[i][(-j)%p]/K for i,j in product(range(p),repeat=2))
        assert affinity == 1/K
    return total


def reflection(rng):
    """QA32--37. Complex insertions, repeated and zero eigenvalues, moving masks."""
    pairs = masks = 0
    for n in (8, 12, 16, 20, 28, 36):
        j = np.arange(n)
        angles = 2*np.pi*j/n
        delta = 1-np.cos(angles)
        chi = np.maximum(0., 1-4*np.minimum(j, n-j)/n)
        hat = np.fft.fft(chi)/n
        close(chi.mean(), .25)
        assert (abs(hat)**2*delta).sum() <= 8/n**2+1e-11
        for a,b in product((0.,.01,.11,.51,.94,1.),repeat=2):
            k = j[1:]
            F = (1-np.cos(np.outer(angles,k))) @ (a**(n-1-k)*b**(k-1))
            num = (a+b)*sum(a**(n-1-q)*b**q for q in range(n))
            den = (a-b)**2+2*a*b*delta
            if a+b:
                close(F[1:], num*delta[1:]/den[1:])
            else:
                close(F, 0.)
            for q in range(1,n):
                assert (F <= np.maximum(1.,delta/delta[q])*F[q]+2e-10).all()
                pairs += 1
        R = rng.random((5,4))
        B = R@R.T
        B /= np.linalg.eigvalsh(B).max()
        eig, U = np.linalg.eigh(B)
        H = [np.linalg.matrix_power(B,k) for k in range(n+1)]
        z = np.trace(H[n])
        X = rng.normal(size=5)
        Y = rng.normal(size=(5,5))+1j*rng.normal(size=(5,5))
        Y -= Y.T.copy()
        for l,p in enumerate(angles[1:],1):
            arr = Y+(X[:, None]-X)/(1-np.exp(-1j*p))
            J = B*arr
            insert = U.T@J@U
            corr = np.zeros(n)
            corr[0] = np.trace((B*abs(arr)**2) @ H[n-1])/z
            for k in range(1, n):
                observed = np.trace(J.conj()@H[k-1]@J@H[n-k-1])/z
                expected = -(abs(insert)**2*(eig[:,None]**(n-k-1))*(eig**(k-1))).sum()/z
                close(observed, expected)
                corr[k] = expected
            fourier = np.fft.fft(corr).real
            assert fourier.min() >= -1e-10
            w = chi*np.exp(1j*p*j)
            v = w.conj()@corr[(j[:,None]-j)%n]@w/n
            close(v,(np.roll(abs(hat)**2,l)*fourier).sum())
            assert v.real <= 5*fourier[l]+1e-9
            masks += 1
    return pairs, masks


def gaussian():
    """Exact Gaussian trace and affinity via discrete periodic covariance matrices."""
    count = 0
    for n, mass, nt in product((8, 12, 16, 24), (.03, .25, 1., 3.), (4, 6, 10)):
        theta = 2*np.pi*np.arange(n)/n
        tau = 2*np.pi*np.arange(nt)/nt
        den = mass**2+4-2*np.cos(theta[:,None])-2*np.cos(tau)
        c0 = (1/den).mean(axis=1)
        c1 = ((-1.)**np.arange(nt)/den).mean(axis=1)
        cols = np.arange(n)
        dist = (cols[:,None]-cols)%n
        X = np.fft.ifft(c0).real[dist]
        Y = np.fft.ifft(c1).real[dist]
        shift = np.roll(np.eye(n), n//2, axis=0)
        both = np.block([[X,Y],[Y,X]])
        other = np.block([[X,Y@shift],[shift@Y,X]])
        def logdet(mat):
            sign, log = np.linalg.slogdet(mat)
            assert sign == 1
            return log
        obs = math.exp((logdet(both)+logdet(other))/4-logdet((both+other)/2)/2)
        odd = (c1[1::2]/c0[1::2])**2
        close(obs, np.sqrt(1-odd).prod())
        W = np.vstack([np.eye(n//2),-np.eye(n//2)])/math.sqrt(2)
        V = W.T@X@W
        A = X[:n//2,:n//2]
        C = Y[:n//2]@W
        H = np.linalg.solve(V,C.T)@np.linalg.solve(A,C)
        r2 = np.linalg.eigvals(H).real
        assert r2.min() >= -1e-10 and r2.max() <= 1+1e-10
        assert odd.sum() <= 80*r2.sum()+1e-10
        assert 1-obs <= -80*np.log(1-r2).sum()+1e-10
        count += 1
    return count


def group_exact():
    """Nonabelian S3: enumerate two torus generators and the puncture in QA52."""
    G = list(permutations(range(3)))
    identity = tuple(range(3))
    def compose(a,b):
        return tuple(a[b[i]] for i in range(3))
    def inv(a):
        return tuple(a.index(i) for i in range(3))
    def comm(a,b):
        return compose(compose(a,b), compose(inv(a),inv(b)))
    def parity(a):
        return (-1)**sum(a[i]>a[j] for i in range(3) for j in range(i+1,3))
    def ch(a):
        return sum(x==i for i,x in enumerate(a))-1
    cnt = 0
    for c,d in ((Fr(1,3),Fr(1,4)), (Fr(3,7),Fr(4,7)), (Fr(5,8),Fr(2,3))):
        f = {g:(1+c*parity(g)+2*d*ch(g))/6 for g in G}
        assert min(f.values()) > 0 and sum(f.values()) == 1
        conv = [{g:Fr(g==identity) for g in G}]
        for k in range(1,13):
            conv.append({g:sum(conv[-1][h]*f[compose(inv(h),g)] for h in G) for g in G})
            for g in G:
                assert 6*conv[k][g] == 1+c**k*parity(g)+2*d**k*ch(g)
        for left,right in product(range(1,7),repeat=2):
            torus = 1+c**(left+right)+d**(left+right)
            direct = sum(conv[left+right][comm(a,b)] for a,b in product(G,repeat=2))/6
            assert direct == torus
            prob = {}
            for g in G:
                rest = sum(conv[right][compose(comm(a,b), inv(g))] for a,b in product(G,repeat=2))/6
                assert rest == 1+c**right*parity(g)+d**right*Fr(ch(g),2)
                prob[g] = conv[left][g]*rest/torus
                cnt += 1
            assert sum(prob.values()) == 1
            for h in G:
                assert sum(prob[compose(h, inv(s))]/6 for s in G) == Fr(1,6)
    return cnt


def partitions(total, bound, left):
    if total == 0:
        yield (0,)*left
    elif left:
        for k in range(min(total,bound),0,-1):
            for q in partitions(total-k,k,left-1):
                yield (k,)+q


def weights():
    count = blocks = 0
    for d in (3,4,7,11):
        for k in range(1,18):
            codes = set()
            for p in partitions(k,k,d):
                s = max(i for i,a in enumerate(p,1) if a>=i)
                code = (p[:s], tuple(sum(v>=j for v in p) for j in range(1,s+1)))
                assert code not in codes
                codes.add(code)
                assert s*s <= k
                count += 1
                for t in (1, 2, 3, 4):
                    if s <= t:
                        continue
                    r = math.ceil(s/t)
                    for j in range(r):
                        row = p[j::r]
                        m = len(row)
                        C = sum(v*v + 2*(m-i-1)*v for i,v in enumerate(row))
                        assert C >= m*sum(row)
                        assert 4*r*r*C >= d*s*s
                        assert 16*C >= d*t*t
                        blocks += 1
    return count, blocks


def lie_checks():
    """QA48 on the natural module and its exterior powers. QA49--51 on SO(2)."""
    num = score = 0
    for d in (2,3,4,5):
        n = 2*d
        vec = np.eye(n, dtype=complex)
        for r in range(1,min(d,3)+1):
            for flip in ((1,-1) if r==d else (1,)):
                # Antisymmetric tensor with rotation weights (1,...,1,+/-1,0,...).
                v = np.zeros((n,)*r,dtype=complex)
                for order in permutations(range(r)):
                    sign = (-1)**sum(order[i]>order[j] for i in range(r) for j in range(i+1,r))
                    term = np.array(1.+0j)
                    for j in order:
                        z = (vec[2*j]+1j*(flip if j==d-1 else 1)*vec[2*j+1])/math.sqrt(2)
                        term = np.multiply.outer(term,z)
                    v += sign*term
                v /= np.linalg.norm(v)
                for mask in range(1,2**d):
                    ids = [i for i in range(d) if mask>>i&1]
                    coords = [2*i+j for i in ids for j in (0,1)]
                    val = np.zeros_like(v)
                    for u in coords:
                        for w in coords:
                            if w<=u:
                                continue
                            X = np.zeros((n,n))
                            X[u,w], X[w,u] = 1., -1.
                            def act(t):
                                return sum(np.moveaxis(np.tensordot(X,t,axes=(1,i)),0,i)
                                           for i in range(r))
                            val -= act(act(v))
                    q = [int(i<r)*(flip if i==d-1 else 1) for i in ids]
                    casimir = sum(a*a + 2*(len(ids)-i-1)*a for i,a in enumerate(q))
                    close(val,casimir*v)
                    num += 1
    u = np.arange(4096)*2*math.pi/4096
    for beta,b,phi in product((.2,1.,5.,22.),(.1,.6,1.),(.15,.7)):
        density = normalized(np.exp(2*beta*b*np.cos(u-phi)))
        grad = -2*beta*b*np.sin(u-phi)
        close(density@grad,0)
        close(density@grad**2,2*beta*b*(density@np.cos(u-phi)))
        assert density@grad**2 <= 2*beta+1e-10
        for l in range(1,15):
            phase = np.exp(1j*l*u)
            c = density@phase
            close(density@(grad*phase),-1j*l*c)
            assert (l*l+2*beta)*abs(c)**2 <= 2*beta+1e-10
            score += 1
    return num, score


def signed_rotations():
    """Exhaust the orientation-preserving signed permutations at D0=6."""
    n = 6
    def rotation(k):
        z = np.eye(n)
        for i in range(n):
            for j in range(i+1,n):
                th = (i+1)*(j+2)*k
                z[[i,j]] = np.array([[math.cos(th),-math.sin(th)],
                                     [math.sin(th),math.cos(th)]]) @ z[[i,j]]
        close(z.T@z,np.eye(n))
        return z
    u,v = rotation(.29), rotation(.41)
    signs = np.array(list(product((-1,1),repeat=n)))
    vals = []
    for p in permutations(range(n)):
        parity = (-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        good = signs[signs.prod(axis=1)==parity]
        z = v[np.ix_(p,p)]
        vals.extend(np.einsum('ij,si,sj->s',u.T*z,good,good)/n)
    close(np.mean(vals),np.trace(u)*np.trace(v)/n**2)
    assert np.var(vals) <= 4/n
    return len(vals)


def shared_span(rng):
    """QA58--61. Jointly span the leading spaces of noncommuting conditional operators."""
    checks = 0
    for dim,r in product((8,11,17), (1,2,3,4)):
        ny,na = 2*dim+1, 7
        vectors = rng.normal(size=(ny,dim))
        vectors /= np.linalg.norm(vectors,axis=1,keepdims=True)
        pi = normalized(rng.random(ny))
        labels = rng.random((r,ny))**4
        nu = labels*pi/labels.sum(axis=0)
        q = rng.random((r,na))**2
        q /= q.sum(axis=1,keepdims=True)
        mix = q.T@nu
        fibres = [(vectors.T*p)@vectors for p in nu]
        C = (vectors.T*pi)@vectors
        close(sum(fibres),C)
        if r>1:
            assert np.linalg.norm(fibres[0]@fibres[1]-fibres[1]@fibres[0]) > 1e-6
        spectrum = np.linalg.eigvalsh(C)[::-1]
        for delta,eta in ((0.,0.), (.02,.000001), (.05,.03)):
            bad = rng.random((na,ny))
            joint = (1-delta)*mix + delta*bad*pi/bad.sum(axis=0)
            cost = tv(joint,mix)
            close(joint.sum(axis=0),pi)
            step = (1-eta)*np.eye(ny) + eta*pi
            close(pi@step,pi)
            observed = joint@step
            cond = [(vectors.T*p)@vectors for p in observed]
            moved = (pi[:,None]*step*(2-2*vectors@vectors.T)).sum()
            for n in range(1,dim//r+1):
                top = sum(np.linalg.eigvalsh(Q)[-n:].sum() for Q in cond)
                spaces = [np.linalg.eigh(Q)[1][:,-n:] for Q in fibres]
                frame = np.linalg.qr(np.concatenate(spaces,axis=1))[0]
                captured = sum(np.trace(W.T@Q@W) for W,Q in zip(spaces,fibres))
                bound = np.trace(frame.T@C@frame)
                assert captured <= bound+1e-10
                assert bound <= spectrum[:r*n].sum()+1e-10
                assert spectrum[:r*n].sum() <= math.sqrt(r*n*(spectrum**2).sum())+1e-10
                assert top+1e-10 >= spectrum[:n].sum()
                assert top <= captured + cost + 2*math.sqrt(max(0.,moved))+1e-9
                checks += 1
    return checks


def half_shift(rng):
    """QA28, QA66--68. Direct half-shift affinity versus fundamental transfer trace."""
    checks = 0
    for n in (8,12,16,20):
        rot = np.roll(np.eye(n), n//2, axis=0)
        P = (np.eye(n)-rot)/2
        for trial in range(8):
            raw = rng.random((n,n))
            B = raw@raw.T/n**2+np.diag(rng.uniform(.65,1.,n))
            B = (B+rot@B@rot)/2
            B /= np.linalg.eigvalsh(B).max()
            Y = np.linalg.matrix_power(B, 5)
            D = Y@Y
            K = np.trace(D)
            joint = Y**2/K
            affinity = np.sqrt(joint*(joint@rot)).sum()
            close(affinity,np.trace(D@rot)/K)
            pi = np.diag(D)/K
            F = Y/np.sqrt(np.diag(D)[:,None])
            close((pi[:,None]*(F@P)**2).sum(), (1-affinity)*.5)
            vec = P@rng.normal(size=(n,2))
            frame = np.linalg.qr(vec)[0]
            weighted = frame.T@(np.sqrt(pi[:,None])*(F@P))
            close((abs(weighted)**2).sum(),np.trace(frame.T@P@D@P@frame)/K)
            checks += 1
    return checks


def fusion():
    """Integer Laurent products and exact coupled SU(2) character moments."""
    from collections import Counter
    chars = 0
    for l in range(64):
        freq = tuple(range(-l,l+1,2))
        left = Counter(x-y for x in freq for y in freq)
        right = Counter(x for j in range(l+1) for x in range(-2*j,2*j+1,2))
        assert left == right
        assert (2*l+1)**3 <= (l+1)**5
        chars += 1
    checks = 0
    for m in range(1,6):
        # The density is a mixture of two products of positive central factors.
        # A single factor is 1+a*chi_1/2+b*chi_2/3, with a+b below 1.
        rows = ((Fr(1),Fr(1,8),Fr(1,45)),(Fr(1),Fr(1,16),Fr(1,18)))
        entries = {u:sum(math.prod(row[l] for l in u) for row in rows)/2
                   for u in product(range(3),repeat=m)}
        if m>1:
            assert entries[(1,1)+(0,)*(m-2)] != entries[(1,)+(0,)*(m-1)]**2
        for step in (1,2):
            C = sum(c**step for c in entries.values())
            full = 0
            for u,c in entries.items():
                dim = math.prod(l+1 for l in u)
                fsum = 0
                for j in product(*(range(l+1) for l in u)):
                    y = tuple(2*t for t in j)
                    fsum += math.prod(t+1 for t in y)*entries.get(y,Fr(0))**step
                assert dim**2*c**(2*step) <= fsum
                assert dim**2*c**(12*step) <= C**6
                if any(u):
                    full += dim**2*c**(13*step)
                checks += 1
            assert full <= C**6*(C-1)
    return chars, checks


def structure():
    here = Path(__file__).resolve().parent
    raw = (here/'README.md').read_text()
    ids = [int(x) for x in re.findall(r'\\tag\{QA(\d+)\}',raw)]
    assert ids == list(range(1,77)), ids
    assert raw.count(r'\[') == raw.count(r'\]')
    assert raw.count(r'\(') == raw.count(r'\)')
    refs = set(x for x in re.findall(r'\]\(([^)]+\.md)\)',raw) if '://' not in x)
    for x in refs:
        assert (here/x).is_file(), x
    return len(ids), len(refs)


def check():
    rng = np.random.default_rng(12022026)
    assert allocations(rng) == (84,50)
    assert thermal_fibres(rng) == (30,3375)
    assert algebraic_cycle() == 498
    assert reflection(rng) == (4104,114)
    assert gaussian() == 48
    assert group_exact() == 648
    assert signed_rotations() == 23040
    print('84 allocations (50 clipped), 30 conditional chains, 3375 spectrum thresholds, 498 exact masks')
    print('4104 spectral ratios, 114 complex windows, 48 Gaussian tori')
    print('648 exact S3 punctured tori, 23040 signed rotations')
    assert weights() == (2760,7051)
    assert lie_checks() == (175,336)
    assert shared_span(rng) == 213 and half_shift(rng) == 32
    assert fusion() == (64,726)
    assert structure() == (76,6)
    print('2760 partitions, 7051 blocks, 175 Lie algebra checks, 336 Fourier tests')
    print('213 joint spans, 32 half-shifts, 64 SU(2) characters, 726 coupled moments')
    print('76 QA tags, 6 local links')


if __name__ == '__main__':
    assert sys.flags.optimize == 0
    assert not sys.argv[1:] or sys.argv[1:] == ['--lean']
    if '--lean' in sys.argv:
        lean()
    check()
