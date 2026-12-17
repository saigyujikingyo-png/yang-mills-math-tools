"""Deterministic FE checks. Uses installed NumPy and, with --lean, compiled Mathlib."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(18612017)
CONJ = np.array([1., -1., -1., -1.])


def close(a, b, tol=3e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def docs():
    md = (HERE / "README.md").read_text()
    tags = re.findall(r"\\tag\{FE(\d+)\}", md)
    assert tags == [str(i) for i in range(1, 74)], tags
    for l, r in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
        assert md.count(l) == md.count(r), (l, md.count(l), md.count(r))
    for expr in re.findall(r"\\\[(.*?)\\\]", md, re.S):
        assert expr.count("{") == expr.count("}")
        stack = []
        for op, env in re.findall(r"\\(begin|end)\{([^}]+)\}", expr):
            if op == "begin":
                stack.append(env)
            else:
                assert stack.pop() == env
        assert not stack
    local = set(re.findall(r"\]\(([^)]+)\)", md))
    for p in local:
        assert (HERE / p).is_file(), p
    count = len(re.findall(r"^theorem (\w+)", (HERE / "Audit.lean").read_text(), re.M))
    assert f"核验 {count} 条" in md
    print(f"README       {len(tags)} displays, {len(local)} local links OK")


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert any(p.parts[-5] == "mathlib" for p in libs), libs
    path = HERE / "Audit.lean"
    body = path.read_text()
    assert not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide)\b", body)
    names = re.findall(r"^theorem (\w+)", body, re.M)
    assert len(set(names)) == len(names)
    assert names == re.findall(r"^#print axioms (\w+)", body, re.M)
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    axs = re.findall(r"'Lens186\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axs += [(name, "") for name in re.findall(
        r"'Lens186\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(name for name, _ in axs) == sorted(names), proc.stdout
    for name, dep in axs:
        assert not dep or set(dep.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, name
    print(f"Lean         {len(names)} theorems, standard axioms only, {release} OK")


def normal(a, axis=None):
    return a / a.sum(axis=axis, keepdims=True)


def swap_ratio(j):
    return j / (j.sum(1)[:, None] * j.sum(0)[None, :])


def kl(a, b):
    return np.sum(a * np.log(a/b))


def entropy(a):
    return -np.sum(a * np.log(a))


def check_bayes():
    # An orbit has two equally weighted hidden states. The two reported
    # conditional laws below retain arbitrary residual dependence.
    count = 0
    for n in (2, 4, 7):
        for noise in (0., .01, .3):
            p = normal(RNG.random(n)+.2)
            row = normal(RNG.random((n, 5))+.01, 1)
            col = normal(RNG.random((n, 4))+.01, 1)
            indep = row[:, :, None]*col[:, None, :]
            cond = (1-noise)*indep + noise*normal(RNG.random((n, 5, 4)), (1, 2))
            q = cond*p[:, None, None]
            j = q.sum(0)
            joint_post = q/j[None, :, :]
            post_y = q.sum(2)/j.sum(1)[None, :]
            post_z = q.sum(1)/j.sum(0)[None, :]
            lam = swap_ratio(j)
            py = q.sum(2)/p[:, None]
            pz = q.sum(1)/p[:, None]
            prod = py[:, :, None]*pz[:, None, :]
            vals = np.log(lam)[None, :, :]+np.log(p)[:, None, None]
            vals -= np.log(post_y)[:, :, None]+np.log(post_z)[:, None, :]
            close(vals, np.log(cond/prod)-np.log(joint_post))
            hy = -np.sum(q.sum(2)*np.log(post_y))
            hz = -np.sum(q.sum(1)*np.log(post_z))
            hyz = -np.sum(q*np.log(joint_post))
            dep = np.sum(q*np.log(cond/prod))
            close(entropy(p)-hy-hz+hyz+dep, np.sum(j*np.log(lam)))
            close(entropy(np.repeat(p/2, 2))-math.log(2), entropy(p))
            assert np.sum(q*abs(vals)) <= dep+hyz+np.sum(abs(q-prod*p[:, None, None]))+1e-12
            if noise == 0:
                b = -np.sum(py*np.log(post_y), axis=1)
                err = np.sum(post_z*(np.log(post_z/p[:, None])-b[:, None]), axis=0)
                i = (j*np.log(lam)).sum(0)/j.sum(0)
                close(i-err, -(q*np.log(joint_post)).sum((0, 1))/j.sum(0))
            count += 1
    print(f"FE3–8        {count} conditioned tables and orbit entropy decompositions OK")


def check_avoiding():
    count = 0
    for dim in (2, 3, 4):
        f = np.sqrt(normal(RNG.random(dim)+.05))
        psi = np.kron(f, f)
        W = (np.eye(dim)+np.outer(f, f))/2
        M = np.kron(W, W)
        for sparsity in (0, 1, dim, dim*dim):
            hit = np.zeros(dim*dim)
            hit[RNG.permutation(len(hit))[:sparsity]] = 1.
            theta = hit @ (psi*psi)
            K = M @ np.diag(1.-hit) @ M
            for n in (1, 3, 17, 83):
                u = np.linalg.matrix_power(K, n) @ psi
                prob = u @ u
                assert prob <= (1.-.75*theta)**n+1e-12
                assert theta*prob <= 4./(3*n)+1e-12
                # Sum over the open path, retaining the reference observation.
                path = psi.copy()
                for _ in range(2*n):
                    path = M @ ((1.-hit)*(M @ path))
                close(theta*psi@path, theta*prob)
                count += 1
    print(f"FE15–17      {count} two-slice paths including empty, rare and full hits OK")


def check_sections():
    # Q makes A,B conditionally independent given m,s,t. P keeps a nontrivial
    # tilt in both private variables, so product and joint changes differ.
    count = 0
    for nm in (1, 2, 3):
        for _ in range(7):
            qmst = normal(RNG.random((nm, 2, 3))+.08)
            qa = normal(RNG.random((nm, 2, 2))+.05, 2)
            qb = normal(RNG.random((nm, 3, 2))+.05, 2)
            q = qmst[:, :, :, None, None]*qa[:, :, None, :, None]*qb[:, None, :, None, :]
            p = normal(q*RNG.uniform(.51, .99, size=q.shape))
            assert np.max(p/q) < 2

            def project(w):
                m = w.sum((1, 2, 3, 4), keepdims=True)
                s = w.sum((2, 3, 4), keepdims=True)
                t = w.sum((1, 3, 4), keepdims=True)
                st = w.sum((3, 4), keepdims=True)
                sa = w.sum((2, 4), keepdims=True)
                tb = w.sum((1, 3), keepdims=True)
                pi = sa*tb/m
                return [m, s, t, st, sa, tb], pi, st*m/(s*t)

            pm, pip, lp = project(p)
            qm, piq, lq = project(q)
            hm, hs, ht, hst, hsa, htb = [a/b for a, b in zip(pm, qm)]
            close(piq*lq, q)
            assert np.max(abs(pip*lp-p)) > 1e-8
            close(pip/piq, hsa*htb/hm)
            close(lp/lq, hst*hm/(hs*ht))
            close(pip*lp*hs*ht, q*hst*hsa*htb)
            close(np.sum(pip/hs), 1.)
            close(np.sum(pip/ht), 1.)
            rejected = RNG.random(q.shape) < .17
            M = 31
            v = np.sum(pip*rejected*(M*lp)**(1/3))
            mid = np.sum(pip*rejected*M*lp*hs*ht)
            assert v**3 <= mid+1.e-12 and mid <= 8*M*q[rejected].sum()+1.e-12
            count += 1
    print(f"FE18–22      {count} section changes with unequal private and joint weights OK")


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def mul(x, y):
    a, b, c, d = np.moveaxis(x, -1, 0)
    e, f, g, h = np.moveaxis(y, -1, 0)
    return np.stack([a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                     a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e], -1)


def action_score(U):
    # Recompute every positive plaquette once, independently of the six staples.
    total = 0.
    for j, k in combinations(range(4), 2):
        a, b = U[..., j, :], U[..., k, :]
        left = mul(a, np.roll(b, -1, axis=j))
        right = mul(b, np.roll(a, -1, axis=k))
        total += np.sum(left*right)
    return total


def check_staples():
    count = 0
    for dims in ((3, 3, 3, 3), (3, 4, 3, 5)):
        U = unit(RNG.normal(size=(*dims, 4, 4)))
        ref = action_score(U)
        for mu in range(4):
            a = np.eye(4, dtype=int)[mu]
            for _ in range(4):
                x = RNG.integers(0, dims)
                def e(pos, direction):
                    return U[(*tuple(pos % dims), direction)]
                staples = np.zeros(4)
                for nu in range(4):
                    if mu == nu:
                        continue
                    b = np.eye(4, dtype=int)[nu]
                    upper = mul(mul(e(x+a, nu), e(x+b, mu)*CONJ), e(x, nu)*CONJ)
                    lower = mul(mul(e(x+a-b, nu)*CONJ, e(x-b, mu)*CONJ), e(x-b, nu))
                    staples += (upper+lower)*CONJ
                assert np.linalg.norm(staples) <= 6+1e-12
                old = e(x, mu).copy()
                new = unit(RNG.normal(size=4))
                e(x, mu)[:] = new
                close(action_score(U)-ref, staples@(new-old))
                e(x, mu)[:] = old
                count += 1
    print(f"FE23         {count} four-dimensional SU(2) six-staple replacements OK")


def check_prediction():
    # Signals are three points on a great circle of S^3. The other two
    # Gaussian coordinates integrate to one under both priors.
    angles = np.array([.18, 1.43, 3.78])
    signals = np.stack([np.cos(angles), np.sin(angles)], 1)
    priors = np.array([[.18, .41, .41], [.54, .32, .14]])
    x, w = np.polynomial.hermite.hermgauss(74)
    grid = np.stack(np.meshgrid(x, x), axis=-1).reshape(-1, 2)*math.sqrt(2.)
    weights = np.outer(w, w).ravel()/math.pi

    def at(h, j, A):
        data = h*signals[:, None, :]+math.sqrt(h)*grid[None, :, :]
        lik = np.exp(data @ signals.T)
        norm = lik @ priors.T
        post = priors*lik[:, :, None, :]/norm[:, :, :, None]
        mean = post @ signals
        cov = (post @ np.einsum("ia,ib->iab", signals, signals).reshape(3, 4))
        cov = cov.reshape(*post.shape[:3], 2, 2)-mean[..., :, None]*mean[..., None, :]
        g = mean[:, :, 1]-mean[:, :, 0]
        g2 = np.sum(g*g, axis=-1)
        drift = np.einsum("ija,ijab,ijb->ij", g, cov[:, :, 1-j], g)
        var = np.sum((cov[:, :, 1]-cov[:, :, 0])**2, axis=(-1, -2))
        Z = np.log(norm[:, :, j]/norm[:, :, 1-j])
        sigmoid = 1/(1+np.exp(Z-A))
        soft = np.logaddexp(0., A)-np.logaddexp(0., A-Z)
        ev = lambda q: priors[j] @ q @ weights
        return np.asarray([ev(Z), ev(g2), ev(var-2*drift), ev(soft),
                           ev(g2*sigmoid**2)/2,
                           ev(1/(1+np.exp(-A))-sigmoid),
                           ev(g2*sigmoid**2*(1-sigmoid))])
    count = 0
    for j, h, A in product((0, 1), (.05, .23, .51), (-1., 1.8)):
        delta = 2e-5
        mid = at(h, j, A)
        deriv = (at(h+delta, j, A)-at(h-delta, j, A))/(2*delta)
        close(deriv[[0, 1, 3, 5]], [mid[1]/2, mid[2], mid[4], mid[6]], 1e-8)
        assert -2*mid[1] <= mid[2]+1.e-10
        count += 1
    print(f"FE24–25,48,54 {4*count} independent Gaussian derivative checks OK")


def check_tails():
    # Gauss-Chebyshev of second kind for the projection of uniform S^3.
    n = 1536
    angle = np.arange(1, n+1)*math.pi/(n+1)
    coord = np.cos(angle)
    weight = 2*np.sin(angle)**2/(n+1)
    close(weight.sum(), 1.)
    for beta, scale in product((1., 2., 8.), (24., 64., 128.)):
        h = beta*scale
        center = .55*h*unit(RNG.normal(size=4))
        shifts = 6*beta*unit(RNG.normal(size=(15, 4)))
        field = center+shifts
        length = np.linalg.norm(field, axis=1)
        assert length.min() >= h/4
        prob = normal(weight*np.exp(length[:, None]*(coord-1)), axis=1)
        proj = prob@coord
        assert np.all(1-proj <= 1.5/length+1e-12)
        assert np.all(1-proj**2 <= 3/length+1e-12)
        mean = unit(field)*proj[:, None]
        diam = np.linalg.norm(mean[:, None, :]-mean[None, :, :], axis=2).max()
        assert diam <= 144*beta/h+1e-12
    assert F(144**2, 2) == 10368 and F(4*4*16, 2) == 128
    assert F(144**2, 2**15) < 1
    levels = 0
    for beta, N, eps, delta in ((1., 1, .25, 1.), (1., 3, .125, .5), (1.25, 4, .3, .75)):
        start = max(2**15*beta**2, 32*math.log(2**16*N/eps))
        mesh = np.arange(1+math.ceil(start*4/delta))*delta/4
        end = 2**16*N*beta**2/eps
        ratio = 1+delta/52
        k = max(0, math.ceil(math.log(end/mesh[-1])/math.log(ratio)))
        mesh = np.r_[mesh, mesh[-1]*ratio**np.arange(1, k+1)]
        assert np.all(np.diff(mesh, 2) >= -1e-9)
        H = mesh[-1]
        assert H >= end and N*(10368*beta**2/H + 128*math.exp(-H/16)) <= .75*eps
        def quad(y):
            return (N/2.)*(np.diff(mesh) @ y)
        t = mesh[1:]
        K0, K1 = (1+t)**-2, (1+t/2)**-3
        Q0, Q1 = quad(K0), quad(K1)
        for Q in (Q0, Q1):
            assert math.exp(-delta/2)*(Q-eps/4) <= N/2 <= math.exp(delta/2)*Q+eps
        gap = quad(np.maximum(0., K0-K1))
        assert N/2 <= math.exp(delta/2)*Q0+eps <= math.exp(delta)*N/2+math.exp(delta/2)*gap+2*eps
        levels += len(t)
    print(f"FE26–28      135 S^3 components and {levels} strength intervals OK")



def cdf(x):
    return .5*math.erfc(-x/math.sqrt(2))


def hitting(a, t):
    return cdf((t-a)/math.sqrt(2*t)) + math.exp(a)*cdf(-(t+a)/math.sqrt(2*t))


def first_density(a, t):
    return a/np.sqrt(4*math.pi*t**3)*np.exp(-(t-a)**2/(4*t))


def check_passage():
    # Integrate the inverse Gaussian on log-time, independently of reflection.
    count = 0
    for a in (.5, 1., 4., 16., 63.):
        x = np.linspace(math.log(a)-14, math.log(a)+14, 40001)
        t = np.exp(x)
        f = t*first_density(a, t)
        close(np.trapz(f, x), 1.)
        close(np.trapz(t*f, x), a)
        close(np.trapz((t-a)**2*f, x), 2*a)
        for target in (.5*a, a, 2*a):
            u = np.linspace(math.log(a)-14, math.log(target), 16001)
            y = np.exp(u)
            close(np.trapz(y*first_density(a, y), u), hitting(a, target), 4e-7)
            d = np.linspace(.00001*target, .99999*target, 24001)
            conv = first_density(.3*a, d)*first_density(.7*a, target-d)
            close(np.trapz(conv, d), first_density(a, target), 1e-10)
            # FE31 for C=target. The positive part of a Gaussian has a closed form.
            z = (a-target)/math.sqrt(2*target)
            short = (a-target)*cdf(z)+math.sqrt(target/math.pi)*math.exp(-.5*z*z)
            assert np.trapz(np.maximum(t-target, 0.)*f, x) <= short+2e-6
            count += 1
    assert hitting(0., .8) == 1.
    print(f"FE29–36      {count} first passage CDFs, means, shortfalls and convolutions OK")


def check_arcs():
    # Actual positive grid powers and a commuting involution. Five successive
    # endpoints include the new cut, then that cut is either retained or omitted.
    count, triples = 0, 0
    total = 12
    for n, twist in product((3, 4, 5), (False, True)):
        perm = np.arange(n)[::-1] if twist else np.arange(n)
        V = RNG.uniform(.04, .3, (n, n))
        V = (V+V.T)/2 + 2*np.eye(n)
        V = (V+V[perm][:, perm])/2
        V = V/np.linalg.eigvalsh(V).max()
        c = math.log(np.trace(np.linalg.matrix_power(V, total)) /
                     np.trace(np.linalg.matrix_power(V, 2*total)))
        W = [np.linalg.matrix_power(math.exp(c/total)*V, i) for i in range(2*total+1)]
        close(W[total].trace(), W[2*total].trace())
        Z = W[total][:, perm].trace()
        marg = np.diag(W[total][:, perm])/Z
        close(marg, marg[perm])
        L = {total: marg@np.log(np.diag(W[total][:, perm]))}
        M, QQ = {}, {}
        for i in range(1, total):
            Q = W[i]*W[total-i][:, perm]/Z
            close(Q.sum(0), marg)
            close(Q.sum(1), marg)
            QQ[i] = Q
            L[i] = np.sum(Q*np.log(W[i]))
            M[i] = marg@np.log(W[i])@marg
            D = W[total//2]
            G = W[i]+W[total-i]-2*D
            assert np.linalg.eigvalsh(G).min() > -1e-12
            assert np.sum(D*abs(G)) <= np.linalg.norm(D, 2)*np.trace(G)+1e-12
            close(W[i]*W[total-i]-D**2, D*G+(W[i]-D)*(W[total-i]-D))
        for h in range(1, total-1):
            for v, w in combinations(range(1, total-h+1), 2):
                assert L[v+h]-L[v] <= L[w+h]-L[w]+1.e-11
                assert L[w+h]-L[w] <= M[v+h]-M[v]+1.e-11
                triples += 1
        for v, w in product(range(1, total), repeat=2):
            q = np.minimum(QQ[v], QQ[w])
            ratio = W[v]/W[w]
            mass = np.sum(QQ[w]*ratio)
            close(mass, W[total+v-w][:, perm].trace()/Z)
            assert np.sum(q*np.log(ratio)) <= mass-q.sum()+1.e-12
        # x --a-- r --h-- y --g-- z --b-- u --d-- Jx
        x, r, y, z, u = np.indices((n,)*5)
        for a, h, g, b in [(1, 2, 2, 3), (2, 1, 4, 1), (2, 2, 2, 2), (1, 1, 1, 1)]:
            d = total-a-h-g-b
            prob = W[a][x, r]*W[h][r, y]*W[g][y, z]*W[b][z, u]*W[d][u, perm[x]]/Z
            close(prob.sum(), 1.)
            prod = prob.sum((3, 4), keepdims=True)*prob.sum((0, 1, 2), keepdims=True)
            ratio = Z*W[g][y, z]*W[d][u, perm[x]] / (
                W[total-a-h][y, perm[x]]*W[total-b][u, perm[z]])
            close(prob/prod, ratio)
            proj, base = prob.sum(2, keepdims=True), prod.sum(2, keepdims=True)
            I, R = kl(prob, prod), kl(prod, prob)
            close(I, math.log(Z)+L[g]+L[d]-L[total-a-h]-L[total-b])
            close(R, -math.log(Z)+L[total-a-h]+L[total-b]-M[g]-M[d])
            close(I+R, L[g]-M[g]+L[d]-M[d])
            dc = np.sum(prod*np.log((prod/base)/(prob/proj)))
            assert dc >= -1.e-12
            close(R-kl(base, proj), dc)
            close(dc, M[g+h]-M[g]-L[total-a]+L[total-a-h])
            close(I-kl(proj, base), L[total-a]-L[total-a-h]-L[g+h]+L[g])
            count += 1
    print(f"FE4,37–44    {count} four-band and nested KL tables, {triples} slope pairs OK")


def positive_exponential(A):
    # Nonnegative powers retain small entries on long shortest paths.
    B = term = np.eye(len(A))
    for k in range(1, 121):
        term = (term @ A)/k
        B = B+term
    assert np.all(B > 0)
    return B


def check_cycle():
    checks = 0
    for b in (0., .9):
        differences = []
        for n in (5, 8, 13, 19, 25):
            H = (np.roll(np.eye(n), 1, 0)+np.roll(np.eye(n), -1, 0))/n
            H[0, 0] += b
            tr = [np.trace(positive_exponential(H*j)) for j in (1, 2, 3)]
            X = tr[0]**2/tr[1]
            c = math.log(tr[0]/tr[1])
            norm = normal(np.diag(positive_exponential(H)))
            assert abs(X-n) < 4
            assert 0 <= X*(tr[0]*tr[2]/tr[1]**2-1) < 4
            i, j = np.indices((n, n))
            dist = np.minimum(abs(i-j), n-abs(i-j))
            v, w = .2, .4
            logs = c*(w-v)+np.log(positive_exponential(H*w)/positive_exponential(H*v))
            assert np.all(logs >= c*(w-v)+dist*math.log(w/v)-1e-12)
            differences.append(norm@logs@norm)
            checks += 1
        assert np.min(np.diff(differences)) > 0 and differences[-1] > 4.
    print(f"FE45–46      {checks} positive cycles, both flattening regimes OK")


def posterior_rational(prior, alt, t):
    return t/(1+t)-sum(p*(t*q)/(t*q+p) for p, q in zip(prior, alt))


def check_soft():
    # Exact responses for opposite weights. Negative entries or a reversed
    # Radon–Nikodym convention would fail the rational equalities.
    rational = 0
    for n in (2, 4, 7):
        for _ in range(6):
            a, b = RNG.integers(1, 100, size=(2, n))
            x = [F(int(i), int(a.sum())) for i in a]
            y = [F(int(i), int(b.sum())) for i in b]
            for t in (F(1, 7), F(1), F(2, 3), F(2), F(17), F(10**12)):
                z = posterior_rational(x, y, t)
                assert 0 <= z <= 1 and z == t*posterior_rational(y, x, 1/t)
                rational += 1
    # Quadrature on the mixture log weights versus direct KL evaluation.
    count = 0
    for n in (3, 5, 7):
        for strength in (.2, 3., 18.):
            raw = np.exp(strength*RNG.standard_normal((n, n+1)))
            J = normal(raw)
            pi = np.outer(J.sum(1), J.sum(0))
            for j in range(n+1):
                P, Q = normal(pi[:, j]), normal(J[:, j])
                lam = Q/P
                A = 8.
                v = np.arange(1, 1601)*(A/1600)
                def response(Z, prob, grid):
                    val = np.exp(-np.logaddexp(0., -grid))
                    return val - np.exp(-np.logaddexp(0., Z[None, :]-grid[:, None]))@prob
                H0 = response(-np.log(lam), P, v)
                H1 = response(np.log(lam), Q, v)
                close(H1, np.exp(v)*response(-np.log(lam), P, -v))
                assert np.min(H0) >= -1.e-12 and np.max(H1) <= 1+1.e-12
                F0 = kl(P, (Q+math.exp(-A)*P)/(1+math.exp(-A)))
                F1 = kl(Q, (P+math.exp(-A)*Q)/(1+math.exp(-A)))
                val = np.sum((1.-np.exp(-v))*(H0-H1))*v[0]
                assert abs(val-F0+F1) <= 5*v[0]+math.exp(-A)
                # Integrate positive and negative log weights by Gauss-Legendre.
                s, w = np.polynomial.legendre.leggauss(96)
                s, w = 20*(s+1), 20*w
                d = response(-np.log(lam), P, s)-response(np.log(lam), Q, s)
                if max(abs(np.log(lam))) < 20.:
                    close((w*(1.-np.exp(-s)))@d, kl(P, Q)-kl(Q, P), 5.e-8)
                count += 1
    print(f"FE47–57      {rational} exact paired derivatives, {count} column integrations OK")


def check_truncation():
    count = 0
    for ell, power in product((16., 32., 64., 128.), (0., .5, 1.)):
        # Small off-diagonal likelihood and an atom saturating the mean.
        X, Q = math.exp(ell), math.exp(-power*ell)
        lam = np.array([Q**2/X, X])
        mass = (1.-lam[0])/(lam[1]-lam[0])
        base = np.array([1.-mass, mass])
        close(lam@base, 1.)
        K = 6.
        q = base@np.maximum(0., np.sqrt(X*lam)-K*lam)
        assert 0 < q <= math.nextafter(Q, math.inf)  # sqrt(X*(Q**2/X)) may round up one ulp.
        A = ell-2*math.log(Q)+2*math.log(ell)
        a = 2*math.log(ell)
        T = (math.sqrt(A+a)+math.sqrt(a))**2
        p = math.sqrt(a/T)
        expo = p*(A-T)+p*p*T
        close(expo, -a)
        err = math.exp(expo)/p
        D = np.logaddexp(0., A)-base@np.logaddexp(0., A+np.log(lam))
        large = math.log1p(math.exp(A+ell/3))*math.exp(-ell/3)
        upper = math.exp((err+large)/2)*(Q/ell+q/(1.-K*math.exp(-ell/3)))
        assert math.exp((ell-D+err)/2) <= (1+2e-12)*upper
        # Independent deterministic normal integral for the cost tail.
        x = np.linspace(-16., 16., 32001)
        remainder = np.logaddexp(0., A-T+math.sqrt(2*T)*x)
        actual = np.trapz(remainder*np.exp(-x*x/2), x)/math.sqrt(2*math.pi)
        assert 0 < actual <= err
        # Cutoff bound in FE9 with no expansion of log(1-epsilon).
        G = lam <= X/(ell**2)
        u = base[G].sum()
        col = -np.log(lam)@base
        hi = np.log(lam[~G])@base[~G]
        assert q >= (1-K/ell)*u*math.sqrt(X)*math.exp((-col-hi)/(2*u))
        assert base@np.maximum(ell-2*math.log(Q)+np.log(lam), 0.) < .01
        count += 1
    print(f"FE9–11,49–53 {count} logarithmic tail and finite cost envelopes OK")


def soft_pair(p, q, b):
    support = p > 0
    x, y = p[support], q[support]
    price = math.log1p(b)-np.sum(x*np.log1p(b*y/x))
    derivative = b/(1+b)-np.sum(b*x*y/(x+b*y))
    return np.array([price, derivative])


def modulus(t, b):
    return 0. if t == 0. else t*math.log1p(b/t)


def check_regularization():
    # A projection of both sides followed by a product lift of each fiber.
    count = 0
    for strength in (.01, .5, 3., 16.):
        for _ in range(8):
            J = normal(np.exp(strength*RNG.normal(size=(6, 8))))
            pi = np.outer(J.sum(1), J.sum(0))
            coarse = J.reshape(3, 2, 4, 2).sum((1, 3))
            pic = pi.reshape(3, 2, 4, 2).sum((1, 3))
            ratio = np.repeat(np.repeat(coarse/pic, 2, axis=0), 2, axis=1)
            delta = .5*np.sum(abs(J-pi*ratio))
            loss = kl(J, pi)-kl(coarse, pic)
            for b in (.1, 1., 13., 1000.):
                diff = soft_pair(pi, J, b)[0]-soft_pair(pic, coarse, b)[0]
                assert -1.e-11 <= diff <= min(b*loss/4, math.log1p(b*delta))+1.e-10
                count += 1
    # The curvature factor b/4 is attained in a vanishing fluctuation around 1/b.
    for b in (2., 5., 10.):
        pi = np.full((4, 4), 1./16)
        coarse = np.array([[1/b, 2-1/b], [2-1/b, 1/b]])/4
        lift = np.repeat(np.repeat(coarse, 2, axis=0), 2, axis=1)/4
        J = lift.copy()
        J[:2, :2] += np.array([[1., -1.], [-1., 1.]])/(2.e3*16*b)
        close(J.sum(0), pi.sum(0))
        close(J.sum(1), pi.sum(1))
        ratio = (soft_pair(pi, J, b)[0]-soft_pair(pi, lift, b)[0])/kl(J, lift)
        close(ratio, b/4, 1.e-5)
    print(f"FE58–59      {count} projected prices, three sharp curvature examples OK")


def check_fiber_and_zeros():
    def tv(x, y):
        return .5*np.sum(abs(x-y))
    def conditional(j, m, z):
        den = j[m].sum()
        if den > 0.:
            p = j[m].sum(1)/den
        else:
            p = np.full(j.shape[1], 1./j.shape[1])
        if j[m, :, z].sum() > 0.:
            q = normal(j[m, :, z])
        else:
            q = np.full(j.shape[1], 1./j.shape[1])
        return p, q
    for err in (0., .000003, .07, .35):
        n = 4
        p = normal(RNG.random(n)+.3)
        rows = np.repeat(np.eye(n), 2, axis=1)
        inside = normal(rows*RNG.random(rows.shape), 1)
        f = (1-err)*inside+err*normal(RNG.random(rows.shape), 1)
        g = (1-err)*inside+err*normal(RNG.random(rows.shape), 1)
        mixt = f[:, :, None]*g[:, None, :]
        cond = (1-err)*mixt+err*normal(RNG.random(mixt.shape), (1, 2))
        joint = cond*p[:, None, None]
        J = joint.sum(0)
        pi = np.outer(J.sum(1), J.sum(0))
        proj = lambda x: x.reshape(n, 2, n, 2).sum((1, 3))
        ratio = np.repeat(np.repeat(proj(J)/proj(pi), 2, axis=0), 2, axis=1)
        y = joint.sum(2)
        z = joint.sum(1)
        eps = tv(joint, y[:, :, None]*z[:, None, :]/p[:, None, None])
        ey = 1-y.reshape(n, n, 2).sum(2).max(0).sum()
        ez = 1-z.reshape(n, n, 2).sum(2).max(0).sum()
        assert tv(J, pi*ratio) <= 2*(eps+ey+ez)+1.e-12
    count = 0
    for _ in range(12):
        J = normal(RNG.random((3, 4, 5))**6)
        Jhat = J.copy()
        Jhat[Jhat < 1.e-5] = 0.
        if _ % 2 == 0:
            Jhat[0, :, 0] = 0.
        if _ % 3 == 0:
            Jhat[2] = 0.
        Jhat = normal(Jhat)
        eps = min(1., 2*tv(J, Jhat))
        for j, b in product((0, 1), (.1, 3., 1000., 1.e6)):
            val = np.zeros(2)
            for m, z in product(range(3), range(5)):
                P, Q = conditional(J, m, z)
                U, V = conditional(Jhat, m, z)
                if j:
                    P, Q, U, V = Q, P, V, U
                h = abs(soft_pair(P, Q, b)-soft_pair(U, V, b))
                assert h[0] <= modulus(tv(P, U), b)+math.log1p(b*tv(Q, V))+1e-12
                assert h[1] <= tv(P, U)+b*tv(Q, V)+1.e-12
                val += J[m, :, z].sum()*h
            assert val[0] <= modulus(eps, b)+math.log1p(b*eps)+1.e-12
            assert val[1] <= min(1., (1+b)*eps)+1.e-12
            count += 1
    print(f"FE60–63      four label lifts, {count} conditioned errors with zero cells OK")


def check_four_points():
    rational = 0
    for t, gamma in product((F(i, 64) for i in range(801)), (F(1, 1000), F(1, 16), F(1, 5))):
        price = t**2/(1+t**2)
        cap = max(F(0), t-gamma*t**2)/2
        assert price <= cap+8*gamma+int(t > 1/(2*gamma))
        rational += 1
    cuts = np.array([1., 2., 4., 8.])
    count = 0
    for n in (12, 24, 48):
        sizes = np.tile(cuts, n//4)
        X = sizes.sum()
        p = sizes/X
        for noise in (0., 1.e-4, .02):
            rows = (1-noise)*np.eye(n)+noise*normal(RNG.random((n, n)), 1)
            cols = (1-noise)*np.eye(n)+noise*normal(RNG.random((n, n)), 1)
            q = p[:, None, None]*rows[:, :, None]*cols[:, None, :]
            joint = q.sum(0)
            nu, eta = joint.sum(1), joint.sum(0)
            product_law = np.outer(nu, eta)
            lam = joint/product_law
            Y = q.sum(2)/nu[None, :]
            Z = q.sum(1)/eta[None, :]
            joint_posterior = q/np.where(joint > 0., joint, 1.)[None, :, :]
            hyz = -(q*np.log(np.where(q > 0., joint_posterior, 1.))).sum((0, 1))/eta
            posterior_product = Y[:, :, None]*Z[:, None, :]
            orbit = sizes[:, None, None]
            K = 2*math.sqrt(8.)
            qz = nu@np.maximum(0., np.sqrt(X*lam)-K*lam)
            combined = np.zeros(n)
            qbound = np.zeros(n)
            for k in cuts:
                b = X/k
                reverse = nu @ (b*lam/(1+b*lam))
                forward = (joint*(b/(b+lam))).sum(0)/eta
                diff = forward-reverse
                H = np.asarray([soft_pair(nu, joint[:, z]/eta[z], b)[1]
                                -soft_pair(joint[:, z]/eta[z], nu, b)[1] for z in range(n)])
                close(diff, H)
                B = math.sqrt(k)*(q*orbit/(orbit+k*posterior_product)).sum((0, 1))/eta
                # The per-column discrepancy from the exact conditional product
                # is bounded here by H(O | y,z)/4, the global sigmoid slope.
                close(orbit/X, p[:, None, None])
                assert np.all(abs(B-math.sqrt(k)*forward) <= math.sqrt(k)*hyz/4+1.e-11)
                t = np.sqrt(b*lam)
                gamma = K*math.sqrt(k)/X
                exceptional = nu @ (t > 1/(2*gamma))
                error = math.sqrt(k)*(8*gamma+exceptional+hyz/4)
                assert np.all(math.sqrt(k)*H >= B-qz/2-error-1e-11)
                combined = np.maximum(combined, math.sqrt(k)*H)
                qbound = np.maximum(qbound, B-qz/2-error)
                count += n
            assert np.all(combined >= qbound-1.e-11)
            if noise == 0.:
                # Deterministically readable orbit. Only matching columns
                # contribute to the baseline when the off-diagonal table is zero.
                matched = np.sqrt(sizes)*(.5-p/(1+p**2))
                assert combined@eta >= matched@eta-1.e-11
    print(f"FE64–68      {rational} exact scalar bounds, {count} column/weight comparisons OK")


def check_fixed_cost():
    # This independent numerical integral evaluates the deterministic benchmark.
    x, w = np.polynomial.hermite.hermgauss(144)
    w = w/math.sqrt(math.pi)
    u, r = np.polynomial.legendre.leggauss(96)
    for T in (.125, .25, .5, 1., 1.5, 2.):
        s = (u+1)*T/2
        sigmoid = 1/(1+np.exp(s[:, None]+2*np.sqrt(s[:, None])*x))
        by_path = (r @ (2*sigmoid**2*(1-sigmoid)) @ w)*T/2
        by_end = .5-w @ (1/(1+np.exp(T+2*math.sqrt(T)*x)))
        close(by_path, by_end, 1.e-9)
        assert 0 < by_end <= 8*T/27
        if T == 1.:
            fixed = by_end
            tilted = .5-.5*math.exp(-.25)*(w @ (1./np.cosh(x)))
            close(fixed, tilted)
            assert fixed > 11/70 and F(1, 2)-F(1, 2)*F(4, 5)*F(6, 7) == F(11, 70)
    for _ in range(64):
        p, q = normal(RNG.random((2, 21))**5, 1)
        tv = .5*sum(abs(p-q))
        a = sum(p*q/(p+q))
        assert (1-tv)/2-1.e-14 <= a <= 1-tv+1.e-14
        for x, y in ((p, q), (q, p)):
            close(soft_pair(x, y, 1.)[1], .5-a)
            assert a <= x@((y/x)**(1/3))+1.e-13
    for n in (15, 30, 60):
        sizes = np.tile([1, 2, 4, 8], n//15)
        weights = sizes/n
        counts = np.array([(sizes == k).sum() for k in (1, 2, 4, 8)])
        close(weights@np.sqrt(sizes), counts@np.array([1., 2., 4., 8.])**1.5/n)
    print(f"FE69–73      64 overlap pairs, six fixed-cost integrals, h(0,1) = {fixed:.12f} OK")


def check_controls():
    v1, v3 = (1/math.tanh(math.pi*j/32) for j in (1, 3))
    for j in (1, 3):
        assert 0 < (4*v1*v3/(v1+v3)**2)**j < 1.
    assert F(2**6, 3**3) == F(64, 27)
    for x in (1., 10., 100., 1000.):
        a = x/100000.
        E = 2*math.asinh(math.sin(math.pi*a/x))/a
        close(x*E, 2*math.pi, 1.e-9)
        assert 2*x*E < 32.
        if x > 100.:
            assert E < .01
    for i, j in product(range(1, 6), repeat=2):
        p, q, r, s = i, j, F(1), F(i+j, i+j+1)
        K = lambda t: p*r**t+q*s**t
        assert K(1)*K(3)-K(2)**2 == p*q*r*s*(r-s)**2 > 0
    assert 2-40*F(1, 20) == 0
    for n in range(4, 29):
        L = 2**n
        assert 4*math.sin(math.pi/L)**2*math.log(L) < 1 and 16/L <= 1
    close(8*math.sin(math.pi/4)**2, 4.)
    print("Controls     U(1), Maxwell both orders, BZ, N=4, Ising, bare UV arithmetic OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true", help="check Lean and all printed axiom sets")
    args = parser.parse_args()
    if not __debug__:
        parser.error("assertions must be enabled")
    docs()
    check_bayes()
    check_avoiding()
    check_sections()
    check_staples()
    check_prediction()
    check_tails()
    check_passage()
    check_arcs()
    check_cycle()
    check_soft()
    check_truncation()
    check_regularization()
    check_fiber_and_zeros()
    check_four_points()
    check_fixed_cost()
    check_controls()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()

