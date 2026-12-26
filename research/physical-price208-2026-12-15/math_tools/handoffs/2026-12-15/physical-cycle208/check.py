"""Deterministic DC checks. Local documents, deterministic tables and the existing Lean cache."""
from fractions import Fraction as F
from itertools import product
from math import prod, exp, sin, asinh, pi, sqrt, log
from pathlib import Path
import os
import re
import subprocess
import sys

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
BIT = (0, 1)


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs
    src = HERE / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(src)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(result.stdout, end="")
    result.check_returncode()
    deps = re.findall(r"'Cycle208\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    deps.extend((n, "") for n in re.findall(
        r"'Cycle208\.(\w+)' does not depend on any axioms", result.stdout))
    text = src.read_text()
    expected = re.findall(r"^theorem (\w+)", text, re.M)
    printed = re.findall(r"^#print axioms (\w+)", text, re.M)
    assert len(deps) == len(set(expected)) == 45
    assert sorted(n for n, _ in deps) == sorted(expected) == sorted(printed)
    assert not re.search(r"\b(?:sorry|admit|axiom)\b", text)
    assert all(not d or set(d.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, d in deps)
    print("Lean declarations and axiom lists", len(deps))


def document():
    doc = (HERE / "README.md").read_text()
    eqs = re.findall(r"\\tag\{DC(\d+[a-z]?)\}", doc)
    wanted = list(map(str, range(1, 15)))+["14"+s for s in "abcdefg"]
    wanted += list(map(str, range(15, 22)))+["21"+s for s in "abcde"]
    assert eqs == wanted+list(map(str, range(22, 30))), eqs
    for a, b in ((r'\[', r'\]'), (r'\(', r'\)'), (r'\begin{split}', r'\end{split}'),
                 (r'\begin{gathered}', r'\end{gathered}')):
        assert doc.count(a) == doc.count(b), (a, b)
    links = set(re.findall(r'\]\(([^)]+)\)', doc))
    assert all((HERE / path).is_file() for path in links)
    index = (HERE.parent / "physical-price208" / "INPUT.md").read_text()
    assert "../physical-cycle208/README.md" in index
    assert doc.count(r"\[") == len(eqs)
    return len(eqs), len(links)


def close(a, b, tol=3.e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def le(a, b):
    assert np.all(a <= b+3.e-10*(1+abs(b))), (a, b)


def normalized(a):
    return a / np.sum(a)


def tensor(pair):
    return np.kron(pair[0], pair[1])


def arc(s, m):
    return s @ np.linalg.matrix_power(s.T @ s, m-1)


def moment(s, m):
    return np.sum(np.linalg.svd(s, compute_uv=False)**(2*m))


def edge(p, m):
    # Direct conditional sampling, with counting reference measures.
    a, c = p.sum(1), p.sum(0)
    k = p/np.outer(a, c)
    s = p/np.sqrt(np.outer(a, c))
    left, right = p/a[:, None], p.T/c[:, None]
    r = left@np.linalg.matrix_power(right@left, m-1)/c[None, :]
    close(arc(s, m), r*np.sqrt(np.outer(a, c)))
    return k, s, r


def open_chain(rng):
    # DC1--9,15--17. Two strips joined at each end by non-product columns.
    local = powers = mixtures = reflection = directions = 0
    for m in range(1, 6):
        for _ in range(5):
            draw = lambda *shape: rng.uniform(.2, 4., shape)
            M, l, r = [draw(2, 2, 2) for _ in range(3)]
            p = normalized(np.einsum('u,ux,xy,yv,v->uxyv',
                            draw(4), tensor(l), tensor(M), tensor(r), draw(4)))
            q = p.sum((0, 3))
            x, y = q.sum(1), q.sum(0)
            prior = np.array([normalized(draw(3)) for i in BIT])
            S = draw(2, 3, 2, 2)
            S[:, 0] = M
            N = draw(2, 3, 2)
            N /= N.sum(2, keepdims=True)
            Nbar = np.einsum('ij,ijc->ic', prior, N)
            terms = {}
            for j, z in product(BIT, range(3)):
                s = S[j, z]
                d = np.zeros((2, 2, 2, 2))
                for u, a, c, v in product(BIT, repeat=4):
                    left = l[j, u, a]/(l[j]@M[j])[u, c]
                    right = r[j, c, v]/(M[j]@r[j])[a, v]
                    d[u, a, c, v] = (log(arc(s, m)[a, c])-(2*m-1)*log(s[a, c])
                                      +(m-1)*log(left*M[j, a, c])
                                      +m*log(right*M[j, a, c])-log(N[j, z, c]))
                    if z == 0:
                        close(d[u, a, c, v], log(arc(M[j], m)[a, c]*left**(m-1)
                                                 *right**m/N[j, z, c]))
                    local += 1
                terms[j, z] = d
            choices = list(product(range(3), repeat=2))
            weights, kernels, cols = [], [], []
            for z in choices:
                weights.append(prod(prior[i, z[i]] for i in BIT))
                s = tensor([S[i, z[i]] for i in BIT])
                col = tensor([N[i, z[i]] for i in BIT])
                h = s*(q/(s*arc(s, m)))**(1/(2*m))
                le(moment(h, m), 1.)
                kernels.append(h)
                cols.append(col)
                powers += 1
            kn, co, w = np.stack(kernels), np.stack(cols), np.array(weights)
            close(w@co, tensor(Nbar))
            for st in (0., (m-1)/2, m-1):
                factor = (co/(w@co))**((1+st)/(2*m))
                le(w@(factor*factor), 1.)
                h = np.einsum('k,ky,kxy->xy', w, factor, kn)
                rhs = np.einsum('k,kxy,kzy->xz', w, kn, kn)
                le(0., np.min(np.linalg.eigvalsh(rhs-h@h.T)))
                le(moment(h, m), 1.)
                dtest = 2*m*np.log(q/(np.sqrt(np.outer(x, y))*h))
                err = np.zeros(3)
                for u, a, c, v in product(range(4), repeat=4):
                    ratios = np.array([q[a, c]/y[c]*p[u, :, c, :].sum()/p[u, a, c, :].sum(),
                                       q[a, c]/x[a]*p[:, a, :, v].sum()/p[:, a, c, v].sum(),
                                       (w@co)[c]/y[c]])
                    err += ratios*p[u, a, c, v]
                    loss = 0.
                    for i in BIT:
                        indices = tuple((z >> i) & 1 for z in (u, a, c, v))
                        b = np.array([terms[1-i, z][indices] for z in range(3)])
                        b -= st*np.log(N[1-i, :, indices[2]]/Nbar[1-i, indices[2]])
                        loss -= 2*m*log(prior[1-i]@np.exp(-b/(2*m)))
                    close(dtest[a, c], loss + np.log(ratios)@np.array([m-1, m, 1]))
                    directions += 1
                close(err, 1.)
                mixtures += 1
            # Verify RT4 by summing all paths with m selected, plus two unselected.
            if m <= 3:
                p0 = normalized(draw(2))
                tr = draw(m+2, 2, 2)
                tr /= tr.sum(2, keepdims=True)
                nu, oracle, transfer = [p0], [], np.eye(2)
                for j, g in enumerate(tr):
                    transfer = transfer@g
                    nu.append(nu[-1]@g)
                    law = nu[-2][:, None]*g
                    aux = draw(2, 2)
                    h = aux*(law/(aux*arc(aux, m)))**(1/(2*m))
                    oracle.append(h/np.sqrt(law/g*nu[-1]) if 1 <= j <= m else g/nu[-1])
                val = 0.
                for path in product(BIT, repeat=m+3):
                    z = p0[path[0]]*prod(tr[j, a, c] for j, (a, c)
                                         in enumerate(zip(path, path[1:])))
                    cost = sum(log(tr[j, a, c]/nu[j+1][c]/oracle[j][a, c])
                               for j, (a, c) in enumerate(zip(path, path[1:])))
                    lam = transfer[path[0], path[-1]]/nu[-1][path[-1]]
                    val += z*exp(.5*log(lam)-cost)
                le(val, 1.)
            # Ordinary positive projection and fixed end columns, repeated reflections.
            b = normalized(draw(4))
            b = b/np.linalg.norm(b)
            ctrl, event = np.outer(b, b), np.outer(b, b)*rng.uniform(size=(4, 4))
            for n in (2, 4, 8):
                projected = np.linalg.matrix_power(event@event.T, n//2)
                le((b@event@b)**n, b@projected@b)
                close(b@np.linalg.matrix_power(ctrl, n)@b, 1.)
                reflection += 1
    return local, powers, mixtures, directions, reflection


def real_cycle(rng):
    # DC10--14,18--25. B is random and genuinely changes the exterior.
    cuts = leaks = switches = cyclic = oracle = changed = 0
    for _ in range(18):
        draw = lambda *shape: rng.integers(1, 15, shape).astype(float)
        l, M, r = draw(3, 2), draw(2, 3), draw(3, 2)
        left, right = draw(3, 3), draw(3, 2)
        raw = np.einsum('bu,ua,ac,cv,bv->buacv', left, l, M, r, right)
        tot = normalized(raw)
        allpairs = tot.sum((0, 1, 4))
        prob = tot.sum((1, 2, 3, 4))
        nu = allpairs.sum(0)
        donors = tot.sum((0, 4))
        data = tot.sum(0)
        for a, c in product(BIT, range(3)):
            # Swap just C in the full two copies before marginalization.
            acc = 0.
            for y in range(3):
                for b, u, v in product(range(3), range(3), BIT):
                    f = tot[b, u, a, c, v]/allpairs[a, c]
                    displaced = tot[b, u, a, y, v]/tot[b, u, a, c, v]
                    mass = np.sum(tot[:, :, :, y, :]*tot[:, :, :, c, :]
                                  /tot[:, :, :, y, :])
                    acc += f*displaced*mass
                    switches += 1
            close(acc, allpairs[a, :].sum()*nu[c]/allpairs[a, c])
            for u in range(3):
                loss = l[u, a]*M[a, c]/(l@M)[u, c]/(allpairs[a, c]/nu[c])
                cost = sum(donors[y, x, c]/nu[c]*l[u, x]*l[y, a]/(l[u, a]*l[y, x])
                           for y, x in product(range(3), BIT))
                close(cost, 1/loss)
                leaks += 1
        for m in (1, 2, 3, 4):
            s0, s1, root = edge(allpairs, m)
            choices = []
            for b in range(3):
                p = tot[b].sum((0, 3))/prob[b]
                close(p, normalized((left[b]@l)[:, None]*M*(r@right[b])[None, :]))
                k, S, R = edge(p, m)
                choices.append((p, k, S, R))
                if 2 <= m <= 3:
                    for a, c in product(BIT, range(3)):
                        val = anchor = weighted = 0.
                        for pairs in product(list(product(BIT, range(3))), repeat=m-1):
                            chain = [(a, c), *pairs]
                            dx = prod(p[x, y] for x, y in pairs)
                            cross = [(x, y) for (x, _), (_, y)
                                     in zip(chain, chain[1:]+chain[:1])]
                            ratio = prod(M[x, y] for x, y in cross)/prod(M[x, y] for x, y in chain)
                            val += dx*prod(k[x, y] for x, y in cross)
                            anchor += dx*ratio
                            weighted += dx*ratio*prod(k[x, y] for x, y in chain)
                            cyclic += 1
                        close(val, R[a, c])
                        close(anchor, 1/k[a, c])
                        close(weighted, val)
                        bare = sum(allpairs[u, v]*M[u, c]*M[a, v]/(M[u, v]*M[a, c])
                                   for u, v in product(BIT, range(3)))
                        changed += int(abs(bare-1/s0[a, c]) > 1.e-9)
            for u, a, c, v in product(range(3), BIT, range(3), BIT):
                H = l[u, a]*M[a, c]/(l@M)[u, c]
                G = M[a, c]*r[c, v]/(M@r)[a, v]
                def score(p, S, R):
                    pre, col = p.sum(0)[c], p.sum(1)[a]
                    al, cr = log(H*pre/p[a, c]), log(G*col/p[a, c])
                    d = log(arc(S, m)[a, c]/S[a, c]**(2*m-1))
                    d += (m-1)*log(H)+m*log(G)-log(pre)
                    close(d, log(R[a, c])+(m-1)*al+m*cr)
                    le(d, log(R[a, c])+(2*m-1)*max(al, cr))
                    return d
                score(allpairs, s1, root)
                post = tot[:, u, a, c, v]/data[u, a, c, v]
                jl = np.log(tot[:, u, :, :, v].sum((1, 2))/data[u, :, :, v].sum()/prob)
                close(np.log(post/prob), jl)
                dz = []
                for b, (p, _, S, R) in enumerate(choices):
                    info = log(p[:, c].sum()/nu[c])
                    cond = log(tot[b, u, :, c, v].sum()/data[u, :, c, v].sum()
                               *nu[c]/(p[:, c].sum()*prob[b]))
                    close(jl[b]-info, cond)
                    d = score(p, S, R)
                    dz.append(d-(m-1)*info)
                    close(d+(m+1)*jl[b]+(m-1)*cond, dz[-1]+2*m*jl[b])
                    cuts += 1
                dmix = -2*m*log(prob@np.exp(-np.array(dz)/(2*m)))
                close(post@np.exp((dmix-np.array(dz)-2*m*jl)/(2*m)), 1.)
                oracle += 1
    assert changed > 0
    return cuts, leaks, switches, cyclic, oracle, changed


def integrated_test(rng):
    # DC14a--g. Generate p by a true optimal ring. Independently enumerate its
    # full law, evaluate the entropy dual and test arbitrary non-optimal inputs.
    rings = trials = conditional = tails = 0
    for m, _ in product(range(1, 5), range(7)):
        b = 2*m-1
        draw = lambda *shape: rng.uniform(.15, 4., shape)
        basis = draw(2, 3)
        basis /= moment(basis, m)**(1/(2*m))
        p = basis*arc(basis, m)
        mu, nu = p.sum(1), p.sum(0)
        ref = np.outer(mu, nu)
        k, s0, R = edge(p, m)
        le(np.sum(p*R**(-1/b)), 1.)
        D = mass = 0.
        for paths in product(list(product(BIT, range(3))), repeat=m):
            dens = prod(basis[a, c]*basis[a2, c]
                        for (a, c), (a2, _) in zip(paths, paths[1:]+paths[:1]))
            D += dens*log(dens/prod(ref[a, c] for a, c in paths))
            mass += dens
            rings += 1
        close(mass, 1.)
        cost = 2*m*np.sum(p*np.log(k))-D
        le(0., cost)
        # External variables have distinct posteriors at the two ends.
        l, r = draw(3, 2), draw(3, 3)
        l /= l.sum(0)
        r /= r.sum(1, keepdims=True)
        joint = np.einsum("ua,ac,cv->uacv", l, p, r)
        um = joint.sum((1, 3))/nu[None, :]
        vm = joint.sum((0, 2))/mu[:, None]
        al = np.log(l[:, :, None]/um[:, None, :])
        cr = np.log(r[None, :]/vm[:, None, :])
        lg = (m-1)*al[:, :, :, None]+m*cr[None, :, :, :]
        Eal = np.sum(l[:, :, None]*al, axis=0)
        Ecr = np.sum(r[None, :]*cr, axis=2)
        le(0., Eal)
        le(0., Ecr)
        prior = cost+np.sum(p*((m-1)*Eal+m*Ecr))
        for ix, trial in enumerate((basis, s0, draw(2, 3), draw(2, 3))):
            S = trial/moment(trial, m)**(1/(2*m))
            Fk = S/np.sqrt(ref)
            J = arc(S, m)/np.sqrt(ref)
            G = np.log(J)+b*np.log(k/Fk)
            u0 = Fk/J**(1/b)
            proof = moment(u0*np.sqrt(ref), m)
            val = np.sum(ref*u0)
            le(val**(2*m), proof)
            le(proof, val)
            close(val, np.sum(p*np.exp(-G/b)))
            le(val, 1.)
            d = G[None, :, :, None]+lg
            le(np.sum(joint*np.exp(-d/b)), 1.)
            le(np.sum(joint*np.maximum(-d, 0)), b/exp(1.))
            reduced = np.sum(joint*d, axis=(0, 3))/p
            close(reduced, G+(m-1)*Eal+m*Ecr)
            for cut, high in product((.05, .2, 1.), (3., 12., 80.)):
                le(np.sum(p[reduced <= cut]),
                   np.sum(joint[d <= high])+(cut+b/exp(1.))/high)
                tails += 1
            trial_edge = Fk*J*ref
            close(trial_edge.sum(), 1.)
            ht = S*(p/trial_edge)**(1/(2*m))
            le(moment(ht, m), 1.)
            close(np.sum(p*G), 2*m*np.sum(p*np.log(k*np.sqrt(ref)/ht)))
            KL = np.sum(p*np.log(p/trial_edge))
            close(np.sum(p*G), 2*m*np.sum(p*np.log(k/Fk))-KL)
            le(cost, np.sum(p*G))
            le(prior, np.sum(joint*d))
            if ix == 0:
                close(cost, np.sum(p*G))
                close(prior, np.sum(joint*d))
            trials += 1
            conditional += p.size
    return rings, trials, conditional, tails


def endpoint_mix(rng):
    interp = odds = entropy = conditioned = sharp = 0
    for m, _ in product(range(1, 6), range(12)):
        draw = lambda *shape: np.exp(rng.uniform(-4., 4., shape))
        prior = normalized(draw(4))
        P = np.array([normalized(draw(3, 5)) for i in prior])
        p = np.einsum("z,zac->ac", prior, P)
        mu, nu = p.sum(1), p.sum(0)
        k, _, _ = edge(p, m)
        left = P.sum(2)/mu[None, :]
        right = P.sum(1)/nu[None, :]
        post = P*prior[:, None, None]/p[None, :, :]
        K, R, kernels = [], [], []
        for pp in P:
            kk, ss, rr = edge(pp, m)
            K.append(kk)
            R.append(rr)
            kernels.append(ss/rr**(1/(2*m)))
        for sign in (True, False):
            blocks = np.array(kernels) if sign else rng.normal(size=P.shape)
            if not sign:
                blocks = np.stack([s/moment(s, m)**(1/(2*m)) for s in blocks])
            svd = [np.linalg.svd(s, full_matrices=False) for s in blocks]
            def mix(z):
                raw = np.stack([(u*(d**(m*z)))@v for u, d, v in svd])
                return np.einsum("z,za,zac,zc->ac", prior, left**((1-z)/2),
                                 raw, np.sqrt(right))
            for v in (0j, .25j, 2j):
                le(np.linalg.norm(mix(v), 2), 1.)
                le(np.linalg.norm(mix(1+v)), 1.)
                interp += 2
            actual = mix(1/m)
            le(moment(actual, m), 1.)
            if not sign:
                continue
            T = actual/np.sqrt(np.outer(mu, nu))
            cost = np.log(R)+np.log(left[:, :, None])
            close(T/k, np.sum(post*np.exp(-cost/(2*m)), axis=0))
            colcost = -2*m*np.log(T/k)
            le(np.sum(p*colcost), np.sum(prior[:, None, None]*P*cost))
            le(np.sum(T*arc(actual, m)*np.sqrt(np.outer(mu, nu))), 1.)
            odds += T.size
            entropy += 1
            # Genuine B over the four endpoints versus resampling B from (A,C).
            U, V = draw(4, 3), draw(4, 5)
            U, V = U/U.sum(0), V/V.sum(0)
            # Artificial exterior mark, conditional only on B,A,C. Normalize by B.
            extra = draw(4, 3, 5, 6)
            extra /= extra.sum(3, keepdims=True)
            cond = post[:, :, :, None]*extra
            cond /= cond.sum(0, keepdims=True)
            delta = np.log(cond/post[:, :, :, None])
            actual_b = cost[:, :, :, None]+2*m*delta
            close(np.sum(cond*np.exp(-actual_b/(2*m)), axis=0),
                  np.broadcast_to((T/k)[:, :, None], (3, 5, 6)))
            J = np.log(P/p)
            A, C = np.log(left[:, :, None]), np.log(right[:, None, :])
            X, Y = np.log(U[0, :, None]), np.log(V[0, None, :])
            lhs = cost+(m-1)*X+m*Y
            rhs = np.log(R)+(m-1)*(X-J+C)+m*(Y-J+A)+J+(m-1)*(2*J-A-C)
            close(lhs, rhs)
            conditioned += delta.size
    for n, eps, m in product((2, 3), (1.e-2, 1.e-4, 1.e-8), (1, 2, 3)):
        u = (1-eps)*np.eye(n)+eps/n
        p = u.T@u/n
        I = np.sum(p*np.log(p*n*n))
        iA = np.sum(u*np.log(u*n))/n
        dual = 0.
        for row in product(range(n), repeat=2*m):
            mass = np.prod(u[:, row], axis=1).mean()
            dual += mass*log(mass*n**(2*m))
        lo = 2*m*I-dual
        le(lo, iA)
        if eps < 1.e-7:
            le(log(n)-1.e-5, lo)
        sharp += 1
    return interp, odds, entropy, conditioned, sharp


def model():
    # DC26--29. Independent enumeration of all reversal pairs at q=2.
    cycles = samples = closure = shapes = 0
    for q in (2, 3, 5, 7):
        dim = q*q
        eps = F(1, dim)
        marks = list(product(range(q), repeat=2))
        i, j, z = np.indices((q, q, q)).reshape(3, -1)
        hit = (z[:, None]+z+np.outer(i, i)+np.outer(j, j)) % q == 1
        K0 = q*hit
        K = (1-float(eps))*K0+float(eps)
        assert np.all(K > 0)
        close(K.mean(0), 1.)
        close(K.mean(1), 1.)
        for d in range(1, 8):
            true = arc(K/len(K), d)*len(K)
            expected = 1+float((1-eps)**(2*d-1)*F(1, dim)**(d-1))*(K0-1)
            close(true, expected)
            if d >= 2:
                copies = int(sqrt(q))
                le((1-1/dim)**copies, true**copies)
                le(true**copies, (1+(q-1)/dim)**copies)
            cycles += true.size
        if q != 2:
            continue

        def sym(delta, size):
            return (1-eps)*delta+eps/size

        def disclose(x, y, w):
            a, b, t = x
            c, d, u = y
            orientation, r, s, v = w
            if orientation == 0:
                return disclose(y, x, (1, s, r, v))
            inner = sum(e*f for e, f in zip(a, d))
            return sym(r == b, dim)*sym(s == c, dim)*sym((t+u+inner) % q == v, q)/2

        states = list(product(marks, marks, range(q)))
        words = list(product(BIT, marks, marks, range(q)))
        for x, y in product(states, repeat=2):
            mass = F(0)
            for w in words:
                raw = disclose(x, y, w)
                orient, a, b, t = w
                mirror = disclose(y, x, (1-orient, b, a, t))
                assert raw == mirror and raw > 0
                mass += raw
                samples += 1
            assert mass == 1
        # All positive-direction noiseless public words with three edges.
        # Check the true telescoping test including the two unreported endpoint labels.
        for a0, a1, a2, b1, b2, b3 in product(marks, repeat=6):
            dot = [sum(u*v for u, v in zip(a, b)) for a, b in
                   zip((a0, a1, a2), (b1, b2, b3))]
            for data in product(range(q), repeat=4):
                z0 = data[0]
                for ix, k in enumerate(dot):
                    t = (data[ix]+data[ix+1]+k) % q
                    z0 = (t-z0-k) % q
                assert z0 == data[-1]
                assert sum(z0 == y for y in range(q)) == 1
                closure += 1
    for q in (11, 97, 1019, 65537, 1000003, 1000000007):
        reps = int(sqrt(q))
        for n in range(1, 9):
            bad = (1-2.**(-n))**reps
            close(bad, float(F(2**n-1, 2**n)**reps))
            eps = F(1, q**2)
            assert 1-(1-eps)**(3*n) <= 3*n*eps
            le(sqrt(q)/q, 1/sqrt(q))
            shapes += 1
    return cycles, samples, closure, shapes


def cut_model():
    counts = exact = 0
    for v in (2, 3, 5, 8, 64, 256):
        n, r = v**4, v**8
        z = 1+F((r-1)**2, n+2*r-2)
        atom = F(v*r*r, v*(r*r+n-1)+(n-1)*(n+2*r-2))
        rho = (v*z-1)/(v*z+n-1)
        for m in range(1, 7):
            target = 1+(n-1)*rho**(2*m-1)
            if v <= 3:
                labels = np.arange(n)
                S = 1+(v-1)*np.eye(n)
                ll = np.where(labels == 0, float(r), 1.)
                p = normalized(S*np.outer(ll, ll))
                close(p[0, 0], float(atom))
                raw = S*(n+2*(r-1)+(r-1)**2*np.eye(n))
                close(edge(normalized(raw), m)[2][0, 0], float(target))
                read = edge(p, m)[2][0, 0]
                le(float(1-(1-atom)/atom), read)
                le(read, float(1/atom))
                exact += 1
            assert 1 < target <= n
            counts += 1
    return counts, exact


def physics():
    angle = gaussian = limits = 0
    for t in (.012, .05, .15):
        def heat(x, u):
            return sum(np.exp(-(x+i)**2/(4*u)) for i in range(-24, 25))/sqrt(4*pi*u)
        N = 96
        v = np.arange(N)/N
        kernel = heat(v[:, None]-v, t)
        for m in (1, 2, 5, 8):
            u = t*(2*m-1)
            f = sum(np.cos(2*pi*j*v)*exp(-4*pi*pi*u*j*j) for j in range(-64, 65))
            close(arc(kernel/N, m)[0]*N, f)
            close(f, heat(v, u))
            angle += N
    for rho, m in product((.2, .5, .9, .99), (1, 2, 4, 8)):
        n = 2*m
        # Expand all independent innovations, then check the full covariance.
        chol = np.zeros((n, n))
        chol[0, 0] = 1.
        for j in range(1, n):
            chol[j] = rho*chol[j-1]
            chol[j, j] = sqrt(1-rho**2)
        C = chol@chol.T
        close(C, rho**abs(np.subtract.outer(np.arange(n), np.arange(n))))
        close(C[0, -1], rho**(2*m-1))
        close(np.trace(np.kron(np.eye(6), C)), 6*n)
        gaussian += 1
    for ratio in (1., 4., 16., 64., 1024., 2.**20):
        n = 2**20
        close(2*n*asinh(sin(pi/(n*ratio))), 2*pi/ratio)
        limits += 1
    for i in range(1, 31):
        assert F(4*2**i, 2**i) == 4 and F(1, 2**i) < F(1, 2**(i-1))
        limits += 1
    return angle, gaussian, limits


if __name__ == "__main__":
    assert sys.flags.optimize == 0 and sys.argv[1:] in ([], ["--lean"])
    if "--lean" in sys.argv:
        lean()
    print("Open tests, Schatten bounds, mixtures, oriented bridge entries, reflections",
          open_chain(np.random.default_rng(208)))
    print("Actual cuts, left resamples, raw swaps, cycle terms, posterior checks, changes",
          real_cycle(np.random.default_rng(20261226208)))
    print("Ring laws, entropy trials, conditioned gains, truncations",
          integrated_test(np.random.default_rng(908)))
    print("Strip boundary norms, merged odds, costs, posterior corrections, sharp examples",
          endpoint_mix(np.random.default_rng(8264)))
    print("Return entries, marked transfer entries, recovered paths, tail checks", model())
    print("DT31-33 powers, direct matrices", cut_model())
    print("Angular entries, free Gaussian walks, physical limits", physics())
    print("Numbered equations, internal links", document())
