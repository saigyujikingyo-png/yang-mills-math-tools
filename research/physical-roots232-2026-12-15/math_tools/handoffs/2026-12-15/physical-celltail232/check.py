"""CTL232. Small exact enumerations and independent floating point checks."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, exp, expm1, factorial, fsum, isclose, log, prod
import os
from pathlib import Path
import re
import subprocess


def verify_lean():
    here = Path(__file__).resolve().parent
    path = here / "Audit.lean"
    src = path.read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(names) == len(set(names)) == 40
    assert names == re.findall(r"^#print axioms CellTail232\.(\w+)", src, re.M)
    assert not re.search(r"\b(sorry|axiom|admit|opaque|native_decide|unsafe|set_option)\b", src)
    release = "leanprover/lean4:v4.32.0"
    roots = [Path(os.getenv("VERIFIED_CORE", "."))]
    roots.extend(p / "VerifiedCore" for p in (*here.parents, Path.cwd(), *Path.cwd().parents))
    for root in roots:
        tc = root / "lean-toolchain"
        libs = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
        if tc.is_file() and tc.read_text().strip() == release and any(
                (d / "Mathlib/Analysis/MeanInequalitiesPow.olean").is_file() for d in libs):
            break
    else:
        raise RuntimeError("请设置 VERIFIED_CORE，指向已有 Mathlib 的 VerifiedCore 4.32.0")
    proc = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
                           str(path)], cwd=here,
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(str(p.resolve()) for p in libs)),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    deps = re.findall(r"'CellTail232\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    deps += [(x, "") for x in re.findall(
        r"'CellTail232\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(x for x, _ in deps) == sorted(names), proc.stdout
    assert all(not d or set(d.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, d in deps)
    print("Lean 4.32.0 警告及公理审计通过", len(deps))


def near(x, y, tol=2e-9):
    assert isclose(x, y, rel_tol=tol, abs_tol=tol), (x, y)


def le(x, y):
    assert x <= y + 2e-9 * max(1., abs(y)), (x, y)


def kl(p, q):
    return fsum(x * log(x / y) for x, y in zip(p, q, strict=True) if x)


def counts_check():
    # Pearson expansion, first and second moments under the exact ordinary law.
    batches = 0
    for s in range(2, 6):
        ps = [F(i + 1, s*(s+1)//2) for i in range(s)]
        for n in range(1, 6):
            lam = [n*p for p in ps]
            ey = ey2 = F(0)
            for zs in product(range(s), repeat=n):
                N = Counter(zs)
                weight = prod(ps[i] for i in zs)
                y = sum((N[e]-lam[e])**2/(n*lam[e]) for e in range(s))
                assert n*(y+1) == sum(1/lam[i] for i in zs) + 2*sum(
                    1/lam[zs[i]] for i in range(n) for j in range(i) if zs[i] == zs[j])
                ey += weight*y
                ey2 += weight*y*y
                batches += 1
            var = sum(p/x**2 for p, x in zip(ps, lam)) - F(s, n)**2
            assert ey == F(s-1, n)
            assert ey2-ey**2 == var/n + F(2*(n-1)*(s-1), n**3)
    # Bounds on the specific growing family, without materializing the large array.
    a = F(1, 32)
    assert 7*a**2 < a/4
    assert 2*F(2, 3) - 1/(1-a) >= F(1, 4)
    assert 5*(1+F(33, 16))/65536 < F(1, 4096)
    for k in range(32, 2049):
        w = (1 << 15)*k.bit_length()
        n = (16 + 33*k)*w//16
        assert n == (k+1)*w + k*w*(1+2*a)
        assert 3*k*w+k+1 < 2*n
        assert (kw := k*w+k+1)**2 > 3*k*w+k+2
        assert kw <= n
        # rho <= 2^-k and exp(-w/4096) <= (k+1)^-8.
        err = F(w+1, 2**k) + F(1028, n) + F((4*n+2)*(3*k+1), (k+1)**8)
        assert err < F(1, 8)
        assert F(w, 2**k)*F(1, 2**(k+1))*8**k == w*2**(k-1)
    print("计数展开", batches, "个有理样本，增长族参数与概率上端", 2048-31, "组")


def scale(weights, groups):
    # Groups are the lists of incident cells of each required margin.
    q = list(map(float, weights))
    for t in range(60000):
        for line, target in groups:
            f = target / fsum(q[i] for i in line)
            for i in line:
                q[i] *= f
        if t % 8 == 0 and max(abs(fsum(q[i] for i in line) - target)
                              for line, target in groups) < 8e-13:
            return q
    raise ArithmeticError("小表缩放未达到公差")


def fit2(lam, N, size):
    idx = list(product(range(size), repeat=2))
    groups = []
    for axis in range(2):
        for i in range(size):
            row = [u for u, v in enumerate(idx) if v[axis] == i]
            groups.append((row, sum(N[idx[u]] for u in row)))
    q = scale([lam[e] for e in idx], groups)
    n, norm = sum(N.values()), fsum(lam.values())
    x = [t/n for t in q]
    obs = [N[e]/n for e in idx]
    p = [lam[e]/norm for e in idx]
    near(kl(obs, p), kl(obs, x) + kl(x, p))
    return dict(zip(idx, q))


def ring_check():
    # Small positive tables of the same graph. Padding is deliberately enlarged
    # for the cancellation checks. Actual margins are rebuilt from counts.
    cases = cycles = comparisons = 0
    a = 1/32
    for k, w, flag in product(range(1, 5), range(1, 4), range(3)):
        size = k+1+k*w
        B = [((j+1) % (k+1), j) for j in range(k+1)]
        rare = (0, 0)
        branches = []
        weights = {e: w for e in B}
        weights[rare] = w*2.**(-k)
        N = Counter({e: w + flag*(j % 2) for j, e in enumerate(B)})
        for j in range(1, k+1):
            layer = []
            for i in range(w):
                u = k+1+(j-1)*w+i
                L, D, R = (j, u), (u, u), (u, j)
                weights.update({L: a, D: 1., R: a})
                N[D] = 1+((i+j) % 2 if flag else 0)
                if flag and i:
                    N[L] = (j+i) % 3
                    N[R] = int(flag == 2) + (i*j) % 2
                layer.append((L, D, R))
            branches.append(layer)
        assert len(weights) == 3*k*w+k+2
        missing = set(product(range(size), repeat=2))-weights.keys()
        pad = (1e-8 if not flag else 1e-4) / len(missing)
        weights.update({e: pad for e in missing})
        x = fit2(weights, N, size)
        z = x[rare]
        tau = fsum(x[e] for e in missing)
        row, col = Counter(), Counter()
        for e in missing:
            row[e[0]] += x[e]
            col[e[1]] += x[e]
        for j, layer in enumerate(branches, start=1):
            A = C = loss = hsum = 0.
            for L, D, R in layer:
                t, u = col[L[1]], row[R[0]]
                near(x[L]-N[L]+x[D]-N[D], -t)
                near(x[R]-N[R]-(x[L]-N[L]), t-u)
                le(-min(N[L], N[R]), x[L]-N[L]+t)
                loss += min(N[L], N[R])
                A += x[L]-N[L]
                C += x[R]-N[R]
                if N[L] == N[R] == 0:
                    hsum += x[L]+t
                comparisons += 1
            le(abs(A-z), tau)
            le(abs(C-z), tau)
            le(hsum, z+2*tau+loss)
            le(N[B[j]]-z-2*tau, x[B[j]])
        for choices in product(*branches):
            lhs = z/weights[rare]*prod(x[L]*x[R]/(a*a*x[D]) for L,D,R in choices)
            rhs = prod(x[e]/w for e in B)
            near(lhs, rhs)
            cycles += 1
        if not flag:
            assert tau < w/4096 and z > w/1024
        cases += 1
    fixed = 0
    for n, eps in product(range(2, 9), (0.2, 0.125, 0.08)):
        xdiag = [(i, i) for i in range(n)]
        forward = [(i, (i+1) % n) for i in range(n)]
        w = {v: exp(-1/eps**2) for v in product(range(n), repeat=2)}
        w.update({e: 1. for e in xdiag+forward})
        w[forward[0]] = eps
        x = fit2(w, Counter(xdiag), n)
        assert x[forward[0]] > eps**(1/n)/4
        near(fsum(log(x[e]) for e in forward), log(eps)+fsum(log(x[e]) for e in xdiag))
        fixed += 1
    print("严格正图", cases, "张，支路", comparisons, "条，环相消", cycles, "次，固定批量环", fixed, "张")


def route_check():
    # All sets of exceptional layers and all admissible retained branches.
    cases = cuts = paths = 0
    a = 1/32
    for k, w, mode in product(range(2, 6), (1, 2), (0, 1)):
        size = k+1+k*w
        B = [((j+1) % (k+1), j) for j in range(k+1)]
        rare = (0, 0)
        jumps = {(i,h): (i+1,h) for i in range(k) for h in range(i+1,k+1)}
        weights = {e: w for e in B}
        weights[B[0]] = weights[B[-1]] = k*w
        N = Counter(weights)
        weights[rare] = w*2.**(-k)
        for (i,h), e in jumps.items():
            weights[e] = 2.**(i-h)
            N[e] = mode*int((i+2*h) % 3 == 0)
        branches = {}
        for j in range(1, k+1):
            layer = []
            for i in range(w):
                u = k+1+(j-1)*w+i
                L, D, R = (j, u), (u, u), (u, j)
                weights.update({L: a, D: 1., R: a})
                N[D] = 1+((i+j) % 2)
                N[L] = mode*int(i and j % 2)
                N[R] = mode*int(i and j % 3)
                layer.append((L,D,R))
            branches[j] = layer
        assert len(weights) == 3*k*w+k+2+k*(k+1)//2
        near(fsum(weights.values())-weights[rare], (65*k/16-1)*w +
             fsum((k+1-d)*2.**(-d) for d in range(1,k+1)))
        missing = set(product(range(size), repeat=2))-weights.keys()
        weights.update({e: 1e-5/len(missing) for e in missing})
        x = fit2(weights, N, size)
        z = x[rare]
        tau = fsum(x[e] for e in missing)
        col = Counter()
        for e in missing:
            col[e[1]] += x[e]
        sumU = sumV = 0.
        for j in range(1,k+1):
            U = sum(N[e] for (i,h),e in jumps.items() if i < j <= h)
            V = fsum(x[e] for (i,h),e in jumps.items() if i < j <= h)
            sumU += U
            sumV += V
            A = C = loss = good = 0.
            for L,D,R in branches[j]:
                A += x[L]-N[L]
                C += x[R]-N[R]
                loss += min(N[L], N[R])
                if N[L] == N[R] == 0 and N[D]:
                    good += x[L]+col[L[1]]
            le(abs(A+V-U-z), tau)
            le(abs(C+V-U-z), tau)
            le(N[B[j]]-z-2*tau-U, x[B[j]])
            le(V+good, z+2*tau+loss+U)
            cuts += 1
        near(sumU, fsum((h-i)*N[e] for (i,h),e in jumps.items()))
        near(sumV, fsum((h-i)*x[e] for (i,h),e in jumps.items()))
        for mask in range(1 << k):
            bad = {j for j in range(1,k+1) if mask & (1 << (j-1))}
            keep = sorted(({0,k} | (set(range(1,k+1))-bad)))
            via, across = [], []
            for i,h in zip(keep,keep[1:]):
                if h == i+1 and h not in bad:
                    via.append(branches[h])
                else:
                    across.append((i,h))
            span = sum(h-i for i,h in across)
            assert len(across) <= len(bad) and span <= 2*len(bad)
            assert len(via) + span == k
            le(fsum(x[jumps[e]] for e in across), sumV)
            jump = prod(x[jumps[i,h]]*2**(h-i) for i,h in across)
            rhs = prod(x[B[i]]/weights[B[i]] for i in keep)
            for path in product(*via):
                lhs = z/weights[rare]*jump*prod(x[L]*x[R]/(a*a*x[D]) for L,D,R in path)
                near(lhs, rhs)
                paths += 1
        cases += 1
    # Full-size parameter bounds. Cross-layer total is k-1+2^-k.
    w = 1 << 30
    for k in range(2, 2050):
        n = (65*k*w)//16-w+k-1
        assert 3*k*w < n < 5*k*w
        assert n+(3*k*w+k+1)+4*k < 3*n
        assert F(30,262144) < F(1,4096)
        assert F(k,2048)+F(16*k*1024,w) <= F(k,1024)
        assert F(7*k*w,2048)+4*k <= F(4*k*w,1024)
        assert k-3*(k-2*F(k,1024))+F(40*k,1024) < -k-1
    print("跨层图", cases, "张，前缀", cuts, "个，绕行相消", paths, "次，线性批量参数", 2048, "组")


def moment_check(m, n, seed):
    # Work in the independent slot base and sum over sorted column values.
    # Separately enumerate all iid root lists, including multiplicities.
    states = list(product(range(2), repeat=m))
    p = {x: F(1+((i+1)**3+7*i*seed+seed**2) % 17) for i, x in enumerate(states)}
    bad = states[-1]
    p[bad] /= 11
    tot = sum(p.values())
    p = {x: v/tot for x, v in p.items()}
    mu = [[sum(v for x, v in p.items() if x[j] == u) for u in range(2)] for j in range(m)]
    h = {x: float(v / prod(mu[j][u] for j,u in enumerate(x))) for x,v in p.items()}
    root_law = Counter()
    for roots in product(states, repeat=n):
        root_law[tuple(map(sum, zip(*roots)))] += prod(p[x] for x in roots)
    assert sum(root_law.values()) == 1
    value = 1/float(p[bad])
    Z = 2-float(p[bad])
    tilted = {x: (value if x == bad else 1.)*h[x]/Z for x in states}
    marginal = [tilted]
    for j in reversed(range(m)):
        marginal.append({x: fsum(float(mu[j][b])*marginal[-1][x+(b,)] for b in (0,1))
                         for x in product(range(2), repeat=j)})
    marginal.reverse()
    near(marginal[0][()], 1.)
    cells = list(product(range(n), repeat=m))
    groups = [([i for i,x in enumerate(cells) if x[j] == t], 1.)
              for j in range(m) for t in range(n)]
    look = {x:i for i,x in enumerate(cells)}
    matches = [[look[(i,)+tuple(a[i] for a in sig)] for i in range(n)]
               for sig in product(permutations(range(n)), repeat=m-1)]
    assert len(matches) == factorial(n)**(m-1)
    const = (m-1)*log(n**n/factorial(n))/n
    # Rank <= mn and the determinant expansion give this conservative positive
    # vertex-coordinate lower bound, with exact delta = 1 for two columns.
    delta = 1. if m == 2 else 1/factorial(m*n)
    expo = log(value)
    posterior, tilted_cells = Counter(), Counter()
    eL = eexp = ex2 = ey = stream = 0.
    for totals, mass in root_law.items():
        obs = [tuple([0]*(n-t)+[1]*t) for t in totals]
        vals = [tuple(obs[j][i] for j,i in enumerate(c)) for c in cells]
        base = float(prod(comb(n,t)*mu[j][0]**(n-t)*mu[j][1]**t for j,t in enumerate(totals)))
        K = [h[x] for x in vals]
        K1 = [k*(value if x == bad else 1.) for k,x in zip(K,vals)]
        q, q1 = scale(K, groups), scale(K1, groups)
        C = exp(-kl(q, K))
        C1 = exp(-kl(q1, K1))
        r = fsum(prod(q[i] for i in sig) for sig in matches)
        likelihoods = [prod(K[i] for i in sig) for sig in matches]
        per = fsum(likelihoods)
        near(base*per/len(matches), float(mass))
        near(per/C, r)
        P = [0.]*len(cells)
        for sig, v in zip(matches, likelihoods):
            for i in sig:
                P[i] += v/per
        L = kl(P, q)/n
        T = fsum(z for z,x in zip(q,vals) if x == bad)/n
        le(n*L, -log(r))
        le(exp(n*expo*T), C1/C)
        le(1+n*T/delta*expm1(delta*expo/n), (C1/C)**(1/n))
        # One-cell sequential updates for the tilted density, independently
        # of scaling. Slots on the same axis have disjoint incident sets.
        w = [float(n**(1-m))]*len(cells)
        seq = 1.
        for u, (line, _) in enumerate(groups):
            j = u//n
            a = {i:w[i]*marginal[j+1][vals[i][:j+1]]/marginal[j][vals[i][:j]]
                 for i in line}
            z = fsum(a.values())/fsum(w[i] for i in line)
            for i in line:
                w[i] = a[i]/z
            seq *= z
            near(fsum(w), n)
        near(log(C1/Z**n), (m-1)*n*log(n)+log(seq)-kl(q1,w))
        le(C1/Z**n, (n**((m-1)*n))*seq)
        stream += base*seq
        mass = float(mass)
        eL += mass*L
        eexp += mass*exp(n*(L + T*expo-log(Z)))
        ex2 += mass*C1/(r*C)
        ey += base*C1/len(matches)
        for x, qv, pv in zip(vals,q,P):
            tilted_cells[x] += mass*qv/n
            posterior[x] += mass*pv/n
    near(stream, 1.)
    near(ex2, ey)
    le(ey, exp(n*const)*Z**n)
    le(eexp, exp(n*const))
    for x in states:
        near(posterior[x], float(p[x]))
    le(kl([float(p[x]) for x in states],[tilted_cells[x] for x in states]), eL)
    le(eL+kl([tilted_cells[x] for x in states],[float(p[x]) for x in states]), const)
    le(tilted_cells[bad], delta*(2*exp(const)-1)/(n*expm1(delta*expo/n)))
    return len(states)**n, len(root_law), len(matches)*len(root_law), len(root_law)*n*m


def whole_tilt(m, n):
    # No sorting. Both the tilt of the observed table and the test on
    # (slot, value) distinguish slot numbers. The auxiliary table may be sparse.
    states = list(product(range(2), repeat=m))
    slots = list(product(range(n), repeat=m))
    count = len(slots)
    labels = {x:j for j,x in enumerate(states)}
    lookup = {x:j for j,x in enumerate(slots)}
    groups = [([i for i,x in enumerate(slots) if x[j] == t], 1.)
              for j in range(m) for t in range(n)]
    matches = [[lookup[(i,)+tuple(a[i] for a in sig)] for i in range(n)]
               for sig in product(permutations(range(n)), repeat=m-1)]
    p = {x: 1+((5*labels[x]+3)**3+2*sum(x)) % 11 for x in states}
    norm = sum(p.values())
    p = {x:v/norm for x,v in p.items()}
    mu = [[fsum(p[x] for x in states if x[j] == u) for u in (0,1)] for j in range(m)]
    h = {x:p[x]/prod(mu[j][u] for j,u in enumerate(x)) for x in states}
    factor = [{x:1+((i+4)*(labels[x]+1)+2*i) % 13 for x in states} for i in range(count)]
    Z = [fsum(p[x]*f[x] for x in states) for f in factor]
    avg = fsum(Z)/count
    marginal = []
    for i in range(count):
        chain = [{x:h[x]*factor[i][x]/Z[i] for x in states}]
        for j in reversed(range(m)):
            chain.append({x:fsum(mu[j][b]*chain[-1][x+(b,)] for b in (0,1))
                          for x in product(range(2), repeat=j)})
        marginal.append(chain[::-1])
    c = (m-1)*log(n**n/factorial(n))/n
    dom = [p[x]/count for _ in slots for x in states]
    base = []
    mass = []
    inclined = []
    summary = []
    integrated = 0.
    mgf = [0.]*3
    for data in product(range(2), repeat=n*m):
        obs = [data[j*n:(j+1)*n] for j in range(m)]
        vals = [tuple(obs[j][a] for j,a in enumerate(s)) for s in slots]
        b = prod(mu[j][v] for j,col in enumerate(obs) for v in col)
        K = [h[x] for x in vals]
        f = [factor[i][x] for i,x in enumerate(vals)]
        K1 = [a*v for a,v in zip(K, f)]
        post = [prod(K[i] for i in sig) for sig in matches]
        per = fsum(post)
        post = [x/per for x in post]
        P = [0.]*count
        for v,sig in zip(post,matches):
            for i in sig:
                P[i] += v
        q, q1 = scale(K,groups), scale(K1,groups)
        ell = kl(P,q)/n
        total = -fsum(v*log(v) for v in P) + fsum(v*log(v) for v in post)
        r = fsum(prod(q[i] for i in sig) for sig in matches)
        near(n*ell+total, -log(r))
        le(0, total)
        density = per/len(matches)
        near((kl(P,K)/n+(m-1)*log(n)), c-(log(density)+total)/n)
        near((kl(q,K)/n+(m-1)*log(n)), c-(log(density)+total)/n-ell)
        w = [n**(1-m)*v/avg for v in Z]
        seq = 1.
        for t,(line,_) in enumerate(groups):
            j = t//n
            new = {i:w[i]*marginal[i][j+1][vals[i][:j+1]]/marginal[i][j][vals[i][:j]]
                   for i in line}
            z = fsum(new.values())/fsum(w[i] for i in line)
            for i in line:
                w[i] = new[i]/z
            seq *= z
            near(fsum(w), n)
        near(-kl(q1,K1)-n*log(avg), (m-1)*n*log(n)+log(seq)-kl(q1,w))
        integrated += b*seq
        mass.append(b*density)
        base.append(b)
        score = sum((j+1)*v for j,v in enumerate(data))
        inclined.append(mass[-1]*(1+(score**2+3*data[0]+7*data[-1]) % 23))
        chosen = matches[(score+3*data[0]) % len(matches)]
        tables = []
        for a,prob in enumerate((0., 0.5, 1.)):
            rho = [((1-prob)*v+prob*(i in chosen))/n for i,v in enumerate(q)]
            for line, _ in groups:
                near(fsum(rho[i] for i in line), 1/n)
            penalty = kl(rho, [x/n for x in q])
            mean = fsum(x*log(y) for x,y in zip(rho,f))
            cost = ell+total/n
            mgf[a] += mass[-1]*exp(n*(cost+mean-penalty-log(avg)-c))
            tables.append((rho,cost,penalty))
        summary.append((vals,tables))
    near(fsum(base), 1.)
    near(fsum(mass), 1.)
    near(integrated, 1.)
    incline = [x/fsum(inclined) for x in inclined]
    for a in range(3):
        le(mgf[a], 1.)
        for chi in (mass,incline):
            lhs = [0.]*len(dom)
            loss = divergence = rowterm = 0.
            for pr,(vals,tables) in zip(chi,summary):
                rho,cost,penalty = tables[a]
                loss += pr*cost
                divergence += pr*penalty
                rowterm += pr*fsum(v*log(v*count) for v in rho if v)
                for i,x in enumerate(vals):
                    lhs[i*len(states)+labels[x]] += pr*rho[i]
            nu0 = [prod(mu[j][v] for j,v in enumerate(x))/count for _ in slots for x in states]
            le(kl(lhs,nu0), kl(chi,base)/n + rowterm)
            le(kl(lhs,dom)+loss, c+kl(chi,mass)/n+divergence)
    return len(mass), len(mass)*len(matches), len(mass)*n*m, 3*len(mass)


def main():
    if not __debug__:
        raise RuntimeError("复算需要启用断言")
    cli = ArgumentParser()
    cli.add_argument("--lean", action="store_true")
    opts = cli.parse_args()
    counts_check()
    ring_check()
    route_check()
    trials = [moment_check(m, n, seed)
              for m,n in ((2,2),(2,3),(2,4),(3,2),(3,3),(4,2)) for seed in range(1,4)]
    roots, tables, perm_count, streamed = map(sum, zip(*trials))
    print("独立根序列", roots, "个，乱序值表", tables, "张，完整配对", perm_count,
          "组，逐槽归一", streamed, "次")
    whole = [whole_tilt(m,n) for m,n in ((2,2),(2,3),(3,2),(3,3),(4,2))]
    raw, perms, slots, penalties = map(sum, zip(*whole))
    print("整表倾斜补充，未排序表", raw, "张，完整配对", perms, "组，非均匀初权更新",
          slots, "次，可行抽格律", penalties, "个，联合 KL", 6*len(whole), "组")
    if opts.lean:
        verify_lean()


if __name__ == "__main__":
    main()
