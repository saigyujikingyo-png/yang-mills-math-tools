"""Deterministic DK checks. No original Wilson data or output files."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libraries = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libraries:
        raise RuntimeError("VerifiedCore Mathlib cache is required")
    path = here / "Audit.lean"
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries)))
    run = subprocess.run(["elan", "run", release, "lean", "-j2",
                          "-DwarningAsError=true", str(path)],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         text=True, env=env)
    print(run.stdout, end="")
    run.check_returncode()
    code = path.read_text()
    assert not re.search(r"\b(sorry|admit|axiom)\b", code)
    names = re.findall(r"^theorem (\w+)", code, flags=re.MULTILINE)
    results = re.findall(r"'Klein212\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    results += [(name, "") for name in re.findall(
        r"'Klein212\.(\w+)' does not depend on any axioms", run.stdout)]
    assert len(names) == len(set(names)) == 55
    assert sorted(names) == sorted(name for name, _ in results)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Quot.sound", "Classical.choice"}
               for _, ax in results)
    print("Lean", release, len(results), "declarations, standard axioms only")


def close(x, y, tol=2e-10):
    assert np.allclose(x, y, rtol=tol, atol=tol), (x, y)


def check_leq(x, y, eps=5e-10):
    assert np.all(np.asarray(x) <= np.asarray(y) + eps*(1+np.abs(y))), (x, y)


def direct_exchange(M):
    a, c = M.shape
    D = np.kron(M, M)
    E = D.reshape(a, a, c, c).swapaxes(2, 3).reshape(a*a, c*c)
    return D, E


def circle_transfer(cross, along, size):
    # All words along the wall. Each tangential interaction is split in two.
    states = np.array(list(product(range(len(cross)), repeat=size)), dtype=int)
    osc = np.sqrt(np.prod(along[states, np.roll(states, 1, axis=1)], axis=1))
    S = osc[:, None]*osc[None, :]
    for col in states.T:
        S *= cross[col[:, None], col[None, :]]
    return S


def mirrors():
    # Two real, positive, interacting t and x transfers. The second has a two-step I.
    powers = np.linalg.matrix_power
    examples = [
        (np.array([[10, 2, 1], [2, 10, 3], [1, 3, 10.]]),
         np.array([[5, 4, 4], [4, 5, 4], [4, 4, 5.]]), 6, 1),
        (np.array([[9, 1], [1, 9.]]), np.array([[11, 10], [10, 11.]]), 8, 2)]
    loops, costs, shifts = 0, [], 0
    for X, V, T, ell in examples:
        q = len(X)
        U = V**2
        for A in (X, U):
            assert np.linalg.eigvalsh(A)[0] > 0
        W = list(product(range(q), repeat=2))
        n = q**4
        # State index (bottom, top, a, a'). The real row order is (bottom,a,top,a').
        ix = np.arange(n).reshape((q,)*4)
        flip = ix.swapaxes(2, 3).ravel()
        raw = circle_transfer(X, U, 4)
        seq = ix.swapaxes(1, 2).ravel()
        S = raw[seq][:, seq]
        Tm = circle_transfer(U, X, T)
        check_leq(0, np.linalg.eigvalsh(S)[0]/S.max())
        check_leq(0, np.linalg.eigvalsh(Tm)[0]/Tm.max())
        Z = np.trace(powers(S, T))
        close(Z, np.trace(powers(Tm, 4)))
        close(S[:, flip], S[flip])
        K = powers(S, T//2)
        outer = powers(S, (T//2-ell)//2)
        p = np.sum(K*K, axis=1)/Z
        assert np.max(K[:,flip]/K) > 1.000001
        eigvals, vec = np.linalg.eigh(S)
        eigvals /= eigvals.max()
        assert min(eigvals) > 0
        Sn = S/np.linalg.eigvalsh(S)[-1]
        Hstep = (T//2-ell)//2
        Wleft = powers(Sn,Hstep)
        odd = np.sum(K*K[:, flip], axis=1)/Z
        check_leq(odd, p)
        close(odd.sum(), np.trace(powers(S,T)[flip])/Z)
        masks = [np.ones(n, dtype=bool), np.arange(n) % 5 == 1,
                 np.arange(n) < flip, np.arange(n) == flip]
        marker = np.arange(n) < flip
        plates = {}
        for i, (u, v) in enumerate(W):
            for j, (a, b) in enumerate(W):
                m = (V[u]*V[v])[:, None]*X*(V[a]*V[b])[None, :]
                plates[i, j] = (X[u, a]*X[v, b], m)
        paths = []
        for base in product(range(q*q), repeat=ell+1):
            times, M = 1., np.eye(q)
            for u, v in zip(base, base[1:]):
                w, m = plates[u, v]
                times *= w
                M = M@m
            D, E = direct_exchange(M)
            yz = tuple(slice(t*q*q, (t+1)*q*q) for t in (base[0],base[-1]))
            paths.append((yz, times*D, E/D))
        for cut, alpha in product([0.0, .2, .65, 1.7, 3.], [.1, .35, .5, .8]):
            S0, S1, B, R, F, A, Bq = np.zeros((7, n, n))
            for yz, D, L in paths:
                d = -np.log(L)
                E = (np.abs(d) <= cut)
                S0[yz] += D
                S1[yz] += D*L
                B[yz] += D*E
                R[yz] += D*E*L
                F[yz] += D*E*(L**alpha)
                A[yz] += D*(L**alpha)
                Bq[yz] += D*(d <= cut)
            close(S0, powers(S, ell))
            if cut == .65:
                longG = A/np.linalg.eigvalsh(S)[-1]**ell
                oneG = np.zeros_like(S)
                for (i,j),(scale,mm) in plates.items():
                    slab = tuple(slice(q*q*x,q*q*(x+1)) for x in (i,j))
                    direct, crossed = direct_exchange(mm)
                    oneG[slab] = scale*direct*(crossed/direct)**alpha
                oneG /= np.linalg.eigvalsh(S)[-1]
                for sublength, G in ((1,oneG),(ell,longG)):
                    check_leq(G@powers(Sn,ell-sublength),longG)
                    c = T//2-sublength
                    Wright = powers(Sn,c-Hstep)
                    for mask in masks:
                        proj = np.diag(mask.astype(float))
                        comm = proj@Wleft-Wleft@proj
                        close((comm**2).sum(),2.*np.trace(proj@Wleft@(np.eye(n)-proj)@Wleft))
                        check_leq(proj@Wleft@G@Wright,proj@Wleft@longG@Wleft)
                        D = Wleft@proj@G@Wright
                        check_leq(np.linalg.norm(D),np.linalg.norm(proj@Wleft@longG@Wleft)
                                  +np.linalg.norm(comm))
                        diag = np.diag(vec.T@proj@G@vec)
                        check_leq(np.abs(diag),1)
                        close(np.diag(vec.T@D@vec),eigvals**c*diag)
                        for beta in (1, 2, 5, 11):
                            r = min(1.,beta/(1.5*c))
                            qh = 2/(2-r)
                            lhs = np.trace(proj@G@powers(Sn,beta))
                            rhs = np.linalg.norm(D)**r * np.sum(eigvals**((beta-r*c)*qh))**(1./qh)
                            check_leq(lhs,rhs)
                            shifts += 1
            K1, B, R, F, A, Bq = [outer@m@outer for m in (S1, B, R, F, A, Bq)]
            close(K1, K[:, flip])
            close(R, B[:, flip])
            check_leq(F, (1-alpha)*B+alpha*R)
            def weighted(a, b):
                return (a*b).sum(axis=1)/Z
            m = weighted(A, K)
            mt = weighted(F, K)
            close(m, np.diag(A@K.T)/Z)
            check_leq(weighted(F, F), weighted(B, B))
            check_leq(mt**2, p*weighted(B, B))
            check_leq(m, p**(1-alpha)*odd**alpha)
            check_leq(m-mt, p*math.exp(-alpha*cut)+odd*math.exp(-(1-alpha)*cut))
            for mask in masks:
                vis = p[mask].sum()
                js = weighted(Bq, Bq)[mask].sum()
                check_leq(weighted(Bq,K)[mask].sum()**2, vis*js)
                check_leq(mt[mask].sum()**2, vis*js)
                check_leq(m[mask].sum(), (math.sqrt(vis*js) + vis*math.exp(-alpha*cut)
                          + odd[mask].sum()*math.exp(-(1-alpha)*cut)))
                loops += 1
            if alpha == .5 and cut == .65:
                costs.append((odd.sum(), m.sum(), mt.sum(),
                              weighted(Bq, Bq)[marker].sum()))
    print("x,t transfers, mirror truncations with masks", loops, "return length tests",shifts)
    print("theta, H, truncated H, marked double probability", np.round(costs, 12))


def tables():
    rng = np.random.default_rng(212212)
    count = 0
    high = []
    for n, k in ((2, 3), (3, 5), (4, 2), (3, 3)):
        for _ in range(60):
            M = rng.integers(1, 39, size=(n, k)).astype(float)
            R = rng.integers(1, 22, size=(n, k)).astype(float)
            z = np.sum(M*R)
            p = M*R/z
            D, E = direct_exchange(M)
            Dr, Er = direct_exchange(R)
            Q, Qs = direct_exchange(p)
            L, Lr = E/D, Er/Dr
            close(L*Lr*Q, Qs)
            theta = (L*Q).sum()
            close(theta, (Lr*Q).sum())
            close(theta, np.trace(M@R.T@M@R.T)/z**2)
            b = np.sqrt(Q*Qs).sum()
            close(b, (np.linalg.svd(np.sqrt(p), compute_uv=False)**4).sum())
            check_leq((z/(n*k*M.max()*R.max()))**2, b)
            check_leq(np.sqrt(p/(n*k)).sum()**4, b)
            second = (n*k)*(p**2).sum()
            check_leq(second**(-2),np.sqrt(p/(n*k)).sum()**4)
            for alpha in [0., .1, .5, .7, 1.]:
                h = Q*(L**alpha)
                ht = Qs/(L**alpha)
                close(h.sum(), ht.sum())
                close(np.sqrt(h*ht), np.sqrt(Q*Qs))
                check_leq(b, h.sum())
            high.append(theta)
            count += 1
    assert min(high) < 1 < max(high)
    print("conditional true returns", count, "odd ratio range", min(high), max(high))


def s3():
    # Face order (bottom, right, top^{-1}, left^{-1}).
    group = list(permutations(range(3)))
    n = len(group)
    idx = {g: i for i, g in enumerate(group)}
    op = np.array([[idx[tuple(a[j] for j in b)] for b in group] for a in group])
    inv = np.argmin(op, axis=1)
    trans = [i for i, g in enumerate(group) if sum(x == j for j, x in enumerate(g)) == 1]
    generator = sum(np.eye(n)[op[t]]-np.eye(n) for t in trans)
    w, eig = np.linalg.eigh(generator)
    close(np.sort(w), [-6., -3., -3., -3., -3., 0.])
    def face(A):
        return n*((eig*np.exp(w*A))@eig.T)[0]

    def trace(A):
        return 1+math.exp(-3*A)+math.exp(-6*A)

    u, v, a, c = np.indices((n,)*4)
    hol = op[op[op[u, c], inv[v]], inv[a]]
    def strip(A):
        return face(A)[hol]
    def wall(A):
        return np.diagonal(strip(A), axis1=2,axis2=3).mean(axis=2)

    T = 7
    t = .09
    A, B = t*2, t*2*(T-1)
    q = np.arange(n)
    # Integrate an elementary interior edge in either direction.
    M, Mr = strip(A), strip(B)
    close(M.sum(axis=3), n)
    close((M.mean(axis=(0,1))@Mr.mean(axis=(0,1)))/n, np.ones((n,n)))
    # Independent bottom values compose across the two rectangles.
    for left, right, mid, top in product(range(n),repeat=4):
        close(M[left,mid]@Mr[right,top]/n,
              strip(A+B)[op[left,right],op[mid,top]])
    KA = wall(A)/n
    KB = wall(B)/n
    close(KA@KB, wall(A+B)/n)
    close(np.trace(KA@KB), trace(A+B))
    check_leq(0, np.linalg.eigvalsh(KA)[0])
    check_leq(0, np.linalg.eigvalsh(KB)[0])
    close(np.trace(np.linalg.matrix_power(wall(t*4)/n, T)), trace(2*(A+B)))
    close(np.trace(np.linalg.matrix_power(wall(t*T)/n, 4)), trace(2*(A+B)))

    # S3 character identity at exp(-3A)=1/2, exp(-3B)=1/4.
    # Denominators of the two matrices and all Haar factors cancel in the ratio.
    def rational_face(denom):
        out = []
        for g in group:
            fixed = sum(x == i for i,x in enumerate(g))
            out.append(denom**2+2*denom*(fixed-1)+(-1 if fixed==1 else 1))
        return np.array(out,dtype=np.int64)
    exact_M = rational_face(2)[hol[0,0]]
    exact_R = rational_face(4)[hol[0,trans[0]]]
    product_exact = exact_M @ exact_R
    assert F(int(np.trace(product_exact@product_exact)),
             int(np.trace(product_exact))**2) == F(1451,1323)
    xhol = op[q[:,None],inv[q[None,:]]].ravel()
    flip = np.arange(n*n).reshape(n,n).T.ravel()
    def column(area):
        mats = strip(area).reshape((-1,n,n))
        P = np.mean([np.kron(m,m) for m in mats], axis=0)/n**2
        close(P, wall(2*area)[xhol[:,None],xhol[None,:]]/n**2)
        close(P, P[:,flip])
        check_leq(0, np.linalg.eigvalsh(P)[0])
        return P
    S = column(A)
    Sr = column(B)
    Z = np.trace(S@Sr)
    close(Z, trace(2*(A+B)))
    alphas = [0., .125, .5, .875, 1.]
    H = np.zeros((len(alphas), n*n, n*n))
    E = np.zeros(len(alphas))
    odds, tips, mass, second = [], [], 0., 0.
    for i,j in product(range(n),repeat=2):
        D, Ex = direct_exchange(M[i,j])
        L = Ex/D
        amps = np.array([D*L**s for s in alphas])
        H += amps/n**4
        for k,l in product(range(n),repeat=2):
            r = Mr[k,l].T
            Rc = np.kron(r,r)
            # Includes all four horizontal and four private holonomies.
            E += np.einsum('ijk,jk->i', amps, Rc)/n**8
            gamma = np.sum(M[i,j]*r)
            odd = np.sum(Ex*Rc)/gamma**2
            close(odd,np.trace((M[i,j]@r.T)@(M[i,j]@r.T))/gamma**2)
            odds.append(odd)
            mass += gamma**2/n**8
            conditional_dens = M[i,j]*r*n**2/gamma
            second += gamma**2/n**8 * np.mean(conditional_dens**2)
    close(mass,Z)
    close(second, face(2*A)[0]*face(2*B)[0])
    check_leq((Z/second)**2,E/Z)
    close(E[0],Z)
    close(E[-1],Z)
    close(E,np.array([np.trace(h@Sr) for h in H]))
    close(H[0], S)
    close(H[-1], S[:,flip])
    check_leq(H[2], (S+S[:,flip])/2)
    check_leq(E/Z,1)
    check_leq(Z/(face(A).max()*face(B).max())**2,E/Z)
    for alpha, row in zip(alphas,H):
        x = face(A)
        r = x[op[q[:,None],inv[q[None,:]]]]
        conv = (r**(1-alpha))@(r**alpha).T/n
        openg = (conv**2).mean()
        close(openg,row.sum()/(n*n))
        check_leq(abs(openg-np.trace(row@Sr)),trace(2*B)-1)
    assert min(odds)<1<max(odds)

    # The vertical path defining J is uncontracted until its own marginal.
    for area, ret in ((.17,1.1), (.35,.95), (.77,.13)):
        UJ = np.diagonal(strip(area), axis1=2,axis2=3)
        joint = UJ*wall(ret).T[:,:,None]
        close(joint.mean(axis=2),wall(area)*wall(ret).T)
        z = joint.mean()
        close(z, trace(area+ret))
        joint /= z*n**3
        UV = joint.sum(axis=2)
        VJ = joint.sum(axis=0)
        V = UV.sum(axis=0)
        close(VJ, V[:,None]/n)
        read = joint*V[None,:,None]/(UV[:,:,None]*VJ[None,:,:])
        close(read, UJ/wall(area)[:,:,None])
        tips.append(float((joint*np.log(read)).sum()))
    print("S3 double-arm circle", n**8, "entries, real return odds", min(odds), max(odds), "exact case 1451/1323")
    print("S3 theta, moments, tip information", E[-1]/Z, E/Z, np.round(tips,10))


def partitions(n, bound=None):
    if n == 0:
        yield ()
        return
    for m in range(min(bound or n, n), 0, -1):
        for rest in partitions(n-m, m):
            yield (m,)+rest


def remove(shape):
    for i, m in enumerate(shape):
        if i+1 == len(shape) or m > shape[i+1]:
            yield shape[:i]+((m-1,) if m>1 else ())+shape[i+1:]


def content_gap(shape):
    n = sum(shape)
    return (n*(n-1)-sum(u*(u-1-2*i) for i,u in enumerate(shape)))//2


def conjugacy_walk(n, regular, critical_error):
    # Count each transposition on a representative, independent of the character formula.
    parts = list(partitions(n))
    ids = {p:k for k,p in enumerate(parts)}
    def representative(p):
        out = []
        for m in p:
            i = len(out)
            out.extend(list(range(i+1, i+m))+[i])
        return out
    def shape(x):
        seen = set()
        ls = []
        for i in range(len(x)):
            if i in seen:
                continue
            j, count = i, 0
            while j not in seen:
                seen.add(j)
                count += 1
                j = x[j]
            ls.append(count)
        return tuple(sorted(ls,reverse=True))

    L = np.zeros((len(parts),)*2)
    pi = np.zeros(len(parts))
    for i,p in enumerate(parts):
        g = representative(p)
        assert shape(g) == p
        pi[i] = 1/math.prod(m**r*math.factorial(r) for m,r in Counter(p).items())
        for a in range(n):
            for b in range(a):
                g[a],g[b] = g[b],g[a]
                L[i,ids[shape(g)]] += 1
                g[a],g[b] = g[b],g[a]
        L[i,i] -= n*(n-1)//2
    H = np.sqrt(pi[:,None]/pi[None,:])*L
    close(H,H.T)
    eig, v = np.linalg.eigh(H)
    close(-eig,sorted(map(content_gap,parts),reverse=True))
    t = math.log(n)/n
    identity = ids[(1,)*n]
    k = ((v*np.exp(t*eig))@v.T)[identity]/np.sqrt(pi[identity]*pi)
    close(pi@k,1)
    close(pi@(k**2),regular)
    test = np.array([2.**p.count(1)/math.e for p in parts])
    close(pi@((k-test)**2),critical_error,tol=1.e-8)


def transpositions():
    # Multiplicities of the ordered r-tuple character by successive restrictions.
    branch = {(): (1,)}
    dim = {(): 1}
    count = 0
    critical = []
    for n in range(1, 33):
        cur = {}
        sq_norm, err, full = 0., 0., 0
        w2 = 0.
        for p in partitions(n):
            count += 1
            reduced = [branch[child] for child in remove(p)]
            cur[p] = (int(len(p) == 1),)+tuple(map(sum, zip(*reduced)))
            dim[p] = d = cur[p][n]
            full += d*d
            m, k = p[0], n-p[0]
            assert d <= math.comb(n,k)*dim[p[1:]]
            if n >= 2*k:
                assert math.comb(n-k,k)*dim[p[1:]] <= d
                for r in range(k, n-k+1):
                    assert cur[p][r] == math.comb(r,k)*dim[p[1:]]
            if len(p)>1 and m>1:
                assert d*d>=n
            gap = content_gap(p)
            assert 2*gap >= n*k and gap >= k*(n-k)
            if p[1:] and m>n/20 and p[1]<=n/40:
                assert 2*gap*40 >= 41*n*k
            if p[1:]:
                assert d*d <= 9**n * n**(k-p[1])
            z = d*n**(-gap/n)
            sq_norm += z*z
            approx = sum(a/math.factorial(r) for r,a in enumerate(cur[p]))/math.e
            w2 += approx**2
            err += (z-approx)**2
        assert full == math.factorial(n)
        close(w2, sum(3**r/math.factorial(r) for r in range(n+1))/math.e**2)
        if 3 <= n <= 11:
            conjugacy_walk(n, sq_norm, err)
        if n in (8, 12, 16, 24, 32):
            critical.append((n,sq_norm,err))
        branch = cur
    print("partitions checked", count, "conjugacy generators n=3..11")
    print("critical regular L2 squared and discrepancy squared", np.array(critical))
    # Bounds using exact real-log scale formulas. No simulations of large groups.
    for n in (10**4, 10**8, 10**16, 10**32):
        for a in (.125,.25,.5,.875):
            b = a*math.log(n)
            p = math.exp(-b*(n-1)/n)
            mean = n*p
            var_rat = (1-p)/mean+(1-1/n)*math.expm1(b/n)
            assert var_rat <= 1/mean+math.expm1(b/n)
            assert mean >= .999*n**(1-a)
    large = 0
    for n in (80, 120, 400, 800, 1800):
        for k in range(n//8+1, 19*n//20+1):
            m = n-k
            second = n//40
            shape = (m,)+(second,)*(k//second)+((k%second,) if k%second else ())
            assert 80*content_gap(shape) >= 41*n*k
            large += 1
    assert math.log(20*math.e)/10-19/40 < 0
    for a in (.01,.1,.25,.5,.75,.9,.99):
        poisson = 1.
        for t, mean in ((-a,4.),(a,2.)):
            poisson *= sum(math.exp(-mean)*mean**k*2.**(t*k)/math.factorial(k)
                           for k in range(65))
        close(poisson, math.exp(2*(2**a+2**(1-a)-3)))
    print("large shapes",large, "critical half moment prediction",math.exp(4*math.sqrt(2)-6))


def su2():
    # Laurent polynomial identity, exact powers for positive densities.
    for d in range(1,101):
        terms = range(1-d,d,2)
        left = Counter(x+y for x in terms for y in terms)
        right = Counter(x for m in range(1,2*d,2) for x in range(1-m,m,2))
        assert left==right
        assert (2*d-1)**5 <= d**8
    for ds in product(range(1,9),repeat=4):
        d = math.prod(ds)
        b = math.prod(2*i-1 for i in ds)
        assert b**5 <= d**8
    # The face is a convex mixture
    # of the constant and chi_m squared, normalized w.r.t. probability Haar.
    examples = []
    for m in range(2,24):
        for j in range(1,6):
            ps = [F(1)]+[F(j,6*d) for d in range(3,2*m,2)]
            z = sum(ps)
            c5 = sum((2*i+1)**2 * a**5 for i,a in enumerate(ps))
            c11 = sum((2*i+1)**2 * a**11 for i,a in enumerate(ps))
            assert c5<=4*z**3 and c11<=z**6
            examples.append((z,c11))
    for z,c in examples:
        for y,b in examples:
            assert c*b<=(z*y)**6
    for i in range(1,10001):
        p = i/10000
        t = (3-2*math.sqrt(2))*p
        close(t+2*math.sqrt(p*t),p)
        check_leq(3-math.sqrt(9-p),t)
    print("SU(2) fusion 100, products 4096, exact face weights",len(examples),
          "weight products",len(examples)**2, "visible roots 10000")


if __name__ == "__main__":
    if "--lean" in sys.argv:
        lean()
    mirrors()
    tables()
    s3()
    transpositions()
    su2()
