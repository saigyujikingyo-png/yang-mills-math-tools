"""DX 228. Finite arithmetic, geometry, quaternion checks. No production samples."""
from collections import Counter
from fractions import Fraction
from itertools import product, permutations
from pathlib import Path
from random import Random
import math
import os
import re
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
C = Counter()
SEED = 22820261227
RNG = Random(SEED)
GEN = np.random.default_rng(SEED)


def lean():
    version = "leanprover/lean4:v4.32.0"
    roots = [Path(os.environ["VERIFIED_CORE"])] if "VERIFIED_CORE" in os.environ else []
    roots.extend(p / "VerifiedCore" for base in (HERE, Path.cwd()) for p in [base, *base.parents])
    paths = list(filter(None, os.environ.get("LEAN_PATH", "").split(os.pathsep)))
    for root in roots:
        stamp = root / "lean-toolchain"
        if stamp.is_file() and stamp.read_text().strip() == version:
            libs = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
            if any((p / "Mathlib").is_dir() for p in libs):
                paths = list(map(str, libs)) + paths
                break
    if not any((Path(p) / "Mathlib").is_dir() for p in paths):
        raise RuntimeError("Set VERIFIED_CORE to a Lean 4.32.0 checkout with a built Mathlib cache, or set LEAN_PATH.")
    code = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(sorry|admit|unsafe|partial|axiom)\b", code)
    names = re.findall(r"^theorem (\w+)", code, re.M)
    assert names and len(set(names)) == len(names)
    assert names == re.findall(r"^#print axioms Crossroads228\.(\w+)", code, re.M)
    run = subprocess.run(["elan", "run", version, "lean", "-j2", "-DwarningAsError=true", "Audit.lean"],
                         cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(paths)),
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(run.stdout, end="")
    run.check_returncode()
    used = re.findall(r"'Crossroads228\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    used.extend((n, "") for n in re.findall(
        r"'Crossroads228\.(\w+)' does not depend on any axioms", run.stdout))
    assert sorted(names) == sorted(n for n, _ in used)
    assert all(not deps or set(deps.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, deps in used)
    print(version, "checked", len(names))


def origin(rep, r, e, s):
    x, t = ((s, -r), (r, s), (-s, r), (-r, -s))[e]
    return (rep, x, t)


def pin(u):
    return min(u[1:3]) == 0


def tagged(p, y=0, z=0):
    return (*p, y, z)


def square(base, tip, edge, axis):
    # Two actual contiguous lattice positions need not match the flat edge endpoints.
    a, b = edge
    w = (1, 0) if axis == "y" else (0, 1)
    return ((tagged(a), tagged(b)), (tagged(tip), tagged(tip, *w)),
            (tagged(b, *w), tagged(a, *w)), (tagged(base, *w), tagged(base)))


def faces(k, i):
    S = 2 * (k // 4)
    a, b = k // 8, S-k//8
    N = b-a
    n = N // 4
    cut = lambda u: max(0, min(S, S*(u-n)//(N-2*n)))

    def idx(t, rep, e, s):
        q = s % S
        return (e + 4*(rep ^ int(s < 0) ^ int(q < cut(i+t))))*S + q

    j, l = a+i, b-i
    tangent, normal = [{}, {}], {}
    for rep, r in enumerate((j, l-1)):
        for t in (0, 1):
            rad = r + int(t != rep)
            for e, s in product(range(4), range(-rad, rad)):
                h = idx(t, rep, e, s)
                assert h not in tangent[t]
                tangent[t][h] = (origin(rep, rad, e, s), origin(rep, rad, e, s+1))
        for e, s in product(range(4), range(-r, r+1)):
            h = idx(0, rep, e, s)
            assert h not in normal
            normal[h] = (origin(rep, r+rep, e, s), origin(rep, r+1-rep, e, s))
    assert len(tangent[0]) == len(tangent[1]) == len(normal) == 8*S
    for h in range(8*S):
        m = (h+1) % (8*S)
        for t in (0, 1):
            x, u = tangent[t][h]
            # Magnetic terms are counted with weight 1/2 at each end.
            s = [tagged(x), tagged(x, 1), tagged(x, 1, 1), tagged(x, 0, 1)]
            yield "yz", 1, h, t, tuple(zip(s, s[1:]+s[:1]))
            for v in "yz":
                yield "c"+v, 1, h, t, square(x, tangent[t][m][0], (x, u), v)
        for v in "yz":
            yield "r"+v, 2, h, 0, square(tangent[0][h][0], tangent[1][h][0], normal[h], v)
        yield "rc", 2, h, 0, tuple((tagged(x), tagged(y)) for x, y in
             (normal[h], tangent[1][h], normal[m][::-1], tangent[0][h][::-1]))


def geometry():
    for k in (32, 47, 64, 96, 256, 389, 512, 899):
        S = 2*(k//4)
        a, b = k//8, S-k//8
        N = b-a
        n = N//4
        assert N % 2 == 0
        # The quotient obstruction uses every strict middle layer except the equal radii.
        valid = 0
        for i in range(n+1, N-n):
            j,l = a+i,b-i
            if j == l:
                continue
            valid += 1
            cut = S*(i-n)//(N-2*n)
            def place(side,s):
                q = s % S
                return (side+4*(int(s<0)^int(q<cut)))*S+q
            corners = {place(side,-j) for side in range(4)}
            assert len(corners)==4 and all(h%S==l for h in corners)
            for side in range(4):
                h = place(side,j-1)
                v = place((side+1)%4,-j)
                assert origin(0,j,side,j)==origin(0,j,(side+1)%4,-j)
                assert v in corners and h not in corners and (h+1)%(8*S) not in corners
                C["去规角槽"] += 1
        assert valid==N-2*n-2
        hits = Counter()
        targets = {}
        for i in range(n+2, n+k//128+1, 2):
            j, l = a+i, b-i
            assert S*(i+1-n)//(N-2*n) < j-3 < l-3
            v, w = (0, j, -j), (1, -l, -l)
            for t in (i-1, i):
                assert t not in targets
                targets[t] = (i, v, w)
        steps = range(n, N-n) if k <= 96 else sorted(targets)
        for t in steps:
            total = 0
            if t in targets:
                i, v, w = targets[t]
                wanted = {tagged(x, y) for x in (v, w) for y in (0, 1)}
            else:
                wanted = set()
            for kind, wt, h, time, edges in faces(k, t):
                total += 1
                placeholder = any(pin(x) and pin(y) for x, y in edges)
                mixed = any(x[0] != edges[0][0][0] for x, _ in edges)
                assert len({frozenset(edge) for edge in edges}) == 4
                if mixed and not placeholder:
                    degree = Counter(x for edge in edges for x in edge)
                    assert any(mult == 1 and not pin(x) for x, mult in degree.items())
                    C["混合自由单端"] += 1
                if wanted:
                    touched = {x for edge in edges for x in edge}
                    if touched & wanted:
                        assert not placeholder
                        C["点规邻面"] += 1
                    if wanted <= touched:
                        assert kind in ("cy", "ry")
                        expect = a+i - (kind == "cy")
                        assert h == expect and (t+time == i if kind == "cy" else t == i)
                        assert sum(x[0] for x, _ in edges) == 1
                        # Replacing only the second copy's y edge must close a real oriented plaquette.
                        moved = [(tagged(v, x[3], x[4]) if x[0] else x,
                                  tagged(v, y[3], y[4]) if y[0] else y) for x,y in edges]
                        assert all(moved[h][1] == moved[(h+1) % 4][0] for h in range(4))
                        assert len({x for x, _ in moved}) == 4
                        assert all(sum(abs(a-b) for a,b in zip(x,y)) == 1 for x,y in moved)
                        hits[i, kind] += wt
                        C["用足四点规"] += 1
            assert total == 9*8*S
            C["构造步"] += 1
            C["平直面"] += total
        for i, _, _ in set(targets.values()):
            assert hits[i, "cy"] == hits[i, "ry"] == 2
            C["角层"] += 1


def exact():
    # Finite integer endpoint tables. Each row of the comparison is a positive Gram vector.
    for _ in range(24):
        nr, nc = RNG.randrange(2, 5), RNG.randrange(2, 5)
        entries = list(product(range(nr), range(nc)))
        m = {x: RNG.randrange(1, 17) for x in entries}
        cap = {x: [RNG.randrange(1, 8) for _ in range(5)] for x in entries}
        def dot(a, b):
            return sum(x*y for x, y in zip(a, b))
        def add(lst):
            return list(map(sum, zip(*lst)))
        gram = {(x, y): dot(cap[x], cap[y]) for x,y in product(entries, repeat=2)}
        z = sum(m.values())
        for i, j in entries:
            ri, cj = [(i,d) for d in range(nc)], [(g,j) for g in range(nr)]
            r, t = sum(m[x] for x in ri), sum(m[x] for x in cj)
            u, v = add([cap[x] for x in ri]), add([cap[x] for x in cj])
            def both(rows, cols):
                a = sum(m[x[0],y[1]]*m[y[0],x[1]] for x,y in product(rows,cols))
                b = sum(gram[x,y] for x,y in product(rows,cols))
                return a, b
            a, aa = both(ri, cj)
            l, ll = both(ri, ri)
            r0, rr = both(cj, cj)
            assert (a,l,r0) == (z*m[i,j],r*r,t*t)
            assert (aa,ll,rr) == (dot(u,v),dot(u,u),dot(v,v))
            assert aa**2 <= ll*rr
            assert Fraction(z*m[i,j],r*t)**2 == (
                Fraction(aa**2, ll*rr) * Fraction(ll,l) * Fraction(rr,r0) / Fraction(aa,a)**2)
            C["精确端表"] += 1

    for n in (2, 3, 4):
        for _ in range(3):
            m = [[RNG.randrange(1, 14) for _ in range(2)] for j in range(2)]
            z = sum(map(sum,m))
            total = Fraction()
            for labels in product(product(range(2), repeat=2), repeat=n):
                mperm = Counter()
                for s in permutations(range(n)):
                    mperm[s[0] != 0] += math.prod(m[x][labels[s[i]][1]] for i,(x,_) in enumerate(labels))
                x, y = labels[0]
                ratio = Fraction(m[x][y]*z, sum(m[x])*sum(row[y] for row in m))
                mass = Fraction(math.prod(m[u][v] for u,v in labels), z**n)
                total += mass * ratio * Fraction(mperm[True], mperm[False])
                C["保一根赔率"] += 1
            assert total == n-1


def close(x, y, atol=3e-10):
    assert np.allclose(x, y, atol=atol, rtol=3e-10), (x, y)


def pressure():
    # Non-symmetric true paired bridge, positive heat Gram comparison, mean-zero mixed sign.
    nodes, weights = np.polynomial.legendre.leggauss(40)
    for trial in range(18):
        nr, nc = 2+trial%3, 2+(trial//3)%3
        cells = list(product(range(nr), range(nc)))
        m = np.exp(GEN.uniform(-0.9, 0.9, size=(nr, nc)))
        p = m/m.sum()
        left, right = p.sum(axis=1), p.sum(axis=0)
        alpha, delta = GEN.uniform(-0.5,0.5,size=(2,nr,nc))
        j = GEN.uniform(0.2, 1.2, size=(nr,nc,5))
        h = GEN.uniform(0.1,0.5,size=(5,5))
        t = h @ h.T
        j = j @ np.linalg.matrix_power(t, 3)
        c1 = np.einsum("abc,dec->abde", j, j)
        u, v = j.sum(axis=1), j.sum(axis=0)
        ref = (u @ v.T)/np.linalg.norm(u,axis=1)[:,None]/np.linalg.norm(v,axis=1)[None,:]
        assert np.min(ref)>0 and np.max(ref)<=1+1e-13
        z = np.log(p/left[:,None]/right[None,:])
        xa, ya = np.array(cells).T
        pairs = list(product(range(len(cells)), repeat=2))
        x1, x2 = np.array(pairs).T
        g1, d1, g2, d2 = xa[x1], ya[x1], xa[x2], ya[x2]
        p2 = (p[g1,d1]*p[g2,d2])[:,None]*np.array([[.5,.5]])
        a = 4 + alpha[g1,d1]+delta[g2,d2]
        target = c1[g1,d2,g2,d1]/(m[g1,d1]*m[g2,d2])
        # A common factor on all target entries leaves the pressure contrast invariant.
        target = target * (2.0 / min(target*np.exp(a)))
        b = a[:,None]+np.arccosh(target*np.exp(a))[:,None]*np.array([[-1.,1.]])
        close(np.mean(np.exp(-b),axis=1),target)
        width = np.ptp(b)
        price = np.zeros_like(m)
        mean = np.zeros_like(m)
        rep2 = np.zeros_like(m)
        cert = np.zeros_like(m)
        for g, d in cells:
            masks = [(g1==g)&(d1==d),(g1==g)&(g2==g),
                     (d1==d)&(d2==d),(g2==g)&(d2==d)]
            masses = np.array([(p2*mask[:,None]).ravel() for mask in masks])
            masses /= masses.sum(axis=1)[:,None]
            values = b.ravel()
            def stats(theta):
                tilted = masses*np.exp(-theta*values)
                sums = tilted.sum(axis=1)
                tilted /= sums[:,None]
                ave = tilted @ values
                var = (tilted*(values-ave[:,None])**2).sum(axis=1)
                return np.log(sums),ave,var
            diff = np.array([-1.,.5,.5,0.])
            dr = np.array([0.,.5,.5,-1.])
            phi,_,_ = stats(1)
            p0,mb,_ = stats(0)
            close(p0,0)
            price[g,d] = phi @ diff
            mean[g,d],rep2[g,d] = -mb@diff,-mb@dr
            close(z[g,d],math.log(ref[g,d])+price[g,d])
            close(z[g,d],math.log(ref[g,d])+phi@dr)
            curv = np.zeros(4)
            for x,w in zip(nodes,weights):
                curv += w*(1-x)*stats((1+x)*.5)[2]*.25
            close(curv,phi+mb)
            close(curv@diff,price[g,d]-mean[g,d])
            C["带号曲率"] += 1
            cur = phi.copy()
            qR = np.zeros(4)
            for level in range(1,16):
                nxt = stats(2.**(-level))[0]
                spread = cur-2*nxt
                assert min(spread)>-1e-12
                qR += 2**(level-1)*spread
                remain = 2**level*nxt+mb
                close(phi+mb,qR+remain)
                err = width**2/(8*2**level)
                assert min(remain)>=-5e-10 and max(remain)<=err+5e-10
                assert abs(remain@diff)<=err+5e-10
                cert[g,d] = qR@diff
                cur = nxt
                C["二进层"] += 1
        center = (alpha+delta)*.5
        center -= np.sum(p*center)
        gu = np.sum(p*center,axis=1)[:,None]/left[:,None]
        dv = np.sum(p*center,axis=0)[None,:]/right[None,:]
        msym = .5*(mean+rep2)
        close(msym,center-gu-dv)
        close(np.sum(p*(msym**2+(gu-dv)**2)),np.sum(p*center**2))
        close(np.sum(p*mean),0)
        close(np.sum(p*rep2),0)
        assert np.sum(p*z) <= np.sum(p*cert)+err+1e-10
        C["斜率相消"] += 1
        # Arbitrary positive calibration in DX10.
        bl, dr = np.exp(GEN.normal(size=nr)), np.exp(GEN.normal(size=nc))
        table = np.einsum("ij,kl->ijkl",p,p)*target.reshape(nr,nc,nr,nc)
        actual = np.sum(table.sum(axis=(2,3))*np.exp(z)/np.sqrt(bl[:,None]*dr[None,:]))
        ltest = sum(table[i,:,i,:].sum()/left[i]/bl[i] for i in range(nr))
        rtest = sum(table[:,d,:,d].sum()/right[d]/dr[d] for d in range(nc))
        assert actual <= math.sqrt(ltest*rtest)+1e-10
        C["试权"] += 1


def quaternion():
    # Signed basis 1,i,j,k, as ±1,±2,±3,±4. The subgroup tests identities, not Haar quadrature.
    elems = (-4,-3,-2,-1,1,2,3,4)
    mult = ((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
    def mul(a,b):
        return (1 if a*b>0 else -1)*mult[abs(a)-1][abs(b)-1]
    def inv(a):
        return a if abs(a)==1 else -a
    def act(l,x,r):
        return mul(mul(l,x),inv(r))
    def dot(a,b):
        return int(a==b)-int(a==-b)
    def pow2(n):
        return Fraction(2**n) if n>=0 else Fraction(1,2**(-n))
    assert all(mul(mul(a,b),c)==mul(a,mul(b,c)) for a,b,c in product(elems, repeat=3))
    for trial in range(16):
        a,d,p,q = [RNG.choice(elems) for _ in range(4)]
        if trial<5:
            p=q=a
        s = dot(a,p)+dot(a,q)
        bins = Counter()
        size = Counter()
        sums = Counter()
        squares = 0
        expz = Fraction(0)
        for x in product(elems,repeat=4):
            l,r,l2,r2 = x
            da = act(l,a,r)
            dd = act(l2,d,r2)
            h = dot(da,dd)
            for miss in range(4):
                bins[miss,x[:miss]+x[miss+1:],h] += 1
            u = dot(act(l,p,r),dd) + dot(act(l,q,r),dd)
            # Terms on at most three variables must not affect the conditional mean.
            u += dot(mul(l,l2),r) - 2*dot(mul(l2,r2),r)
            size[h] += 1
            sums[h] += u
            squares += u*u
            expz += pow2(u)
            C["四点规"] += 1
        assert size == Counter({0:3072,-1:512,1:512})
        assert len(bins) == 4*8**3*3
        assert all(n==(1 if h else 6) for (_,_,h),n in bins.items())
        assert all(sums[h] == s*h*size[h] for h in size)
        assert 4*squares >= s*s*(8**4)
        assert expz >= sum(size[h]*pow2(s*h) for h in size)
        C["点规投影"] += len(size)
        C["真子集"] += len(bins)
    # All spanning-tree edge values are independent uniform even at shared vertices.
    tree = ((0,1),(1,2),(1,3))
    raw = (2,-3,1)
    path = (-1,2,4)
    outcomes = Counter()
    weight = Fraction(0)
    for gauges in product(elems,repeat=4):
        y = tuple(act(gauges[l],raw[i],gauges[r]) for i,(l,r) in enumerate(tree))
        outcomes[y] += 1
        weight += pow2(sum(dot(a,b)-1 for a,b in zip(y,path)))
        C["平直树规"] += 1
    assert len(outcomes)==8**3 and set(outcomes.values())=={8}
    assert weight/8**4==Fraction(17,32)**3
    C["树值"] = len(outcomes)
    # Exact zeta powers, followed by a floating entropy calculation on nonconstant test laws.
    for trial in range(14):
        base = np.array([RNG.randrange(1,100) for _ in outcomes],dtype=float)
        base /= base.sum()
        loss = np.array([sum(1-dot(a,b) for a,b in zip(y,path)) for y in outcomes])
        beta = (1+trial)*math.log(2)
        zeta = (1+6*math.exp(-beta)+math.exp(-2*beta))/8
        close(np.mean(np.exp(-beta*loss)),zeta**3)
        if trial % 2:
            base = np.exp(-beta*loss)
            base /= base.sum()
        kl = float(base @ np.log(base*len(outcomes)))
        lower = -beta*(base @ loss) - 3*math.log(zeta)
        assert kl >= lower - 1e-11
        if trial % 2:
            close(kl,lower)
        C["变分下界"] += 1
        # The flat law on the three tree group elements is exactly uniform.
        # Both normalized corrections preserve its mass. The true density is optimal.
        raw = 1/(base*len(outcomes))
        test = np.exp(-beta*loss)/zeta**3
        optimal = base*len(outcomes)
        for b in (test, optimal):
            close(base @ (raw*b), 1)
            gain = base @ np.log(b)
            close(kl + base @ np.log(raw*b), gain)
            close(kl-gain, base @ np.log(optimal/b))
            assert gain <= kl + 1e-11
            C["树面扣除"] += 1
        close(base @ np.log(test), lower)
        for level in (.05, .3, .7):
            keep = beta*loss <= level
            lhs = float(base[keep] @ raw[keep])
            assert lhs <= math.exp(level)*zeta**3+1e-12
            # Two draws with arbitrary dependence via the diagonal coupling.
            cutoff = .6
            prob = float(np.sum(base[raw >= cutoff]))
            assert prob <= 2*np.sum(base[~keep])+lhs/cutoff+1e-12
            C["截断取并"] += 1
    # A continuous quaternion test of the two different oriented paths.
    def unit():
        a=GEN.normal(size=(512,4))
        return a/np.linalg.norm(a,axis=1)[:,None]
    def product4(a,b):
        w=a[:,0]*b[:,0]-np.sum(a[:,1:]*b[:,1:],axis=1)
        xyz=a[:,0,None]*b[:,1:]+b[:,0,None]*a[:,1:]+np.cross(a[:,1:],b[:,1:])
        return np.column_stack((w,xyz))
    def conj(a):
        return a*np.array([1,-1,-1,-1])
    def adj(l,a,r):
        return product4(product4(l,a),conj(r))
    u0,u1,u2,u3,a,d,g0,g1,g2,g3,h0,h1 = [unit() for _ in range(12)]
    p = product4(product4(conj(u0),u1),u2)
    q = product4(product4(u0,u3),conj(u2))
    ap = adj(g0,a,g1)
    dp = adj(h0,d,h1)
    for path in (p,q):
        pp = adj(g0,path,g1)
        close(np.sum(pp*ap,axis=1),np.sum(path*a,axis=1))
        close(product4(pp,conj(dp))[:,0],np.sum(pp*dp,axis=1))
        C["四元数"] += len(pp)


def one_end():
    # Adaptive exact reveal of a three-bit separator. Cells always use the fixed prefix.
    letters = list(product(range(2),repeat=3))
    fd = Fraction
    negative = 0
    for run in range(15):
        prior = [RNG.randrange(1,20) for _ in letters]
        pri = [fd(x,sum(prior)) for x in prior]
        g = [fd(RNG.randrange(1,10),10) for _ in letters]
        d = [fd(RNG.randrange(1,10),10) for _ in letters]
        for a,b in product((0,1), repeat=2):
            vals = [[p,p*v,p*u,p*v*u] for p,x,y in zip(pri,g,d)
                    for v,u in [(x if a else 1-x, y if b else 1-y)]]
            def masses(cell):
                return tuple(sum(vals[i][j] for i in cell) for j in range(4))
            def ratio(cell):
                z,l,r,h = masses(cell)
                return h*z/(l*r)
            root=list(range(len(letters)))
            ez=ratio(root)
            probs=[]
            def step(cell,rest,seen,weights,score,high):
                nonlocal negative
                if not rest:
                    assert len(cell)==1
                    assert ratio(cell)==1
                    p,q=weights
                    assert q/p==ez/score
                    probs.append((p,q,score,high))
                    C["终局"] += 1
                    return
                axis = rest[(a+2*b+sum(seen)+run) % len(rest)]
                branches = [[i for i in cell if letters[i][axis]==x] for x in (0,1)]
                cs = [tuple(v/w for v,w in zip(masses(branch),masses(cell))) for branch in branches]
                h = sum(l*r/z for z,l,r,y in cs)
                assert h>0 and h-1==sum((l-z)*(r-z)/z for z,l,r,y in cs)
                z,l,r,_=cs[1]
                t,u,v = 2*z-1,2*l-1,2*r-1
                assert h-1==(u-t)*(v-t)/(1-t*t)
                negative += int(h<1)
                C["三预测交叉"] += 1
                for x,(branch,(base,left,right,actual)) in enumerate(zip(branches,cs)):
                    assert ratio(cell)/ratio(branch)==left*right/(base*actual)
                    p=weights[0]*actual
                    q=weights[1]*left*right/(base*h)
                    assert q/p==ez/(score*h*ratio(branch))
                    step(branch,[i for i in rest if i!=axis],seen+[x],(p,q),score*h,max(high,q/p))
            step(root,[0,1,2],[],(fd(1),fd(1)),fd(1),fd(1))
            assert sum(p for p,q,s,m in probs)==sum(q for p,q,s,m in probs)==1
            assert sum(p/s for p,q,s,m in probs)==1/ez
            assert sum(q*s for p,q,s,m in probs)==ez
            close(sum(float(p)*math.log(s) for p,q,s,m in probs)-math.log(ez),
                  sum(float(p)*math.log(p/q) for p,q,s,m in probs))
            for level in (fd(101,100),fd(11,10),fd(3,2),fd(2)):
                assert level*sum(p for p,q,s,m in probs if m>=level)<=1
                C["首次停时"] += 1
    assert negative > 0
    C["负交叉"] = negative


def mirrors():
    for n in (128,2048,4096):
        for x in (1,2,4,8,32,256,1024,16384):
            e = 2*n*math.asinh(math.sin(math.pi/(n*x)))
            assert abs(e*x-2*math.pi)<=22/(n*x)**2+2e-15
            C["色散"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions.")
    if any(x != "--lean" for x in sys.argv[1:]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    geometry()
    exact()
    pressure()
    quaternion()
    one_end()
    mirrors()
    print(dict(C), flush=True)
    if "--lean" in sys.argv:
        lean()
