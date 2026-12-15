"""UN1--31. Finite algebra, group columns, cut geometry and counterexamples.

Run with python3 -B. No network or writes. Integer/Fraction checks and
floating-point regressions are kept separate.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS", "MKL_NUM_THREADS",
            "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, exp, log, prod, sqrt
from pathlib import Path
from random import Random
import re

import numpy as np

rng = np.random.default_rng(129407)
rand = Random(129407)


def close(a, b, rtol=2e-11, atol=2e-12):
    assert np.allclose(a, b, rtol=rtol, atol=atol), (a, b)


def positive_kernel(n):
    x = rng.uniform(0.04, 1.0, (n, n))
    w = np.diag(rng.uniform(.5, 1.8, n)) + x @ x.T / n
    return w / np.linalg.eigvalsh(w)[-1]


def marked_bridges():
    """Outside pins, four exact markers, both conditional copies. UN4--6."""
    n, count = 4, 0
    grid = np.arange(n)
    for _ in range(12):
        w = positive_kernel(n)
        t = int(rng.integers(1, 10))
        wv = np.linalg.matrix_power(w, t)
        # Two exterior pieces of length 2, four markers and three unit gaps.
        ztot = np.trace(np.linalg.matrix_power(w, t+11))
        marks = rng.integers(0, 3, size=(n, n))
        marks = np.tril(marks) + np.tril(marks, -1).T
        hs = [w * (marks == j) for j in range(3)]
        f = [np.linalg.norm(w @ h, axis=1) for h in hs]
        mz, rz = 0., 0.
        for a, b, left, right in product(range(2), repeat=4):
            ix, iy = np.where(grid//2 == a)[0], np.where(grid % 2 == b)[0]
            km = w @ np.diag((grid//2 == left).astype(float)) @ w
            kp = w @ np.diag((grid % 2 == right).astype(float)) @ w
            pick = np.ix_(ix, iy)
            den = (wv[pick]*(km @ np.linalg.matrix_power(w, 7) @ kp)[pick]).sum()
            u = np.stack([(km @ h @ v)[ix] for h, v in zip(hs, f)])
            v = np.stack([(kp @ h @ v)[iy] for h, v in zip(hs, f)])
            m = u @ wv[pick] @ v.T / den
            r = np.stack([(km @ h @ w @ h @ w @ h @ w @ h @ kp)[pick]
                          for h in hs])
            assert np.all(r <= u[:, :, None]*v[:, None, :] + 2e-14)
            p = wv[pick] * r / den
            pj = p.sum(axis=(1, 2))
            assert pj.sum() <= 1+1e-11
            a0, b0, c0, d0 = np.indices((2,)*4)
            z = wv[pick]
            tilt = z[a0,d0]*z[c0,b0]/(z[a0,b0]*z[c0,d0])
            first = np.einsum("iab,jcd,abcd->ij", p, p, tilt)
            half = np.einsum("iab,jcd,abcd->ij", p, p, np.sqrt(tilt))
            assert np.all(first <= m*m.T+1e-13)
            assert np.all(half <= np.sqrt(m*m.T*np.outer(pj,pj))+1e-13)
            assert half.sum() <= max(pj)*m.sum()+1e-13
            mz += den/ztot*m.sum()
            rz += den/ztot
            count += 1
        close(rz, 1)
        assert mz <= np.sum(w*w)/ztot+1e-12
    return count


def step_counterexample():
    """UN28--31. Exact local bridge coupling and finite spectral checks."""
    r = F(1,100)
    diag = (1+2*r**3)/3
    def m(a,b):
        return (1-r)/3+r*(a==b)

    tables = []
    for a in range(3):
        p = [[m(a,i)*m(i,j)*m(j,a)/diag for j in range(3)] for i in range(3)]
        assert sum(sum(row) for row in p) == 1
        row = [[sum(p[l][j] for l in range(3))/3-F(1,18)
                for j in range(3)] for _ in range(3)]
        col = [[p[i][j]-row[i][j] for j in range(3)] for i in range(3)]
        for i,j in product(range(3),repeat=2):
            assert F(95,900) <= p[i][j] <= F(107,900)
            assert min(row[i][j],col[i][j])>0
        assert all(sum(q)==F(1,6) for q in row)
        assert all(sum(q)==F(1,6) for q in zip(*col))
        tables.append((p,row,col))
    for a,b in product(range(3),repeat=2):
        p,pr,pc = tables[a]
        q,qr,qc = tables[b]
        z = {}
        for i,j,k,l in product(range(3),repeat=4):
            mass = 6*((i==k)*pr[i][j]*qr[k][l]+(j==l)*pc[i][j]*qc[k][l])
            assert not mass or i==k or j==l
            z[i,j,k,l] = mass
        for i,j in product(range(3),repeat=2):
            assert sum(z[i,j,k,l] for k,l in product(range(3),repeat=2)) == p[i][j]
            assert sum(z[k,l,i,j] for k,l in product(range(3),repeat=2)) == q[i][j]
    # Ideal zero-penalty anchor space, including the star. Use a direct matrix
    # and the independent Walsh block formula; the suppressions may set in late.
    lam = float((1-r**3)/(1+2*r**3))
    for k in range(1,9):
        n = 432*k**3
        h = 1<<k
        b = lam**(n//k)
        v = exp(1/k)
        rows = np.asarray([[b**((i^j).bit_count()) for j in range(h)]
                           for i in range(h)])
        t = np.full((h+1,h+1), lam**n*sqrt(v))
        t[:h,:h] = rows
        t[h,h] = v
        expected = list(np.linalg.eigvalsh([
            [(1+b)**k,sqrt(h*v)*lam**n],[sqrt(h*v)*lam**n,v]]))
        for i in range(1,k+1):
            expected.extend([(1+b)**(k-i)*(1-b)**i]*comb(k,i))
        close(np.linalg.eigvalsh(t),np.sort(expected),atol=2e-10)
    for k in (1024,2048,4096):
        # An explicit asymptotic tail test, not the full Hilbert space.
        assert (k+1)*log(2)+432*k*k*log(lam) < -.0005*k*k
    return 3**6, 8


def folded_geometry():
    """All 2^8 height assignments on a periodic 8^3 lattice, one open 3-step slab."""
    side = 8
    points = np.indices((side,)*3).reshape(3,-1).T
    def cell(p):
        return (p//4) @ np.array([4,2,1])
    idx = cell(points)
    boundary_vertex = (points%4 == 0).any(axis=1)
    heights = 1+((np.arange(256)[:,None] >> np.arange(8)) & 1)
    h = heights[:,idx]
    # bond[direction][time] is a (256,8^3) matrix of {-1,0,+1}.
    bond = [[] for _ in range(4)]
    minus = np.full(h.shape,-1,dtype=np.int8)
    plus = -minus
    bond[0] = [minus,np.where(boundary_vertex,0,np.where(h==1,1,-1)),plus]
    shift = []
    for j in range(3):
        dx = np.zeros(3,dtype=int)
        dx[j] = 1
        shift.append(np.ravel_multi_index(((points+dx)%side).T,(side,)*3))
        wall = (np.delete(points,j,axis=1)%4 == 0).any(axis=1)
        bond[j+1] = [minus,np.where(wall | (h==1),0,-1),
                     np.where(wall | (h==2),0,1),plus]
    count = 0
    def check(q):
        assert not ((np.minimum.reduce(q)<0)&(np.maximum.reduce(q)>0)).any()
    for a,b in combinations(range(4),2):
        for t in range(3 if a==0 else 4):
            vx = bond[b][t+1] if a==0 else bond[b][t][:,shift[a-1]]
            check([bond[a][t],vx,bond[a][t][:,shift[b-1]],bond[b][t]])
            count += h.size
    # The y,z state loop sits strictly inside a cell at local offsets (2,1,1).
    pos = np.where(((points%4)==[2,1,1]).all(axis=1))[0]
    for t in range(4):
        loop = [bond[2][t][:,pos],bond[3][t][:,shift[1][pos]],
                bond[2][t][:,shift[2][pos]],bond[3][t][:,pos]]
        assert all(np.array_equal(loop[0],w) for w in loop)
    for t in range(3):
        check([bond[2][t][:,pos],bond[2][t+1][:,pos]])
    assert all(np.all(bond[j][0]<0) and np.all(bond[j][-1]>0)
               for j in range(1,4))
    return heights.shape[0], count


def source_checks():
    doc = Path(__file__).with_name("README.md")
    if not doc.exists():
        return "standalone"
    raw = doc.read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{UN([0-9]+[a-z]?)\}",raw)
    expected = [str(t) for t in range(1,32)]
    expected[24:25] = ["24a","25"] + ["25"+letter for letter in "abcdefghijklmno"]
    expected[expected.index("28"):expected.index("28")] = ["27a","27b","27c"]
    assert tags == expected, tags
    links = re.findall(r"\]\((\.\./[^)#]+)",raw)
    if (doc.parent.parent/"physical-opening128").exists():
        for link in links:
            assert (doc.parent/link).is_file(), link
    return len(tags),len(links)


def main():
    print("UN4--6 marked pin cases (float)",marked_bridges())
    print("UN9--11 two-arm projections (float)",arm_martingales())
    print("UN13--16 four-link pairs / strict cuts (integer)",hypergraph_swap())
    print("UN17--18 two-channel pairs / small failure (integer)",ribbons())
    print("UN20 SU(2) angular quadratures (float)",angular_kernel())
    print("UN21--23 Z2 schedules / ratios (integer/Fraction)",magnetic_deletions())
    print("UN24 Q8 rotated electric columns (integer)",quaternion_columns())
    print("UN24a spatial bipartitions / terminal swaps (integer)",spatial_seams())
    print("UN25--26 paired local states (integer)",optional_surfaces())
    print("UN25a--b accepted proposals / changed global factors (exact)",
          adaptive_acceptance())
    print("UN25c--f graph kernels / simple paths (integer)",self_avoiding())
    print("UN25g--k openings / faces / corner graphs (integer)",sparse_screens())
    print("UN25k--l partitions / minimum codimension / H^1 / Q8",local_reports())
    print("UN25m--o fixed / adaptive comparisons (Fraction)",common_directions())
    print("UN27a noncommuting schedules / intermediate laws (exact)",schedules())
    print("UN27b--c conditional reports / singular values (float)",report_tests())
    print("UN28--31 coupling entries / spectral sizes (Fraction, float)",
          step_counterexample())
    print("UN31 folds / lattice plaquettes (integer)",folded_geometry())
    print("UN §7.4 adaptive intervals (integer/Fraction)",adaptive_intervals())
    print("UN tags / source links",source_checks())
    print("UN finite checks passed")


def arm_martingales():
    """Enumerate the actual four independent open arms under Lambda. UN9--11."""
    total = 0
    for _ in range(12):
        n = 3
        w = positive_kernel(n)
        wp = [np.linalg.matrix_power(w, j) for j in range(11)]
        phi = np.sqrt(np.diag(w))
        assert np.max(w - np.outer(phi,phi)) < 1e-12
        # [0,5] with common core [2,3], all inner arm coordinates are explicit.
        ix = np.asarray(list(product(range(n), repeat=4)), dtype=int)
        pair = []
        for start, stop in [(0, 1), (2, 0)]:
            x = np.column_stack([np.full(len(ix),start), ix, np.full(len(ix),stop)])
            lam = np.prod(w[x[:,:-1], x[:,1:]][:,[0,1,3,4]], axis=1)
            lam *= phi[x[:,2]]*phi[x[:,3]]
            pair.append((x,lam))
        (x,lx),(y,ly) = pair

        def ratio(a,s,t):
            return wp[t-s][a[:,s],a[:,t]]/(
                (wp[2-s] @ phi)[a[:,s]]*(wp[t-3] @ phi)[a[:,t]])

        def crossed(s,t):
            a = wp[t-s]
            raw = (a[x[:,s,None], y[None,:,t]]*a[y[None,:,s], x[:,t,None]]
                   / np.outer(a[x[:,s],x[:,t]],a[y[:,s],y[:,t]]))
            return raw*np.outer(ratio(x,s,t),ratio(y,s,t))

        weights = np.outer(lx,ly)
        last = crossed(2,3)
        close((last*weights).sum(), wp[5][0,0]*wp[5][2,1])
        for s in range(3):
            for t in range(3,6):
                ids = np.zeros(len(ix), dtype=int)
                for at in [*range(1,s+1), *range(t,5)]:
                    ids = ids*n + x[:,at]
                idx = (ids[:,None]*(ids.max()+1)+ids[None,:]).ravel()
                grouped = np.bincount(idx, weights=(weights*last).ravel())
                base = np.bincount(idx, weights=weights.ravel())
                predicted = (grouped/base)[idx].reshape(weights.shape)
                close(predicted, crossed(s,t))
                assert np.max(predicted) <= 1+1e-12
                rr = ratio(x,s,t)*ratio(x,0,5)/(ratio(x,s,5)*ratio(x,0,t))
                actual = (wp[t-s][x[:,s],x[:,t]]*wp[5][0,1]/
                          (wp[5-s][x[:,s],1]*wp[t][0,x[:,t]]))
                close(rr, actual)
                total += 1
        # Restore the other arc and compare the logarithmic four-trace formula.
        outer = wp[4]
        z = np.trace(wp[9])
        law = np.einsum("ij,jk,kl,li->ijkl", wp[2],w,wp[2],outer)/z
        delta = np.array([np.log(w[j,k]*wp[5][i,l]/(wp[3][j,l]*wp[3][i,k]))
                          for i,j,k,l in product(range(n), repeat=4)]).reshape((n,)*4)
        def ell(k):
            return np.sum(wp[k]*wp[9-k]*np.log(wp[k]))/z
        kl = np.sum(law*delta)
        close(kl, ell(1)+ell(5)-2*ell(3))
        assert kl >= -2e-12
    return total


# Quaternion units. Encoded as sign times 1,i,j,k with 1-based magnitudes.
Q8 = (-4,-3,-2,-1,1,2,3,4)
MUL = ((1,2,3,4), (2,-1,4,-3), (3,-4,-1,2), (4,3,-2,-1))


def mul(a,b):
    value = MUL[abs(a)-1][abs(b)-1]
    return value if a*b > 0 else -value


def inverse(a):
    return a if abs(a) == 1 else -a


def wilson(g):
    return 3**(1 + (g if abs(g) == 1 else 0))


def hypergraph_swap():
    """Exact mass comparison on four-link factors, all orientable cuts. UN13--16."""
    hyper = ((0,1,2), (0,2,3), (1,3), (1,2,4), (2,3,4))
    count, strict = 0, 0
    # Each entry is a four-link SU(2) face with some fixed quaternion links.
    for _ in range(9):
        variables = [rand.sample(Q8,2) for _ in range(5)]
        tables = []
        for cell in hyper:
            frozen = [rand.choice(Q8) for _ in range(4-len(cell))]
            values = {}
            for bits in product(range(2), repeat=len(cell)):
                aa,bb,cc,dd = [variables[i][b] for i,b in zip(cell,bits)]+frozen
                values[bits] = wilson(mul(mul(aa,bb),mul(inverse(cc),inverse(dd))))
            tables.append(values)
        masses, all_mass = [], []
        for final in range(2):
            disconnected, weight = 0, 0
            for mid in product((0,1), repeat=6):
                x,y = (0,*mid[:3],final), (1,*mid[3:],1-final)
                active = {i for i in range(5) if x[i] != y[i]}
                face = []
                for h,table in zip(hyper, tables):
                    def pair_value(s):
                        bit = tuple((y if i in s else x)[i] for i in h)
                        other = tuple((x if i in s else y)[i] for i in h)
                        return table[bit]*table[other]
                    minimum = min(pair_value({k for k,u in zip(h,z) if u})
                                  for z in product((0,1), repeat=len(h)))
                    q = pair_value(set())
                    face.append((set(h) & active, q, minimum))
                full = prod(q for _,q,_ in face)
                weight += full
                ds, tot = 0, 0
                for mask in range(1 << len(face)):
                    opened, mass = [], 1
                    for j,(h,q,m) in enumerate(face):
                        if mask >> j & 1:
                            opened.append(h)
                            mass *= q-m
                        else:
                            mass *= m
                    tot += mass
                    if not mass:
                        continue
                    reach = {0}
                    for _ in range(len(face)):
                        for h in opened:
                            if reach & h:
                                reach |= h
                    if 4 not in reach:
                        ds += mass
                assert tot == full
                # The best cut is selected after observing all actual values.
                max_closed = 0
                for mask in range(8):
                    s = {0} | {i for i in (1,2,3) if mask >> (i-1) & 1}
                    closed = prod(m if (h & s and h-s) else q for h,q,m in face)
                    assert closed <= ds
                    max_closed = max(max_closed,closed)
                strict += (ds < full)
                disconnected += ds
                count += 1
            masses.append(disconnected)
            all_mass.append(weight)
        assert masses[0] == masses[1]
        assert F(masses[0],all_mass[0]) == F(all_mass[1],all_mass[0])*F(masses[1],all_mass[1])
    assert strict > 0
    return count, strict


def chain_disconnected(kernels, final):
    """Exact as integers, including coincidences in the interior."""
    n = len(kernels)
    ds, mass = 0, 0
    tight = 0
    for string in product((0,1), repeat=2*n-2):
        x = (0,*string[:n-1],final)
        y = (1,*string[n-1:],1-final)
        raw, swap = [], []
        for i, mat in enumerate(kernels):
            raw.append(mat[x[i]][x[i+1]]*mat[y[i]][y[i+1]])
            swap.append(mat[x[i]][y[i+1]]*mat[y[i]][x[i+1]])
        w = prod(raw)
        unconnected = w-prod(max(0,a-b) for a,b in zip(raw,swap))
        mass += w
        ds += unconnected
        if 2*unconnected < w:
            tight += 1
            assert all(a>b for a,b in zip(raw,swap))
            assert sum(F(b,a) for a,b in zip(raw,swap)) <= F(2*unconnected,w)
    return ds, mass, tight


def ribbons():
    ncase, tight = 0, 0
    for n in range(1,7):
        chains = [[[ [rand.randint(25,49),rand.randint(1,6)],
                     [rand.randint(1,6),rand.randint(25,49)] ]
                   for _ in range(n)] for _ in range(2)]
        mass = [1,1]
        ds = [1,1]
        for chain in chains:
            for target in (0,1):
                d,w,c = chain_disconnected(chain, target)
                ds[target] *= d
                mass[target] *= w
                tight += c
                ncase += 2**(2*n-2)
        assert ds[0] == ds[1] <= min(mass)
    assert tight > 0
    return ncase, tight


def angular_kernel():
    """Quadrature on the true SU(2) angular measure and normalized characters."""
    theta = (np.arange(4096)+.5)*(np.pi/4096)
    h = 2*np.sin(theta)**2/len(theta)
    dim = np.arange(1,201)
    chars = np.sin(dim[:,None]*theta)/np.sin(theta)
    nchecks = 0
    for beta in (1.,3.,10.,25.,50.,120.):
        law = np.exp(beta*(np.cos(theta)-1))
        law /= law @ h
        vals = chars @ (law*h)/dim
        close(vals[0],1)
        close((dim*vals)@(dim*vals), law**2 @ h, rtol=3e-11)
        assert np.max(np.abs(vals[1:])) < 1-.25/beta
        for d in (3,11,29,100):
            gap = ((dim[1:]**2)*np.abs(vals[1:])**d).sum()
            assert gap <= (law**2 @ h-1)*exp(-.25*(d-2)/beta)+1e-12
            nchecks += 1
    return nchecks


def quaternion_columns():
    """Exact x-column rotation removal with arbitrary fixed time links. UN24."""
    count = 0
    for n in (1,2,3,5,8):
        for _ in range(12):
            top = [rand.choice(Q8) for _ in range(n)]
            bot = [rand.choice(Q8) for _ in range(n)]
            def transfer(a,b):
                return np.asarray([[wilson(mul(mul(i,b),mul(inverse(j),inverse(a))))
                                    for j in Q8] for i in Q8], dtype=object)
            electric = np.eye(len(Q8),dtype=object)
            magnetic = electric.copy()
            for t,(a,b) in enumerate(zip(top,bot)):
                step = transfer(a,b)
                electric = electric @ step
                magnetic = magnetic @ step
                if t < n-1:
                    magnetic = magnetic @ np.diag(np.array(
                        [rand.choice((1,3,9)) for _ in Q8],dtype=object))
            clean = np.linalg.matrix_power(transfer(1,1),n)
            for i,start in enumerate(Q8):
                for j,stop in enumerate(Q8):
                    gauge = stop
                    for a,b in reversed(list(zip(top,bot))):
                        gauge = mul(mul(a,gauge),inverse(b))
                    assert electric[i,j] == clean[i,Q8.index(gauge)]
            if n > 1:
                assert np.min(magnetic-electric) >= 0
            count += 64
    return count


def magnetic_deletions():
    """Two squares sharing an edge, exact Z2 Gauss transfer in two flux bits."""
    # Magnetic sets determined by fully independent column timestamps.
    cells = ((0,1,2,3),(3,4,5,6))
    tmax, gap = 9, 5
    mod = list(product((0,1), repeat=2))
    inc = [0]*4
    for step in product((0,1), repeat=7):
        f = tuple(sum(step[e] for e in cell)%2 for cell in cells)
        inc[mod.index(f)] += 3**(7-sum(step))
    assert sum(inc) == 4**7
    k = np.asarray([[inc[i^j] for j in range(4)] for i in range(4)],dtype=object)
    magnetic = {mask:np.diag(np.array([
        prod((5 if letter[b] == 0 else 1) for b in range(2) if mask >> b & 1)
        for letter in mod],dtype=object)) for mask in range(4)}

    def bridge(code):
        v = k.copy()
        for symbol in code:
            v = (v @ magnetic[symbol]) @ k
        return v

    full = bridge((3,)*(tmax-1))
    schedules = set()
    for start in product(range(5),repeat=7):
        masks = []
        for t in range(1,tmax):
            early, late = set(),set()
            for e,s in enumerate(start):
                if t<=s:
                    early.add(e)
                if t>=s+gap:
                    late.add(e)
            masks.append(sum(1<<j for j,cell in enumerate(cells)
                             if set(cell)<=early or set(cell)<=late))
        schedules.add(tuple(masks))
    lower = F(2**gap-1,2**gap+1)**14
    count = 0
    for schedule in schedules:
        w = bridge(schedule)
        for i,j in combinations(range(4),2):
            for k0,k1 in combinations(range(4),2):
                after = F(w[i,k0]*w[j,k1],w[i,k1]*w[j,k0])
                before = F(full[i,k0]*full[j,k1],full[i,k1]*full[j,k0])
                accept = lambda a, b: F(w[a,b],full[a,b])
                measured = (accept(i,k1)*accept(j,k0)/(accept(i,k0)*accept(j,k1)))
                assert measured*after == before
                assert lower <= after <= 1/lower
                count += 1
    assert len(schedules)>10
    return len(schedules), count


def optional_surfaces():
    """UN25 and UN26 by enumeration of symmetric local couplings and stopped cuts."""
    count = 0
    for _ in range(24):
        # Two paths L-i-j-R, L-k-l-R. Cuts choose one site on each path.
        edges = ((0,1),(1,2),(2,5),(0,3),(3,4),(4,5))
        pairmat = []
        for _edge in edges:
            base = [[rand.randint(1,9) for _ in range(4)] for _ in range(4)]
            swap = (0,2,1,3)
            pairmat.append([[base[a][b]*base[swap[a]][swap[b]]
                             for b in range(4)] for a in range(4)])
        one, both = 0,0
        marginal = {x:0 for x in product((0,1),repeat=6)}
        for p in product(range(4),repeat=6):
            x,y = tuple(q//2 for q in p),tuple(q%2 for q in p)
            w = prod(m[p[i]][p[j]] for (i,j),m in zip(edges,pairmat))
            marginal[x] += w
            one += w*(x[0]!=x[5])
            exists = any(x[i]==y[i] and x[j]==y[j]
                         for i in (1,2) for j in (3,4))
            both += w*(exists and x[5]!=y[5])
            count += 1
        assert both <= 2*one
        # A separate single-layer Markov field for the optional-stopping claim.
        # The marginalized two-copy field need not be a local field on one copy.
        wg = [rand.randint(2,16) for _ in edges]
        mu = {x:prod((a if x[i]==x[j] else 1) for (i,j),a in zip(edges,wg))
              for x in marginal}
        scores = {}
        for i,j in product((1,2),(3,4)):
            for x,w in mu.items():
                key = (i,j,x[i],x[j])
                scores[key] = scores.get(key,0)+w*(2*x[5]-1)
        miss = core = 0
        for x,w in mu.items():
            # The decision at the near site sees that site and the common core.
            i = 1 if x[0] == x[1] else 2
            j = 3 if x[0] != x[3] else 4
            predicted = int(scores[(i,j,x[i],x[j])] > 0)
            miss += w*(predicted!=x[5])
            core += w*(x[0]!=x[5])
        assert miss <= core
    return count


def spatial_seams():
    """Exact Z2 gauge transfer on an open strip of four squares."""
    # Vertex numbers 2*x+y. Vertical edges 0..4, then horizontal pairs.
    edges = [(2*x,2*x+1) for x in range(5)]
    edges += [(2*x+y,2*x+2+y) for x in range(4) for y in range(2)]
    cells = [(i,i+1,5+2*i,6+2*i) for i in range(4)]
    count = [0]*16
    for step in product((0,1),repeat=len(edges)):
        flux = sum((sum(step[e] for e in face)%2)<<i for i,face in enumerate(cells))
        count[flux] += 3**(len(edges)-sum(step))
    assert sum(count) == 4**len(edges)
    kernel = np.array([[count[i^j] for j in range(16)] for i in range(16)],dtype=object)
    transfers = {}
    nt = 8
    for mask in range(16):
        mag = np.diag(np.array([3**(mask & ~state).bit_count()
                                for state in range(16)],dtype=object))
        transfers[mask] = np.linalg.matrix_power(kernel @ mag,nt-1) @ kernel
    samples, nontautological = 0, 0
    for internal in product((0,1),repeat=6):
        color = (0,0,*internal,1,1)
        seam = {e for e,(a,b) in enumerate(edges) if color[a]!=color[b]}
        assert 0 not in seam and 4 not in seam
        left = sum(1<<i for i,b in enumerate(cells) if not seam.intersection(b))
        w = transfers[left]
        lower = F(2**nt-1,2**nt+1)**(2*len(seam))
        for a,b in product(range(0,16,2),range(8)):
            cross = F(w[a,b]*w[a^1,b^8],w[a,b^8]*w[a^1,b])
            assert lower <= cross <= 1/lower
            nontautological += (cross != 1)
            samples += 1
    assert nontautological > 0
    return 64,samples


def adaptive_intervals():
    """Independent letter projections, a central positive contraction, all products."""
    q,n = 2,4
    states = list(product(range(q),repeat=n+1))
    size = len(states)
    # Integer matrices scaled by size. Products below are exact.
    def resample(keep):
        def entry(x,y):
            return 2**len(keep) if all(x[i]==y[i] for i in keep) else 0
        return np.asarray([[entry(x,y) for y in states] for x in states],dtype=object)
    a = [resample(list(range(k+1))) for k in range(1,n+1)]
    b = [resample([0]+list(range(k,n+1))) for k in range(1,n+1)]
    color = resample([0])
    c = q*color+2*resample(list(range(1,n+1)))
    factors = [color,*a,c,*b,color]
    for k in range(1,n+1):
        trans = np.linalg.multi_dot([*a[k-1:],c,*b[:k]])
        multiplier = size**(n+1) * 2*q
        for i,x in enumerate(states):
            for j,y in enumerate(states):
                assert trans[i,j] == multiplier*((x[0]==y[0])+(x[k]==y[k]))
    full = np.linalg.multi_dot(factors)
    assert F(full[0,-1],full[0,0]) == F(1,q+1)
    for q in (2,3,5,10,17):
        hit = (1-1/F(q))/q**2
        exact = 1-(1-hit)**(q*q)
        assert F(2,5) < exact < F(2,3)
    return n*size*size


def adaptive_acceptance():
    """Every selected pair of retained sites separates the two terminals."""
    edges = ((0,1),(1,2),(2,5),(0,3),(3,4),(4,5))
    states = list(product(range(2), repeat=6))
    transcripts = list(product(range(2),repeat=3))
    count, changed = 0,0

    def weight(x,b):
        # Queries 2 and 3 are allowed to use previous answers for site choice.
        score = 1
        for j,(i,k) in enumerate((edges[0],edges[3+b[0]],edges[2+3*b[1]])):
            p = 1+2*x[i]+x[k]
            score *= (p if b[j] else 5-p)
        return score

    for _ in range(6):
        mult = [rand.randrange(3,19) for _ in edges]
        p = {x:prod(w if x[i]==x[j] else 1 for (i,j),w in zip(edges,mult))
             for x in states}
        z = sum(p.values())
        err = F(sum(p[x] for x in states if x[0]!=x[5]),z)
        assert all(sum(weight(x,b) for b in transcripts) == 5**3 for x in states)
        moved = {}
        def exchange(x,y):
            active = {j for j in range(6) if x[j]!=y[j]}
            s = {5} & active
            for _ in range(6):
                for i,j in edges:
                    if i in s and j in active:
                        s.add(j)
                    if j in s and i in active:
                        s.add(i)
            assert 0 not in s
            return (tuple(y[i] if i in s else x[i] for i in range(6)),
                    tuple(x[i] if i in s else y[i] for i in range(6)))
        for b in transcripts:
            i,j = 1+b[0],3+b[1]
            for a,c in product(range(2),repeat=2):
                block = [x for x in states if x[i]==a and x[j]==c]
                zn = sum(p[x] for x in block)
                for x,y in product(block,repeat=2):
                    u,v = exchange(x,y)
                    assert p[x]*p[y] == p[u]*p[v]
                    assert weight(x,b)*weight(y,b)==weight(u,b)*weight(v,b)
                    prob = min(weight(x,b),weight(y,b))
                    changed += prob != min(weight(u,b),weight(v,b))
                    count += 1
                    moved[x,y] = moved.get((x,y),0)+F(p[x]*p[y]*prob,z*zn*5**3)
        for x in states:
            remaining = F(p[x],z)-sum(moved.get((x,y),0) for y in states)
            assert remaining >= 0
            moved[x,x] += remaining
        assert all(moved[x,y] == moved[y,x] for x,y in moved)
        switch = sum(m for (x,y),m in moved.items() if x[5]!=y[5])
        assert 0 < switch <= 3*err
        # An actual likelihood-ratio threshold, including the diagonal rejections.
        for b in (F(1,2),F(1),F(2)):
            small = sum(m for (x,y),m in moved.items()
                        if x[5]!=y[5] and m <= b*moved.get(exchange(x,y),0))
            assert small <= (1+b)*err
    assert changed > 0
    return count,changed


def self_avoiding():
    """Sharp rational comparisons with beta=log(2), tanh(beta)=3/5."""
    graphs = [
        (6,[(0,1),(1,2),(2,3),(3,4),(4,5)]),
        (6,[(0,1),(1,2,3),(2,4),(3,4),(4,5)]),
        (6,[(0,1,2),(1,2,3,4),(3,4,5)]),
        (6,[(0,1,2,3),(3,4,5),(1,4),(2,4)]),
        (6,[(0,1),(0,2),(1,3),(2,4),(3,5),(4,5)]),
        (7,[(0,1),(1,2),(2,3,4,5),(3,4,5,6)]),
        (6,[(0,1),(1,2,3),(4,5)]),
    ]
    cases = paths = 0
    for n,edges in graphs:
        def routes(v=0,visited=(0,),used=()):
            if v==n-1:
                yield visited,used
                return
            for j,e in enumerate(edges):
                if j not in used and v in e:
                    for i in e:
                        if i not in visited:
                            yield from routes(i,(*visited,i),(*used,j))
        pp = list(routes())
        assert len(pp)==len(set(pp))
        for repeat in range(48):
            flagged = {rand.randrange(len(edges))} if repeat%2 else set()
            expo = sum((F(3,5)**(len(set(p)-flagged)-1) for _,p in pp), F())
            assert all(set(p)-flagged for _,p in pp)
            unary = [rand.choices((1,2,11,41,251),k=2) for _ in range(n)]
            factor = []
            for j,e in enumerate(edges):
                vals = {}
                for crit in product((0,1),repeat=len(e)):
                    val = rand.choice((1,2,4)) if repeat%3 else (
                        4 if sum(crit)%2==0 else 1)
                    if j in flagged:
                        val *= rand.choice((1,10,101))
                    vals[crit] = val
                factor.append(vals)
            eff = [[0,0],[0,0]]
            for x in product((0,1),repeat=n):
                w = prod(m[i] for m,i in zip(unary,x))
                w *= prod(m[tuple(x[i] for i in e)] for m,e in zip(factor,edges))
                eff[x[0]][x[-1]] += w
            ratio = F(eff[0][0]*eff[1][1],eff[0][1]*eff[1][0])
            lhs = max(ratio,1/ratio)
            # D(K) <= log(16)*expo. Check by integer powers, no rounding.
            assert lhs.numerator**expo.denominator <= (
                lhs.denominator**expo.denominator * 16**expo.numerator)
            total = sum(sum(r) for r in eff)
            for a,b in product((0,1),repeat=2):
                density = F(eff[a][b]*total,sum(eff[a])*sum(row[b] for row in eff))
                assert 1/lhs <= density <= lhs
            cases += 1
            paths += len(pp)
    return cases, paths


DIR = tuple(combinations(range(8),2))


def check_corner(bits):
    """One of three basic direction graphs plus vertices joined at least thrice."""
    edges = {e for j,e in enumerate(DIR) if bits>>j & 1}
    adj = [{i^j^d for i,j in edges if i==d or j==d} for d in range(8)]
    vertices = {i for i,s in enumerate(adj) if s}
    assert min(len(adj[i]) for i in vertices) >= 3
    for size in (6,5):
        for group in combinations(sorted(vertices),size):
            if len({v//2 for v in group}) != 3:
                continue
            core = {(i,j) for i,j in combinations(group,2) if i//2 != j//2}
            if len(core-edges)>size-5:
                continue
            done = set(group)
            if all(len(adj[v]&done)>=3 for v in vertices-done):
                return
    raise AssertionError((vertices,edges))


def sparse_screens():
    """Each chamber can have arbitrarily many loops, each neck has two faces."""
    total, holes, corners = 0,0,set()
    for m in (5,6,8):
        side,nt = 2*m,4*m+1
        shape = (side,)*3
        points = np.indices(shape).reshape(3,-1).T
        powers = np.array([4,2,1])
        block = (points//m)@powers
        local = points%m
        phases = np.arange(8)%m
        rng.shuffle(phases)
        gates = [[t for t in range(2,nt-1) if t%m==phase] for phase in phases]
        holes += sum(map(len,gates))
        # -1 retained, 0 source, 1 sink, the remaining positive indices
        # alternate between an isolated opening and a large unfixed chamber.
        chamber = []
        opening = []
        expected = []
        start = 2
        for group in gates:
            assert len(group) >= 3
            seq = [0,*range(start,start+2*len(group)-1),1]
            start += 2*len(group)-1
            expected += [tuple(sorted(edge)) for edge in zip(seq,seq[1:])]
            chamber.append(seq[::2])
            opening.append(seq[1::2])
        bonds = []
        shift = []
        for j in range(3):
            v = np.zeros(3,dtype=int)
            v[j] = 1
            shift.append(np.ravel_multi_index(((points+v)%side).T,shape))
        portal = (local==np.array([2,2,2])).all(axis=1)
        wall = (local==0).any(axis=1)
        for t in range(nt+1):
            plate = np.array([t in g for g in gates])[block]
            room = np.array([chamber[j][sum(u<=t for u in g)]
                             for j,g in enumerate(gates)])[block]
            pin = np.array([opening[j][g.index(t)] if t in g else -1
                            for j,g in enumerate(gates)])[block]
            b = [np.where(wall,-1,room)]
            for j in range(3):
                along_wall = (np.delete(local,j,axis=1)==0).any(axis=1)
                horizontal = np.where(along_wall | plate,-1,room)
                if j==0:
                    horizontal = np.where(portal & plate,pin,horizontal)
                    assert (horizontal[portal]>=0).all()
                b.append(horizontal)
            bonds.append(b)
        observed = []
        incidences = np.zeros((nt+1,4,side**3),dtype=np.uint8)
        stars = np.zeros((nt+1,side**3),dtype=np.int32)
        for a,b in combinations(range(4),2):
            for t in range(nt if a==0 else nt+1):
                shifted = bonds[t+1][b] if a==0 else bonds[t][b][shift[a-1]]
                faces = np.stack([bonds[t][a],shifted,
                                  bonds[t][a][shift[b-1]],bonds[t][b]])
                total += faces.shape[1]
                hi = faces.max(axis=0)
                good = hi < 0
                incidences[t,a] += good
                incidences[t,b] += good
                incidences[t,a,shift[b-1]] += good
                if a==0:
                    incidences[t+1,b] += good
                else:
                    incidences[t,b,shift[a-1]] += good
                sites = np.flatnonzero(good)
                for i,j in product((0,1),repeat=2):
                    v = shift[b-1][sites] if j else sites
                    if a and i:
                        v = shift[a-1][v]
                    stars[t+(i if a==0 else 0),v] |= 1<<DIR.index((2*a+i,2*b+j))
                low = np.where(faces<0,start,faces).min(axis=0)
                mixed = np.where(hi>low)[0]
                for ix in mixed:
                    assert (a,b)==(0,1)
                    z = tuple(sorted(set(faces[:,ix])-{-1}))
                    assert len(z)==2
                    observed.append(z)
        assert sorted(observed)==sorted(expected)
        for t in range(nt+1):
            for d in range(1 if t==nt else 0,4):
                assert np.all(incidences[t,d][bonds[t][d]<0]>=3)
        corners.update(int(b) for b in np.unique(stars) if b)
    for bits in corners:
        check_corner(bits)
    return holes,total,len(corners)


def center_rank(m,torus):
    """First mod-two cohomology dimension of a box plate or a coarse wall mesh."""
    def step(v,i):
        return tuple((x+(j==i))%m for j,x in enumerate(v))
    vertices = list(product(range(m),repeat=3))
    edges = {(v,i):None for v in vertices for i in range(3)
             if torus or v[i]<m-1}
    if not torus:
        del edges[(2,2,2),0]
    edges = {e:1<<j for j,e in enumerate(edges)}
    basis = {}
    for v in vertices:
        for i,j in combinations(range(3),2):
            cell = ((v,i),(step(v,i),j),(step(v,j),i),(v,j))
            if not all(e in edges for e in cell):
                continue
            row = sum(edges[e] for e in cell)
            while row:
                pivot = row.bit_length()-1
                if pivot not in basis:
                    basis[pivot] = row
                    break
                row ^= basis[pivot]
    return len(edges)-len(basis)-len(vertices)+1


def local_reports():
    """Small finite algebra used in UN25k, including signs and subtracted edges."""
    def partitions(n,groups=(0,)):
        if len(groups)==n:
            if max(groups):
                yield groups
            return
        for label in range(max(groups)+2):
            yield from partitions(n,groups+(label,))
    tests, minima = [], []
    for n,missing in ((6,False),(6,True),(5,False)):
        graph = [(i,j) for i,j in combinations(range(n),2) if i//2!=j//2]
        if missing:
            graph.remove((0,2))
        count, minimum = 0,100
        for assignment in partitions(n):
            a = max(assignment)+1
            cross = [(assignment[i],assignment[j]) for i,j in graph
                     if assignment[i]!=assignment[j]]
            for mask in range(1<<(a-1)):
                groups = list(range(a))
                same = 0
                for u,v in cross:
                    if not ((mask>>u)^(mask>>v))&1:
                        same += 1
                    else:
                        i,j = groups[u],groups[v]
                        groups = [i if t==j else t for t in groups]
                codim = same+len(cross)-3*(a-1)+a-len(set(groups))
                assert codim>=1
                assert 64*codim-2*(same+len(cross))>=16
                minimum = min(minimum,codim)
                count += 1
        minima.append(minimum)
        tests.append(count)
    ranks = ([center_rank(m,False) for m in (6,7,8)] +
             [center_rank(m,True) for m in (3,4,5)])
    assert ranks==[0,0,0,3,3,3]
    total = 0
    for common,path,other in product(Q8,repeat=3):
        face,dual = mul(common,path),mul(common,other)
        # Both four-step loops start along the common edge.  The other
        # three steps of each have products path and other respectively.
        a = face if abs(face)==1 else 0
        b = dual if abs(dual)==1 else 0
        dot = (1 if face==dual else -1 if face==-dual else 0) - a*b
        six = mul(path,inverse(other))
        assert (six if abs(six)==1 else 0) == a*b+dot
        total += 1
    assert comb(6,2)<16 and 128*64**17-2*24>128*64**16
    assert 256-2*24>128 and 128-2*24>max(24+1,4)
    return tests,minima,ranks,total


def common_directions():
    """Exact classwise exit inequalities.  All tables share a fixed pin."""
    fixed = adaptive = 0
    labels = range(3)
    states = list(product(labels,range(2),range(2),range(2),range(2)))
    fields = [(i,j) for i in (1,2) for j in (3,4)]
    fields += [(1,2,3),(1,2,4),(1,3,4),(2,3,4)]
    for _ in range(8):
        # No assumed product structure for the finite probabilities.
        w = [rand.randrange(1,30) for x in states]
        rho = [F(a,sum(w)) for a in w]
        comp = [(63*F(1,len(w))+p)/64 for p in rho]
        assert all(p<=64*q for p,q in zip(rho,comp))
        pos = range(len(states))
        def tables(law):
            by_field = []
            for field in fields:
                groups = {}
                for j,x in enumerate(states):
                    groups.setdefault(tuple(x[t] for t in field),[]).append(j)
                cond = [None]*len(w)
                for g in groups.values():
                    z = sum(law[j] for j in g)
                    p = [sum(law[j] for j in g if states[j][0]==v)/z for v in labels]
                    for j in g:
                        cond[j] = (p,g,z)
                by_field.append(cond)
            b = [sum(law[j]*max(1-t[j][0][v] for t in by_field)
                     for j in pos if states[j][0]==v) for v in labels]
            assert sum(b)==sum(law[j]*max(1-t[j][0][states[j][0]]
                                            for t in by_field) for j in pos)
            return by_field,b
        cond,b = tables(rho)
        cmp,bp = tables(comp)
        for t,u in zip(cond,cmp):
            for v in labels:
                wrong = sum(rho[j]*min(t[j][0][v],1-t[j][0][v]) for j in pos)
                actual = sum(rho[j]*t[j][0][v]*(1-t[j][0][v]) for j in pos)
                pred = sum(rho[j]*((states[j][0]==v)-u[j][0][v])**2 for j in pos)
                tilted = sum(comp[j]*u[j][0][v]*(1-u[j][0][v]) for j in pos)
                assert wrong<=2*actual<=2*b[v]
                assert actual<=pred<=64*tilted<=64*bp[v]
                fixed += 1
        for mode in range(3):
            chooser = []
            for i,x in enumerate(states):
                weights = [rand.randrange(1,11) for t in cond]
                if mode>0:
                    # The selection can depend on the whole state, even the
                    # true letter and the best adversarial field for leaving it.
                    p = [t[i][0][x[0]] for t in cond]
                    weights[p.index(min(p))] += 10**(mode*2)
                chooser.append([F(a,sum(weights)) for a in weights])
            moved = [F(),F(),F()]
            proposed = [F(),F(),F()]
            for k,t in enumerate(cond):
                for i,x in enumerate(states):
                    p,g,z = t[i]
                    proposed[x[0]] += rho[i]*chooser[i][k]*(1-p[x[0]])
                    for j in g:
                        if states[j][0]!=x[0]:
                            moved[x[0]] += rho[i]*rho[j]/z*min(chooser[i][k],chooser[j][k])
            for v in labels:
                assert 0<moved[v]<=proposed[v]<=b[v]
                adaptive += 1
    return fixed,adaptive


def schedules():
    """Nonreversible, noncommuting laws preserve the same equilibrium."""
    # Three labels with two sites per label, constant stationary mass.
    cycles = [(0,1,2,3,4,5),(1,3,5),(0,4,2),(0,1),(2,3),(4,5)]
    kernels = []
    d = 197
    for cycle in cycles:
        q = np.eye(6,dtype=object)*d
        for x,y in zip(cycle,cycle[1:]+cycle[:1]):
            q[x,x] -= 1
            q[x,y] += 1
        assert all(z==d for z in q.sum(axis=0))
        kernels.append(q)
    assert not np.array_equal(kernels[0]@kernels[1],kernels[1]@kernels[0])
    runs = count = 0
    for v in range(3):
        take = np.arange(6)//2==v
        worst = max(q[take][:,~take].sum() for q in kernels)
        for plan in product(range(len(kernels)),repeat=3):
            dist = take.astype(object)*1
            norm = 2
            for j,index in enumerate(plan,1):
                out = dist @ kernels[index]
                assert max(out) <= d**j
                assert out[~take].sum()<=worst*d**(j-1)
                out[~take] = 0
                dist = out
                norm *= d
                assert norm-dist.sum()<=worst*j*d**(j-1)
                count += 1
            runs += 1
    return runs,count


def report_tests():
    """Compare the observed two-report law, its latent labels and both projections."""
    count = 0
    for n in range(2,8):
        for _ in range(8):
            p = rng.uniform(1,4,n)
            p /= p.sum()
            def observation():
                v = rng.uniform(.1,1,(n,n))
                v /= v.sum(axis=1,keepdims=True)
                delta = rng.uniform(1e-6,1e-3)
                return (1-delta)*np.eye(n)+delta*v
            a,b = observation(),observation()
            pair = np.einsum('i,ij,ik->ijk',p,a,b)
            r,s = p@a,p@b
            pq = pair.sum(axis=0)
            pp = np.outer(r,s)
            tv = .5*np.abs(pq-pp).sum()
            errors = 2-p@(a.diagonal()+b.diagonal())
            assert tv >= 1-p@p-2*errors-1e-12
            information = (pq*np.log(pq/pp)).sum()
            ha = -(p[:,None]*a*np.log(p[:,None]*a/r)).sum()
            hb = -(p[:,None]*b*np.log(p[:,None]*b/s)).sum()
            assert information>=-p@np.log(p)-ha-hb-1e-12
            ident = np.eye(n)
            ix = np.indices((n,n,n)).reshape(3,-1)
            dt,dr,ds = [np.sqrt(pair.ravel()[:,None]/dist)*ident[index]
                         for dist,index in zip((p,r,s),ix)]
            matrix = pq/np.sqrt(pp)
            close(dr.T@ds,matrix)
            defect = max(np.linalg.norm(dt-d@(d.T@dt),ord=2) for d in (dr,ds))
            assert defect < .25
            singular = np.linalg.svd(matrix,compute_uv=False)
            assert singular[-1]**2 >= 1-4*defect**2/(1-defect**2)-1e-12
            count += 1
    return count


if __name__ == "__main__":
    main()
