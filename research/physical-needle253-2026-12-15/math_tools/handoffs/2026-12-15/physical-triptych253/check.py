"""Exact finite checks for TGL. No lattice simulation or project builds."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, prod
import os
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
counts = Counter()


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def matmul(a, b):
    return tuple(tuple(dot(x, col) for col in zip(*b, strict=True)) for x in a)


def trace(m):
    return sum(m[i][i] for i in range(len(m)))


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def replicas():
    # A fixed bottom, one repeated negative arm and independent positive copies.
    points = ((0, 0), (1, 0), (0, 1), (-1, 0), (0, -1), (Q(3, 5), Q(4, 5)))
    states = range(3)
    for weights in ((1, 1, 1), (2, 3, 5)):
        p = tuple(Q(a, sum(weights)) for a in weights)
        for f in product(points, repeat=3):
            mu = tuple(dot(p, col) for col in zip(*f, strict=True))
            centered = tuple(sub(x, mu) for x in f)
            c = [[sum(p[i] * centered[i][a] * centered[i][b] for i in states)
                  for a in range(2)] for b in range(2)]
            hs = sum(x*x for row in c for x in row)
            gram = sum(p[i]*p[j]*dot(centered[i], centered[j])**2
                       for i, j in product(states, repeat=2))
            assert hs == gram
            m = dot(mu, mu)
            total = sum(p[i]*p[j]*(dot(f[i], f[j])-m)**2
                        for i, j in product(states, repeat=2))
            assert hs <= total
            counts['covariances'] += 1
            for g in points:
                v = sum(p[i] * dot(g, centered[i])**2 for i in states)
                assert v**2 <= hs
                counts['unit_pairings'] += 1
            for spin in product((0, 1), repeat=3):
                theta = dot(p, spin)
                q = [p[i] * (spin[i] - theta) for i in states]
                assert sum(q) == 0
                assert dot(q, spin) == theta * (1-theta)
                norm = sum(dot(q, col)**2 for col in zip(*f, strict=True))
                replica = sum(q[i]*q[j]*(dot(f[i], f[j])-m)
                              for i, j in product(states, repeat=2))
                assert norm == replica and norm**2 <= total
                counts['binary_centers'] += 1

    # All ternary skew reports, including nonzero three-edge sums.
    for u, v, w in product((-1, 0, 1), repeat=3):
        s = ((0, u, v), (-u, 0, w), (-v, -w, 0))
        p = (Q(1, 3), Q(1, 6), Q(1, 2))
        for f in product((-1, 0, 1), repeat=3):
            a = sum(p[i]*p[j]*s[i][j]*f[i] for i, j in product(states, repeat=2))
            b = sum(p[i]*p[j]*p[k]*p[l]*s[i][j]*s[k][l]*(f[i]*f[k]-Q(1, 5))
                    for i, j, k, l in product(states, repeat=4))
            assert a*a == b
            counts['four_replicas'] += 1

    for law in product((0, 1), repeat=9):
        # Conditional disagreement, then replication with one shared variable.
        p = [Q(1, 6), Q(2, 6), Q(3, 6)]
        t = [dot(p, law[i::3]) for i in states]
        mis = [2*x*(1-x) for x in t]
        assert all(min(x, 1-x) <= y for x, y in zip(t, mis))
        for r in (2, 3, 6, 9):
            assert dot(p, mis)**r <= dot(p, [x**r for x in mis])
            counts['shared_bridge'] += 1
        centered = [[law[3*i+j] - dot(p, law[3*i:3*i+3])
                     for j in states] for i in states]
        lhs = sum(p[i]*p[j]*centered[i][j]**2 for i, j in product(states, repeat=2))
        rhs = sum(p[i]*p[j]*(law[3*i+j] - t[j])**2 for i, j in product(states, repeat=2))
        m = dot(p, t)
        assert lhs + rhs >= m*(1-m)
        counts['independent_votes'] += 1

    for u in product(points, repeat=4):
        for g in points:
            da, db = sub(u[0], u[1]), sub(u[2], u[3])
            r, s = dot(da, g), dot(db, g)
            val = dot(da, da) + dot(db, db) + (2 if r*s >= 0 else -2)*dot(da, db)
            assert (abs(r)+abs(s))**2 <= val <= 8 + 2*abs(dot(da, db))
            counts['projection_sum'] += 1


def widths():
    for n in range(1, 6):
        for a in product(range(1, 7), repeat=n):
            if any(sum(a[j:]) + a[j] >= 16 for j in range(n)):
                continue
            # Cut away the first segment and reflect the whole active string.
            for j in range(n):
                end = sum(a[j:])
                assert end + a[j] < 16 and end - a[j] == sum(a[j+1:])
                counts['peel_cuts'] += 1
            for u in range(1 + (16-sum(a))//2):
                assert 2*u + sum(a) <= 16
                counts['move_to_start'] += 1
    for n in range(1, 12):
        w = Q(1)
        rate = Q(1)
        cost = Q(0)
        for j in range(1, n+1):
            d = Q(1, 2**j)
            w += d
            assert w + d == 2
            rate = (rate - d) / 2
            cost += d * 2**(j-1)
            assert rate == (1-cost) / 2**j
            counts['pressure_product'] += 1
        assert w == 2 - Q(1, 2**n)
        assert cost == Q(n, 2)
    for k in range(2, 12):
        for s in range(1, 4*k):
            for w in range(k+1, 2*k):
                # Strict choices at physical scale, then use an integer refinement.
                n = 1 + max((2*(w-k))//(4*k-s), (w-k)//(2*k-w))
                d = Q(w-k, n)
                assert 4*k-2*d > s and w+d < 2*k
                counts['equal_steps'] += 1


def heat(v, t, n):
    return tuple(tuple(Q(v[i]*v[j], dot(v, v))*(1-t**n) + int(i == j)*t**n
                       for j in range(len(v))) for i in range(len(v)))


def check_bridge():
    for v in ((1, 2), (2, 3, 4), (1, 1, 1, 1)):
        states = range(len(v))
        for t in (Q(1, 3), Q(2, 3)):
            K = [heat(v, t, m) for m in range(25)]
            for m in range(24):
                assert matmul(K[m], K[1]) == K[m+1]
                assert all(dot(row, v) == a for row, a in zip(K[m], v))
                counts['perron'] += 1
            for k in range(2, 7):
                for d in range(1, k//2 + 1):
                    z4 = trace(K[4*k])
                    ylaw = {(x,z):K[2*k][x][z]**2/z4
                            for x,z in product(states, repeat=2)}
                    assert sum(ylaw.values()) == 1
                    alt = Q(0)
                    r2 = Q(0)
                    ptab, mutab = {}, {}
                    # C is the last slice of the peeled segment.
                    for (x,z), mass in ylaw.items():
                        mu = [K[d][x][c]*v[c]/v[x] for c in states]
                        p = [K[d][x][c]*K[2*k-d][c][z]/K[2*k][x][z] for c in states]
                        assert sum(mu) == sum(p) == 1
                        ptab[x,z] = p
                        mutab[x] = mu
                        for c in states:
                            ratio = p[c]/mu[c]
                            assert ratio == K[2*k-d][c][z]*v[x]/(v[c]*K[2*k][x][z])
                            r2 += mass*mu[c]*ratio**2
                            alt += mass*p[c]**2*len(v)
                            counts['bridge_rows'] += 1
                            if d >= 2:
                                second = Q(0)
                                for u in states:
                                    bridge = K[1][x][u]*K[d-1][u][c]/K[d][x][c]
                                    raw = K[1][x][u]*K[d-1][u][c]*K[2*k-d][c][z]/K[2*k][x][z]
                                    assert raw == p[c]*bridge
                                    second += raw**2/(mu[c]*bridge)
                                    counts['middle_keys'] += 1
                                assert second == p[c]**2/mu[c]
                    assert r2 == trace(K[4*k-2*d])/z4
                    assert 1 <= r2 and r2**k <= (trace(K[2*k])/z4)**d
                    counts['heat_ratios'] += 1
                    counts['wrong_uniform'] += int(alt != r2)

                    # Arbitrary joint words on the two sides of a new cut.
                    # The signed factor on the positive side is a contraction.
                    for seed in range(5):
                        d2, h, tails, low = Q(0), Q(0), [Q(0)]*3, [Q(0)]*3
                        lims = (Q(1, 2), Q(1), Q(2))
                        for (x,z), mass in ylaw.items():
                            p, mu = ptab[x,z], mutab[x]
                            h2 = K[k]
                            pp = [h2[x][u]*h2[u][z]/K[2*k][x][z] for u in states]
                            words = [[Q((13*u+seed*c+u*c+x+2*seed)%7-3,3)
                                      for c in states] for u in states]
                            mm = [sum(pp[u]*(-1)**(u+z)*words[u][c] for u in states)
                                  for c in states]
                            for c in states:
                                d2 += mass*mu[c]*mm[c]**2
                                h += mass*p[c]*abs(mm[c])
                                for j, lim in enumerate(lims):
                                    if p[c] > lim*mu[c]:
                                        tails[j] += mass*p[c]
                                    else:
                                        low[j] += mass*p[c]*abs(mm[c])
                        assert h*h <= r2*d2
                        for j, lim in enumerate(lims):
                            assert low[j]**2 <= lim*d2 and h <= tails[j]+low[j]
                            counts['selector_tail'] += 1


def information():
    for n in range(2, 8):
        for bits in range(1, 8):
            # Uniform Z and independent uniform A_j. X records all A_j xor Z.
            # All unconditional pair laws are uniform, each conditional
            # probability ratio for A_j and Z is exactly 2**bits.
            size = 2**bits
            for bit in range(size):
                values = {z ^ bit for z in range(size)}
                assert len(values) == size
                counts['xor_pairs'] += 1
            individual, joint = n*bits, bits
            total_corr = (n-1)*bits
            assert individual == joint + total_corr
            counts['chain_exact'] += 1
    # Exact checks of the chain inequality by products of rational probabilities.
    for ws in product((1, 2), repeat=8):
        tab = dict(zip(product(range(2), repeat=3), ws, strict=True))

        def entropy_power(cols):
            marginal = Counter()
            for x, m in tab.items():
                marginal[tuple(x[c] for c in cols)] += m
            return prod(Q(sum(ws), m)**m for m in marginal.values())

        def info_power(i, j):
            return entropy_power(i)*entropy_power(j)/entropy_power(i+j)

        x, y, z = (0,), (1,), (2,)
        assert info_power(x,z)*info_power(y,z) <= info_power(x+y,z)*info_power(x,y)
        counts['chain_weighted'] += 1
    # Two genuine gaps. All kernel entries including the diagonal are rational.
    v, t = (1, 2, 3), Q(2, 5)
    K = [heat(v, t, i) for i in range(21)]
    for a,b,g,h in product((1,2,3,4), repeat=4):
        gap = min(g,h)
        n = a+b+g+h
        for x,y in product(range(3), repeat=2):
            assert K[g][x][y]**2 <= K[gap][x][x]*K[gap][y][y]
            assert K[h][x][y]**2 <= K[gap][x][x]*K[gap][y][y]
            counts['two_gap'] += 1
        assert trace(K[n]) <= trace(K[gap])**2


def algebra():
    # Three equal reachable copies, each with two transverse eigenvalues.
    # A seventh state is unreachable.
    for t in range(1, 7):
        v = ((1, t), (-t, 1))
        x = ((1, 0), (0, Q(1, t+1)))
        for word in product((v,x,tuple(zip(*v))), repeat=4):
            op = eye(2)
            for u in word:
                op = matmul(op,u)
            def element(i,j):
                if i == 6 or j == 6:
                    return int(i == j)
                return int(i//2 == j//2)*op[i%2][j%2]
            for i, j in product(range(6), repeat=2):
                assert element((i+2)%6, (j+2)%6) == element(i,j)
                assert (i//2-j//2)*element(i,j) == 0
                assert element(6,j) == 0
                counts['intertwining'] += 1
            assert all(((c+1)%3 - c) % 3 == 1 for c in range(3))
            counts['matrix_words'] += 1
    # A symmetric agreement of self-pair laws is an extra hypothesis.
    h = [[[Q(int((i-j)%3 == c),3) for j in range(3)] for i in range(3)]
         for c in range(3)]
    for f in product((-1,0,1), repeat=3):
        for g in product((-1,0,1), repeat=3):
            def pair(c, u, v):
                return sum(u[i]*h[c][i][j]*v[j] for i, j in product(range(3), repeat=2))
            if pair(0,f,f) == pair(1,f,f):
                assert pair(0,f,g) == pair(1,f,g) == pair(2,f,g)
                counts['flat_diagonal'] += 1
            elif pair(1,f,g) != pair(2,f,g):
                counts['skew_diagonal'] += 1


def unitary(d, i):
    # Signed cyclic permutation followed by an exact rational plane rotation.
    p = tuple(tuple((-1)**((x+1)*i)*int((x+i)%d == y) for y in range(d))
              for x in range(d))
    r = [list(row) for row in eye(d)]
    r[0][:2], r[1][:2] = (Q(3,5),Q(-4,5)), (Q(4,5),Q(3,5))
    m = matmul(p,r)
    assert matmul(m,tuple(zip(*m))) == eye(d)
    return m


def tensor_loop(path,d):
    n = len(path)
    op = [unitary(d, i+2*path[i]) for i in range(n)]
    full = eye(d)
    for a in op:
        full = matmul(full,a)
    # Edge e runs between path[e] and path[e+1]. Each interface has
    # its own index list. Test the contraction as a product of local maps.
    interfaces = {h:[] for h in range(-1, max(path)+1)}
    for e in range(n):
        x,y = path[e],path[(e+1)%n]
        assert abs(x-y) == 1
        interfaces[min(x,y)].append(e)
    returns, folded = 0, ((1,),)
    for a in range(max(path)+1):
        left,right = interfaces[a-1], interfaces[a]
        here = [i for i,h in enumerate(path) if h == a]
        turns = sum(path[i-1] == path[(i+1)%n] for i in here)
        returns += turns
        local = []
        for l in product(range(d),repeat=len(left)):
            row = []
            for r in product(range(d),repeat=len(right)):
                assign = dict(zip(left+right,l+r,strict=True))
                val = prod(op[i][assign[(i-1)%n]][assign[i]] for i in here)
                row.append(val)
            local.append(row)
        # A tensor of through unitaries and rank-one return factors.
        through = len(here)-turns
        assert sum(x*x for row in local for x in row) == d**(through+turns)
        if len(local)*len(local[0]) <= 100:
            u,vt = local,tuple(zip(*local))
            if len(u) > len(vt):
                u,vt = vt,u
            assert matmul(matmul(u,vt),u) == tuple(tuple(x*d**turns for x in row) for row in u)
            counts['local_norm'] += 1
        folded = matmul(folded,local)
        counts['local_tensor'] += 1
    assert folded == ((trace(full),),)
    assert 2 <= returns <= n and returns % 2 == 0
    assert d**(returns//2-1) * d == d**(returns//2)
    counts['loops'] += 1
    counts['free_loops'] += int(returns == 2)


def tensor():
    for d in (2,3):
        for length in (2,4,6,8):
            if d == 3 and length > 6:
                continue
            for steps in product((-1,1),repeat=length):
                if sum(steps):
                    continue
                trace_path = [sum(steps[:j]) for j in range(length)]
                path = tuple(x-min(trace_path) for x in trace_path)
                tensor_loop(path,d)
    for d in (4,5,8):
        tensor_loop((0,1,2,3,2,1),d)


def compression():
    # Bernstein spectral filters with more than one selected interval.
    for n in range(8,57,2):
        band = [j for j in range(n+1) if 7*n <= 24*j <= 9*n or 19*n <= 24*j]
        p = [0]*(n+1)
        for j in band:
            for h in range(n+1-j):
                p[j+h] += comb(n,j)*comb(n-j,h)*(-1)**h
        assert sum(map(abs,p)) <= 3**n
        assert all(p[l] == 0 for l in range(min(band)))
        for x in (Q(0),Q(1,30),Q(1,6),Q(1,3),Q(1,2),Q(2,3),Q(5,6),Q(1)):
            val = sum(c*x**l for l,c in enumerate(p))
            assert val == sum(comb(n,j)*x**j*(1-x)**(n-j) for j in band)
            assert 0 <= val <= min(1,2**n*x**min(band))
            counts['bernstein'] += 1
    # Two laterally separated windows. Each observation uses two time bands.
    # Slice a nonproduct weight in y and represent x by products in time.
    for seed in range(4):
        xx = list(product(range(2),repeat=2))
        yy = list(product(range(3),repeat=2))
        def hl(l,u,i):
            return (l*(u+1)+(i+seed)%2+u+2)
        def hr(l,v,j):
            return ((l+1)*v+(j+1)%2+seed*l+1)
        def raw(x,y):
            return sum(hl(l,x[0],y[0])*hr(l,x[1],y[1]) for l in range(2))
        cells = {}
        fibers, mass = {}, {}
        for y in yy:
            mass[y] = sum(raw(x,y) for x in xx)
            h = tuple(Q(raw(x,y),mass[y]) for x in xx)
            cells.setdefault(h,y)
            fibers[y] = cells[h]
        assert len(cells) <= 4
        for bits in product((-1,1),repeat=len(yy)):
            w = dict(zip(yy,bits))
            totals = Counter()
            for y in yy:
                totals[fibers[y]] += mass[y] * w[y]
            for x in xx:
                direct = sum(w[y]*raw(x,y) for y in yy)
                lifted = sum(Q(m*hl(l,x[0],y[0])*hr(l,x[1],y[1]),mass[y])
                             for y,m in totals.items() for l in range(2))
                assert direct == lifted
                counts['joint_slices'] += 1
    for y in map(lambda a: Q(a,40),range(41)):
        for x in map(lambda a: Q(a,40),range(-40,41)):
            b = x*x-y*y+2*y
            assert b >= 0
            if y == 1 or x in (1,-1):
                assert b >= 1
            counts['barrier'] += 1
    # A physical shift of a factor lies between two positive transfer gaps.
    # Two different gaps give independent matrices in each translated interval.
    v = (1,2)
    for steps in range(6,17):
        K = [heat(v,Q(1,2),q) for q in range(steps+1)]
        a = [tuple(K[q][i][0]*K[steps-q][0][j] for i,j in product(range(2),repeat=2))
             for q in range(steps+1)]
        for i,j in product(range(1,steps-1),repeat=2):
            if i >= j:
                continue
            for l in range(1-i,steps-j):
                x,y = a[i+l],a[j+l]
                det = dot(x,x)*dot(y,y)-dot(x,y)**2
                assert det > 0
                assert det == sum((x[k]*y[h]-x[h]*y[k])**2
                                  for h in range(4) for k in range(h))
                counts['gram_shifts'] += 1


def circumference():
    # The real and the coefficient of omega in the basis (1, omega).
    root = ((1,0),(0,1),(-1,-1))
    v = (1,2,3)
    K = [heat(v,Q(2,3),j) for j in range(9)]
    for x,z in product(range(3),repeat=2):
        pu = [K[1][x][u]*K[1][u][z] for u in range(3)]
        assert sum(pu) == K[2][x][z]
        for j in range(1,8):
            pv = [K[1][x][b]*K[j][b][z] for b in range(3)]
            for seed,coord in product(range(6),range(2)):
                def wf(u,b):
                    return Q((u*3+u*b+2*b+seed)%7-3,3)
                def ch(u,b):
                    return root[(u-b)%3][coord]
                original = sum(pu[u]*pv[b]*wf(u,b)*ch(u,b)
                               for u,b in product(range(3),repeat=2))
                together = Q(0)
                separate = Q(0)
                for b in range(3):
                    cond = [w/sum(pu) for w in pu]
                    together += pv[b]*sum(pu)*sum(cond[u]*ch(u,b)*wf(u,b) for u in range(3))
                    separate += (pv[b]*sum(pu)*sum(cond[u]*ch(u,b) for u in range(3))
                                 * sum(cond[u]*wf(u,b) for u in range(3)))
                assert original == together
                counts['joint_bridge'] += 1
                counts['separate_wrong'] += int(original != separate)


def reflection():
    # The reflection on each copy has an inner parity and reverses the colour.
    # Test all assignments and all finite leading cutoffs in each example.
    for n in range(1,8):
        for parity in product((-1,1),repeat=n):
            for k in range(1,n+1):
                even = parity[:k].count(1)
                odd = k-even
                tr = 0
                for c,i in product(range(3),range(k)):
                    s = parity[i]
                    tr += s*int((-c)%3 == c)
                    assert (-((-c+1)%3))%3 == (c-1)%3
                    assert (-c)%3 == (2*c)%3 and s*s == 1
                    counts['reflected_basis'] += 1
                assert 3*k+tr == 2*(2*even+odd)
                assert 3*k-tr == 2*(even+2*odd)
                assert 3*k > abs(tr)
                counts['parity_blocks'] += 1


def nested():
    for k in range(4,41):
        for w in range(k+1,2*k):
            for d in range(1,(2*k-w+1)//2):
                n = 1+(w-k)//d
                assert w < k+n*d <= w+d
                for l in range(1,n+1):
                    j=n-l+1
                    assert (k+l*d)+d < 2*k
                    assert n-l == j-1 and n-(l-1) == j
                    counts['nested_windows'] += 1
    for exponent in range(16,65,4):
        # Use log base two, with powers of sixteen, so all quantities are exact.
        prev = 2**exponent
        assert exponent <= 2**(exponent//4)
        for k in range(1,12):
            b2 = Q(k,prev)*2**(exponent//2)
            assert b2*exponent**2 <= k*k
            counts['nested_costs'] += 1


def audit_lean():
    lean = Path.home()/'.elan/toolchains/leanprover--lean4---v4.32.0/bin/lean'
    files = sorted((ROOT/'VerifiedCore/.lake/packages').glob('*/.lake/build/lib/lean'))
    assert lean.is_file() and any((p/'Mathlib').is_dir() for p in files)
    version = subprocess.check_output([lean, '--version'],text=True)
    assert '4.32.0' in version, version
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(str(p) for p in files))
    source = HERE/'Audit.lean'
    names = re.findall(r'^theorem (\w+) ',source.read_text(),re.M)
    assert len(names) == 53 and len(set(names)) == len(names)
    run = subprocess.run([lean,'-DwarningAsError=true',source],cwd=HERE,env=env,
                         stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    assert run.returncode == 0, run.stdout
    found = {}
    for line in run.stdout.splitlines():
        match = re.fullmatch(r"'TGL\.(\w+)' depends on axioms: \[(.*?)\]",line)
        assert match and match[1] not in found,line
        axioms = set(match[2].split(', ')) if match[2] else set()
        assert axioms <= {'propext','Classical.choice','Quot.sound'},line
        found[match[1]]=axioms
    assert set(names) == set(found)
    counts['lean'] = len(found)


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    ap = argparse.ArgumentParser()
    ap.add_argument('--lean',action='store_true')
    opts = ap.parse_args()
    replicas()
    widths()
    check_bridge()
    information()
    algebra()
    tensor()
    compression()
    circumference()
    reflection()
    nested()
    if opts.lean:
        audit_lean()
    print('TGL exact checks passed')
    for tag,count in counts.items():
        print(f'{tag:24} {count:>6}')


if __name__ == '__main__':
    main()
