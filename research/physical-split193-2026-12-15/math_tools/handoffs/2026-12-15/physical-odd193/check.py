"""Deterministic finite tests for DO. No production sampling or output files."""
import argparse
from collections import Counter
from fractions import Fraction as F
import importlib.util
from itertools import combinations, product
from math import pi
import os
from pathlib import Path
import re
import subprocess

for env_name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[env_name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("dpl", HERE.parent/"physical-pulse186/check.py")
dpl = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(dpl)
close, le = dpl.close, dpl.le


def text_check():
    s = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{DO(\d+\w*)\}", s)
    expected = [str(i)+suffix for i in range(1,42)
                for suffix in ({5:("", "a"),39:("", "a", "b", "c","d")}.get(i, ("",)))]
    assert tags == expected, tags
    assert not re.search(r"[\x00-\x09\x0b-\x1f]|(?<!\\)\\$", s, re.M)
    for op, cl in [(r"\(", r"\)"), (r"\[", r"\]")]:
        assert s.count(op) == s.count(cl)
        for block in re.findall(re.escape(op)+"(.*?)"+re.escape(cl), s, re.S):
            assert block.count("{") == block.count("}"), block
            assert block.count(r"\begin{") == block.count(r"\end{"), block
    for env in set(re.findall(r"\\begin\{(\w+)\}", s)):
        assert s.count(r"\begin{"+env+"}") == s.count(r"\end{"+env+"}"), env
    links = re.findall(r"\]\(([^ #)]+)\)", s)
    for link in links:
        assert (HERE/link).is_file(), link
    assert s.count("~~~") % 2 == 0
    print(f"Text        {len(tags)} DO labels, {len(links)} relative links")


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    version = (core/"lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    cache = sorted((core/".lake/packages").glob("*/.lake/build/lib/lean"))
    assert cache
    f = HERE/"Audit.lean"
    source = f.read_text()
    assert not re.search(r"\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b", source)
    names = re.findall(r"^theorem (\w+)", source, re.M)
    assert len(names) == len(set(names)) == 73
    assert names == re.findall(r"^#print axioms (\w+)", source, re.M)
    result = subprocess.run(["elan", "run", version, "lean", "-j1",
                             "-DwarningAsError=true", str(f)], cwd=HERE,
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    rows = re.findall(r"'Odd193\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    rows += [(n, "") for n in re.findall(
        r"'Odd193\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(n for n, _ in rows) == sorted(names), result.stdout
    for n, used in rows:
        assert not used or set(used.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, n
    print(f"Lean        {len(names)} finite theorems, 4.32.0, one thread, standard axioms only")


def planar_geometry():
    def disk(a, b, slope):
        return {(t, x) for t in range(-a, a) for x in range(-b-a-1, b+a+1)
                if abs((2*x+1)+slope*(2*t+1)) <= 2*b}

    def boundary(cells):
        runs = Counter()
        for i, j in cells:
            runs.update(((i,j,0), (i,j+1,0), (i,j,1), (i+1,j,1)))
        edges = [a for a in runs if runs[a] == 1]
        vert = Counter()
        for i, j, k in edges:
            vert[i,j] += 1
            vert[i+(k == 0),j+(k == 1)] += 1
        assert set(vert.values()) == {2}
        return set(vert), edges

    ncell = 0
    nrings = 0
    for slope, a, b, w in product((-1, 0, 1), (8, 12), (13, 17), (2, 3, 4)):
        outer = disk(a+w, b+w, slope)
        inner = disk(a-w, b-w, slope)
        assert inner < outer
        o, eout = boundary(outer)
        i, ein = boundary(inner)
        v, e = boundary(outer-inner)
        assert set(e) == set(eout+ein) and o.isdisjoint(i)
        assert v == o | i
        assert min(max(abs(x-x1), abs(y-y1)) for x,y in i for x1,y1 in o) >= w
        for t, x in outer-inner:
            u, v = abs(t+.5), abs(x+.5+slope*(t+.5))
            assert abs(u-a) <= w or abs(v-b) <= w
        ncell += len(outer-inner)
        nrings += 1

    # Piecewise exact verification of the two sets of wide strips on a
    # synthetic large grid. Coordinates here are the linear coordinates u,v.
    layouts = 0
    for m, p in ((1, 1), (2, 1), (3, 2), (5, 4)):
        rows = [600 + 200*j for j in range(m)]
        cols = [800 + 220*j for j in range(p)]
        us = {0} | {r+d for r in rows for d in range(-20, 21)}
        vs = {0} | {r+d for r in cols for d in range(-35, 36)}
        for u, v in product(us, vs):
            H = [j for j,r in enumerate(rows) if abs(u-r) <= 12 and v <= cols[-1]+12]
            V = [l for l,s in enumerate(cols) if abs(v-s) <= 12 and u <= rows[-1]+12]
            public = bool(H and any(abs(v-s) <= 25 for s in cols))
            assert len(H) <= 1 and len(V) <= 1
            assert not H or not V or public
            for j, l in product(range(m), range(p)):
                r, s = rows[j], cols[l]
                if max(u-r, v-s) in range(-2,3):
                    assert j in H or l in V or public
                if max(u-rows[-1]-8, v-cols[-1]-8) in range(-2,3):
                    assert (m-1) in H or (p-1) in V or public
                    assert max(u-r,v-s) >= 6
                layouts += 1
    print(f"DO3/28      {nrings} digital annuli, {ncell} cells, {layouts} grid checks")


def indices(x):
    while x:
        b = x & -x
        yield b.bit_length()-1
        x ^= b


def bits(items):
    ans = 0
    for j in items:
        ans |= 1 << j
    return ans


def apply(x, cols):
    z = 0
    for j in indices(x):
        z ^= cols[j]
    return z


def basis(cols):
    out = {}
    for j, v in enumerate(cols):
        witness = 1 << j
        while v:
            q = v.bit_length()-1
            if q not in out:
                out[q] = v, witness
                break
            a, b = out[q]
            v ^= a
            witness ^= b
    return out


def solve(x, pivots):
    y = 0
    while x:
        q = x.bit_length()-1
        if q not in pivots:
            return None
        v, w = pivots[q]
        x ^= v
        y ^= w
    return y


def components(mask, adj):
    while mask:
        visited = 0
        frontier = mask & -mask
        while frontier:
            visited |= frontier
            nxt = 0
            for j in indices(frontier):
                nxt |= adj[j]
            frontier = nxt & mask & ~visited
        yield visited
        mask ^= visited


def cylinder(n, width):
    # X = [0,width] x (Z/n)^3. Digit 0 is radial, 1 is the perimeter.
    cells = []
    for k in range(5):
        part = []
        for dirs in combinations(range(4), k):
            verts = product(range(width+int(0 not in dirs)), *[range(n)]*3)
            part.extend((v, dirs) for v in verts)
        cells.append(part)
    maps = []
    for k in range(4):
        idx = {c:j for j,c in enumerate(cells[k])}
        cols = [0]*len(idx)
        for j, (v, dirs) in enumerate(cells[k+1]):
            for d in dirs:
                step = list(v)
                step[d] += 1
                if d:
                    step[d] %= n
                shorter = tuple(i for i in dirs if i != d)
                for w in (v, tuple(step)):
                    cols[idx[w,shorter]] ^= 1 << j
        maps.append(cols)
    return cells, maps


def test_cylinder():
    n, width = 3, 8
    cells, maps = cylinder(n, width)
    E, P = cells[1:3]
    rank = [0]+[len(basis(d)) for d in maps]+[0]
    betti = [len(c)-a-b for c,a,b in zip(cells,rank,rank[1:])]
    assert betti == [1,3,3,1,0], betti
    for a,b in zip(maps, maps[1:]):
        assert all(apply(x,b) == 0 for x in a)
    dv, de, df = maps[:3]

    def wall(c, r):
        return bits(j for j,(v,dirs) in enumerate(c) if v[0] == r and 0 not in dirs)

    wall_in, wall_out = (wall(E, r) for r in (0, width))
    near_in = bits(j for j,(v,dirs) in enumerate(P) if v[0] <= 1)
    near_out = bits(j for j,(v,dirs) in enumerate(P) if v[0] >= width-2)
    restricted = basis([c if not (wall_out>>j)&1 else 0 for j,c in enumerate(de)])
    middle = basis([c if not ((wall_in|wall_out)>>j)&1 else 0 for j,c in enumerate(de)])
    base = basis(de)

    cubes = [0]*len(cells[3])
    for j,c in enumerate(df):
        for k in indices(c):
            cubes[k] |= 1 << j
    adj = [0]*len(P)
    for mask in de+cubes:
        for j in indices(mask):
            adj[j] |= mask
    seams, loops = [], []
    for d in range(1,4):
        seams.append(bits(j for j,(v,dirs) in enumerate(E)
                          if dirs==(d,) and v[d]==0))
        loops.append(bits(j for j,(v,dirs) in enumerate(E)
                          if dirs==(d,) and sum(v)==v[d]))
    for s in seams:
        assert apply(s, de) == 0
        assert solve(apply(s & wall_in, de), middle) is None  # DO12 obstruction

    def periods(z):
        return sum((((z & mask).bit_count() % 2) << j) for j, mask in enumerate(loops))

    def cut(mask):
        selected = 0
        for c in components(mask, adj):
            assert not (c & near_in and c & near_out)
            if c & near_in:
                selected |= c
        return selected

    def corrected(z, mask=None):
        curl = apply(z,de)
        if mask is None:
            mask = curl
        assert not (curl & ~mask)
        j = cut(mask)
        lift = solve(curl & j, restricted)
        assert lift is not None and not lift & wall_out
        assert not (apply(z ^ lift,de) & wall(P,0))
        return periods(z ^ lift)

    # Nonexact sheet plus another nonexact sheet may be exact together.
    sheets = [bits(j for j,(v,dirs) in enumerate(P)
                   if dirs==(1,2) and v[1]==x and v[2]==0) for x in (0,1)]
    assert all(apply(z,df)==0 and solve(z,base) is None for z in sheets)
    assert solve(sheets[0]^sheets[1],base) is not None

    in_edges = list(indices(wall_in))
    out_edges = list(indices(wall_out))
    raw_wrong = 0
    tests = 0
    for group in range(8):
        flat = apply(group,seams)
        assert periods(flat) == group
        for k in range(64):
            a = 1 << in_edges[(k*13+group)%len(in_edges)]
            b = 1 << out_edges[(k*17+group)%len(out_edges)]
            c = 1 << in_edges[(k*23+group+1)%len(in_edges)]
            s = flat ^ a ^ b ^ dv[(17*k+group)%len(dv)]
            t = flat ^ c ^ dv[(7*k+group)%len(dv)]
            cs, ct = apply(s,de), apply(t,de)
            assert corrected(s) == corrected(t) == group
            raw_wrong += int(periods(s) != group)
            mask = cs | ct
            assert corrected(s,mask) == corrected(t,mask) == group
            selected = cut(mask)
            # Solve both walls by moving all fixed edges to the RHS.
            prescribed = (s ^ t) & wall_in
            target = (cs ^ ct) & selected
            omega = solve(target ^ apply(prescribed,de), middle)
            assert omega is not None
            omega ^= prescribed
            assert (omega & wall_in)==prescribed and not omega & wall_out
            s1, t1 = s ^ omega, t ^ omega
            assert (s1 ^ t1)==(s ^ t) and s1 ^ omega == s and t1 ^ omega == t
            ds1, dt1 = apply(s1,de), apply(t1,de)
            assert ds1 == ((cs & ~selected) | (ct & selected))
            assert dt1 == ((ct & ~selected) | (cs & selected))
            assert (ds1 | dt1) == mask
            assert ds1.bit_count()+dt1.bit_count() == cs.bit_count()+ct.bit_count()
            assert corrected(s1) == corrected(t1) == group
            tests += 1
    assert raw_wrong > 0
    print(f"DO6–12      Betti {betti}, {tests} two-wall switches, {raw_wrong} raw-loop errors")


def minimizer():
    # Periodic 2x2x2 complex: remove the radial flanks from the product.
    c, d = cylinder(2, 1)
    def section(k):
        return [j for j,(v,dirs) in enumerate(c[k]) if v[0]==0 and 0 not in dirs]
    vertices, edges, faces, cubes = map(section, range(4))

    def submap(cols, lower, upper):
        return [bits(k for k,j in enumerate(upper) if (cols[i]>>j)&1) for i in lower]

    de = submap(d[1],edges,faces)
    df = submap(d[2],faces,cubes)
    im = list(x[0] for x in basis(de).values())
    assert len(im)==14
    curl = [0]
    for z in im:
        curl += [a^z for a in curl]
    adj = [0]*len(faces)
    for k in range(len(cubes)):
        mask = bits(i for i,key in enumerate(df) if key>>k & 1)
        for i in indices(mask):
            adj[i] |= mask
    for x in de:
        for i in indices(x):
            adj[i] |= x
    checks = 0
    for a in (1, 0x123456, 0x555555, 0x654321, 0xE3AF09):
        optimum = min((a^d for d in curl),key=lambda z:(z.bit_count(),z))
        for k in range(0,len(curl),7):
            s, t = a^curl[k], a^curl[(k*3001+23)%len(curl)]
            extra = (k*10007) % (1<<len(faces))
            all_active = optimum | s | t | extra
            mask = 0
            for z in components(all_active,adj):
                if z.bit_count() >= 4:
                    mask |= z
                else:
                    assert solve(z & (optimum^s),basis(de)) is not None
            assert (optimum & mask).bit_count() <= (s & mask).bit_count()
            if mask:
                assert any(4*(part & z).bit_count()>=z.bit_count()
                           for part in (s,t,extra) for z in components(mask,adj))
            checks += 1
    assert 2**4 * (2*2048**2)**4 * 12 < 2**400
    print(f"DO10–11     {len(curl)} exact curvatures, {checks} minimum-weight comparisons")



def quaternion_check():
    def gp(a, b):
        s,x,y,z = a
        p,u,v,w = b
        return (s*p-x*u-y*v-z*w,s*u+x*p+y*w-z*v,
                s*v-x*w+y*p+z*u,s*w+x*v-y*u+z*p)

    def inv(a):
        return (a[0],-a[1],-a[2],-a[3])

    def unit(axis, t):
        m = 1 + t*t
        return ((1-t*t)/m,)+tuple((2*t/m if j==axis else 0) for j in range(3))

    def trace(q):
        return gp(gp(q[0],q[1]),gp(inv(q[2]),inv(q[3])))[0]

    tests = 0
    noncommute = 0
    for k in range(32):
        x = [unit((i+k)%3,F(i+1,9+(k+i)%8)) for i in range(4)]
        y = [gp(a,unit((i+2*k)%3,F((-1)**i,2**(12+k%4)))) for i,a in enumerate(x)]
        eps2 = max(sum((s-t)**2 for s,t in zip(a,b)) for a,b in zip(x,y))
        assert trace(x)!=0
        noncommute += int(gp(x[0],x[1]) != gp(x[1],x[0]))
        for flip in (1,-1):
            costs = []
            for mask in range(16):
                a = [y[i] if mask>>i & 1 else x[i] for i in range(4)]
                b = [x[i] if mask>>i & 1 else y[i] for i in range(4)]
                costs.append(flip*(trace(a)+trace(b)))
            assert max(costs)-min(costs) <= 12*eps2
            assert costs==costs[::-1]
            tests += 16
    assert noncommute == 32
    print(f"DO9         {tests} exact rational quaternion partial exchanges")


def normalize(a, axis=-1):
    return a/a.sum(axis=axis,keepdims=True)


def odd(a, g, axis):
    return (a-np.take(a,np.arange(8)^g,axis=axis))/2


def tables():
    rng = np.random.default_rng(19321)
    count = 0
    H = np.array([[(-1)**((i&j).bit_count()) for j in range(8)] for i in range(8)])
    close("Hadamard", H@H.T, 8*np.eye(8))
    for g in (2,4,6):
        flip = np.arange(8)^g
        oddchars = H[H[:,g]<0]
        for z in range(19):
            # General positive conditional laws on two neutral labels,
            # eight hidden states on each end, nonuniform outer priors.
            m,n = 2+z%3,3+z%5
            k = rng.exponential(size=(m,8,n,8))+.025
            k += k[:,flip][:,:,:,flip]
            k = normalize(k,(2,3))
            km = odd(k,g,3)
            close("biodd",odd(km,g,1),km)
            u = abs(km).sum(axis=3)
            U = u.mean(axis=1)
            le(U.sum(axis=1),1.)
            prior = normalize(rng.exponential(size=(m,8)))
            w = k*prior[:,:,None,None]
            four = odd(odd(w,g,1),g,3)
            target = (prior+prior[:,flip])[:,:,None,None]*km/2
            close("projected",four,target)
            mass = abs(four).sum(axis=(1,3))
            close("real odd mass",mass,(u*prior[:,:,None]).sum(axis=1))
            q = w.sum(axis=(1,3))
            gamma = (u/k.sum(axis=3)).max(axis=1)
            le(mass,q*gamma)
            # All sixteen genuine hidden moments, with inversion.
            coeff = np.einsum("ur,xryt,vt->xuyv",oddchars,w,oddchars)
            back = np.einsum("ur,xuyv,vt->xryt",oddchars,coeff,oddchars)/64
            close("signed moments",four,back)
            le(mass,abs(coeff).sum(axis=(1,3)))
            # Density after the small conditional perturbation is not
            # replaced by its unperturbed denominator.
            pert = normalize(w+.003*rng.random(w.shape),axis=(1,2,3))
            excess = abs(odd(odd(pert,g,1),g,3)).sum((1,3))-gamma*pert.sum((1,3))
            le(np.maximum(excess,0.).sum(),2*abs(w-pert).sum())

            # Layer integral for the common signed threshold test, in two
            # orders. Test with genuinely different row caps.
            Q = normalize(rng.exponential(size=(7,m*8)))
            Qodd = odd(Q.reshape(7,m,8),g,2).reshape(7,m*8)
            M = km.reshape(m*8,n*8)
            overlap = np.zeros((m*8,m*8))
            A = np.zeros(7)
            for col in M.T:
                overlap += (np.outer(np.sign(col),np.sign(col)) *
                            np.minimum.outer(abs(col),abs(col)))
                order = np.argsort(abs(col))
                levels = abs(col[order])
                sizes = np.diff(np.r_[0.,levels])
                marked = Q[:,order]*np.sign(col[order])
                tail = marked[:,::-1].cumsum(axis=1)[:,::-1]
                A += (tail**2)@sizes
            close("common threshold",A,np.diag(Qodd@overlap@Qodd.T))
            le(abs(overlap),1.)
            for L in (.0001,.001,.01,.1,1.):
                nu = normalize(rng.random((7,n))+.1)
                low = np.clip(M[None,:,:],-L*np.repeat(nu,8,axis=1)[:,None,:],
                              L*np.repeat(nu,8,axis=1)[:,None,:])
                paid = abs(np.einsum("ij,ijk->ik",Q,low)).sum(axis=1)
                le(paid,np.sqrt(8*L*A))
                large = U[None,:,:]>L*nu[:,None,:]/8
                high = np.einsum("ixr,xry,ixy->i",Q.reshape(7,m,8),u,large)
                le(abs(Q@M).sum(axis=1),np.sqrt(8*L*A)+high)
                le((large*nu[:,None,:]).sum(axis=2),8/L)
                count += 7
    print(f"DO15–23     {count} nonuniform row caps, signed projections and 16-mode inversions")


def hidden_likelihood():
    cases = 0
    rng = np.random.default_rng(15193)
    for b in (1,2,4,8):
        for m,n in product((3,8,11),(4,9)):
            for shift in range(17):
                prior = normalize(rng.random(b)**(1+shift%7)+1.e-12)
                a = normalize(rng.random((b,m))**3+.002)
                c = normalize(rng.random((b,n))**4+.001)
                p = (a.T * prior) @ c
                py = p.sum(axis=0)
                forecasts = [normalize(rng.random((m,n))), normalize(p)]
                for q in forecasts:
                    likelihood = q/py
                    le((likelihood*p).sum(),b)
                    for threshold in (.25, .5, 1., 2., 8., 16., 128.):
                        le(p[likelihood>threshold].sum(),b/threshold)
                        cases += 1
        # Exact matching hidden bits; omitting the alphabet factor
        # already fails at two states.
        score = sum(F(1,b)*b for _ in range(b))
        assert score == b
        if b>1:
            assert score>1
    print(f"DO29        {cases} positive likelihood tails, sharp hidden-alphabet example")


def rank_and_grid():
    rng = np.random.default_rng(19336)
    tests = 0
    for n,m in product((4, 7, 13), (3, 9, 17)):
        for k in range(22):
            p = normalize(rng.exponential(size=(m,n))**(k%7+1)+1.e-6, axis=(0,1))
            signed = p*rng.uniform(-1.,1.,p.shape)
            base = np.outer(p.sum(axis=1),p.sum(axis=0))
            h = (signed**2/base).sum()
            a,d,b = np.linalg.svd(signed,full_matrices=False)
            for r in (0,1,2):
                model = (a[:,:r]*d[:r])@b[:r]
                e = abs(model-signed).sum()
                for L in (1.,1.8,3.,7.,10.,20.,100.):
                    mask = p>=L*base
                    mass = abs(signed[mask]).sum()
                    le(mass,e+r/L)
                    le(L*mass**2,h)
                    tests += 1
    # CP27 functional, evaluated for arbitrary positive three-dimensional
    # arrays, no independence assumed in the tested law. Each a,b is a
    # pair of binary wall readings. Last axis is the neutral interior.
    cube = 0
    for _ in range(150):
        p = normalize(rng.exponential(size=(2,2,2,2,3))**3+.001,axis=None)
        def marginal(indices):
            return p.sum(axis=tuple(i for i in range(5) if i not in indices),keepdims=True)
        py = marginal([4])
        a = marginal([0,1])
        b = marginal([2,3])
        ab = marginal([0,1,2,3])
        ay = marginal([0,1,4])
        by = marginal([2,3,4])
        J0, J1 = np.log(ab/a/b),np.log(p*py/ay/by)
        h = np.log(p/ab/py)
        ra,rb = np.log(ay/a/py),np.log(by/b/py)
        close("grid identity",J0+h-ra-rb,J1)
        f = (J0+h+ra+rb+2*np.log(a/marginal([0])/marginal([1]))
             +2*np.log(b/marginal([2])/marginal([3])))
        sh = sum(np.log(marginal([j,l,4])/marginal([j,l])/py)
                 for j,l in product((0,1),(2,3)))
        le((p*np.exp((sh-f)/4)).sum(),1.)
        cube += 1
    print(f"DO31–36     {tests} signed rank and trace inequalities, {cube} full grid laws")


def paths():
    rng = np.random.default_rng(19339)
    laws = 0
    wrong = 0
    for g in (2,4,6):
        flip = np.arange(8)^g
        roots = [j for j in range(8) if j < (j^g)]
        for m in (1,2,3,5):
            steps = []
            for i in range(m):
                p = rng.exponential(size=(2,8,2,8))
                p = normalize(p+p[:,flip][:,:,:,flip],(2,3))
                steps.append(p)
            prior = normalize(rng.random(8))
            for word in product((0,1), repeat=m+1):
                kernels = [t[word[i],:,word[i+1],:] for i,t in enumerate(steps)]
                full = np.eye(8)
                naive = np.eye(8)
                for k in kernels:
                    full = full @ k
                    naive = naive @ normalize(k)
                d = []
                h = np.ones(8)
                for k in reversed(kernels):
                    r = k*h
                    d.append(normalize(r))
                    h = r.sum(axis=1)
                post = normalize(prior*h)
                smoothed = np.diag(post)
                gamma = 1.
                for k in reversed(d):
                    close("conditional equivariance",k,k[flip][:,flip])
                    gamma *= abs(k-k[flip]).sum(axis=1).max()/2
                    smoothed = smoothed @ k
                true = normalize(np.diag(prior)@full,(0,1))
                close("neutral backward weight",smoothed,true)
                le(abs(odd(odd(true,g,0),g,1)).sum(),gamma)
                if np.max(abs(normalize(full)-naive)) > 1.e-5:
                    wrong += 1
                # Give the two residual bits per shell. Retention of a
                # whole word dominates the product of the signed biases.
                if m <= 3 and word[0] == 0:
                    for cosets in product(roots,repeat=m+1):
                        rho = prior[[cosets[0],cosets[0]^g]]
                        w = np.diag(rho)
                        bias = 1.
                        best = 1.
                        for i,k in enumerate(kernels):
                            r,t = cosets[i:i+2]
                            block = k[[r,r^g]][:,[t,t^g]]
                            x,y = block[0]
                            close("increment",block,[[x,y],[y,x]])
                            w = w@block
                            bias *= (x-y)/(x+y)
                            best *= max(x,y)/(x+y)
                        w /= w.sum()
                        close("bias product", w[0,0]+w[1,1]-w[0,1]-w[1,0],bias)
                        le(abs(bias),best)
                laws += 1
    assert wrong > 50
    print(f"DO37–40     {laws} conditioned paths, {wrong} naive unweighted failures")


def transverse_modes():
    """Encoded a,y,z use the low bit for a. True hidden priors are skew."""
    rng = np.random.default_rng(19305)
    flip = lambda l: np.arange(8)^(2*l)
    chars = np.array([[(-1)**((i&j).bit_count()) for i in range(4)] for j in range(4)])
    full = np.array([[(-1)**((i&j).bit_count()) for i in range(8)] for j in range(8)])
    def charged(b, lam, sign):
        p = np.array([[(1+b*sign[x%2,y%2]*chars[lam,(x^y)//2])/8
                       for y in range(8)] for x in range(8)])
        assert p.min()>0
        return p
    def fourier(p, lam):
        return np.array([[(p[c,d::2]@chars[lam]) for d in range(2)] for c in range(2)])
    positives = 0
    modal = 0
    stops = 0
    for g in (1,2,3):
        odd_lam = [k for k in range(4) if chars[k,g]<0]
        plus = np.ones((2,2))
        pattern = np.array([[1,-1],[1,-1]])
        first = charged(.999,odd_lam[0],plus)
        second = charged(.999,odd_lam[1],plus)
        third = charged(.999,odd_lam[0],pattern)
        close("fake local signal",abs(first-first[flip(g)]).sum(axis=1)/2,.999)
        close("incompatible charges",second@first,np.ones((8,8))/8)
        close("cancellation",fourier(third,odd_lam[0])@fourier(first,odd_lam[0]),
              np.zeros((2,2)))
        for length in (1,2,3,5,9):
            for h in range(12):
                steps = []
                for _ in range(length):
                    p = rng.exponential(size=(8,8))+.01
                    p = normalize(sum(p[flip(l)][:,flip(l)] for l in range(4)))
                    if h % 3 == 0:
                        sign = rng.choice((-1.,1.),size=(2,2))
                        p = .9*charged(.96,odd_lam[0],sign)+.1*p
                    steps.append(p)
                total = np.eye(8)
                for p in steps:
                    total = p @ total
                prior = normalize(rng.random(8)**4+.001)
                q = prior[:,None]*total
                p = odd(odd(q,2*g,0),2*g,1)
                avg = sum(p[flip(l)][:,flip(l)] for l in range(4))/4
                close("simultaneous average",abs(p).sum(),abs(avg).sum())
                coef = full@q@full.T
                keep = np.array([[i//2==j//2 and i//2 in odd_lam for j in range(8)]
                                 for i in range(8)])
                assert keep.sum()==8
                close("eight matched moments",avg,full.T@(coef*keep)@full/64)
                le(abs(avg).sum(),abs(coef*keep).sum())
                positives += 1
                # Integrating both tangent bits leaves precisely two
                # conditional rows for a neutral interior.
                likelihood = normalize(rng.random((2,5)))
                cond = likelihood[np.arange(8)%2]
                external = normalize(rng.exponential(size=(8,11)))
                joint = (cond.T*prior)@external
                reduced = sum(np.outer(likelihood[a],prior[a::2]@external[a::2])
                              for a in range(2))
                close("two-term mixture",joint,reduced)
                assert np.linalg.matrix_rank(joint) <= 2
                for lam in odd_lam:
                    direct = np.eye(2)
                    norm_product = 1.
                    for p in steps:
                        b = fourier(p,lam)
                        direct = b@direct
                        norm_product *= abs(b).sum(axis=1).max()
                    close("same-charge product",direct,fourier(total,lam))
                    le(abs(direct).sum(axis=1).max(),norm_product)
                    for f in (0,1):
                        vals = [np.array([1.,(-1)**f])]
                        for d in steps:
                            vals.append(fourier(d,lam)@vals[-1])
                        labels = []
                        for v in vals:
                            sgn = np.where(v>=0,1,-1)
                            e = int(sgn[0]!=sgn[1])
                            labels.append(sgn[0]*full[2*lam+e])
                        # The outer value is chosen once from the neutral
                        # path. All intermediate signs are then predicted.
                        expectation = prior@abs(vals[-1][np.arange(8)%2])
                        for e in (0,1):
                            le(abs(coef[2*lam+e,2*lam+f]),expectation)
                        for eps in (.001,.025,.2,.75):
                            correct = 0.
                            for sign in (-1,1):
                                state = prior*((labels[-1]==sign) &
                                               (abs(vals[-1][np.arange(8)%2])>=eps))
                                for j in reversed(range(length)):
                                    passed = ((labels[j]==sign) &
                                              (abs(vals[j][np.arange(8)%2])>=eps))
                                    state = (state@steps[j])*passed
                                correct += state.sum()
                            le(expectation-eps,correct)
                            stops += 1
                        modal += 1
    print(f"DO5a/39a–c  {positives} averaged eight-mode tables, {modal} signed products, "
          f"{stops} enumerated path-sum stopping bounds")


def adaptive_routes():
    # X_i encodes a visible bit in its high bit and one concealed charge.
    # Six nested shells can be skipped, based only on visible records.
    rng = np.random.default_rng(19306)
    points = np.indices((2,)+(4,)*6).reshape(7,-1)
    t,x = points[0],points[1:]
    hidden,visible = x%2,x//2
    terminal = visible[-1]
    flip = np.arange(4)^1
    tested = entries = exact = positive = 0
    for trial in range(18):
        p = np.full(t.shape,.5)
        for i in range(6):
            r = rng.exponential(size=(4,4))+.02
            transition = normalize(r+r[flip][:,flip])
            p *= transition[x[i-1] if i else t,x[i]]
        if trial % 2:
            noise = rng.exponential(size=p.shape)
            inds = np.ravel_multi_index((1-t,*(x^1)), (2,)+(4,)*6)
            noise += noise[inds]
            p = .97*p+.03*noise/noise.sum()
        sigma = p*(.8+1.6*t)
        sigma /= sigma.sum()
        root_key = 8*t+2*x[0]+terminal
        start = np.bincount(root_key,sigma)
        price = 0.
        ordinary = {}
        for i in range(5):
            # The DO13 comparison keeps the complete external prefix.
            txp = sigma.reshape(-1,4,4**(5-i))
            plain = p.reshape(txp.shape).sum(axis=0)
            comparison = txp.sum(axis=2,keepdims=True)*normalize(plain)[None,:,:]
            price += abs(txp-comparison).sum()/2
            for j in range(i+1,6):
                key = terminal*16+4*x[i]+x[j]
                k = normalize(np.bincount(key,p,minlength=32).reshape(2,4,4))
                close("adaptive transverse symmetry", k[:,flip][:,:,flip], k)
                ordinary[i,j] = k
        if trial % 2:
            assert price > 0
        else:
            close("exact separator",price,0.)
            exact += 1
        for policy in range(8):
            # A path visits either all six records or a subsequence.
            # Aggregate all completions, since unvisited records are hidden.
            # Encode a skipped node by digit 0 and an observed X_i by
            # digit X_i+1. All completions must give the same model weight.
            node = np.zeros_like(t)
            key = t+2*(x[0]+1)
            acc = terminal.copy() if policy & 1 else np.zeros_like(t)
            score,bound = start[root_key],np.ones_like(p)
            for i in range(5):
                here = node==i
                acc[here] ^= visible[i,here]
                jump = 1 + (acc if policy & 2 else 0)
                if policy & 4:
                    jump = jump + (visible[i]^terminal)
                node[here] = np.broadcast_to(np.minimum(5,i+jump),t.shape)[here]
                for j in range(i+1,6):
                    use = here & (node==j)
                    if not use.any():
                        continue
                    k = ordinary[i,j][terminal[use],x[i,use]]
                    row = np.arange(len(k))
                    c = 2*visible[j,use]
                    a,b = k[row,c],k[row,c+1]
                    score[use] *= k[row,x[j,use]]
                    bound[use] *= abs(a-b)/(a+b)
                    key[use] += (x[j,use]+1)*2*5**j
            assert (node==5).all()
            _,first,idx = np.unique(key,return_index=True,return_inverse=True)
            actual = np.bincount(idx,sigma)
            model,norms = score[first],bound[first]
            labels = 1-2*(hidden[0,first]^hidden[-1,first])
            close("adaptive duplicate completions",score,model[idx])
            close("adaptive normalization",model.sum(),1.)
            tv = .5*abs(actual-model).sum()
            le(tv,2*price)
            le(abs(labels@model),norms@model)
            le(abs(labels@actual),norms@actual+4*price)
            tested += 1
            entries += len(model)
            positive += int(tv>1e-7)
    assert exact==9 and positive>=50
    peek = sum(a if a else b for a,b in product(range(2),repeat=2))
    assert F(peek,4)==F(3,4)>F(1,2)
    print(f"DO39d       {tested} adaptive policy tests, {entries} observed paths, "
          f"{positive} nonzero errors, lookahead 3/4 vs 1/2")


def character_masks():
    atoms = 0
    for k in (1,2,3):
        n = 1 << k
        H = np.array([[(-1)**((i&j).bit_count()) for i in range(n)] for j in range(n)])
        close("mask characters", H@H.T,n*np.eye(n))
        assert 2*n*n*F(1,2*n)**2 == F(1,2)
        for a,b,r in ((.9,.8,.6),(.3,.7,.9),(.95,.1,.05),(.5,0.,.5)):
            masks = np.array(list(product(range(n),repeat=4)))
            x = np.bitwise_xor.reduce(masks,axis=1)
            match = (x[:,None]==np.arange(n))
            K = (1-r)/n+r*match
            # Recover every normalized CP13 coefficient from the actual
            # five-letter neutral law. Only the all-pinned corner changes.
            law = K.reshape((n,)*5)/n**4
            for target in (0,1):
                R = 1-r+r*n*(target==0)
                point = (0,0,0,0,target)
                coeff = np.zeros(32)
                mask = np.array([[(s>>j)&1 for j in range(5)] for s in range(32)])
                for s,bits in enumerate(mask):
                    index = tuple(v if bit else slice(None) for v,bit in zip(point,bits))
                    coeff[s] = law[index].sum()*n**sum(bits)
                close("CP13 normalized coefficients",coeff[:-1],1.)
                close("CP14 corner",coeff[-1],R)
                close("CP14 alternating logarithm",
                      (-1.)**(5-mask.sum(axis=1))@np.log(coeff),np.log(R))
                v = np.linspace(-1,1,5)
                close("CP13 normalized generating function",
                      coeff@np.exp(mask@v),np.prod(1+np.exp(v))+(R-1)*np.exp(v.sum()))
                for j in range(5):
                    idx = np.flatnonzero(mask[:,j]==0)
                    odds = coeff[idx+(1<<j)]/coeff[idx]*np.exp(v[j])
                    close("CP16 calibrated switch",
                          (-1.)**(4-mask[idx].sum(axis=1))@(odds/(1+odds)),
                          1/(1+np.exp(-v[j])/R)-1/(1+np.exp(-v[j])))
            signed = r*b*match
            assert K.min() > 0
            for j in range(4):
                # Giving any proper triple of shares leaves uniform y.
                shape = (n,n,n,n,n)
                close("proper triple",K.reshape(shape).mean(axis=j),1/n)
                # Each resulting signed table is (rb/n) times a permutation.
                arm = signed.reshape(shape).swapaxes(j,3).reshape(-1,n,n)/n
                close("complement trace",(arm**2).sum(axis=(1,2))*n**2,n*r*r*b*b)
                if b:
                    assert np.all(np.linalg.matrix_rank(arm)==n)
            theta = np.array([1.,-1.])
            paired = ((K[:,None,:,None] +
                       signed[:,None,:,None]*theta[None,:,None,None]*theta[None,None,None,:])/2)
            assert paired.min()>0
            close("probability",paired.sum(axis=(2,3)),1.)
            for j in range(n):
                arm = (1+theta*a*H[j,x,None])/2
                plus = np.einsum("xi,xiyj->yj",arm,paired)/len(masks)
                minus = np.einsum("xi,xiyj->yj",arm[:,::-1],paired)/len(masks)
                close("direction TV",abs(plus-minus).sum()/2,a*b*r)
            # Independent copies of x at the two monitored windows.
            gram = a*a*(H.T@H)
            close("half-row norm",abs(gram).sum()/n**2,a*a)
            close("match probability",(K*match).sum()/len(masks),r+(1-r)/n)
            atoms += paired.size
    print(f"DO41        {atoms} positive masked-channel atoms, CP14–16 pins and b=0 counterexample")


def physical():
    dpl.controls()
    v1,v3 = 1/np.tanh(pi*np.array([1.,3.])/32)
    for q in (1,3):
        assert 0 < (4*v1*v3/(v1+v3)**2)**q < 1
    for u,v,p,q in product((.1,.2,.4),(.3,.8),(1,5),(2,7)):
        close("two thermal roots",(p*u+q*v)*(p*u**3+q*v**3)-(p*u*u+q*v*v)**2,
              p*q*u*v*(u-v)**2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean",action="store_true")
    args = parser.parse_args()
    text_check()
    planar_geometry()
    test_cylinder()
    minimizer()
    quaternion_check()
    tables()
    hidden_likelihood()
    rank_and_grid()
    paths()
    transverse_modes()
    adaptive_routes()
    character_masks()
    physical()
    if args.lean:
        lean()
    print("DO          all finite checks passed")


if __name__ == "__main__":
    main()

