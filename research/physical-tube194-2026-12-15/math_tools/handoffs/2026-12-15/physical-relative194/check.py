"""Finite independent checks for DR. No production draws, file writes, or network."""
import argparse
from collections import Counter
from fractions import Fraction as F
import importlib.util
from itertools import combinations, product
from math import exp, log
import os
from pathlib import Path
import re
import subprocess

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("odd", HERE.parent/"physical-odd193/check.py")
odd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(odd)
bits, indices, apply = odd.bits, odd.indices, odd.apply
basis, solve, components = odd.basis, odd.solve, odd.components
close, le = odd.close, odd.le


def documents():
    s = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{DR(\d+\w*)\}", s)
    expected = [str(i)+j for i in range(1,39)
                for j in {35:("", "a", "b", "c", "d"),
                          36:("", "a"), 37:("", "a", "b", "c", "d", "e")}.get(i,("",))]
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
    print(f"Text        {len(tags)} DR labels, {len(links)} local links")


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
    assert len(names) == len(set(names)) == 65
    assert names == re.findall(r"^#print axioms (\w+)", source, re.M)
    checked = subprocess.run(["elan", "run", version, "lean", "-j1",
                              "-DwarningAsError=true", str(f)], cwd=HERE,
                             env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))),
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if checked.returncode:
        print(checked.stdout)
        checked.check_returncode()
    rows = re.findall(r"'Relative194\.(\w+)' depends on axioms: \[([^\]]+)\]", checked.stdout)
    rows += [(n, "") for n in re.findall(
        r"'Relative194\.(\w+)' does not depend on any axioms", checked.stdout)]
    assert sorted(n for n, _ in rows) == sorted(names), checked.stdout
    for n, used in rows:
        assert not used or set(used.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, n
    print(f"Lean        {len(names)} finite theorems, 4.32.0, one thread, standard axioms only")


def rel_complex(width, height, n):
    # Quotient by the two t-faces. Coordinates: radial x, t, y, z.
    cells = []
    for k in range(5):
        part = []
        for ds in combinations(range(4), k):
            for v in product(range(width+int(0 not in ds)),
                             range(height+int(1 not in ds)), range(n), range(n)):
                if 1 in ds or v[1] not in (0, height):
                    part.append((v,ds))
        cells.append(part)
    cols = []
    for lower, upper in zip(cells, cells[1:]):
        idx = {c:j for j,c in enumerate(lower)}
        d = [0]*len(lower)
        for i,(v,ds) in enumerate(upper):
            for a in ds:
                z = list(v)
                z[a] += 1
                if a >= 2:
                    z[a] %= n
                short = tuple(b for b in ds if b != a)
                for p in (v,tuple(z)):
                    key = p,short
                    if key in idx:
                        d[idx[key]] ^= 1 << i
                    else:
                        assert 1 not in short and p[1] in (0,height)
        cols.append(d)
    return cells, cols


def relative():
    total = wrong = fillings = 0
    for width, height, n in ((7,3,3), (8,4,3), (8,3,4)):
        cells, maps = rel_complex(width,height,n)
        ranks = [0]+[len(basis(d)) for d in maps]+[0]
        betti = [len(c)-lo-hi for c,lo,hi in zip(cells,ranks,ranks[1:])]
        assert betti == [0,1,2,1,0], betti
        for a,b in zip(maps, maps[1:]):
            assert all(apply(x,b)==0 for x in a)
        dv, de, df = maps[:3]
        E, P = cells[1:3]

        def wall(c, r):
            return bits(i for i,(v,d) in enumerate(c) if v[0]==r and 0 not in d)

        left, right = wall(E,0), wall(E,width)
        outer = basis([x if not right>>i&1 else 0 for i,x in enumerate(de)])
        middle = basis([x if not (left|right)>>i&1 else 0 for i,x in enumerate(de)])
        seam = bits(i for i,(v,d) in enumerate(E) if d==(1,) and v[1]==1)
        path = bits(i for i,(v,d) in enumerate(E) if d==(1,) and v[0]==v[2]==v[3]==0)
        assert apply(seam,de)==0 and solve(seam,basis(dv)) is None
        assert solve(apply(seam & left,de), middle) is None
        # A strip spanning the whole transverse torus has no primitive
        # vanishing at both radial ends, even far from the two ends.
        half = bits(i for i,(v,d) in enumerate(E) if v[0] <= width//2)
        sheet = apply(half & seam,de)
        assert apply(sheet,df)==0 and solve(sheet,outer) is not None
        assert solve(sheet,middle) is None
        assert not sheet & (wall(P,0)|wall(P,width))
        for a in [2,3]:
            flux = bits(i for i,(v,d) in enumerate(P)
                        if d==(1,a) and v[1]==1 and v[a]==0)
            assert not apply(flux,df) and solve(flux,basis(de)) is None
        cubes = [0]*len(cells[3])
        for i,d in enumerate(df):
            for k in indices(d):
                cubes[k] |= 1 << i
        adj = [0]*len(P)
        for mask in de+cubes:
            for i in indices(mask):
                adj[i] |= mask
        w0,w1 = wall(P,0), wall(P,width)

        def choose(mask):
            j = 0
            for g in components(mask,adj):
                assert not (g&w0 and g&w1)
                if g&w0:
                    j |= g
            return j

        def phase(s, mask):
            f = apply(s,de)
            assert not f & ~mask
            z = solve(f & choose(mask),outer)
            assert z is not None and not z & right
            assert not apply(z^s,de)&w0
            return (path & (z^s)).bit_count() & 1

        a, b = list(indices(left)), list(indices(right))
        mid = [i for i,(v,d) in enumerate(E) if v[0]==width//2]
        for e in mid:
            for g in components(de[e],adj):
                assert solve(g,middle) is not None
                fillings += 1
        for h,k in product(range(2),range(96)):
            u = h*seam ^ (1<<a[k%len(a)]) ^ (1<<b[(3*k)%len(b)]) ^ dv[k]
            v = h*seam ^ (1<<a[(k+7)%len(a)]) ^ (1<<mid[k%len(mid)]) ^ dv[(2*k)%len(dv)]
            f,g = apply(u,de), apply(v,de)
            mask = f|g
            assert phase(u,f)==phase(v,g)==phase(u,mask)==phase(v,mask)==h
            wrong += int(((u&path).bit_count()&1) != h)
            j = choose(mask)
            pred = (u^v)&left
            w = solve(((f^g)&j)^apply(pred,de),middle)
            assert w is not None
            w ^= pred
            assert (w&left)==pred and not (w&right)
            p,q = u^w,v^w
            fp,fq = apply(p,de),apply(q,de)
            assert fp==(f&~j)|(g&j) and fq==(g&~j)|(f&j)
            assert fp|fq==mask and phase(p,fp)==phase(q,fq)==h
            assert (p^q)==(u^v) and p^w==u and q^w==v
            total += 1
    assert wrong
    print(f"Relative    Betti {betti}, {total} switches, {wrong} raw errors, {fillings} fillings")


def exact_wilson():
    # A one-step t strip with trivial horizontal walls: unfrozen edges
    # are t links +/-1 on a finite x,y grid. Include adjacent faces of
    # each elementary cube in the cluster graph. Stronger star cutoff.
    w,n = 6,3
    def at(x,y):
        return x*n+(y%n)
    left = bits(range(n))
    right = left << (n*w)
    pairs = []
    for x,y in product(range(w+1),range(n)):
        pairs.append((at(x,y),at(x,y+1)))
        if x<w:
            pairs.append((at(x,y),at(x+1,y)))
    stars = [bits(i for i,e in enumerate(pairs) if z in e) for z in range((w+1)*n)]
    cubes = []
    for x,y in product(range(w),range(n)):
        q = {at(x,y),at(x,y+1),at(x+1,y),at(x+1,y+1)}
        cubes.append(bits(i for i,e in enumerate(pairs) if set(e)<=q))
    adj = [0]*len(pairs)
    for mask in cubes+stars:
        for z in indices(mask):
            adj[z] |= mask
    near = []
    for m in stars:
        seen = 0
        for z in indices(m):
            seen |= adj[z]
        near.append(bits(i for i,h in enumerate(stars) if h&seen))

    def allowed(rem):
        if not rem:
            yield 0
            return
        z = (rem&-rem).bit_length()-1
        yield from allowed(rem^(1<<z))
        for a in allowed(rem&~near[z]):
            yield a|(1<<z)

    states = list(allowed((1<<len(stars))-1))
    curl = {a:apply(a,stars) for a in states}
    for s in states:
        assert sorted(components(curl[s],adj))==sorted(stars[i] for i in indices(s))
    # beta=log 2. Each flipped plaquette costs a factor 1/4.
    power = max(v.bit_count() for v in curl.values())
    def law(prime):
        return {s:4**(power-curl[s].bit_count())*prime**((s&right).bit_count())
                for s in states}
    p,q = law(3), law(7)
    mass, bad = Counter(), Counter()
    passing = blocked = 0
    for s,t in product(states,repeat=2):
        a,b = s&left,t&left
        weight = p[s]*q[t]
        mass[0,a] += weight
        mass[1,b] += weight
        selected = 0
        for block in components(s|t,near):
            if block&left:
                selected |= block
        if selected&right:
            blocked += 1
            bad[0,a] += weight
            bad[1,b] += weight
            continue
        toggle = (s^t)&selected
        u,v = s^toggle,t^toggle
        assert (u&left,v&left)==(b,a) and (u&right,v&right)==(s&right,t&right)
        assert u|v==s|t and p[u]*q[v]==weight
        assert (u&selected)|(s&~selected)==u
        assert ((u^v)&selected)==toggle
        passing += 1
    eps = max(F(bad[k],mass[k]) for k in mass)
    assert 0 < eps < F(1,10) and passing and blocked
    atypical = False
    for i,a in mass:
        assert mass[i,a]-bad[i,a]==mass[1-i,a]-bad[1-i,a]
        assert (1-eps)*mass[i,a] <= mass[1-i,a]
        atypical |= mass[i,a] != mass[1-i,a]
    assert atypical
    print(f"Wilson      {len(states)} relative star states, {passing} good pairs, "
          f"{blocked} blocked, worst conditional failure {float(eps):.6g}")


def sparse_constants():
    # Rational bounds for the large-set enlargement, gain and path sums.
    assert (2*2048**2)**4*12*2**4 < 2**400
    assert 2*(F(19,20)*F(1,10)-F(1,20)) >= F(1,12)
    assert 5*F(1,200) <= F(1,20)
    assert F(1,2)*F(1,401)>F(1,1000)
    assert F(1,400)+F(1,1000)<F(1,200)
    for k in range(1,257):
        for t in range(1,257):
            if 400*t>=k:
                assert 1000*t>2*(t+k)
            if 4*t>=k:
                assert t+k<=5*t
    print("Sparse      integer enlargement, energy gain and activation constants")


def geometry():
    samples = missing = 0
    for r, swap_bottom, swap_top, width in product((2,3),range(2),range(2),(3,4)):
        w = 8*r
        d,h,b,far = width*w,10*w,6*w,34*w
        l0,l1 = sorted((-14*w,-26*w),reverse=bool(swap_bottom))
        r0,r1 = sorted((14*w,26*w),reverse=bool(swap_top))
        x = np.arange(-far-w,far+w+1)
        holes = 0
        for t in range(-h-w,h+w+1):
            cap = abs(abs(t)-h)<=w
            pub = (abs(t)<=w)&(abs(x)>=b)
            s = cap|pub
            m = (abs(t)<=w)&(abs(x)<b)
            outer = ((-h-r<=t<=r)&(x>=l0-r)&(x<=r0+r) |
                     (-r<=t<=h+r)&(x>=l1-r)&(x<=r1+r))
            inner = ((-h+r<t<-r)&(x>l0+r)&(x<r0-r) |
                     (r<t<h-r)&(x>l1+r)&(x<r1-r) |
                     (abs(t)<=r)&(x>max(l0,l1)+r)&(x<min(r0,r1)-r))
            assert not (inner&~outer).any() and not (m&~inner).any()
            joints = np.zeros(len(x),dtype=bool)
            covers = np.zeros(len(x),dtype=int)
            for center,t0,t1 in ((l0,-h,0),(r0,-h,0),(l1,0,h),(r1,0,h)):
                u = abs(x-center)
                frame = (u<=d+w)&(t0-w<=t<=t1+w)
                wall = frame&((abs(t-t0)<=w) or (abs(t-t1)<=w))
                end = frame&~wall&(abs(u-d)<=w)
                v = (u<=w)&(t0+w<t<t1-w)
                ring = (u<=d+r)&(t0-r<=t<=t1+r)&~((u<d-r)&(t0+r<t<t1-r))
                assert not (wall&~s).any() and not (ring&~(wall|end)).any()
                assert not (v&(s|m|wall|end|ring)).any()
                assert not (frame&(s|m)&~wall).any()
                joints |= v
                covers += frame
            assert covers.max()<=1
            assert not (outer&~inner&~(joints|s)).any()
            assert not (outer&(abs(x)>=far-w)).any()
            holes += int((outer&~inner&~(joints|cap)).sum())
            samples += len(x)
        assert holes>0
        missing += 1
    print(f"Geometry    {samples} sites, {missing} stepped layouts, each fails with a missing step")


def normalize(x,axis=-1):
    return x/x.sum(axis=axis,keepdims=True)


def mutual(p):
    return float((p*np.log(p/(p.sum(axis=0,keepdims=True)*p.sum(axis=1,keepdims=True)))).sum())


def positive_tables():
    # Conditional on the long walls. Outer and inner records carry two
    # hidden bits each. One flips simultaneously across the whole strip.
    atoms = 0
    for j in range(1,25):
        shape = (3+(j%3),2,2,4+(j%4),2,2)
        p = np.arange(1,np.prod(shape)+1,dtype=float).reshape(shape)
        p = 2+np.sin(j*p**1.3)
        p = normalize(p+p[:,:,::-1,:,:,::-1],None)
        a,b,c,x,y,z = shape
        # End records reveal the two entire states. The middle equality
        # marginalizes the flipping bit separately from the parity bit.
        full = mutual(p.reshape(a*b*c,x*y*z))
        neutral = mutual(p.sum(axis=(1,2,4,5)))
        q = p.sum(axis=(2,5))
        par = mutual(q.reshape(a*b,x*y))
        le(full,par+log(2))
        le(par,neutral+2*log(2))
        close("uniform orbit",p.sum(axis=(0,1,3,4,5)),np.array([.5,.5]))
        # Hidden likelihood test. Given the outer record H, the output
        # kernel is a mixture of two local rows with arbitrary hidden prior.
        t = np.arange(1,a*b*11+1,dtype=float).reshape(a,b,11)
        rows = normalize(.03+np.cos(j*t)**4)
        weight = normalize(p.sum(axis=(2,3,4,5)),1)
        exact = (weight[:,:,None]*rows).sum(axis=1)
        upper = rows.mean(axis=1)
        le(exact,2*upper)
        pred = normalize((np.arange(1,11*a+1).reshape(a,11)+j)**1.5)
        for cut in (1,2,5,20,100):
            le((exact*(pred>cut*upper)).sum(axis=1),2/cut)
        atoms += p.size
    # Cross two visible fair bits with the two hidden parities.
    # Add full-support noise, maintaining the simultaneous flip.
    chan = np.zeros((8,8))
    for x,c,g in product(range(2),repeat=3):
        chan[4*x+2*c+g,4*c+2*x+g] = 1/8
    p = (1-1.e-7)*chan+1.e-7/64
    h = p.reshape((2,2,2,2,2,2))
    close("visible bits independent",h.sum(axis=(1,2,4,5)),np.full((2,2),.25))
    assert mutual(p)>3*log(2)-.00001
    assert mutual(h.sum(axis=(2,5)).reshape(4,4))>2*log(2)-.00001
    for n in (2,3,5,32,256):
        t = F(1,n*n)
        joint = {}
        for o,c,v in product(range(2),repeat=3):
            joint[o,c,v] = (t if o else 1-t)*(t if o!=c else 1-t)*(t if c!=v else 1-t)
        assert min(joint.values())>0 and sum(joint.values())==1
        assert sum(z for (o,c,v),z in joint.items() if v)==3*t-6*t*t+4*t**3
        assert sum(z for (o,c,v),z in joint.items() if o and v)/t==1-2*t+2*t*t
        assert (t+1-t)/2==F(1,2)
    print(f"Tables      {atoms} positive atoms, sharp three-bit cost and five prior shifts")


def band_and_packing():
    # A positive binary version of the information identity with an
    # additional common variable. The innermost row is not sufficient.
    total = loss_tests = 0
    for k in range(1,6):
        sh = (2,)*(k+3)
        p = np.arange(1,2**(k+3)+1,dtype=float).reshape(sh)
        p = normalize(.005+np.sin(k*p)**4,None)
        m = list(range(3,3+k))
        def conditional(a,b):
            a,b = set(a),set(b)
            def retain(u):
                return p.sum(axis=tuple(i for i in range(k+3) if i not in u),keepdims=True)
            return np.log(retain(a|b)/retain(b))
        def total_dependence(b):
            return conditional(m,b)-sum(conditional([j],b) for j in m)
        def info(a,b,c):
            return conditional(a,b+c)-conditional(a,c)
        j = info(m,[1],[0])
        hj = [info([2],[1,t],[0]) for t in m]
        h = info([2],[1]+m,[0])
        rr = info([2],[1],[0])
        lhs = total_dependence([0,1,2])
        rhs = (j+total_dependence([0])-sum(info([v],[1],[0]) for v in m)
               +h-sum(hj)+(k-1)*rr)
        close("band chain identity",lhs,rhs)
        if k>=2:
            assert abs(h-hj[0]).max()>.01
        total += p.size
    for u in product((F(-4),F(0),F(1,16),F(1,8),F(1,4),F(1)),repeat=4):
        assert 4*min(max(F(0),F(1,8)-v) for v in u) <= max(F(0),F(1,2)-sum(u))
        loss_tests += 1
    print(f"Band        {total} atoms, {loss_tests} deficits")

def finite_packing():
    # Exhaust the optimal one-bit codes independently by dynamic programming,
    # then exhaust the greedy construction with both bit values.
    n, v = 5, 6
    tests = plans = restricted = ranks = 0

    def code(c, xi, mass, keep):
        states = {0:0}
        for a in range(n):
            if not keep>>a&1:
                continue
            valid = [x for x in range(1,1<<v) if mass[c,a,x]>=1-xi]
            out = dict(states)
            for seen,k in states.items():
                for x in valid:
                    if not seen&x:
                        out[seen|x] = max(out.get(seen|x,0),k+1)
            states = out
        return max(states.values())

    for key in range(7):
        rows = {}
        mass = {}
        for a,c in product(range(n),range(2)):
            h = min(24,4+(a+2*c+3*key)%22)
            target = (a+c*key)%n
            r = [F(h*int(j==target)+(25-h)*int(j==v-1),26)+F(1,26*v)
                 for j in range(v)]
            assert sum(r)==1
            rows[a,c] = r
            for x in range(1<<v):
                mass[c,a,x] = sum(r[j] for j in indices(x))
        w = [F(a+1,n*(n+1)//2) for a in range(n)]
        p = [[(F(a+1,n+1)*rows[a,0][j]+F(n-a,n+1)*rows[a,1][j])
             for j in range(v)] for a in range(n)]
        q = [sum(w[a]*p[a][j] for a in range(n)) for j in range(v)]
        radius = sum(max(r[j] for r in rows.values()) for j in range(v))
        for xi in [F(1,10),F(1,5),F(1,3),F(9,20)]:
            each = {(c,mask):code(c,xi,mass,mask) for c in range(2) for mask in range(1<<n)}
            cap = [each[c,(1<<n)-1] for c in range(2)]
            N = max(cap)
            assert N*(1-xi)<=radius
            for z in (F(3,2),F(2),F(3),F(4),F(7)):
                high = [bits(j for j in range(v) if p[a][j]>z*q[j]) for a in range(n)]
                lhs = sum(w[a]*p[a][j] for a,t in enumerate(high) for j in indices(t))
                assert all(sum(q[j] for j in indices(t))<=1/z for t in high)
                assert lhs<=1-xi+2*N/z
                t = [[w[a]*F(n-a if c else a+1,n+1) for a in range(n)] for c in range(2)]
                for c,mask in each:
                    prob = sum(t[c][a] for a in indices(mask))
                    assert each[c,mask] >= z*(xi*prob-(1-lhs))
                    restricted += 1
                for j in range(v):
                    assert sum(w[a] for a in range(n) if high[a]>>j&1)<=1/z
                # Coordinate row spaces: both the signed and positive
                # approximation benefits equal the mass in the support.
                for x,y in ((1,2),(1,1),(3,1),(6,12),(1,32),(0,0),(15,3),(32,32)):
                    extra = F(x.bit_count()+y.bit_count(),1)/z
                    benefit = sum(t[c][a]*mass[c,a,x if not c else y]
                                  for c,a in product(range(2),range(n)))
                    both = sum(w[a]*min(mass[0,a,x],mass[1,a,y]) for a in range(n))
                    assert both<=benefit and lhs <= 1-benefit+extra
                    ranks += 1
                pending = [(0,0,0)]
                while pending:
                    S,i,k = pending.pop()
                    assert i<=cap[0] and k<=cap[1]
                    assert sum(q[j] for j in indices(S))<=F(i+k,1)/z
                    moves = [(a,c) for a,c in product(range(n),range(2))
                             if mass[c,a,high[a]&~S]>=1-xi]
                    if not moves:
                        plans += 1
                        assert lhs<=1-xi+sum(q[j] for j in indices(S))
                    for a,c in moves:
                        pending.append((S|high[a],i+1-c,k+c))
                tests += 1

    # Strictly positive common-erasure channel. Every successful region
    # must contain letter 0, so the packing number is exactly one.
    n = 64
    xi, z = F(1,5), F(n,2)
    noise = F(1,200*(n+1))
    for h in (F(3,4),F(79,100)):
        rows = [[h*(j==a)+(F(199,200)-h)*(j==0)+noise for j in range(n+1)]
                for a in range(1,n+1)]
        assert all(sum(row)==1 and sum(row[1:])<1-xi for row in rows)
        q = [sum(r[j] for r in rows)/n for j in range(n+1)]
        lhs = sum(r[j] for r in rows for j,x in enumerate(r) if x>z*q[j])/n
        assert h<=lhs<=1-xi+2/z<1
    print(f"Packing     {tests} exact capacity tests, {plans} greedy stops, {restricted} row subsets, "
          f"{ranks} two-space bounds, two strict tests")



def long_windows():
    # Partition every tree into connected medium blocks. One witness of
    # excessive density is enough, and it fits in a short time sleeve.
    trees = blocks = patterns = 0
    for r, n, mode in product((2,3,5,8,13,21),range(2,101),range(4)):
        if n<r:
            continue
        parents = [-1]+[ (j-1,0,(j-1)//2,(97*j+43+11*n)%(j))[mode]
                       for j in range(1,n)]
        kids = [[] for _ in range(n)]
        for j in range(1,n):
            kids[parents[j]].append(j)
        deg = max(len(ch)+int(j>0) for j,ch in enumerate(kids))
        height = [0]*n
        for j in range(1,n):
            height[j] = height[parents[j]]+((j*n+11)%9-4)
        rest = [{j} for j in range(n)]
        parts = []
        for j in range(n-1,-1,-1):
            if len(rest[j])>=r:
                parts.append(rest[j])
            elif j:
                rest[parents[j]].update(rest[j])
            else:
                b = next(a for a in parts if any(parents[u] in rest[0] for u in a))
                b.update(rest[0])
        assert set.union(*parts)==set(range(n)) and sum(map(len,parts))==n
        for part in parts:
            assert r<=len(part)<=(deg+1)*r
            assert sum(parents[j] in part for j in part)==len(part)-1
            t = [height[j] for j in part]
            assert max(t)-min(t)<=4*(deg+1)*r
        for j in range(3):
            bad = {k for k in range(n) if (k*k+j*k+3*n)%7<=j}
            assert max(F(len(p&bad),len(p)) for p in parts) >= F(len(bad),n)
        trees += 1
        blocks += len(parts)
    for m in range(2,7):
        pairs = list(combinations(range(m),2))
        for x,y in product(range(1<<m),repeat=2):
            both = any(all((u>>j)&1 for u,idx in ((x,i),(y,k)) for j in idx)
                       for i,k in product(pairs,repeat=2))
            assert both==(min(x.bit_count(),y.bit_count())>=2)
            patterns += 1
    for p,n in product(range(1,15),range(65)):
        q = F(n,64)
        theta = 1-(1-q)**p
        assert (1-theta)*(1+p*q)<=1
        if theta<=F(1,2):
            assert p*q<=2*theta
    print(f"Long        {trees} trees, {blocks} connected blocks, {patterns} two-sided patterns")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean",action="store_true")
    args = parser.parse_args()
    documents()
    relative()
    exact_wilson()
    sparse_constants()
    odd.quaternion_check()
    geometry()
    positive_tables()
    band_and_packing()
    finite_packing()
    long_windows()
    odd.physical()
    if args.lean:
        lean()
    print("DR          all finite checks passed")


if __name__=="__main__":
    main()
