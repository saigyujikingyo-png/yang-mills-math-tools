"""Deterministic finite checks for FC. No production Wilson samples."""
import argparse
from fractions import Fraction as F
from itertools import product, combinations
import json
import math
import os
from pathlib import Path
from random import Random
import re
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    assert any('mathlib' in p.parts for p in libs)
    path = HERE / 'Audit.lean'
    src = path.read_text()
    assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert len(names) == len(set(names))
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout, end='')
        proc.check_returncode()
    axs = re.findall(r"'Cap190\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axs += [(name, '') for name in re.findall(
        r"'Cap190\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(name for name, _ in axs) == sorted(names), proc.stdout
    for name, dep in axs:
        assert not dep or set(dep.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, name
    print(f'Lean {len(names)} theorems, {release}, standard axioms only, warnings fatal')


def geometry():
    # Positive links on a genuine four-torus. Includes sides crossing the coordinate seam.
    shape = (10, 12, 4, 4)
    sites = tuple(product(*(range(d) for d in shape)))

    def inc(x, j):
        return x[:j] + ((x[j]+1) % shape[j],) + x[j+1:]

    edges = [(x, j) for x in sites for j in range(4)]
    ends = {(x, j): (x, inc(x, j)) for x, j in edges}
    faces = [((x, j), (inc(x, j), k), (inc(x, k), j), (x, k))
             for x in sites for j, k in combinations(range(4), 2)]
    n = corner = 0
    for t, x in ((0, 0), (7, 9), (9, 3)):
        for a, b in product(range(3, 7), range(3, 8)):
            def coord(z):
                return (z[0]-t) % shape[0], (z[1]-x) % shape[1]
            closed = {z for z in sites if coord(z)[0] <= a and coord(z)[1] <= b}
            inside = {z for z in closed if 0 < coord(z)[0] < a and 0 < coord(z)[1] < b}
            interior = {e for e in edges if set(ends[e]) <= closed and set(ends[e]) & inside}
            rim = {e for e in edges if set(ends[e]) <= closed-inside}
            hor = {(z, j) for z, j in rim if j != 0 and coord(z)[0] in (0, a)}
            ver = {(z, j) for z, j in rim if j != 1 and coord(z)[1] in (0, b)}
            assert rim == hor | ver
            assert len(hor & ver) == 4*2*shape[2]*shape[3]
            corner += len(hor & ver)
            for f in faces:
                if any(e in interior for e in f):
                    assert all(e in interior or e in rim for e in f)
                n += 1
    print('4D rim', n, 'plaquettes,', corner, 'corner links shared once')


def gibbs():
    # A positive, sparse nearest-neighbour Gibbs grid. Y has two spins at the origin.
    # Additional exterior bits tilt only the edge of the largest box.
    sites = [(j, 0) for j in range(-2, 4)] + [(0, j) for j in range(-2, 4) if j]
    sites += [(1, 1), (1, 2), (2, 1), (2, 2)]
    center = sites.index((0, 0))
    aux, left, right = range(len(sites), len(sites)+3)
    masks = np.arange(1 << (right+1), dtype=np.int32)
    bits = [((masks >> j) & 1).astype(np.int8) for j in range(right+1)]
    spins = [2*b-1 for b in bits]
    links = [(i, j) for i, a in enumerate(sites) for j, b in enumerate(sites)
             if i < j and sum(abs(x-y) for x, y in zip(a, b)) == 1]
    links += [(aux, center), (aux, sites.index((0, 1))), (aux, sites.index((-1, 0))),
              (left, sites.index((3, 0))), (right, sites.index((0, 3)))]
    Z = spins[center]
    W = (bits[center] ^ bits[aux]).astype(np.int32)
    rng = np.random.default_rng(19001)
    log = sum(rng.uniform(.1, .63)*spins[i]*spins[j] for i, j in links)
    log += .42*spins[aux]*spins[sites.index((1, 0))]*spins[sites.index((1, 1))]*spins[sites.index((0, 1))]
    base = np.exp(log)
    base /= base.sum()
    tilted = base*(1+.72*spins[left]*spins[right])
    tilted /= tilted.sum()
    err = 0.

    def equal(u, v):
        nonlocal err
        residual = np.max(np.abs(u-v))
        err = max(err, residual)
        assert residual < 2e-11, residual

    def key(indices, pin=True):
        k = W.copy() if pin else np.zeros_like(W)
        for j in sorted(indices):
            k = 2*k + bits[j]
        return k

    def ce(f, k, p=tilted):
        den = np.bincount(k, weights=p)
        num = np.bincount(k, weights=p*f)
        return (num/np.where(den == 0, 1., den))[k]

    def wall(a, b):
        return {j for j, (x, y) in enumerate(sites) if
                (abs(x) == a and abs(y) <= b) or (abs(y) == b and abs(x) <= a)}

    def outer(a, b):
        return {j for j, (x, y) in enumerate(sites) if abs(x) >= a or abs(y) >= b} | {left, right}

    scores = {}
    pin_gap = extension_gap = 0.
    base_tables = {}
    for a, b in product(range(1, 4), repeat=2):
        rim = key(wall(a, b))
        ext = key(outer(a, b))
        A = ce(Z, rim)
        scores[a, b] = A
        equal(A, ce(Z, ext))
        equal(A, ce(Z, rim, base))
        equal(A, ce(Z, ext, base))
        equal(ce(A*Z, ext), A*A)
        pin_gap = max(pin_gap, tilted @ (A-ce(Z, key(wall(a,b),False)))**2)
        base_tables[a,b] = (rim, ext)
    for axis in (0, 1):
        for fixed in (1, 2, 3):
            cap = {j for j, z in enumerate(sites) if abs(z[axis]) == fixed}
            capkey = key(cap)

            def idx(n):
                return (fixed, n) if axis == 0 else (n, fixed)

            s = ce(Z, capkey)
            for n in (2, 3):
                rm, ext = base_tables[idx(n)]
                A = scores[idx(n)]
                equal(ce(A, capkey), s)
                for d in range(1, n):
                    inner = scores[idx(n-d)]
                    v = ce((inner-A)**2, ext)
                    equal(v, ce((inner-A)**2, rm))
                    equal(v, ce((inner-A)**2, rm, base))
                    equal(v, ce(Z*(inner-A), rm))
                    equal(v, ce(inner*inner, rm)-A*A)
                    equal(ce(inner, rm), A)
                    equal(ce(v, capkey), ce(inner*inner, capkey)-ce(A*A, capkey))
                    if d > 1:
                        mid = scores[idx(n-1)]
                        midkey = base_tables[idx(n-1)][0]
                        equal(v, ce((mid-A)**2, rm) + ce(ce((inner-mid)**2, midkey), rm))
                    short = wall(*idx(n-d))
                    post = ce(spins[left]+spins[right], key(short))
                    more = ce(spins[left]+spins[right], key(short|cap))
                    extension_gap = max(extension_gap, tilted @ (post-more)**2)
    assert pin_gap > .01 and extension_gap > 1e-6
    print('Gibbs', len(masks), 'states, max error %.2g, orbit/extension changes %.4g %.4g'
          % (err, pin_gap, extension_gap))


def maximal():
    # A binary tree with unequal node masses, terminal sign means; exact backwards projections.
    rng = Random(19002)
    ncases = hits = 0
    for k in range(2, 9):
        for _ in range(5):
            n = 1 << k
            mass = [F(rng.randrange(1, 33)) for _ in range(n)]
            total = sum(mass)
            mass = [p/total for p in mass]
            means = [F(rng.randrange(-10, 11), 10) for _ in mass]
            ranks = [(mass, means)]
            for j in range(k):
                p, u = ranks[-1]
                pp = [x+y for x, y in zip(p[::2],p[1::2])]
                uu = [(p[2*i]*u[2*i]+p[2*i+1]*u[2*i+1])/x for i,x in enumerate(pp)]
                ranks.append((pp, uu))
            costs = [{}]
            for j in range(1,k+1):
                w, u = ranks[j]
                row = {}
                for r, (p, a) in enumerate(zip(w,u)):
                    for d in range(1,j+1):
                        v,b = ranks[j-d]
                        js = range(r << d, (r+1) << d)
                        row[r,d] = sum(v[l]*(b[l]-a)**2 for l in js)/p
                        if d > 1:
                            vv=ranks[j-1][0]
                            assert row[r,d] == row[r,1]+sum(
                                vv[l]*costs[j-1][l,d-1] for l in (2*r,2*r+1))/p
                costs.append(row)
            for t in (F(1,40), F(1,10), F(1,4), F(1,2), F(1)):
                last = [F() for _ in range(n)]
                bad = F()
                for j in range(1,k+1):
                    vv = ranks[j-1][0]
                    w = ranks[j][0]
                    now = []
                    for r,p in enumerate(w):
                        m = max(F(), max(costs[j][r,d]-t*d for d in range(1,j+1)))
                        before = sum(vv[l]*last[l] for l in (2*r,2*r+1))/p
                        assert m+t*(m>0) <= before+costs[j][r,1]
                        bad += p*(m>0)
                        hits += m > 0
                        ncases += 1
                        now.append(m)
                    last=now
                assert t*bad <= sum(p*x*x for p,x in zip(mass,means))-ranks[k][1][0]**2
    assert hits
    print('All widths', ncases, 'conditional envelope steps,', hits, 'positive')


def positive_kernels():
    # The earlier/later joint masses are unnormalised on the same reference slices.
    ctr = 0
    for p,q,e,f in product(range(1,8), range(1,8), range(1,6), range(1,6)):
        a,b=F(p-q,p+q), F(e-f,e+f)
        # Each direction uses one private fair choice between the two endpoints.
        mean_inner = sum(2*s*F(w, e+f)/2 for s,w in ((1,e),(-1,f)))
        mean_outer = sum(-2*s*F(w, p+q)/2 for s,w in ((1,p),(-1,q)))
        assert mean_inner+mean_outer == b-a
        assert -mean_outer == a
        for l,r in ((1,2),(3,1),(2,2)):
            assert max(0,(l-r)*(p+q)) == (p+q)*max(0,l-r)
        for c in (F(1), F(0), F(-1)):
            assert max(a*a-2*a*c,0) <= (a-c)**2
        ctr+=1
    print('Two signed votes and positive parts',ctr,'rational bridge pairs')


def square_caps():
    rng = Random(19003)
    count=0
    for n in (3,5,7):
        for _ in range(8):
            law=[]
            for i in range(n):
                nums=[rng.randrange(1,25) for _ in range(8)]
                law.append([F(x,sum(nums)) for x in nums])
            a=[F(1,j+1) for j in range(n)]
            use=[w*F(rng.randrange(5),4) for w in a]
            # y=0,1,2,3 opposite under y^1; c=0,1.
            def rows(m):
                return [sum(m[:4]),sum(m[4:])], [x+y for x,y in zip(m[:4],m[4:])]
            caps,ys=zip(*(rows(m) for m in law))
            prod=[[x*y for x in c for y in p] for c,p in zip(caps,ys)]
            diff=[[x-y for x,y in zip(p,q)] for p,q in zip(law,prod)]
            odd=[[q[j]-q[j^1] for j in range(4)] for q in ys]
            e=sum(abs(sum(m[i]*m[j] for m in diff)) for i,j in product(range(8),repeat=2))
            z=sum(abs(sum(w*c[l]*q[i]*q[j] for w,c,q in zip(a,caps,odd)))
                  for l,i,j in product(range(2),range(4),range(4)))
            for _ in range(16):
                h=[F(rng.choice((-1,1))) for _ in range(8)]
                err=sum(w*sum(x*y for x,y in zip(m,h)) for w,m in zip(use,diff))
                main=sum(w*sum(c[l]*q[j]*h[4*l+j] for l,j in product(range(2),range(4)))
                         for w,c,q in zip(use,caps,odd))
                assert err**2 <= e*sum(w*w for w in use)
                assert main**2 <= z*sum(use)
                count+=1
    print('One-cap FP3/FP12 selection',count,'exact tests')


def parity():
    checks = 0
    for k in (2,3,5,8,16,32,64):
        r=1-F(1,4*k)
        rho=F(3,4)
        d=rho*r**(2*k)
        assert d >= F(3,8)
        for a in (k//2,k):
            for b in range((k+1)//2,k+1):
                t=rho*r**(a+b)
                for step in range(1,b+1):
                    outer=t
                    inner=t/r**step
                    l=inner**2-outer**2
                    assert l/inner**2 == 1-r**(2*step)
                    assert l/inner**2 <= F(step,2*k)
                    if step == 1:
                        assert F(15,32) <= k*l/inner**2 < F(1,2)
                    checks+=1
                for x,y,u,v in product((-1,1),repeat=4):
                    cost=sum(max(F(),t*t-2*t*h*j*((x if h==1 else y)+(u if j==1 else v)))
                             for h,j in product((-1,1),repeat=2))/4
                    assert cost >= t*t
    print('Two-axis noisy parity',checks,'exact inward moves')


def density():
    # Y -> y^1, D -> d^1. Every density uses the same symmetric reference.
    rng=Random(19004)

    def row(m):
        cells=[rng.randrange(1,32) for _ in range(m)]
        return [F(x,sum(cells)) for x in cells]

    count=0
    for _ in range(16):
        pi=[p/2 for p in row(3) for _ in range(2)]
        kernel=[row(6) for _ in range(6)]
        for j in range(0,6,2):
            kernel[j+1]=[kernel[j][i^1] for i in range(6)]
        b=[[x/p for x,p in zip(r,pi)] for r in kernel]
        for _ in range(8):
            tau=row(6)
            p=[sum(r[j]*v for r,v in zip(b,tau)) for j in range(6)]
            dp=[p[j]-p[j^1] for j in range(6)]
            d=sum(abs(x)*m for x,m in zip(dp,pi))/2
            energy=sum(x*y*m for x,y,m in zip(dp,p,pi))
            assert energy==sum(x*x*m for x,m in zip(dp,pi))/2
            assert energy>=2*d*d
            for M in (F(1,4),F(1),F(3),F(9)):
                clipped=sum(t*m*x*min(M,v) for t,r in zip(tau,b)
                            for m,x,v in zip(pi,dp,r))
                tail=sum(t*m*v*max(0,v-M) for t,r in zip(tau,b)
                         for m,v in zip(pi,r))
                assert energy <= clipped+tail
                count+=1
    print('Conditional-density truncation',count,'exact tests')


def gate(data):
    # T is the first index of the four-endpoint densities. Rows of "bridge"
    # are the ordinary conditional probabilities of Y, with paired columns.
    earlier,later,bridge=([[F(v) for v in row] for row in data[key]]
                         for key in ('earlier','later','bridge'))
    h,tau=F(data['h']),F(data['tau'])
    if not (0<h<1 and 0<tau<=1 and earlier and len(earlier)==len(later)==len(bridge)):
        raise ValueError('incompatible rows, offset or threshold')
    if not (earlier[0] and all(len(r)==len(earlier[0]) for r in earlier+later)
            and sum(map(sum,earlier))==sum(map(sum,later))
            and bridge[0] and len(bridge[0])%2==0
            and all(len(r)==len(bridge[0]) and sum(r)==1 for r in bridge)
            and all(v>=0 for r in earlier+later+bridge for v in r)):
        raise ValueError('nonnegative equal-mass tables and paired probability rows required')
    lam=[sum(max(y-x,0) for x,y in zip(a,b))/h for a,b in zip(earlier,later)]
    dist=[sum(abs(x-y) for x,y in zip(r[::2],r[1::2])) for r in bridge]
    return dict(weights=list(map(str,lam)), distance=list(map(str,dist)),
                mass=str(sum(lam)), selected=str(sum(w for w,d in zip(lam,dist) if d>=tau)),
                first=str(sum(w*d for w,d in zip(lam,dist))),
                second=str(sum(w*d**2 for w,d in zip(lam,dist))))


def two_gaps():
    # Unit length is 16 steps. Compute all four entries before forming the positive part.
    n=0
    for m in (2,4,8,16):
        r=F(1,16*m)

        def w(j,a,b):
            return ((1+r)**j+(-1)**(a^b)*(1-r)**j)/2

        pairs=list(product(range(2),repeat=2))

        def mass(gap,x,y):
            a,b=x
            c,d=y
            return w(2,a,b)*w(2,c,d)*w(gap,b,c)*w(12-gap,d,1-a)

        tables=[[[mass(gap,x,y) for y in pairs] for x in pairs] for gap in (4,6)]
        bridge=[[w(1,a,j)*w(1,j,b)/w(2,a,b) for j in range(2)] for a,b in pairs]
        ans=gate(dict(earlier=tables[0],later=tables[1],bridge=bridge,h='1/8',tau='1/2'))
        assert F(ans['mass'])>0 and F(ans['first'])>=F(ans['second'])>0
        for a,b in pairs:
            assert F(ans['distance'][2*a+b]) == (F(0) if a!=b else (1-r*r)/(1+r*r))
        projected=sum(max(0,sum(b)-sum(a)) for a,b in zip(*tables))*8
        assert projected==0
        n+=2*len(pairs)**2
    print('Four endpoints',n,'exact cells, projection before clipping gives zero')


def physics():
    v=[1/math.tanh(math.pi*j/32) for j in (1,3)]
    b=4*math.prod(v)/sum(v)**2
    assert 0 < b**3 < b < 1
    assert (F(1,2)**3)**2/(F(1)**3*F(1,3)**3) == F(27,64)
    for n in (512,2048,8192):
        energies=[]
        for ratio in (1,8,64):
            N=n*ratio
            q=2*n*math.asinh(math.sin(math.pi/N))
            assert abs(q*ratio-2*math.pi) < 1e-4
            energies.append(q)
        assert energies[0] > energies[1] > energies[2]
        assert 4*math.sin(math.pi/n)**2*math.log(n)<.001
        assert n/n**2 == 1/n
    assert 4*math.pi < 32 and abs(8*math.sin(math.pi/4)**2-4)<1e-12
    assert 2-40*F(1,20)==0
    for x,y in product((F(1,2),F(1,3),F(1,4)),repeat=2):
        assert (x+y)*(x**3+y**3)-(x*x+y*y)**2 == x*y*(x-y)**2
    print('Thermal/UV arithmetic',round(b,7),round(b**3,7),'64/27, 2π and 2πY/x')


def docs():
    md=(HERE/'README.md').read_text()
    tags=re.findall(r'\\tag\{FC(\d+)\}',md)
    assert tags == [str(i) for i in range(1,len(tags)+1)] and len(tags) >= 20, tags
    for l,r in [(r'\[',r'\]'),(r'\(',r'\)'),('{','}')]:
        assert md.count(l)==md.count(r),(l,md.count(l),md.count(r))
    for expr in re.findall(r'\\\[(.*?)\\\]',md,re.S):
        assert expr.count('{')==expr.count('}')
        stack=[]
        for op,env in re.findall(r'\\(begin|end)\{([^}]+)\}',expr):
            if op=='begin':
                stack.append(env)
            else:
                assert stack.pop()==env
        assert not stack
    for p in re.findall(r'\]\(([^)]+)\)',md):
        assert (HERE/p).is_file(),p
    print('README',len(tags),'ordered displays and links')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean',action='store_true')
    parser.add_argument('--gate',type=argparse.FileType('r'),help='rational FC18-21 tables, JSON or -')
    args=parser.parse_args()
    if args.gate:
        print(json.dumps(gate(json.load(args.gate)),ensure_ascii=False))
        if args.lean:
            lean()
        return
    geometry()
    gibbs()
    maximal()
    positive_kernels()
    square_caps()
    parity()
    density()
    two_gaps()
    physics()
    docs()
    if args.lean:
        lean()


if __name__=='__main__':
    main()
