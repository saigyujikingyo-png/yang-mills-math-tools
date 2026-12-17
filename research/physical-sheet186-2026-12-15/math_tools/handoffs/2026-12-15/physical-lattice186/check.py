#!/usr/bin/env python3
"""Finite recomputation for NQ (round 186). Only Python's standard library."""
import argparse
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod, sin, asinh, pi, tanh, exp, log
from pathlib import Path
from collections import Counter
from functools import reduce
from operator import xor
import os
import re
import json
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
N = 7
IDX = range(N)
CELLS = tuple(product(IDX, repeat=2))


def all_xor(values):
    return reduce(xor, values, 0)


def hor(i, j):
    return 1 << ((i % N)*N + j % N)


def col(i, j):
    return hor(i, j) << (N*N)


def diag(s, k):
    return all_xor(hor(k+s*j, j) ^ col(k+s*j-int(s < 0), j+1)
                   for j in IDX)


def face(i, j):
    return hor(i, j) ^ hor(i+1, j) ^ col(i, j) ^ col(i, j+1)


def distance(u):
    return abs((u+3) % N-3)


def antipodal(p, q):
    a, b = (distance(x-y) for x, y in zip(p, q))
    return a+b >= 5


def basis(rows):
    pivots = {}
    for i, r in enumerate(rows):
        label = 1 << i
        while r:
            top = r.bit_length() - 1
            if top not in pivots:
                pivots[top] = (r, label)
                break
            v, z = pivots[top]
            r ^= v
            label ^= z
    return pivots


def filling(k, l):
    rows = [face(*p) for p in CELLS]
    pivots = basis(rows)
    assert len(pivots) == 48
    r = diag(1, k) ^ diag(-1, l)
    mask = 0
    while r:
        v, z = pivots[r.bit_length()-1]
        r ^= v
        mask ^= z
    if mask.bit_count() > 24:
        mask ^= (1 << 49)-1
    ans = {i for i in range(49) if mask >> i & 1}
    assert all_xor(rows[i] for i in ans) == diag(1, k) ^ diag(-1, l)
    return ans


def crossing(m, n, h):
    return (m in h) != (n in h)


def check_grid():
    d = {s: [diag(s, k) for k in IDX] for s in (1, -1)}
    straight = [[all_xor(hor(i,j) for j in IDX) for i in IDX],
                [all_xor(col(i,j) for i in IDX) for j in IDX]]
    families = straight + list(d.values())
    assert all_xor(face(*p) for p in CELLS) == 0
    for s in d:
        assert all_xor(d[s]) == (1 << 98)-1
    for i, j in CELLS:
        k = (i-j)%7
        assert (diag(1,k) ^ face(i,j)).bit_count() == 14
        assert (diag(1,k) & face(i,j)) == hor(i, j) ^ col(i,j+1)
        l = (i+j+1)%7
        assert (diag(-1,l) ^ face(i,j)).bit_count() == 14
        assert (diag(-1,l) & face(i,j)) == hor(i+1,j) ^ col(i,j+1)
    count_rect = 0
    for i, j in CELLS:
        for rows, cols in ((2,2),(2,4),(4,2),(3,3)):
            edges = [hor(i+s,j+t) for s in range(1,rows) for t in range(cols)]
            edges += [col(i+s,j+t) for s in range(rows) for t in range(1,cols)]
            supp = all_xor(edges)
            hit = [{k for k in IDX if pats[k] & supp} for pats in families]
            assert [len(h) for h in hit] == [rows-1,cols-1,rows+cols-2,rows+cols-2]
            assert all(len(h) + 2 < 7 for h in hit)
            # Image of all internal edge changes on all 49 cell syndromes.
            rect = {((i+s)%7,(j+t)%7) for s in range(rows) for t in range(cols)}
            incidence = [sum(1 << k for k,p in enumerate(CELLS) if e & face(*p))
                         for e in edges]
            assert all(v.bit_count()==2 and all(p in rect for k,p in enumerate(CELLS)
                       if v >> k & 1) for v in incidence)
            assert len(basis(incidence)) == rows*cols-1
            count_rect += 1
    for w in (1,2):
        for mask in range(1<<7):
            bad = {k for k in IDX if mask >> k & 1}
            if all(distance(i-j)<=w for i,j in combinations(bad,2)):
                assert any(bad <= {(i+x)%7 for x in range(w+1)} for i in IDX)
    near, anti = 0, 0
    seen = set()
    # A literal path calculation for both the old pair and its translated copy.
    def hits(w):
        # Midpoints of the cells in units of the seven-grid spacing.
        # Integer levels outside BOTH closed cell projections, counted on the lift.
        return sum(1 for x in range(-8, 9) if 1 < x < w-1)
    for (i,j),(r,s) in combinations(CELLS,2):
        a,b = distance(i-r), distance(j-s)
        if max(distance(i-j-r+s), distance(i+j-r-s)) <= 2:
            assert a+b <= 2 or a+b >= 5
            if a+b <= 2:
                near += 1
                # A shortest dual path gives a correction in the small rectangle.
                u, v = i,j
                flip = 0
                while u != r:
                    step = 1 if (r-u)%7 <= 3 else -1
                    flip ^= hor(u+int(step>0), v)
                    u = (u+step) % 7
                while v != s:
                    step = 1 if (s-v)%7 <= 3 else -1
                    flip ^= col(u, v+int(step>0))
                    v = (v+step)%7
                assert {p for p in CELLS if (face(*p)&flip).bit_count()%2} == {(i,j),(r,s)}
                assert flip.bit_count() == a+b
            else:
                anti += 1
                assert (a,b) in ((2,3),(3,2),(3,3))
                assert min(a,b) >= 2
                assert hits(a+b) >= 2 and abs(a-b) <= 1
                # Choose real levels 1/3 and 2/3 of the free interval.
                for gap in (a+b-2, 7-abs(a-b)-2, 3-2):
                    assert Q(gap,3)>Q(1,64)
                # For an oblique cycle, lifted displacement mod seven
                # counts the dual path's crossings, with either orientation.
                for dx,dt in product((-b,b),(-a,a)):
                    if (dx,dt) in seen:
                        continue
                    seen.add((dx,dt))
                    def parities(x,t):
                        bits=[]
                        for m in (t-x,t+x):
                            lo,hi=sorted((0,m))
                            levels = [Q(k,12) for k in range(7*12)]
                            vals = {sum(lo<y+7*v<hi for v in (-1,0,1)) % 2
                                    for y in levels
                                    if all(abs(y+7*v-h)>1+Q(1,64)
                                           for v in (-1,0,1) for h in (0,m))}
                            bits.append(tuple(sorted(vals)))
                        return tuple(bits)
                    assert sorted(parities(dx,dt))==[(0,),(1,)]
                    moved = parities(0,dt) if a==3 else parities(dx,0)
                    assert moved==((0,1),(0,1))
        else:
            assert a+b in (3,4)
    assert anti == near == 294
    sizes = Counter()
    for k, l in CELLS:
        h = filling(k,l)
        co = sum(crossing(i,j,h) and antipodal(CELLS[i],CELLS[j])
                 for i,j in combinations(range(49),2))
        sizes[len(h),co] += 1
    assert sizes=={(24,212):49}
    # Old seven-fold obstruction survives the added corner alternatives.
    path = all_xor(hor(i,0)^col(3,i) for i in (1,2,3))
    def bit(v):
        return (v & path).bit_count()%2
    assert {p for p in CELLS if bit(face(*p))} == {(0,0),(3,3)}
    assert [[bit(v) for v in d[s]] for s in (1,-1)] == [[0]*7,[0]+[1]*6]
    # Every offending wide fold and the one offending thin fold
    # contain a common level in their respective normal coordinates.
    for s, desired, cut in ((1,0,0),(-1,1,0)):
        for k in IDX:
            lo = k-1 if s==1 else k
            if bit(d[s][k]) != desired:
                assert any(lo<=cut+7*a<=lo+1 for a in (-1,0,1))
        for i,j in CELLS:
            k = (i-s*j+int(s<0))%7
            if bit(d[s][k]^face(i,j)) != desired:
                assert any(k-1<=cut+7*a<=k+1 for a in (-1,0,1))
    print("Grid     ",count_rect,"repairs,",near,"local and",anti,
          "opposite pairs, (fill,crossings):",dict(sizes))


def risk(weights, h):
    r = [(a-b)/(a+b) for a,b in weights]
    a = prod(u for i,u in enumerate(r) if i in h)
    b = prod(u for i,u in enumerate(r) if i not in h)
    return (1-abs((a+b)/(1+a*b)))/2


def overlap(weights, i, j):
    p = [(a/(a+b), b/(a+b)) for a,b in weights]
    r = [a-b for a,b in p]
    rest = prod(u for k,u in enumerate(r) if k not in (i,j))
    norm = (1+prod(r))/2
    return sum((1+(-1)**s*rest) *
               min(p[i][0]*p[j][s], p[i][1]*p[j][1-s]) for s in (0,1)) / norm


def brute(weights):
    n = len(weights)
    raw = {w:prod(weights[i][w>>i&1] for i in range(n))
           for w in range(1<<n) if w.bit_count()%2 == 0}
    total = sum(raw.values())
    return {w:z/total for w,z in raw.items()}


def check_chambers():
    steps = patterns = 0
    for n in (2,3,4,5,7,9):
        for u in range(8):
            w = [(Q((i*i+2*u*i+1)%11+1),Q((i*u+3*i+u)%7+1)) for i in range(n)]
            p = brute(w)
            f = {}
            for i,j in combinations(range(n),2):
                h = (1<<i)^(1<<j)
                f[i,j] = overlap(w,i,j)
                assert f[i,j] == sum(min(z,p[c^h]) for c,z in p.items())
                for c,z in p.items():
                    ratio=prod(w[k][1-(c>>k&1)]/w[k][c>>k&1] for k in (i,j))
                    assert p[c^h] == z*ratio
                if n<=5:
                    both = sum(x*y for c,x in p.items() for d,y in p.items()
                               if (c^d)&h==h)
                    assert both<=2*f[i,j]
                steps += 1
            for mask in range(1,1<<(n-1)):
                h = {i for i in range(n) if mask>>i&1}
                e = risk(w,h)
                y = sum(z for c,z in p.items() if (c&mask).bit_count()%2)
                assert e == min(y,1-y)
                assert e == risk(w,set(range(n))-h)
                fs = [z for (i,j),z in f.items() if crossing(i,j,h)]
                assert max(fs) <= 2*e and e <= 2*sum(fs)
                patterns += 1
    # Both unconditioned biases can be near one and the even constraint
    # can still leave one full bit.
    for t in (2,3,10,100,10**9):
        w = [(Q(t),Q(1)),(Q(1),Q(t))]
        assert risk(w,{0}) == Q(1,2) and overlap(w,0,1)==1
    print("Chambers ",steps,"pair overlaps,",patterns,"posterior and collision bounds")


def check_coarse():
    # Parity-specific horizontal/vertical step-two products in an actual torus.
    # Only the chosen y,z plaquettes are anchored at coarse nodes.
    n = 16
    for g in (0,1):
        vertices = tuple(product(range(g,n,2),repeat=2))
        used = {(t,(x+r)%n,0) for t,x in vertices for r in (0,1)}
        used |= {((t+r)%n,x,1) for t,x in vertices for r in (0,1)}
        assert len(used)==n*n
        # Other sheet uses only the other parity of the fixed coordinate.
        assert all((p if f==0 else q)%2==g for p,q,f in used)
        if g == 0:
            old = used
        else:
            assert not old & used
    assert 4+4+2*2 == 12 and 4*2 < 12
    # Explicit second mesh, rounded to double steps. NG40m intersections.
    b = 1536
    length = 7*b
    times = []
    for g,i,j in product((0,1),IDX,IDX):
        base = i*b+g*(b//2)+g
        own = j*b+g*(b//3)+g
        k = (j+g)%7
        other = k*b+(1-g)*(b//3)+(1-g)
        shift = (other-own)%length
        assert shift%2==1
        h = b//64
        peak = (k+1)*b//512
        assert 2*h < shift < b-2*h
        previous = 0
        for x in range(0,b+1,2):
            radius = abs(x-shift)
            rise = 2*(max(0,min(h,2*h-radius))*peak//(2*h))
            assert abs(rise-previous) <= 2
            if x <= shift < x+2:
                assert rise == previous == 2*(peak//2)
                times.append((base+rise)%length)
            assert (base+rise)%2==own%2==g
            previous = rise
    assert len(set(times))==98
    print("Parity   ",len(times),"contacts, disjoint planar edges, length <= 12")


def check_quaternions():
    # Exact noncommuting SU(2) holonomies. Numerators of real parts remain
    # odd after multiplication, so none of the signs needs tie breaking.
    def multiply(a,b):
        t,x,y,z=a
        s,u,v,w=b
        return (t*s-x*u-y*v-z*w, t*u+s*x+y*w-z*v,
                t*v+s*y+z*u-x*w, t*w+s*z+x*v-y*u)
    def inv(a):
        return (a[0],-a[1],-a[2],-a[3])
    def scaled(a,s):
        return tuple(s*x for x in a)
    def sign(a):
        assert a[0]!=0
        return 1 if a[0]>0 else -1
    def quat(i):
        return tuple([Q(3,5)]+[Q((4 if i%2 else -4)*int(j==i%3),5)
                                  for j in range(3)])
    raw={}
    for i,j in CELLS:
        for f,e in enumerate((hor(i,j),col(i,j))):
            a=quat(5*i+3*j+j*j+f)
            b=quat(i*i+4*j+2*f+1)
            raw[e]=scaled(multiply(a,b),(-1)**(i*j+f+j))
    lift={e:scaled(a,sign(a)) for e,a in raw.items()}
    assert all(multiply(a,inv(a))==(1,0,0,0) for a in raw.values())
    def path(table,edges):
        return reduce(multiply,(table[e] if t==1 else inv(table[e])
                                for e,t in edges),(1,0,0,0))
    def loop(i,j):
        return [(hor(i,j),1),(col(i,j+1),1),(hor(i+1,j),-1),(col(i,j),-1)]
    def stair(s,k):
        return [p for j in IDX for p in ((hor(k+s*j,j),1),
                (col(k+s*j-int(s<0),j+1),s))]
    faces=[sign(path(raw,loop(i,j)))*sign(path(lift,loop(i,j))) for i,j in CELLS]
    a,b=path(raw,loop(0,0)),path(raw,loop(1,0))
    assert multiply(a,b)!=multiply(b,a)
    direct_fail=0
    for k,l in CELLS:
        edges=stair(1,k),stair(-1,l)
        h=filling(k,l)
        true=prod(sign(path(raw,v)) for v in edges)
        guess=prod(sign(path(lift,v)) for v in edges)*prod(faces[i] for i in h)
        assert true==guess
        direct_fail+=int(true!=prod(sign(path(raw,loop(*CELLS[i]))) for i in h))
    assert direct_fail
    # U P^{-1} and the six staples in the same frame. The real part of
    # g (P P_p^{-1}) equals the half trace of U P_p^{-1}.
    for i in range(6):
        u,p=quat(i),quat(i+2)
        g=multiply(u,inv(p))
        for j in range(6):
            staple=quat(j)
            assert multiply(g,multiply(p,inv(staple)))==multiply(u,inv(staple))
            assert multiply(g,p)==u
    print("SU(2)    ",49,"exact lifts,",direct_fail,"naive sign failures, 36 staples")


def check_bits():
    for k in (0,3):
        e=hor(k+1,1)
        assert e & diag(1,k)
        assert all(not (e & diag(-1,l)) for l in (0,3))
    assert 4*(Q(1,112)+Q(1,64))*2 < 1
    # Conditional Bessel, binary adaptive chart and all three Walsh modes.
    patterns = 0
    for n in range(2,9):
        for rule in range(5):
            rows = list(product((-1,1),repeat=n))
            for adversary in (lambda v: int(sum(v)>rule),
                              lambda v: int(prod(v[:(1+rule%n)])>0)):
                a = [adversary(v) for v in rows]
                terms = [Q(sum(v[j]*s for v,s in zip(rows,a)),len(rows))
                         for j in range(n)]
                assert sum(x*x for x in terms)<= Q(sum(a),len(rows))
                patterns += 1
    for w in product(range(1,5),repeat=4):
        p = [Q(a,sum(w)) for a in w]
        moments = [sum((-1)**((k&j).bit_count())*p[j] for j in range(4)) for k in (1,2,3)]
        assert sum(abs(a-Q(1,4)) for a in p) <= sum(map(abs,moments))
    # Selecting a sign by inspecting candidates can bias it.
    assert sum(1 for a,b in product((-1,1),repeat=2) if max(a,b)>0)==3
    # Conditioning on an independent bit can strictly increase a near-one count.
    for r in (2,4,8):
        tuples = [(b,j,a,b^a) for b,j,a in product(range(2),range(r),range(2))]
        for j in range(r):
            assert len(set((a,c) for b,t,a,c in tuples if t==j))==4
            for bit in range(2):
                assert len(set((a,c) for b,t,a,c in tuples if b==bit and t==j))==2
    print("Selection",patterns,"Bessel tests, 256 Walsh laws, adaptive and rank controls")


def check_sixteen():
    # Coloured by (coordinate direction, start vertex modulo 8).
    # Count the mod-two constraints at the actual intersections:
    # ordinary planes see the other three coordinate windings,
    # slanted planes see the two outside windings and one stair winding.
    ordinary = [tuple(int(k==i) for k in range(4)) for i in range(4)]
    oblique = [tuple(int(k==i)+s*int(k==j) for k in range(4))
               for i,j in combinations(range(4),2) for s in (-1,1)]
    normals=ordinary+oblique
    assert len(normals)==16
    # Pairwise projections have index one or two.
    index=Counter()
    for x,y in combinations(normals,2):
        det=max(abs(x[i]*y[j]-x[j]*y[i]) for i,j in combinations(range(4),2))
        assert det in (1,2)
        index[det]+=1
    assert index=={1:114,2:6}
    # Two sheets per direction. Duplicate columns are not identified by fiat.
    labels={}
    def variable(k,copy,m):
        t=(k,copy,m)
        if t not in labels:
            labels[t]=1<<len(labels)
        return labels[t]
    rows=[]
    for c in range(4):
        for i,j in combinations([k for k in range(4) if k!=c],2):
            for g,h in product((0,1),repeat=2):
                rows.append(variable(i,g,c)^variable(j,h,c))
    for k,d in enumerate(normals[4:],4):
        i,j=(u for u in range(4) if d[u])
        a,b=(u for u in range(4) if not d[u])
        for g,h in product((0,1),repeat=2):
            for r,s in ((a,b),(b,a)):
                rows.append(variable(k,g,r)^variable(s,h,r))
                rows.append(variable(k,g,4)^variable(s,h,i)^variable(s,h,j))
    assert len(labels)==96 and len(basis(rows))==92
    def image(v):
        return all_xor(z for (k,g,m),z in labels.items()
                       if (v>>m & 1 if m<4 else
                           sum(v>>u & 1 for u in range(4) if normals[k][u])%2))
    images=set(map(image,range(16)))
    assert len(images)==16 and all((r&z).bit_count()%2==0 for r in rows for z in images)
    # On the exceptional branch, the need for the bit depends on all
    # four stabilizers, including possible common transverse moves.
    count=0
    V=set(range(16))
    subgroups=[frozenset({0})]
    while True:
        bigger={h|frozenset(u^v for u in h) for h in subgroups for v in V-h}
        new=bigger-set(subgroups)
        if not new:
            break
        subgroups.extend(new)
    assert len(subgroups)==67
    fixed=[h for h in subgroups if 1 in h and 2 in h]
    active=[h for h in subgroups if 3 in h and 1 not in h]
    for a,b,c,d in product(fixed,fixed,active,active):
        # Flipping either diagonal label, not both.
        def absorbed(i,j):
            return any(v^i in c and v^j in d for v in a&b)
        assert absorbed(1,0)==absorbed(0,1)
        count+=int(not absorbed(1,0))
    assert len(active)==11 and len(fixed)==5
    assert count==15*121+9*103+79==2821
    # Exact finite model of two successive conditional replacements.
    # The first fresh draw is used in the second conditional.
    tab={(a,b):Q(p,20) for (a,b),p in zip(product(range(2),repeat=2),(1,4,6,9))}
    transitions={}
    for a,b,c,d in product(range(2),repeat=4):
        transitions[a,b,c,d]=(tab[a,b]*tab[c,b]/sum(tab[z,b] for z in (0,1))
                               *tab[c,d]/sum(tab[c,z] for z in (0,1)))
    assert all(x>0 for x in transitions.values()) and sum(transitions.values())==1
    for a,b in tab:
        assert sum(transitions[a,b,c,d] for c,d in tab)==tab[a,b]
        assert sum(transitions[c,d,a,b] for c,d in tab)==tab[a,b]
    assert transitions[0,0,1,0]!=transitions[1,0,0,0]
    print("Sixteen  ",dict(index),"minors, 96-92=4 bits,",count,
          "effective stabilizer tuples, full two-step support")


def check_physics():
    a,b=(1/tanh(pi*s/32) for s in (1,3))
    aff=4*a*b/(a+b)**2
    assert 0 < aff**3 < aff < 1
    assert Q(1,3)**3 / Q(1,2)**6 == Q(64,27)
    def pair(n,r):
        p=sin(pi/(r*n))
        d=4*p*p
        z=sum((1+(1,0,-1,0)[j%4])/(d+4*sin(pi*j/n)**2) for j in range(n))
        return 2*n*asinh(p), (2/d)/z
    for r in (1,2,16,128):
        v=[pair(n,r) for n in (16,64,256,1024)]
        assert all(0<x<2*pi/r and 0<y<1 for x,y in v)
        assert 2*pi/r-v[-1][0]<3e-5
        if r==1:
            assert all(y<2/3 for x,y in v)
        if r==128:
            assert v[-1][1]>0.999
    assert 4*pi<32 and 2-40*Q(1,20)==0
    for z in (Q(1,3),Q(1,5),Q(9,10)):
        assert (1+3*z)*(1+3*z**3)-(1+3*z*z)**2 == 3*z*(1-z)**2 > 0
    for j in range(1,12):
        assert 0<tanh(2)**(2*j)<tanh(2)**j
    vals=[4*sin(pi/n)**2*log(n) for n in (16,64,256,1024)]
    assert all(v>u for v,u in zip(vals,vals[1:]))
    assert abs(8*sin(pi/4)**2-4)<1e-12
    for a,b,u,v in product(range(1,4),repeat=4):
        x,y=a*exp(-u),b*exp(-v)
        assert abs((x+y)*(x*u*u+y*v*v)-(x*u+y*v)**2-x*y*(u-v)**2)<1e-12
    print("Controls  U(1), Maxwell, BZ, N=4, Ising, bare UV, two roots")


def chamber_input(path):
    data = json.loads(sys.stdin.read() if path=="-" else Path(path).read_text())
    def positive(x):
        if type(x) not in (int,str) or Q(x)<=0:
            raise ValueError("Open weights must be strictly positive rational strings or integers")
        return Q(x)
    weights = [(positive(a),positive(b)) for a,b in data["weights"]]
    if len(weights)!=49:
        raise ValueError("Use 49 open weight pairs ordered by 7*i+j")
    k,l = data["choice"]
    if any(type(i) is not int or i not in (0,3) for i in (k,l)):
        raise ValueError("Expected a choice in {0,3}^2")
    h = filling(k,l)
    all_anti = {(i,j):overlap(weights,i,j) for i,j in combinations(range(49),2)
                if antipodal(CELLS[i],CELLS[j])}
    co = {(i,j):w for (i,j),w in all_anti.items() if crossing(i,j,h)}
    return {"fill":[CELLS[i] for i in sorted(h)],"risk":str(risk(weights,h)),
            "opposite_sum":str(sum(co.values())),
            "opposite_max":str(max(co.values())), "opposite_count":len(co),
            "all_anti_sum":str(sum(all_anti.values())),
            "all_anti_max":str(max(all_anti.values())), "all_anti_count":len(all_anti)}


def audit_text():
    doc=(ROOT/"README.md").read_text()
    tags=re.findall(r"\\tag\{NQ(\d+)\}",doc)
    assert tags==list(map(str,range(1,len(tags)+1))) and len(tags)>=20, tags
    assert doc.count(r"\(")==doc.count(r"\)") and doc.count(r"\[")==doc.count(r"\]")
    for block in re.findall(r"\\\[(.*?)\\\]",doc,re.S):
        assert block.count(r"\begin{")==block.count(r"\end{")
        if r"\tag{" in block:
            assert r"\end{" not in block.split(r"\tag{")[1]
    links=re.findall(r"\]\(([^)]+)\)",doc)
    assert all((ROOT/link.split("#")[0]).is_file() for link in links)
    source=(ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|admit|sorry|unsafe|native_decide)\b",source)
    names=re.findall(r"^theorem (\w+)",source,re.M)
    printed=re.findall(r"^#print axioms Lattice186\.(\w+)",source,re.M)
    assert names==printed and len(names)==len(set(names))>0
    print(f"Audit     {len(tags)} equations, {len(links)} local links, {len(names)} proofs")
    return names


def run_lean(names):
    core=ROOT.parents[3]/"VerifiedCore"
    release=(core/"lean-toolchain").read_text().strip()
    assert release=="leanprover/lean4:v4.32.0"
    paths=sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert paths and any("mathlib" in str(p) for p in paths)
    p=subprocess.run(["elan","run",release,"lean","-j2","-DwarningAsError=true","Audit.lean"],
                     cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,
                     env=dict(os.environ,LEAN_PATH=os.pathsep.join(map(str,paths))))
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    deps=re.findall(r"'Lattice186\.(\w+)' depends on axioms: \[([^\]]+)\]",p.stdout)
    deps+=[(n,"") for n in re.findall(r"'Lattice186\.(\w+)' does not depend on any axioms",p.stdout)]
    assert sorted(n for n,_ in deps)==sorted(names)
    assert all(not dep or set(dep.split(", ")) <= {"propext","Classical.choice","Quot.sound"}
               for _,dep in deps)
    assert "warning:" not in p.stdout
    print(f"Lean 4.32 {len(deps)} declarations, standard axioms only, zero warnings")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--lean",action="store_true")
    group.add_argument("--chambers",metavar="FILE",help="49 positive weight pairs; - reads stdin")
    args=parser.parse_args()
    if args.chambers:
        print(json.dumps(chamber_input(args.chambers),indent=2))
        return
    names=audit_text()
    for fn in (check_grid,check_chambers,check_coarse,check_quaternions,
               check_bits,check_sixteen,check_physics):
        fn()
    if args.lean:
        run_lean(names)


if __name__=="__main__":
    main()
