#!/usr/bin/env python3
"""Deterministic finite checks for NW, round 187. No sampling or network."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from math import pi, sin, cos, asinh, exp, tanh
import json
import os
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PAIRS = tuple(combinations(range(4), 2))
G = tuple(range(8))


def dot(x, y):
    return (x & y).bit_count() % 2


def span(basis):
    a = {0}
    for x in basis:
        a |= {x ^ y for y in a}
    return a


def wedge(x, y):
    return sum(((((x >> i) & (y >> j)) ^ ((x >> j) & (y >> i))) & 1) << k
               for k, (i, j) in enumerate(PAIRS))


def rows(v):
    return [sum(1 << (i ^ j ^ a) for k, (i, j) in enumerate(PAIRS)
                if a in (i, j) and (v >> k) & 1) for a in range(4)]


def rank(v):
    return len(span(rows(v))).bit_length()-1


def trans(v, a, b):
    return v ^ wedge(1 << a, rows(v)[b])


def legal(v, w, a):
    """Same static graph, changed electric row belongs to its row space."""
    p, q = rows(v), rows(w)
    mask = 15 ^ (1 << a)
    static = [p[b] & mask for b in range(4) if b != a]
    return (static == [q[b] & mask for b in range(4) if b != a]
            and p[a] ^ q[a] in span(static))


def check_switch():
    graphs = range(64)
    count = Counter(rank(v) for v in graphs)
    assert count == {0: 1, 2: 35, 4: 28}
    for v in graphs:
        reach = {v}
        while True:
            step = {trans(m, a, b) for m in reach for a in range(4)
                    for b in range(4) if a != b}
            if step <= reach:
                break
            reach |= step
        assert reach == {w for w in graphs if rank(w) == rank(v)}
        for a in range(4):
            for b in range(4):
                if a != b:
                    assert legal(v, trans(v, a, b), a)
    routes = 0
    for a, h in product(range(4), repeat=2):
        if a == h:
            continue
        t, y = 1 << a, 1 << h
        for g in range(1, 16):
            if g & t or g == y:
                continue
            b = g & ~y
            trail = [wedge(t, g), wedge(t, b), wedge(t ^ y, b), wedge(y, b)]
            assert all(rank(m) == 2 for m in trail)
            assert all(legal(m, n, k) for m, n, k in zip(trail, trail[1:], (h, h, a)))
            m = trail[-1]
            assert legal(m, m ^ wedge(t, b), a)
            routes += 1
    assert routes == 72
    # A spatial slit by one coordinate cannot remove twists on the other axes.
    assert not legal(wedge(1, 2), wedge(1, 8), 2)
    # Integer basis for a rational slope period r/2=p/q.
    from math import gcd
    trials = 0
    for p, q in product(range(1, 17), repeat=2):
        if gcd(p, q) != 1:
            continue
        u = next(i for i in range(q+1) if (1-i*p) % q == 0)
        v = (1-u*p)//q
        assert u*p+v*q == 1 and u*(-p)-q*v == -1
        assert (q*Q(p,q)-p, q*Q(p,q)+p) == (0, 2*p)
        assert Q(1,q)*2*p == 2*Q(p,q)
        trials += 1
    print(f"Switch   rank census {dict(count)}, 768 row steps, {routes} paths, {trials} bases")


def check_kernel():
    # A positive two-state kernel with a suppressed odd eigenvalue.
    # A signed arbitrary insertion has absolute value bounded entrywise by T.
    tested = 0
    for e, o in ((Q(1), Q(1, 16)), (Q(9, 8), Q(1, 4)), (Q(1), Q(0))):
        k = [[(e + (-1)**(i ^ j)*o)/2 for j in (0, 1)] for i in (0, 1)]
        for policy in product((-1, 0, 1), repeat=4):
            val = sum(k[i][j]*policy[2*i+j]*(k[j][i]-k[j][1-i])
                      for i, j in product((0, 1), repeat=2))
            assert abs(val) <= 2*e*o
            tested += 1
    for i in range(1, 81):
        x = Q(i, 37)
        a, b = x, x**7
        assert a**2 <= 4*a*b + 4*(a-b)**2
        assert (a-b)**2 == x**2-2*x**8+x**14
    print(f"Trace    {tested} bounded signed kernels, 80 short-time roots")


def state_report(i, left, right, hidden=False):
    # Deliberately contaminate each side of a slot differently.
    u = Q(1, 2) if hidden else {
        (False, False): Q(5, 6), (True, False): Q(2, 7),
        (False, True): Q(6, 11), (True, True): Q(1, 3)}[left, right]
    return (u, 1-u) if i == 0 else (1-u, u)


def path_tables(beta, hidden=False):
    # Exact sum of all antiperiodic paths of T=[[1,beta],[beta,1]].
    # Different initial states and all 128 subsets of odd parity.
    n = 8
    tables = Counter()
    ordinary = Q(0)
    one_jump = Counter()
    for mask in range(1 << n):
        k = mask.bit_count()
        wt = beta**k
        if k % 2 == 0:
            ordinary += 2*wt
            continue
        changed = [bool((mask >> j) & 1) for j in range(n)]
        j = changed.index(True)
        for start in range(2):
            states = [start]
            for b in changed:
                states.append(states[-1] ^ b)
            assert states[-1] == start ^ 1
            if k == 1:
                one_jump[start, j] += wt
            for s in (2, 4):
                def report(r):
                    return state_report(states[r], changed[r-1], changed[r], hidden)
                a, b = report(0), report(s)
                tags = {7: "near-left-0", 0: "near-right-0",
                        s-1: "near-left-s", s: "near-right-s"}
                tag = tags.get(j, "inside" if j < s else "outside") if k == 1 else "multiple"
                for x, y in product(range(2), repeat=2):
                    tables[s, tag, x, y] += a[x]*b[y]*wt
    assert ordinary == (1+beta)**8+(1-beta)**8
    for state, j in product(range(2), range(8)):
        assert one_jump[state, j] == beta
    for s in (2, 4):
        assert sum(w for (q, _, _, _), w in tables.items() if q == s) == (
            (1+beta)**8-(1-beta)**8)
    tags = {t for _, t, _, _ in tables}
    sigma = [state_report(i, False, False, hidden) for i in range(2)]
    tv = Q(0)
    for x, y in product(range(2), repeat=2):
        def diff(tag):
            return tables[4, tag, x, y]-tables[2, tag, x, y]
        assert all(diff(t) == 0 for t in tags if t.startswith("near"))
        assert diff("inside") == 2*beta*sum(sigma[i][x]*sigma[i ^ 1][y] for i in range(2))
        assert diff("outside") == -2*beta*sum(sigma[i][x]*sigma[i][y] for i in range(2))
        cov = sum(8*beta*(sigma[i][x]-sigma[1-i][x])*(sigma[i][y]-sigma[1-i][y])
                  for i in range(2))
        assert sum(diff(t) for t in tags if t != "multiple") == -cov/8
        tv += abs(sum(diff(t) for t in tags))
    assert (tv == 0) == hidden
    return tv, ordinary


def check_slots():
    for s in (2, 4):
        near = {0, 7, s-1, s}
        inside = set(range(s))-near
        outside = set(range(8))-set(range(s))-near
        assert (len(inside),len(outside)) == (s-2, 8-s-2)
        for j in outside | inside:
            p = (0-j-1) % 8
            q = (s-j-1) % 8
            assert 1 <= p <= 6 and 1 <= q <= 6
            assert Q(abs(p-q),8)+Q(1,16) <= Q(9,16)
            assert (q < p) == (j in inside)
    for k in (8, 16, 32, 64):
        b = Q(1,k)
        for hidden in (True, False):
            tv, ordinary = path_tables(b, hidden)
            assert 2 < ordinary < 4
            if not hidden:
                assert tv >= 2*b
    print("Windows  2048 paths with unequal endpoint contamination, near cancellation and NW21")


def check_orbits():
    dual = [set(k for k in G if mask >> k & 1) for mask in range(1, 256, 2)]
    dual = [a for a in dual if span(a) == a]
    assert len(dual) == 16
    straight = diagonal = 0
    for w in dual:
        stab = {v for v in G if all(dot(a, v) == 0 for a in w)}
        assert len(stab)*len(w) == 8
        for g in G:
            eligible = [a for a in w if dot(a, g)]
            if g in stab:
                assert not eligible
                continue
            assert 2*len(eligible) == len(w)
            if eligible == [7]:
                assert w == {0, 7} and all((g ^ v) in stab for v in (1,2,4))
                diagonal += 1
            else:
                a = next(a for a in eligible if a != 7)
                y = next(b for b in (1,2,4) if not a & b)
                assert g & ~y and not dot(a,y)
                straight += 1
    # Exact signed posteriors on a mixture of regular orbits.
    weights = [Q(2,15), Q(1,3), Q(8,15)]
    channels = [[Q(2,3),Q(1,3)], [Q(1,5),Q(4,5)], [Q(1,2),Q(1,2)]]
    reliab = [Q(1,6), Q(5,8), Q(3,4)]
    rates = [Q(1,17), Q(1,23), Q(1,31)]
    ys = list(product(range(2), repeat=2))
    def law(o, i, y):
        loc, s = y
        return channels[o][loc]*(1+(-1)**(s ^ i)*reliab[o])/2
    def psi(o, i, a):
        return (-1)**i if o == a else 0
    p = {y: sum(weights[o]*law(o, i, y)/2 for o, i in product(range(3),range(2))) for y in ys}
    f = {(a,y): sum(weights[o]*psi(o,i,a)*law(o,i,y)/2
                    for o,i in product(range(3),range(2))) / p[y]
         for a,y in product(range(3),ys)}
    d = [sum(p[y]*f[o,y]**2 for y in ys)/weights[o] for o in range(3)]
    assert all(sum(abs(f[o,y]) for o in range(3)) <= 1 for y in ys)
    assert all(sum(f[o,y]*law(o,i,y) for y in ys) == (-1)**i*d[o]
               for o,i in product(range(3),range(2)))
    tensor = {(y,z): sum(2*rates[o]*(law(o,0,y)-law(o,1,y))*(law(o,0,z)-law(o,1,z))
                         for o in range(3)) for y,z in product(ys,repeat=2)}
    val = sum(tensor[y,z]*f[a,y]*f[a,z] for y,z,a in product(ys,ys,range(3)))
    assert 8*sum(rates[o]*d[o]**2 for o in range(3)) <= val <= sum(map(abs,tensor.values()))
    print(f"Orbits   16 stabilizers, {straight} straight and {diagonal} diagonal cases, posterior tensor")


def strip_scores(data):
    """Exact NW25 on a finite two-bit equivariant report."""
    def rat(x):
        if type(x) not in (str, int):
            raise ValueError("Use integers and rational strings.")
        return Q(x)
    m = [[rat(x) for x in row] for row in data["weights"]]
    X = rat(data["X"])
    n = len(m)
    if X <= 0 or n == 0 or any(len(row)!=n or min(row)<0 for row in m):
        raise ValueError("Need positive X and square nonnegative weights.")
    e = list(range(n))
    u, v = data["flips"]
    if any(len(f)!=n or any(type(t) is not int or not 0 <= t < n for t in f)
           for f in (u, v)):
        raise ValueError("Need two zero-based permutations.")
    if any(u[u[i]] != i or v[v[i]] != i or u[v[i]] != v[u[i]] for i in e):
        raise ValueError("Permutations must be commuting involutions.")
    if any(m[f[i]][f[j]] != m[i][j] for i,j,f in product(e,e,(u,v))):
        raise ValueError("Joint weights must be invariant under simultaneous flips.")
    t = [sum(row) for row in m]
    if min(t) <= 0 or [sum(row) for row in zip(*m)] != t:
        raise ValueError("Both marginals must agree and be positive.")
    z = sum(t)
    result = {}
    for a in range(4):
        val = Q(0)
        for i,j in product(e,repeat=2):
            orbit = [i,u[i],v[i],u[v[i]]]
            k = sum((-1)**dot(a,b)*m[orbit[b]][j] for b in range(4))*z/(4*t[i]*t[j])
            g = min(2*X,max(-2*X,k))
            val += 2*m[i][j]*g/z-g*g*t[i]*t[j]/z**2
        result[f"{a&1}{a>>1}"] = str(val)
    return result


def check_scores():
    examples = 0
    for n in (4,8,12):
        for a,b in ((0,1),(1,0),(2,3),(7,13)):
            m = [[b+a*int(i==j) for j in range(n)] for i in range(n)]
            data = {"X":2*n, "weights":m, "flips":[[i^k for i in range(n)] for k in (1,2)]}
            actual = strip_scores(data)
            r = Q(a,a+b*n)**2
            assert Q(actual["00"]) == 1+(n//4-1)*r
            assert all(Q(actual[slot]) == n//4*r for slot in ("10","01","11"))
            examples += 1
    data = {"X":1,"weights":[[int(i==j) for j in range(12)] for i in range(12)],
            "flips":[[i^k for i in range(12)] for k in (1,2)]}
    assert set(strip_scores(data).values()) == {"8/3"}
    for k in range(1, 7):
        n = 2**k
        r = n-1
        # Kernel of the nonconstant Walsh characters. The auxiliary b-bit
        # changes the sign and leaves the L1 norm unchanged.
        norm = sum(abs(sum((-1)**dot(j,u^v) for j in range(1,n)))
                   for u,v in product(range(n), repeat=2))
        assert Q(4*norm,n*n) == Q(8*r, r+1)
    print(f"Scores   {examples} exact Haar-marginal tables and clipping, 6 Walsh checks")


def check_fills():
    # In the x,y,z torus an edge is a start vertex and positive direction.
    def move(v, h, n=1):
        a = list(v)
        a[h] = (a[h]+n) % L
        return tuple(a)
    def walk(steps, offset):
        v = (0,offset,0)
        edges = set()
        for dim, s in steps:
            u = move(v,dim,s)
            edges ^= {(v if s==1 else u,dim)}
            v = u
        assert v == (0,offset,0)
        return edges
    def face(v,i,j):
        assert i != j
        return {(v,i),(v,j),(move(v,i),j),(move(v,j),i)}
    def sign(edges):
        return (-1)**sum((17*x+5*y+23*z+7*j+x*y+y*z+j*z) % 13 < 6
                         for (x,y,z), j in edges)
    cnt = 0
    for L in (8,16,32,64):
        for steps in ([(0,1)]*L, [(2,1)]*L, [(1,1),(2,-1)]*L):
            start, stop = walk(steps,0), walk(steps,L//4)
            bd = set()
            p = 1
            swept = 0
            for u,d in start:
                if d==1:
                    continue
                for k in range(L//4):
                    w = face(move(u,1,k), d, 1)
                    bd ^= w
                    p *= sign(w)
                    swept += 1
            assert bd == start ^ stop
            assert p == sign(start)*sign(stop)
            assert swept <= 2*L*(L//4)
            cnt += 1
    print(f"Filling  {cnt} mod-two annuli, including the (1,-1) winding")



def check_overlaps():
    # Joint character columns on the same finite four-axis root.
    # Each allowed nonzero character has one column in every admissible axis.
    # Axis-dependent extra signs vary the cross inner products.
    rows16 = [(v, z) for v in range(16) for z in range(8)]
    for t in range(9):
        def sign(i, chi, v, z):
            return (-1)**(dot(v, chi) ^ (z<t and i % 2 == 1 and chi != 0))
        loss = Q(0)
        cross = Q(0)
        for i,j in combinations(range(4), 2):
            chars = [h for h in range(16) if not (h & ((1 << i) | (1 << j)))]
            assert len(chars)==4
            for h in chars:
                inner = Q(sum(sign(i,h,v,z)*sign(j,h,v,z) for v,z in rows16),len(rows16))
                cross += inner**2
                loss += (1-inner**2)/2
        assert 4*loss == (16*8-48)-(4*8+2*cross)
    print("Overlap  9 joint roots, 54 ordinary axis pairs, 216 common-character columns")


def check_physics():
    v = [1/tanh(pi*s/32) for s in (1,3)]
    bound = 4*v[0]*v[1]/sum(v)**2
    assert 0 < bound**3 < bound < 1 and 4*pi < 32
    assert Q(4,3)**3 == Q(64,27)
    n = 256
    rates = []
    for ratio in (1,8,64):
        N = n*ratio
        d = 4*sin(pi/N)**2
        R = (2/d)/sum((1+cos(pi*k/2))/(d+4*sin(pi*k/n)**2) for k in range(n))
        E = 2*n*asinh(sin(pi/N))
        rates.append((E,R))
    assert rates[0][1] <= 2/3 and rates[-1][1] > 0.999
    assert abs(rates[0][0]-2*pi)<0.001 and rates[-1][0]<0.1
    assert 2-40*Q(1,20)==0
    for q in (Q(1,3),Q(1,2),Q(4,5)):
        assert (1+3*q)*(1+3*q**3)-(1+3*q*q)**2 == 3*q*(1-q)**2 > 0
    assert tanh(1)**32 < tanh(1)**8 and abs(8*sin(pi/4)**2-4)<1e-14
    a,b,u,w = 2,3,1,4
    a,b = a*exp(-u),b*exp(-w)
    assert abs((a+b)*(a*u*u+b*w*w)-(a*u+b*w)**2-a*b*(u-w)**2)<1e-14
    print("Controls U(1) %.6f, three copies %.6f, R %.6f to %.6f, BZ, thermal, Ising, UV" %
          (bound, bound**3, rates[0][1],rates[-1][1]))


def audit():
    doc=(HERE/"README.md").read_text()
    tags=re.findall(r"\\tag\{NW(\d+)\}",doc)
    assert tags == list(map(str,range(1,34))), tags
    for a,b in ((r"\(",r"\)"),(r"\[",r"\]"),(r"\begin{",r"\end{")):
        assert doc.count(a)==doc.count(b)
    links=re.findall(r"\]\(([^)]+)\)",doc)
    assert all((HERE/link.split("#")[0]).is_file() for link in links)
    lean=(HERE/"Audit.lean").read_text()
    names=re.findall(r"^theorem (\w+)",lean,re.M)
    assert not re.search(r"\b(axiom|unsafe|native_decide|admit|sorry)\b",lean)
    assert names == re.findall(r"^#print axioms Weld187\.(\w+)",lean,re.M)
    assert len(names)==len(set(names))>0
    print(f"Audit    {len(tags)} displays, {len(links)} local links, {len(names)} checked declarations")
    return names


def run_lean(names):
    core=HERE.parents[3]/"VerifiedCore"
    tc=(core/"lean-toolchain").read_text().strip()
    assert tc=="leanprover/lean4:v4.32.0"
    libs=sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in str(p) for p in libs)
    p=subprocess.run(["elan","run",tc,"lean","-j2","-DwarningAsError=true","Audit.lean"],
                     env=dict(os.environ,LEAN_PATH=os.pathsep.join(map(str,libs))),
                     cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    deps=re.findall(r"'Weld187\.(\w+)' depends on axioms: \[([^\]]+)\]",p.stdout)
    deps+=[(n,"") for n in re.findall(r"'Weld187\.(\w+)' does not depend on any axioms",p.stdout)]
    assert sorted(n for n,_ in deps)==sorted(names)
    assert all(not dep or set(dep.split(", ")) <= {"propext","Classical.choice","Quot.sound"}
               for _,dep in deps)
    assert "warning:" not in p.stdout
    print(f"Lean     4.32, {len(names)} declarations, standard axioms only, zero warnings")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--lean",action="store_true")
    mode.add_argument("--strip",metavar="FILE",help="JSON finite table, use - for stdin")
    args=parser.parse_args()
    if args.strip:
        data=json.load(sys.stdin) if args.strip=="-" else json.loads(Path(args.strip).read_text())
        print(json.dumps(strip_scores(data),ensure_ascii=False))
        return
    names=audit()
    for f in (check_switch,check_kernel,check_slots,check_orbits,check_scores,
              check_fills,check_overlaps,check_physics):
        f()
    if args.lean:
        run_lean(names)


if __name__=="__main__":
    main()

