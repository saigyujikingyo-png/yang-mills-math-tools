"""Finite PSG checks. Standard library only, no data or cache writes."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import os
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Passage250\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Passage250\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 33
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)


def grid():
    moves = 0
    for q in range(3, 42):
        pts = {0} | {2*i for i in range(1-q, q)}
        for s in [1, -1]:
            for i in range(1, q):
                for j in range(2*i, i, -1):
                    old, new = s*j, s*(j-1)
                    assert old in pts and new not in pts
                    a, b = s*(j-2), s*(j+1)
                    assert abs(a-b) == 3 and abs(old-a) == abs(new-b) == 2
                    assert not any(min(a,b) < p < max(a,b) for p in pts-{old})
                    pts.remove(old)
                    pts.add(new)
                    moves += 1
        assert pts == set(range(1-q, q))
        assert all(2*q-p == 2*q+(-p) and -p in pts for p in pts)
    assert moves == sum(q*(q-1) for q in range(3, 42))
    return moves


def shift():
    tr = swap = bgt = 0
    # Non-uniform positive transfer, eigenvectors (1,2), (2,-1).
    for v, cap in product([F(1,7), F(1,2), F(5,6)], [2, 3, 5, 25]):
        def heat(t,i,j):
            return ((1,2)[i]*(1,2)[j]+(2,-1)[i]*(2,-1)[j]*v**t)/5
        z = 1+v**10
        p, q = {}, {}
        pair = []
        for a,b in product(range(2), repeat=2):
            mass = heat(3,a,b)*heat(7,a,b)/z
            for x in range(2):
                p[a,x,b] = heat(1,a,x)*heat(2,x,b)*heat(7,a,b)/z
                q[a,x,b] = heat(2,a,x)*heat(1,x,b)*heat(7,a,b)/z
                assert p[a,x,b] == heat(2,b,x)*heat(1,x,a)*heat(7,b,a)/z
                tr += 1
            assert sum(p[a,x,b] for x in range(2)) == mass
            assert sum(q[a,x,b] for x in range(2)) == mass
            for x,y in product(range(2), repeat=2):
                w = p[a,x,b]*q[a,y,b]/mass
                rev = q[a,x,b]*p[a,y,b]/mass
                r = heat(1,a,x)*heat(2,x,b)/(heat(2,a,x)*heat(1,x,b))
                t = heat(1,a,y)*heat(2,y,b)/(heat(2,a,y)*heat(1,y,b))
                assert w/rev == r/t
                pair.append((w,w/rev))
                swap += 1
        assert sum(p.values()) == sum(q.values()) == sum(t for t,r in pair) == 1
        roots = sorted(p, key=lambda i: p[i]/q[i], reverse=True)
        def roc(x):
            out = 0
            for i in roots:
                b = min(x,q[i])
                out += b*p[i]/q[i]
                x -= b
            return out
        for j in range(33):
            x = F(j,32)
            r = roc(x)
            dual = min(t*x+sum(max(0,p[i]-t*q[i]) for i in p)
                       for t in [0]+[p[i]/q[i] for i in p])
            assert dual == r and x <= r <= 1
            assert roc(2*x) <= 2*r
            for u in [1,2,3]:
                one = sum(p[i]*min(cap,max(1,p[i]/q[i]))**u for i in p)
                two = sum(w*min(cap,max(1,r0))**u for w,r0 in pair)
                assert 2**(u+1)*two >= one
                assert max(0,r-one/F(cap**u))**(u+1) <= one*x**u
                bgt += 1
    return tr, swap, bgt


def sub(a,b):
    return tuple((x-y)%3 for x,y in zip(a,b))


def add(a,b):
    return tuple((x+y)%3 for x,y in zip(a,b))


def weight(a):
    return sum(x != 0 for x in a)


def sign(a):
    return next((1 if x == 1 else -1 for x in a if x),0)


def quotient(n):
    # A repetition subspace in dimension 3 and a self-dual one in dimension 4.
    def proj(a):
        if n == 3:
            return ((a[1]-a[0])%3,(a[2]-a[0])%3)
        return ((a[2]-a[0]-a[1])%3,(a[3]-a[0]+a[1])%3)
    full = list(product(range(3),repeat=n))
    base = list(product(range(3),repeat=2))
    zero = (0,0)
    ker = [a for a in full if proj(a) == zero]
    dual = [a for a in full if all(sum(x*y for x,y in zip(a,b))%3 == 0 for b in ker)]
    assert min(map(weight,ker[1:])) == 3 and len(dual) == len(base)
    rep = {}
    for d in base:
        if d not in rep:
            u = min((a for a in full if proj(a)==d),key=weight)
            rep[d] = u
            rep[sub(zero,d)] = sub((0,)*n,u)
        assert proj(rep[d]) == d and rep[sub(zero,d)] == sub((0,)*n,rep[d])
    counts = ordinary = reports = 0
    for v in [F(1,8), F(1,3), F(2,3), F(7,8), F(63,64)]:
        g, k = {}, {}
        for t in [1,2,3,4,6]:
            y = v**t
            g[t] = {a: ((1+2*y)/3)**(n-weight(a))*((1-y)/3)**weight(a) for a in full}
            k[t] = {d: sum(g[t][a] for a in full if proj(a)==d) for d in base}
            assert sum(k[t].values()) == 1
            assert len(base)*k[t][zero] == sum(y**weight(a) for a in dual)
            for d in base:
                assert abs(len(base)*k[t][d]-1) <= sum(y**weight(a) for a in dual[1:])
                for b in range(3):
                    p = (1+2*y)/3 if b == 0 else (1-y)/3
                    w = sum(g[t][a] for a in full if proj(a)==d and a[0]==b)
                    assert abs(len(base)*w-p) <= p*sum(y**weight(a[1:]) for a in dual[1:])
                    ordinary += 1
        for j,t in [(1,1),(1,2),(2,2),(3,3)]:
            for d in base:
                assert sum(k[j][x]*k[t][sub(d,x)] for x in base) == k[j+t][d]
                counts += 1
        bad = defaultdict(F)
        for a,b in product(full,repeat=2):
            c = add(a,b)
            if c != add(rep[proj(a)],rep[proj(b)]):
                bad[proj(c)] += g[1][a]*g[2][b]
        for d in base:
            jnt = defaultdict(F)
            m, m2 = defaultdict(F), defaultdict(F)
            for x,y in product(base,repeat=2):
                p = k[1][x]*k[1][sub(y,x)]*k[1][sub(d,y)]/k[3][d]
                a,b = (add(rep[t],rep[sub(d,t)]) for t in (x,y))
                assert proj(a) == proj(b) == d
                jnt[a,b] += p
                m[a] += p
                m2[b] += p
            assert sum(jnt.values()) == 1 and m == m2
            err = sum(p for (a,b),p in jnt.items() if a != b)
            assert err <= 2*bad[d]/k[3][d]
            atoms = max(g[3][a]/k[3][d] for a in full if proj(a)==d)
            collision = sum(p*p for p in m.values())
            assert collision <= max(m.values()) <= atoms+bad[d]/k[3][d]
            miss = tie = 0
            for (a,b),p in jnt.items():
                for (aa,bb),q in jnt.items():
                    left, right = sign(sub(a,aa)), sign(sub(b,bb))
                    assert left == -sign(sub(aa,a))
                    tie += p*q*(left==0)
                    miss += p*q*(left!=right)
            assert tie == collision and miss <= 2*err
            reports += 1
    return counts, ordinary, reports


def constants():
    h = F(17,16)**32*32**2/3**16
    assert 2*h < 1 and 3*F(125,128)**64 < 1 and F(65,64)**32 < 2
    assert (1+F(2,3**12))**2 < 3
    for n in range(64,1025,32):
        err = F(1,3**(n//4))
        assert (1-F(1,3**12))*(1-err*3**12)/3/(1+err) >= F(1,4)
        assert 2*h**(n//32) < 1
    total = 0
    for h,t in product([F(19,10),F(2),F(21,10)],[F(0), F(1,4096), F(1,2), F(1)]):
        n = 2048
        u = (1-F(7,8)*t)*h/n
        g = h-(n-1)*u
        a = [u*j for j in range(1,n)]
        b = [(j-F(1,2))*u for j in range(1,n)]+[a[-1]+g*j/n for j in range(1,n)]
        def step(points):
            return max(y-x for x,y in zip([0]+points,points+[h]))
        assert all(0 < v < h for v in a+b) and len(set(a+b)) == len(a+b)
        assert step(b) < F(1,512)
        if t <= F(1,4096):
            assert step(a) < F(1,512)
        if t == 1:
            assert g >= F(3,2)
        total += 1
    return total


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks require Python assertions")
    print("PSG single-slice moves",grid())
    print("PSG ordinary triples / matched swaps / testing bounds",shift())
    for dim in (3,4):
        print("PSG dimension",dim,"convolutions / first components / true bridges",quotient(dim))
    print("PSG moving grids",constants())
    if "--lean" in sys.argv[1:]:
        lean()
