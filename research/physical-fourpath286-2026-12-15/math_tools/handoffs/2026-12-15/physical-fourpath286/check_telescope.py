"""Exact scalar, finite quaternion and support checks for GP and GS.
No Wilson samples or continuum estimates are inferred from this run.
"""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from pathlib import Path
import runpy
import numpy as np

lib = runpy.run_path(str(Path(__file__).with_name("check_path.py")))
path, flip, order, snap = [lib[k] for k in ("path", "flip", "order", "snap")]
quat, adj = lib["quat"], lib["adj"]
rng = np.random.default_rng(286022)
counts = Counter()


def gp():
    for n in range(1, 65):
        for sign in (-1, 1):
            x = (F(3, 5), F(sign*4, 5), F(0), F(0))
            z = tuple(F((n*i*17 % 23) - 11, i+1) for i in range(1, 5))
            r = sum(t*t for t in z)
            y = tuple(2*t/(1+r) for t in z)
            assert sum(t*t for t in y) <= 1
            assert 1 - sum(a*b for a,b in zip(x,y)) == sum((a-b)**2 for a,b in zip(x,z))/(1+r)
            assert abs(2*(1-r)/(1+r)**2) <= 2
            assert (1-F(4, 8*n))**n >= F(1, 2)
            counts["GP1 exact"] += 1
    # A product sign rule suffices to test the common-shift algebra.
    # Rational unit quaternions, 8 symmetric displacements in each edge.
    from itertools import permutations
    axes = [np.array(y) for y in set(permutations((0,0,0,1)))]
    offsets = [e*a for e in axes for a in (-.125,.125)]
    xs = [np.array([1.,0.,0.,0.]), np.array([0.,0.,0.,-1.])]
    for x,y in product(xs, repeat=2):
        for g in [lambda v:v[0] + .4*v[2]**2, lambda v:np.sin(v[0]+2*v[3])]:
            mu = lambda a: np.mean([g(a+e) for e in offsets])
            a,b = mu(x),mu(y)
            da = np.array([g(x+e)-a for e in offsets])
            db = np.array([g(y+e)-b for e in offsets])
            for s in (-1,1):
                # z=x+y+e, a_x uses y+e, a_y uses x+e.
                cost = np.mean(np.exp(s*(da+db)/2))
                assert cost <= np.sqrt(np.mean(np.exp(s*da))*np.mean(np.exp(s*db))) + 1e-13
                assert np.mean(np.exp(s*(a-b+(da-db)/2))) >= np.exp(s*(a-b))-1e-13
                counts["GP4 shared noise"] += 1
    for _ in range(128):
        masks = rng.integers(0,2,(9,16))
        masks[:,0] = 1
        inc = masks/np.sqrt(masks.sum(axis=1)[:,None])
        op = np.linalg.eigvalsh(inc@inc.T)[-1]
        assert op <= masks.sum(axis=0).max()+1e-12
        counts["GP6 Gram"] += 1


def fan():
    # Cost of both shared spokes includes their nesting.
    for d in range(1,131):
        w = int(np.ceil(d**.5))
        for b in (1,d,2*d):
            used = Counter()
            for z in range(1,w+1):
                for point in range(b):
                    used[0,z,point] += 1
                for side in (1,2):
                    for point in range(z):
                        used[side,0,point] += 1
            num = sum(c*c for c in used.values())
            assert num == b*w + 2*sum(j*j for j in range(1,w+1))
            assert num <= b*w + 2*w**3
            counts["GS2 nested"] += 1
    for a,b,w in product(range(1,5),range(1,6),range(1,5)):
        groups = {}
        for i,j,k in product(range(2*a+1), range(2*b+1), range(2*w+2)):
            base = i%(a+1),j%(b+1),k%(2*w+1)
            keys = {(l,x,k+r,0) for l in range(i,i+a)
                    for x in range(j,j+b) for r in range(1,w+1)}
            keys |= {(l,x,y,1) for l in range(i,i+a)
                     for x in [j,j+b] for y in range(k,k+w)}
            group = groups.setdefault(base,set())
            assert not group.intersection(keys)
            group.update(keys)
            counts["GS1 groups"] += 1
    for h in [2**j for j in range(1,31)]:
        ds = [2**j for j in range(h.bit_length()-1)]
        assert sum(1/d**.25+d/(64*h) for d in ds)<7
        assert sum((u*64*h)**.5 for u in ds) < 64*h
        counts["GS3 geometric"] += 1


def stacks():
    for s in [128,256,512,1024,2048]:
        h = s//64
        ds = [2**j for j in range(1,h.bit_length())]
        for _ in range(26):
            j,t = int(rng.integers(s//2-2,2*s+3)),int(rng.integers(-2*s,2*s))
            v = (j,t,0,0)
            g = v
            later = []
            for u in ds:
                new = snap(g,rng.integers(u,size=4),u)
                later.extend(path(g,new))
                g = new
            earlier = []
            p = (0,0,g[2],g[3])
            taken = [set(),set()]
            for u in ds:
                target = tuple(int(x) for x in rng.integers(u//2,u,2))+p[2:]
                earlier += path(p,target,(0,1))
                for axis,m in enumerate((max(1,u//4),u//2)):
                    segment = set(range(p[axis],target[axis]))
                    assert not segment.intersection(taken[axis])
                    taken[axis].update(segment)
                    assert len(segment) <= 4*m
                    counts["GS4 disjoint"] += 1
                p = target
            assert g[0]>=h>p[0]
            earlier += path(p,g,(1,0))
            full = earlier+flip(later)
            for key,_ in full:
                if key[1]<2 and (key[0][0] or not key[1] or key[0][1]==0):
                    for d in (0,1):
                        assert order(key)<order((v,d))
                        counts["GS5 order"] += 1
            # Genuine transported product comparison, shifted by a
            # tangential displacement in axial gauge.
            quats = {}
            def evaluate(edges,shift):
                out = np.array([1.,0.,0.,0.])
                for (loc,axis),sgn in edges:
                    key = (loc[0],loc[1],loc[2]+shift,loc[3],axis)
                    if key not in quats:
                        q = rng.normal(size=4)
                        quats[key]=q/np.linalg.norm(q)
                    q = quats[key]
                    out=quat(out,q if sgn==1 else adj(q))
                return out
            if s<=512:
                segs = []
                for k,e in enumerate(earlier):
                    if k==0 or earlier[k-1][0][1]!=e[0][1]:
                        segs.append([])
                    segs[-1].append(e)
                diff = lambda arc: np.linalg.norm(evaluate(arc,0)-evaluate(arc,h))
                assert diff(earlier) <= sum(map(diff,segs))+1e-10
                counts["GS5 quaternion"] += 1
    for n in range(1,140):
        # Exact majorants with log2 replacing log.
        assert sum((1+j)*(1+n-j) for j in range(n+1)) <= (1+n)**3
        w = sum(F(4**(n-j),2**(6*(n-j))) for j in range(n+1))
        assert w<=F(16,15)
        counts["GS8 weights"] += 1


if __name__ == "__main__":
    gp()
    fan()
    stacks()
    print(dict(counts))
