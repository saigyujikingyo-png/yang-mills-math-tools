"""Independent deterministic finite checks for SP. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Window193\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window193\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 13
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def geometry():
    # Independent check of the separator graph, including a deliberately broken control.
    from itertools import product,combinations
    shape=(12,24,2,2)
    sites=list(product(*map(range,shape)))
    def nxt(z,h):return z[:h]+((z[h]+1)%shape[h],)+z[h+1:]
    edges={(z,h):(z,nxt(z,h))for z in sites for h in range(4)}
    faces=[((z,i),(nxt(z,i),j),(nxt(z,j),i),(z,j))for z in sites for i,j in combinations(range(4),2)]
    def comps(pinned):
        dad={e:e for e in edges if e not in pinned}
        def root(e):
            while e!=dad[e]:
                dad[e]=dad[dad[e]]
                e=dad[e]
            return e
        for f in faces:
            left=[root(e) for e in f if e in dad]
            for e in left[1:]:
                dad[e]=left[0]
        return {e:root(e)for e in dad}
    n=miss=good=0
    for shift in (0,13):
        pos={z:(z[0],(z[1]-shift)%24)for z in sites}
        def wall(h,t,x,y):
            return {e for e,(p,q) in edges.items() if pos[p][h]==pos[q][h]==t and x<=pos[p][1-h]<=y and x<=pos[q][1-h]<=y}
        for h in (1,2,3):
            T={e for e,(p,q) in edges.items() if pos[p][0]==pos[q][0] and pos[p][0] in (0,1)}
            H={t:wall(0,t,2,22)for t in (6-h,6,6+h)}
            C={t:{e for e in hs if any(pos[z][1]<=9 or pos[z][1]>=15 for z in edges[e])}for t,hs in H.items()}
            S=T|H[6-h]|H[6+h]|C[6]
            Sp=T|C[6-h]|C[6+h]|C[6]
            M=H[6]-C[6]
            B=(wall(1,2,6-h,6+h)|wall(1,22,6-h,6+h))-S
            for l,r in product((0,1),repeat=2):
                A=set()
                Vs=[]
                for a, t in enumerate((6-h,6)):
                    for x in ((4,7)[a^l], (17,20)[a^r]):
                        D=wall(0,t,x-1,x+1)|wall(0,t+h,x-1,x+1)
                        assert D<=S
                        A|=(wall(1,x-1,t,t+h)|wall(1,x+1,t,t+h))-D
                        Vs.append(wall(1,x,t,t+h)-D)
                V=set().union(*Vs)
                assert sum(map(len,Vs))==len(V) and not V&(A|S|M|B)
                for pins in (S,Sp):
                    g=comps(pins|V)
                    path=bool({g[e] for e in M}&{g[e] for e in B})
                    if pins==S:
                        assert not path
                    else:
                        miss+=path
                g=comps(S|M|A)
                parts=[{g[e]for e in v} for v in Vs]
                assert all(not x&y for x,y in combinations(parts,2))
                assert all(not x&{g[e] for e in B} for x in parts)
                n+=1
                good+=len(faces)*3
    assert n == miss == 24 and good == 497664
    return n, miss, good

def local():
    """An exactly enumerable family of non-product four-channel Wilson-type tests.
    m is binary, a and v have four bits each, b reads v, c is public.
    The graph is c,m -> a -> v -> b, with c also entering each channel.
    """
    rows = [np.array(t, dtype=int) for t in product(range(2), repeat=4)]
    bits = np.stack(rows, axis=0)
    b = np.array([0, 1])
    total = equal = 0
    for seed, c in product(range(19), range(2)):
        rng = np.random.default_rng(71213+2*seed+c)
        ma = rng.integers(1, 8, (2, 16)).astype(float)
        ma /= ma.sum()
        tri = np.where(bits[:, None, :] == bits[None, :, :],
                       rng.integers(2, 16, (1, 1, 4)), 1).astype(float)
        tri /= np.power(tri.prod(-1).sum(1)[:, None, None], .25)
        va = tri.prod(-1)
        # Each local kernel can also be checked without taking a log.
        assert np.max(abs(va.sum(1)-1)) < 2.e-14
        bv = rng.integers(1, 7, (16, 2)).astype(float)
        bv[:, 0] += 30*(bits.sum(-1) >= 2)
        bv /= bv.sum(axis=1)[:, None]
        q = rng.integers(1, 7, (4, 2)).astype(float)
        q /= q.sum(-1)[:, None]
        qs = np.prod([q[j, bits[:, j]] for j in range(4)], axis=0)
        joint = ma[:, :, None, None]*va[None, :, :, None]*bv[None, None, :, :]
        mv, mb = joint.sum(axis=(1, 3)), joint.sum(axis=(1, 2))
        pm = ma.sum(1)
        pmb = mb/mb.sum(axis=0)
        pmv = mv/mv.sum(axis=0)
        pvm = mv/pm[:, None]
        z = np.log(va/qs[None, :])[None, :, :, None]
        J = np.log(pmb/pm[:, None])[:, None, None, :]
        x = (pmb[:, None, None, :]/pmv[:, None, :, None],
             pvm[:, None, :, None]/va[None, :, :, None],
             (qs/mv.sum(0))[None, None, :, None])
        assert abs(joint.sum()-1) < 3.e-14
        for L in x:
            assert abs((joint*L).sum()-1) < 3.e-14
        assert np.max(abs(z-J+sum(np.log(L) for L in x))) < 3.e-14
        for u in (1, 2, 7, 25):
            l = np.maximum(.5-z/u, 0)
            up = (joint*np.maximum(.5-J/u, 0)).sum()+3/u
            assert (joint*l).sum() <= up+1.e-13
        total += joint.size
        equal += 3
    return total, equal


def envelopes():
    # Exact two-ended chain. v is the hidden middle bit. All emissions are positive.
    from collections import defaultdict
    cells = [tuple(x) for x in product(range(2), repeat=8)]
    ncases = maxes = 0
    for rate, skew in product((1, 2, 5, 8), (2, 3, 7)):
        tables = [defaultdict(lambda: [0, 0]) for _ in range(9)]
        for x in cells:
            val = [skew, 1]
            for t, obs in enumerate(x):
                for j in range(2):
                    val[j] *= rate+t+int(obs == j)*(10-t)
            for k, tbl in enumerate(tables):
                for j in range(2):
                    tbl[x[:k]][j] += val[j]
        mass = sum(tables[0][()])
        env = F(0)
        mi = 0.
        for x in cells:
            w = tables[-1][x]
            pred = [[F(s, sum(tbl[x[:k]])) for s in tbl[x[:k]]]
                    for k, tbl in enumerate(tables)]
            env += F(sum(w), mass)*sum(max(row[j] for row in pred) for j in range(2))
            mi += sum(w[j]/mass*math.log(pred[-1][j]/pred[0][j]) for j in range(2))
        assert 1 <= env <= 9 and env <= math.e/(math.e-1)*(1+mi)+1.e-14
        for t in [F(n, 4) for n in range(4, 47)]:
            tail = 0
            for x in cells:
                w = tables[-1][x]
                for j in range(2):
                    for k, tbl in enumerate(tables):
                        cur = tbl[x[:k]]
                        init = tables[0][()]
                        if init[j]*sum(cur)*t.denominator >= t.numerator*cur[j]*mass:
                            tail += w[j]
                            break
            assert t*tail <= mass
            maxes += 1
        ncases += len(cells)*2
    return ncases, maxes


def fourth():
    # A two-level common environment. Check the fourth power before mixing labels.
    seen = 0
    for xs in product(range(5), repeat=4):
        p = [F(x, sum(xs)) for x in xs] if sum(xs) else [F(1, 4)]*4
        tail = [sum(p[i:]) for i in range(1, 4)]
        mean = sum((i*pi for i, pi in enumerate(p)), F())
        assert mean == sum(tail)
        assert mean**4 <= 27*sum(a**4 for a in tail)
        seen += 1
    for j, m in product(range(9), range(2, 19)):
        loss = F(1, m)
        p = F(j, 8)
        four = p*loss**4
        assert (p*loss)**4 <= four
        seen += 1
    return seen


if __name__ == '__main__':
    print("SP6 face graph, deleted endpoint controls, face visits", geometry())
    print("SP7–8 positive rows, normalization identities", local())
    print("SP10–11 fourth moment", fourth())
    print("SP12–15 paths, maximal tails", envelopes())
    if '--lean' in sys.argv:
        lean()
    print("SP OK")
