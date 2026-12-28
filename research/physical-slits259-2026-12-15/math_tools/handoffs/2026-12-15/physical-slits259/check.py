"""Offline checks of the SWL finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product, combinations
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
    results = re.findall(r"'Slits259\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Slits259\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 34
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def close(a, b, tol=2.e-11):
    assert np.all(np.isfinite(np.asarray(a))) and np.all(np.isfinite(np.asarray(b)))
    assert np.max(np.abs(np.asarray(a) - np.asarray(b))) < tol, (np.shape(a), np.shape(b))


class Law:
    """Positive binary-vector law. Marginals lifted to the original support."""
    def __init__(self, p):
        assert p.ndim == 1 and np.min(p)>0 and abs(p.sum()-1)<1.e-12
        self.p = p
        self.n = len(p).bit_length()-1
        assert len(p)==2**self.n
        self.full = len(p)-1
        self.probs = {}

    def mass(self, a):
        if a not in self.probs:
            i = np.arange(len(self.p)) & a
            self.probs[a] = np.bincount(i, weights=self.p)[i]
        return self.probs[a]

    def cond(self, a, b=0):
        return self.mass(a|b)/self.mass(b)

    def info(self, a, b, s=0):
        assert not (a&b or a&s or b&s)
        return np.log(self.cond(a,b|s)/self.cond(a,s))

    def mean(self, g):
        return self.p @ g

    def raw(self, z):
        assert sum(z)==self.full
        return np.log(self.p)-sum(np.log(self.cond(a,z[i-1])) for i,a in enumerate(z))

    def open(self, blocks, index):
        z = blocks[index:]+blocks[:index]
        j, rest = z[0], z[1:]
        left, right = rest[-1], rest[0]
        q = self.mass(right)*self.cond(j,left|right)
        for i in range(1,len(rest)):
            q *= self.cond(rest[i],rest[i-1])
        close(q.sum(),1)
        f = np.log(self.p/q)
        v, w = self.info(left,right), self.info(left,right,j)
        close(f,self.raw(blocks)+v-w)
        chain = self.info(j,sum(rest[1:-1]),left|right)
        for i in range(2,len(rest)):
            chain += self.info(rest[i],sum(rest[:i-1]),rest[i-1])
        close(f,chain)
        # Deliberately choose non-marginal product factors.
        c = np.max(self.mass(left|right))*2**((left|right).bit_count())
        assert self.mean(np.exp((v-w)/2))<=math.sqrt(c)+1.e-12
        law = Law(q)
        close(law.mass(left),self.mass(left))
        close(law.mass(right),self.mass(right))
        if len(z)==4:
            close(self.raw(z),self.info(j,z[2],left|right)+self.info(left,right,z[2])+w-v)
        return law,f,c

    def total(self, sets):
        s = self.full-sum(sets)
        return np.log(self.p/self.mass(s))-sum(np.log(self.cond(z,s)) for z in sets)

def wall_cases():
    rng = np.random.default_rng(77007003)
    cuts = layouts = policies = trees = splits = 0
    for n in range(6,11):
        z = [1<<i for i in range(n)]
        for trial in range(10):
            x = rng.integers(1,500,size=1<<n).astype(float)**(1+trial%4)
            if trial%3==1:
                x[np.arange(1<<n)%3==1] *= 1.e-5
            p = Law(x/x.sum())
            u = p.raw(z)
            cand = [[z[a],z[b]] for a,b in combinations(range(n),2) if 3<=b-a<=n-3]
            if n>=9:
                cand.append([1,8,64])
            if n>7:
                cand.append([3,48])
            scores = [np.zeros_like(x)]+[p.total(seq) for seq in cand]
            win = np.argmax(scores,axis=0)
            best = np.maximum.reduce(scores)
            prob = np.bincount(win,weights=p.p)
            ent = -sum(v*math.log(v) for v in prob if v>0)
            for j in range(n):
                q,f,c = p.open(z,j)
                cuts += 1
                close(p.mean(np.exp(-f)),1)
                assert p.mean(best)<=p.mean(f)+max(map(len,cand))*ent+1.e-12
                assert p.mean(np.exp(-u/2))<=math.sqrt(c)+1.e-12
                for seq,t in zip(cand,scores[1:]):
                    h = len(seq)
                    s = p.full-sum(seq)
                    close(q.total(seq),0)
                    diff = np.log(p.mass(s)/q.mass(s))
                    for v in seq:
                        diff += np.log(p.cond(v,s)/q.cond(v,s))
                    close(t+diff,f)
                    assert p.mean(t)<=p.mean(f)+1.e-12
                    assert p.mean(np.exp((t-f)/h))<=1+1.e-12
                    assert p.mean(np.exp((t-u)/(h+1)))<=c**(1/(h+1))+1.e-12
                    close(t,sum(p.info(v,sum(seq[:i]),s) for i,v in enumerate(seq[1:],1)))
                    layouts += 1
            for start in range(n):
                kk = z[start:]+z[:start]
                work = np.zeros_like(x)
                while len(kk)>4:
                    i = int(rng.integers(len(kk)-1))
                    a,x1,x2,b = kk[i-1],kk[i],kk[i+1],kk[(i+2)%len(kk)]
                    new = kk[:i]+[x1|x2]+kk[i+2:]
                    inc = p.info(a,x2,x1)+p.info(x1,b,x2)
                    close(p.raw(kk)-p.raw(new),inc)
                    assert p.mean(inc)>=-1.e-12
                    work += inc
                    kk = new
                    splits += 1
                close(work,u-p.raw(kk))
                cut,f,c = p.open(kk,0)
                two = [kk[0],kk[2]]
                close(cut.total(two),0)
                assert p.mean(np.exp((p.total(two)-u+work)/3))<=c**(1/3)+1.e-12
                trees += 1
            # A deliberately nonuniform conditional disclosure rule.
            a,b = cand[0]
            s = p.full-a-b
            q,f,_ = p.open(z,trial%n)
            policy = 0.02 + 0.96*rng.random(len(x))
            reveal = leak = st = sel = old = 0.0
            for rep in (policy,1-policy):
                w = p.mean(rep)
                p1 = Law(rep*p.p/w)
                kd = p1.mean(np.log(rep/w))
                kt = p1.mean(p1.total([a,b]))
                leak += w*kd
                sel += w*kt
                old += w*p1.mean(p.total([a,b]))
                reveal += w*p1.mean(np.log(p1.mass(s)/q.mass(s)))
                st += w*sum(p1.mean(np.log(p1.cond(y,s)/q.cond(y,s))) for y in (a,b))
                assert p1.mean(p.total([a,b])-f)<=2*kd+1.e-12
            close(reveal+st+sel,p.mean(f)+leak)
            close(old,p.mean(p.total([a,b])))
            policies += 1
    print("SWL  seams, multi-slit checks, conditional reports, trees, merges",
          cuts,layouts,policies,trees,splits)

def equal_mesh():
    rng = np.random.default_rng(428106)
    meshes = coeff = averaged = 0
    for n in (4,6,8,9,10,12):
        bits = np.arange(1<<n)
        for _ in range(4):
            wt = rng.integers(1,6,size=len(bits))**4
            m = 0.
            for i in range(n):
                m += wt[bits]
                bits = (bits>>1) | ((bits&1)<<(n-1))
            p = Law(m/m.sum())
            h = np.array([-p.mean(np.log(p.mass((1<<i)-1))) for i in range(n+1)])
            cs = -np.diff(h,n=2)
            assert min(cs)>=-1.e-12
            for width in range(1,n//4+1):
                if n%width:
                    continue
                val = n//width*(h[2*width]-h[width])-h[-1]
                j = np.arange(1,n)
                row = n//width*np.clip(j-width,0,width)-j
                close(val,cs @ row)
                shifted = []
                formula = np.log(p.p)
                for i in range(n):
                    key = sum(1<<((i+j)%n) for j in range(width))
                    nxt = sum(1<<((i+width+j)%n) for j in range(width))
                    formula += (np.log(p.mass(key))-np.log(p.mass(key|nxt)))/width
                    if i<width:
                        group = [sum(1<<((a+i+j)%n) for j in range(width))
                                 for a in range(0,n,width)]
                        sc = p.raw(group)
                        close(p.mean(sc),val)
                        shifted.append(sc)
                        if n==4*width:
                            pq,f,c = p.open(group,0)
                            close(pq.total([group[0],group[2]]),0)
                            # Actual separated subslits inside opposite blocks.
                            score = p.total([group[0]&-group[0],group[2]&-group[2]])
                            assert p.mean(np.exp((score-sc)/3))<=c**(1/3)+1.e-11
                close(np.mean(shifted,axis=0),formula)
                cost = p.mean(np.maximum(0,-shifted[0]))
                for base,hi in product((0,.01,.1,.2),(.08,.3,1,5)):
                    assert p.mean(formula>base)>=p.mean(shifted[0]>hi)-(base+cost)/hi-1.e-11
                    averaged += 1
                meshes += 1
    for n in range(4,101):
        prev = None
        for r in range(1,n//4+1):
            # Integer coefficients for n consecutive edge-count units.
            row = [F(n,r)*min(r,max(i-r,0))-i for i in range(1,n)]
            assert all(x<=0 for x in row[:r])
            if prev:
                assert all(u>=v for u,v in zip(prev,row))
                assert row[:r-1]==prev[:r-1] and row[2*r-1:]==prev[2*r-1:]
            prev = row
            coeff += len(row)
    print("SWL  equal length/phase tests, scalar coefficient entries, tails",
          meshes,coeff,averaged)


def examples():
    ratios = unnorm = witness = subsets = 0
    for n in range(4,13):
        for m in range(2,19):
            for a in (F(1,23),F(1,2),F(8,9)):
                stay = 1-a + a/m
                # Trace from power recursion and common-label projection.
                ret = F(1)
                for _ in range(n):
                    ret = stay*ret+a/m*(1-ret)
                assert m*ret == 1+(m-1)*(1-a)**n > 1
                unnorm += 1
                only = a+(1-a)*m
                assert only+(m-1)*a==m
                assert only/m**n+(m-1)*a/m**n==F(1,m**(n-1))
                subsets += 1
    for h in range(2,12):
        for power in range(2,26):
            e = F(1,2**power)
            pi = (1-e*e)*e+e*e/(2**h)
            pm = (1-e*e)*e+e*e/2
            report = pi/2
            assert pm>=pi and pm<=2*pi
            assert (pi/(pm**h))/(pi*2**h)==1/(2*pm)**h
            L = math.log(1/float(report))
            ratio = -h*math.log(2*float(pm))/L
            assert h*(1-math.log(8)/L)-1.e-12<=ratio<=h
            if power>=11:
                assert ratio>1
            ratios += 1
    # Small all-proper marginals under the modular constraint.
    for n,m in ((6,2),(6,3),(7,3),(8,2)):
        z = np.array(list(product(range(m),repeat=n)))
        w = 1+4*m*(np.sum(z,axis=1)%m==0)
        assert w.sum()==5*len(z)
        for i in range(n):
            for j in range(i+1,n):
                counts = w.reshape((m,)*n)
                assert np.all(counts.sum(axis=i)==5*m)
                assert np.all(counts.sum(axis=(i,j))==5*m*m)
                witness += 1
    print("SWL  raw ratios, unnormalised returns, modular coefficients and pair deletions",
          ratios,unnorm,subsets,witness)


if __name__=="__main__":
    wall_cases()
    equal_mesh()
    examples()
    if "--lean" in sys.argv:
        lean()
