"""Independent deterministic finite checks for CH. No Wilson sampling."""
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
    results = re.findall(r"'Window195\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window195\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 15
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)




def check_arrays():
    """Binary stochastic tables with no assumed Markov structure."""
    from itertools import permutations
    rng = np.random.default_rng(29715484)
    rnd = rng.integers
    counts = [0]*6
    for n, trials in [(1,18),(2,15),(3,6),(4,2)]:
        z = 2**(2*n)
        idx = np.arange(z)
        for trial in range(trials):
            num = rnd(1,91,(2,2,z))
            p = num/num.sum()
            # first axis A, second V, final D
            mu = p.sum(1)
            f = (p/mu[:,None,:])**.5
            v0 = (p.sum(0)/p.sum((0,1)))**.5
            base = np.log(f**2/v0**2)
            psel = {}
            for mask in range(z):
                proj = (idx&mask)
                buckets = np.unique(proj)
                s = np.stack([num[:,:,proj==b].sum(2) for b in buckets],axis=2)
                sel = np.searchsorted(buckets,proj)
                a, v, t = s.sum(1,keepdims=True), s.sum(0,keepdims=True), s.sum((0,1))
                ratio = s*t/(a*v)
                ln = np.log(ratio)
                psel[mask] = ln[:,:,sel]
                # exact unnormalised ticket, direct free and pinned counts
                odds = 1 + trial%7
                raw = odds*s*t
                assert np.all(raw>0)
                assert np.max(abs(1/(1+np.exp(-ln)/odds)-raw/(raw+a*v)))<1e-13
                counts[0] += s.size
            assert np.max(abs(psel[z-1]-base))<1e-13
            for sigma in permutations(range(n)):
                product_r = F(1)
                comb = np.zeros_like(p)
                # exact signed product using all pinned array totals at 0
                for cols in range(1<<(n+2)):
                    cp = cols>>2
                    mask = cp + sum(1<<(n+sigma[i]) for i in range(n) if cp&(1<<i))
                    pieces = num[:1 if cols&1 else 2,:1 if cols&2 else 2,(idx&mask)==0]
                    u = int(pieces.sum())
                    sg = (-1)**(cols.bit_count()+n+2)
                    product_r *= F(u)**sg
                    if (cols&3)==3:
                        comb += sg*psel[mask]
                assert abs(math.log(product_r)-comb[0,0,0])<3e-12
                counts[1] += 1
            for j,k in product(range(n),repeat=2):
                drop = [1<<j,1<<(k+n)]
                both = drop[0]+drop[1]
                complement = (idx&both)==0
                js = np.zeros_like(num)
                for bit,m in enumerate(drop+[both]):
                    for b in idx[(idx&m)==0]:
                        s0 = num[:,:,(idx&~m)==b].sum(2)
                        js[:,:,(idx&~m)==b] = s0[:,:,None]
                    # CH8, conditions include A
                    if bit==0: g=js.copy()
                    if bit==1: h=js.copy()
                def logk(t): return np.log(t/t.sum(1,keepdims=True))
                def mix(t,s,u,v): return np.log((t*s)/(u*v))
                lhs = logk(num)-logk(js)
                rhs = 2*logk(num)-logk(g)-logk(h)
                rhs -= mix(num,js,g,h)
                rhs += mix(*[w.sum(1,keepdims=True) for w in (num,js,g,h)])
                assert np.max(abs(lhs-rhs))<3e-13
                counts[2] += num.size
                # Gaps may be dependent given all uncovered bits.
                for av in range(2):
                    for b in idx[complement]:
                        a0 = idx[(idx&~both)==b]
                        px = mu[av,a0]/mu[av,a0].sum()
                        fx = f[av][:,a0].T
                        ff = px@fx
                        dot = (px[:,None]*px) * (fx@fx.T)
                        assert abs(ff@ff-dot.sum())<2e-14
                        for tau in (.1,.2,.5,1.,2.,3.):
                            mg = px@(fx**2)
                            q = fx**2/mg
                            err = (px[:,None]*(fx**2)*(q<math.exp(tau))).sum()
                            assert ff@ff <= (math.exp(-tau/2)+err**.5)**2+2e-13
                            counts[3] += 1
            if n>3:
                continue
            for a in range(2):
                m = mu[a]/mu[a].sum()
                r = m**.5
                ff = f[a].T*r[:,None]
                pp = []
                for j,k in product(range(n),repeat=2):
                    I = idx&~((1<<j)+(1<<(k+n)))
                    y = (I[:,None]==I)*r
                    y *= r[:,None]/(y@r)[:,None]
                    assert np.max(abs(y.T-y))+np.max(abs(y@y-y))<1e-12
                    pp.append(y)
                hmax = max(np.sum((o@ff)**2) for o in pp)
                for trial0 in range(20):
                    x = ff
                    for _ in range(1+trial0//2):
                        x = pp[int(rnd(0,len(pp)))]@x
                    assert -1e-13 <= np.sum(ff*x) <= hmax+1e-12
                    counts[4]+=1
                rate = np.arange(1,len(pp)+1)
                rates = rate/rate.sum()
                val, vec = np.linalg.eigh(sum(q*(np.eye(z)-k) for q,k in zip(rates,pp)))
                w = np.sum((vec.T@ff)**2,axis=1)
                for t in (.02,.5,1.,3.,25.,170.):
                    low = math.exp(-t)
                    assert low-2e-12 <= np.exp(-t*val)@w <= low+(1-low)*hmax+3e-12
                    counts[5]+=1
    print('CH ticket/permutation/chain/projection/scan/Poisson',*counts)

def pads():
    tests=0
    for q,n,eps in product(range(2,9),range(1,7),(F(1,10),F(3,31),F(1,137))):
        s = F(1,q)
        dist = [1]+[0]*(q-1)
        for _ in range(n):
            dist = [(1-eps)*x+eps*sum(dist)/q for x in dist]
        p=(1-eps)**n
        h0=p+(1-p)*s
        h1=(1-p)*s
        assert dist[0]==h0 and all(w==h1 for w in dist[1:])
        for t in (0,1):
            other = [s]*q if t else dist
            px = np.array([[sum(dist[(i-v)%q]*other[(j-v)%q]*s for v in range(q)) for j in range(q)] for i in range(q)],dtype=object)
            assert all(w==s for w in px.sum(1)) and all(w==s for w in px.sum(0))
            for i,j in product(range(q),repeat=2):
                k = dist[i]*other[j]/px[i,j]
                if i==j==0:
                    if t:
                        assert k==q*h0 and px[0,0]*q*q == 1
                    else:
                        h=h0*h0+(q-1)*h1*h1
                        assert k==q*h0*h0/h and px[0,0]*q*q==q*h
                assert k == (k/(q*dist[i]))*(k/(q*other[j]))*(px[i,j]*q*q)
                tests+=1
    print('CH two pads',tests)


def ladder():
    roots=flows=shifts=0
    for n, tilt, sign in product((2,3,4,5,8,12,16,25,40),
                                   (F(1,129),F(1,256),F(1,1024)), (-1,0,1)):
        # Exact sparse positive table at the balanced point.
        m = [F(1)] + [(1+F(sign*(-1)**j,4))*tilt**j for j in range(1,n)] + [F(1)]
        p = list(w/sum(m) for w in m)
        assert p[0]==p[-1]
        for l in range(1,n):
            inflow = sum(p[-l-1:-1])
            assert inflow/(p[-1]*(1-p[-1])) <= 4*tilt**(n-l)/(1-tilt)
            flows+=1
        a = float(tilt)
        for b in (-2,-1,-.1,0,.1,1,2):
            z = np.array([float(e)*math.exp(b*j/n) for j,e in enumerate(m)])
            z /= z.sum()
            logistic = math.exp(b)/(1+math.exp(b))
            ref = np.zeros_like(z)
            ref[0],ref[-1] = 1-logistic,logistic
            assert np.abs(ref-z).sum()/2 <= 2*a/(1-a)+1e-14
            shifts+=1
        root = np.roots(np.array(m[::-1],dtype=float))
        omega = np.exp(1j*math.pi*(np.arange(n)*2+1)/n)
        near = abs(root[:,None]-omega)
        assert np.max(near.min(0))<16*a/n
        assert np.max(near.min(1))<16*a/n
        d = np.min(np.abs(np.angle(root)))
        assert -1e-10<=n*d-math.pi<=32*a+1e-10
        roots+=len(root)
    print('CH positive polynomial zeros/flows/shifts',roots,flows,shifts)


if __name__ == "__main__":
    assert set(sys.argv[1:]) <= {"--lean"}
    check_arrays()
    pads()
    ladder()
    if "--lean" in sys.argv:
        lean()
