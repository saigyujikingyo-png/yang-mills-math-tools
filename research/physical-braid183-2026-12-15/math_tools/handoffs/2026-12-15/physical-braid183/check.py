"""Independent deterministic finite checks for BR1–26. No Wilson sampling."""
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
    results = re.findall(r"'Braid183\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Braid183\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 55
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def le(x, y):
    assert x <= y + 1e-10 * (1 + abs(x) + abs(y)), (x, y)


def equal(x, y):
    le(x, y)
    le(y, x)


def norm(a):
    return a / a.sum()


def hw(p):
    a = p.sum(axis=1)
    b = p.sum(axis=0)
    return a, b, p / (a[:, None]*b[None, :])


def cost(p, k):
    pos = p[:, :, None, None]*p[None, None, :, :]
    neg = pos.transpose(2, 1, 0, 3)
    return float(np.maximum(pos-k*neg, 0).sum())


def couple(p, q, mix, reverse):
    # A non-symmetric transport. Rows have mass p, columns have mass q.
    if reverse:
        q = q[::-1]
    u = np.cumsum(p)[:, None]
    v = np.cumsum(q)[None, :]
    inter = np.maximum(0., np.minimum(u, v)-np.maximum(u-p[:, None], v-q[None, :]))
    mass = mix*p[:, None]*q[None, :]+(1.-mix)*inter
    if reverse:
        mass = mass[:, ::-1]
    return mass / p[:, None]


def different(rng):
    # A column t=(V,Y), with V and Y respectively binary and ternary.
    grid = np.arange(6)
    V = grid//3
    Y = grid % 3
    count = 0
    for j in range(180):
        mats = []
        for side in range(2):
            n = 2+(j+side) % 3
            G = (np.arange(n)[:, None]+V+side) % 3 == Y
            p = norm(rng.integers(1, 99, (n, 6)) * np.where(
                G, 2.**(j % 13), 1.))
            a, b, L = hw(p)
            R = b/b.reshape(2,3).sum(axis=1)[V]
            err = p[~G].sum()
            fee = ((p-a[:, None]*b[None, :])*np.log(L)).sum()
            # BR21. Independently resample a second row for the same column.
            cash = bad = var = 0.
            for x, y, t in product(range(n), range(n), range(6)):
                wt = p[x,t]*a[y]
                price = L[x,t]/L[y,t]
                var += wt*math.log(price)
                if G[x,t] and not G[y,t]:
                    cash += wt/math.sqrt(R[t]*price)
                if R[t] <= .2 and G[y,t]:
                    bad += wt
            equal(var, fee)
            le(bad, .2)
            le(cash, math.sqrt(err))
            mats.append((p, a, L, R, G, err, fee))
        (p,a,l,r,g,e,f), (pp,b,h,z,w,d,ff) = mats
        q = couple(a,b,.41,j%2)
        y = couple(b,a,.07,not j%2)
        assert np.allclose(a@q,b) and np.allclose(b@y,a)
        # Broadcast independent row draws, independent random cross transports,
        # and full partner columns. No assumption of reverse-adjoint kernels.
        lp = l[:,None,None,None,:,None]
        lh = h[None,:,None,None,None,:]
        ln = l[None,None,:,None,:,None]
        lk = h[None,None,None,:,None,:]
        prob = (p[:,None,None,None,:,None]*pp[None,:,None,None,None,:]
                *q[:,None,None,:,None,None]*y[None,:,:,None,None,None])
        good = (g[:,None,None,None,:,None]&w[None,:,None,None,None,:]
                &~g[None,None,:,None,:,None]&~w[None,None,None,:,None,:])
        ratio = lp*lh/(ln*lk)
        rr = r[:,None]*z[None,:]
        equal(prob.sum(),1.)
        equal((prob/ratio).sum(),1.)
        equal((prob*np.log(ratio)).sum(), f+ff)
        le((prob*good/np.sqrt(rr*ratio)).sum(),math.sqrt(e*d))
        le((prob*~good*(np.maximum(r[:,None],z[None,:])<=.2)).sum(), e+d+.4)
        le((prob*np.maximum(-np.log(ratio),0)).sum(), 1./math.e)
        for C in (1.,1.4,3.):
            # Wrong row kernels, trimmed after arrival with no reverse sharing.
            q0 = np.roll(q,1,axis=1)
            y0 = np.roll(y,-1,axis=1)
            ma, mb = b@y0, a@q0
            da, db = np.maximum(ma-C*a,0).sum(), np.maximum(mb-C*b,0).sum()
            uq = q0*np.minimum(1.,C*b/mb)
            uy = y0*np.minimum(1.,C*a/ma)
            trim = (p[:,None,None,None,:,None]*pp[None,:,None,None,None,:]
                    *uq[:,None,None,:,None,None]*uy[None,:,:,None,None,None])
            le(1.-trim.sum(),da+db)
            le((trim*good/np.sqrt(rr*ratio)).sum(),C*math.sqrt(e*d))
            count += 1
    print("BR5–6, 21–25  180 non-adjoint conditional pairs,",count,"trimmed tests")

def codes():
    checks = misses = 0
    for j in range(42):
        # All probabilities, breakpoint unions, and rounding errors are rational.
        raw = [[[(1+(7*c+13*i+3*y+i*y+11*j*i+j*c*y)%19)**(1+j%2)
                 for y in range(3)] for i in range(3)] for c in range(3)]
        cuts = [[F(0)] for _ in raw]
        tot = sum(sum(map(sum,m)) for m in raw)
        for c, m in enumerate(raw):
            for r in m:
                cuts[c].append(cuts[c][-1]+F(sum(r),sum(map(sum,m))))
            assert cuts[c][-1]==1
        split = sorted(set(sum(cuts, [])))
        assert len(split)-1<=1+len(raw)*(len(raw[0])-1)
        def row(a,b):
            z=[]
            for m,k in zip(raw,cuts):
                i = next(index for index in range(3) if k[index]<=a<b<=k[index+1])
                z += [(b-a)*F(val*sum(map(sum,m)),sum(m[i])*tot) for val in m[i]]
            return z
        coarse = [row(a,b) for a,b in zip(split,split[1:])]
        for a,b,r0 in zip(split,split[1:],coarse):
            assert sum(r0)==b-a
            for c,m in enumerate(raw):
                assert sum(r0[3*c:3*c+3])==(b-a)*F(sum(map(sum,m)),tot)
        p=np.array(coarse,dtype=float)
        base = 0.
        for m in raw:
            p0=np.array(m,dtype=float)/tot
            a,b,l=hw(norm(p0))
            base += ((p0-p0.sum()*a[:,None]*b[None,:])*np.log(l)).sum()
        a,b,l=hw(p)
        equal(base, ((p-a[:,None]*b[None,:])*np.log(l)).sum())
        for den in (3,11,41):
            refined=sorted(set(split+[F(k,den) for k in range(den+1)]))
            fine=[row(a0,b0) for a0,b0 in zip(refined,refined[1:])]
            flags=[int(a0*den) for a0 in refined[:-1]]
            bins=[[sum((r0[h] for r0,i in zip(fine,flags) if i==k), F(0))
                   for h in range(9)] for k in range(den)]
            err = sum(sum(abs(x-(b0-a0)*den*y) for x,y in zip(r0,bins[i]))
                      for r0,i,a0,b0 in zip(fine,flags,refined,refined[1:]))/2
            assert err<=F(2,den)
            for k in (1,1.5,4):
                price=cost(p,k)
                val=cost(np.array(bins,dtype=float),k)
                le(val,price)
                le(price,val+float(err)*2*(1+k))
                checks+=1
            misses += int(err>0)
    print("BR16–19      42 exact interval tables,",misses,"nontrivial errors,",checks,"tests")


def cuts_test():
    n=0
    for l in (14,31,59,100):
        for i in range(1,9):
            s=F(i,8)
            for w in (1,2,3):
                v=min(F(w,3),F(3))
                if 4*v>s*l:
                    continue
                for x,y in product(range(27),repeat=2):
                    h=F(x+y,26)
                    if h*l>s*l-v:
                        assert max(F(x,26),F(y,26))>s/4
                        assert (2+h)*l-F(w,2)>=(2+s)*l-w
                    else:
                        assert max(x,y)*l<=26*(l-v)
                        assert (4-h)*l-w>=(4-s)*l-w
                    n+=1
    for m in range(2,201):
        hi=F(m*m-m+1,m)
        low=F(1,m)
        assert (hi+(m-1)*low)/m==1
        assert hi/low==m*m-m+1
        assert (hi/m)**2*F(m-1,m)>=1-F(3,m)
    print("BR8,26      ",n,"threshold cases, 199 exact masks")


def contrasts():
    # Dyadic row margins permit exact equal-mean but unequal-tail witnesses.
    a = np.array([[5,1],[1,1]],dtype=float)/8
    b = np.array([[1,1],[2,4]],dtype=float)/8
    seed = np.array([[0,0,0,1],[0,1,1,1]])
    def build(ix):
        parts=[]
        for m,t in enumerate((a,b)):
            u = ix[m]
            parts.append((t/t.sum(axis=1)[:,None])[u]/8)
        return np.hstack(parts)
    p0=build(seed)
    seed[1] = seed[1,::-1]
    p1=build(seed)
    prices=[]
    for p in (p0,p1):
        a0,b0,l=hw(p)
        prices.append(((p-a0[:,None]*b0[None,:])*np.log(l)).sum())
        equal(p.sum(),1.)
    equal(*prices)
    assert abs(cost(p0,1.)-cost(p1,1.))>1e-4
    print("BR24         two realizations, common symmetrized KL %.10f, deficits %.9f %.9f"
          %(prices[0],cost(p0,1.),cost(p1,1.)))


if __name__=="__main__":
    different(np.random.default_rng(183))
    codes()
    cuts_test()
    contrasts()
    if "--lean" in sys.argv:
        lean()
