"""Independent deterministic finite checks for RC. No Wilson sampling."""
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
    results = re.findall(r"'Window196\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window196\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 19
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)





def normalize(a):
    n = sum(a)
    return tuple(F(x, n) for x in a)


def cond(b, weights):
    return sum(x*y for x, y in zip(b, weights, strict=True))


def bernoulli(z, i):
    return z if i else 1-z


def power(a, n):
    return sum(a**j * (1-a)**(n-j) * math.comb(n, j) for j in range(1, n+1))


def posterior():
    # Independent of auxiliary order. Recompute every marginal from the table.
    rng = np.random.default_rng(196072)
    n1 = n2 = n3 = 0
    for size in range(2, 8):
        for _ in range(13):
            w = normalize(list(map(int, rng.integers(1, 21, size))))
            g = [normalize(list(map(int, rng.integers(1, 25, 4)))) for _ in w]
            b = [[w[i]*g[i][j] for i in range(size)] for j in range(4)]
            R = np.array(g, float)**0.5
            q = np.array(w, float)**0.5
            ew = math.fsum(math.fsum(math.sqrt(x) for x in row)**2 for row in b)
            assert abs(ew - np.dot(q@R, q@R)) < 1e-12
            assert ew <= np.linalg.norm(R, 2)**2 + 1e-11
            for r in range(1, size+1):
                tail = sum(sum(sorted(row)[:-r]) for row in b)
                assert r*tail <= ew + 1e-11
                n1 += 1
            # RC20: refined true posterior dominated by comparison list + TV.
            rows = [normalize(list(map(int, rng.integers(1, 11, 8)))) for _ in w]
            L = [[w[i]*rows[i][j] for i in range(size)] for j in range(8)]
            tv = sum(abs(b[j][i]-L[2*j][i]-L[2*j+1][i])
                     for j in range(4) for i in range(size))/2
            for r in range(1, size+1):
                cut = F(1, r*r)
                miss = sum(x for p in L for x in p if x < cut*sum(p))
                assert miss <= tv + float((ew + 1)/r) + 1e-10
                n2 += 1
            # RC16 for a genuinely signed matrix with rank at most two.
            for m in (3, 6, 13):
                a = np.diag(rng.integers(1, 8, m)) + .005
                a /= a.sum()
                r = np.outer(a.sum(1), a.sum(0))-np.outer(
                    rng.normal(size=m), rng.normal(size=m))/m**2
                for cut in (1., 2., 4., 6., 8.):
                    mass = a[a >= cut*np.outer(a.sum(1), a.sum(0))].sum()
                    assert mass <= min(1., abs(a-r).sum()) + 2/cut + 1e-13
                    n3 += 1
    return n1, n2, n3


def joint_coin():
    # All ordered auxiliary lists, including different subsets of observations.
    rng = np.random.default_rng(196065)
    n1 = n2 = n3 = 0
    for ell in range(2, 6):
        for k in (1, 2, 3, 4):
            w = normalize(list(map(int, rng.integers(1, 20, ell))))
            b = [normalize(list(map(int, rng.integers(1, 17, 2))))[1] for _ in w]
            f = [normalize(list(map(int, rng.integers(1, 18, 2))))[1] for _ in w]
            for u in product(range(2), repeat=k):
                v = [[bernoulli(x, bit) for x in f] for bit in u]
                for hj in product(range(3), repeat=k):
                    j = tuple(i for i in range(k) if hj[i] == 1)
                    z = tuple(i for i in range(k) if hj[i] == 2)
                    seq = j+z
                    def like(l, t):
                        return math.prod(v[a][l] for a in t)
                    marg = [wi*like(l,j) for l, wi in enumerate(w)]
                    base = normalize(marg)
                    den = cond(base, [like(l,z) for l in range(ell)])
                    aug = normalize([wa*bi for wa, bi in zip(marg,b)])
                    num = cond(aug, [like(l,z) for l in range(ell)])
                    assert num/den == (sum(w[i]*like(i,seq)*b[i] for i in range(ell))
                        *sum(marg)/(sum(w[i]*like(i,seq) for i in range(ell))*cond(marg,b)))
                    lauf = base
                    chain = F(1)
                    for a in z:
                        chain *= cond(lauf,v[a])
                        lauf = normalize([x*y for x, y in zip(lauf, v[a])])
                    assert den == chain
                    for l, _ in enumerate(w):
                        ratio = like(l,z)/den
                        assert ratio*base[l] <= 1
                        assert num/den >= ratio*aug[l]
                        n1 += 1
                # RC26: expectation of running negative parts at fixed label.
            for l in range(ell):
                m = F(0)
                for u in product(range(2), repeat=k):
                    h, c, mass = w, F(1), F(1)
                    for bit in u:
                        vec = [bernoulli(x,bit) for x in f]
                        c *= max(F(1),cond(h,vec)/vec[l])
                        h = normalize([a*d for a,d in zip(h,vec)])
                        mass *= vec[l]
                    m += c*mass
                assert m <= 2**k
                n2 += 1
            for j in range(1, 9):
                assert sum(wi*power(x,j) for wi,x in zip(w,f)) >= (
                    sum(wi*min(1,j*x) for wi,x in zip(w,f))*F(63,100))
                n3 += 1
    return n1, n2, n3


def separator():
    # Non-Markovian outer law; internally a genuine conditional bridge.
    rng = np.random.default_rng(196011)
    m1 = m2 = m3 = 0
    for n in (2, 3, 4, 5):
        for _ in range(11):
            t = rng.integers(1,17,(n,n))
            y = t+t.T + np.eye(n,dtype=int)
            left = rng.integers(1,13,(n,n,n))
            right = rng.integers(1,13,(n,n,n))
            orig = np.einsum("iab,ax,xy,yz,zb,iba->iaxzyb",
                             left,y,y,y,y,right,optimize=True).astype(float)
            orig /= orig.sum()
            # axes I,T-,D,T+,V,H; I and H enter via outer factors
            pm = orig.sum((0,5))
            joint = orig/orig.sum(4,keepdims=True)
            ref = pm/pm.sum(3,keepdims=True)
            assert np.abs(joint-ref[None,...,None]).max() < 1.e-11
            m1 += orig.size
            for a,b,c in product(range(n),repeat=3):
                g = pm[a,b,c,:]
                x = pm[:,b,c,:].sum(0)
                z = pm[:,b,:,:].sum((0,1))
                ratios = [g/g.sum(), x/x.sum(), z/z.sum()]
                f = [np.log(xx) for xx in ratios]
                assert np.abs((f[0]-f[1])+(f[1]-f[2])-(f[0]-f[2])).max() < 1e-11
                m2 += n
            # Contraction under disintegration costs TV of joint and marginal.
            p = pm.reshape(n*n,-1)
            q = rng.uniform(.01,1,p.shape)
            q /= q.sum()
            h = (q/q.sum(1,keepdims=True))*p.sum(1,keepdims=True)
            assert abs(h-p).sum() <= 2*abs(q-p).sum()+1e-12
            assert p[abs(np.log(p/q))>1].sum()*(1-math.exp(-1)) <= abs(q-p).sum()
            m3 += 1
    return m1, m2, m3


def gain():
    rng = np.random.default_rng(196019)
    count = 0
    for n in (2,3,7,17,23,43):
        for _ in range(31):
            p = rng.lognormal(0,3.0,(n,n))
            p /= p.sum()
            q = np.outer(p.sum(1), p.sum(0))
            z = np.log(p/q)
            d = np.sum(p*z)
            for t in (0.01,1,2,3,5,10,12,16,20,40):
                witness = np.where(z >= t/3,z/2,0.)
                cost = np.log(np.sum(q*np.exp(witness)))
                assert cost <= math.exp(-t/6)+1e-12
                assert d >= np.sum(p*witness)-cost-1e-12
                count += 1
    # An isolated error can mask arbitrary relative entropy at fixed TV.
    p = np.array([.9999,.0001])
    assert p[0]*math.log(p[0])+p[1]*(math.log(p[1])+1e8)>9900
    # One record with a missing interval does not equal two views on one draw.
    for m in range(2,11):
        z = np.zeros((m,m,m),int)
        for i in range(m):
            for t in range(m):
                z[i,t,(t+i)%m] = 1
        assert (z.sum(1)==1).all() and (z.sum(2)==1).all() and (z.sum(0)==1).all()
    return count


if __name__ == "__main__":
    print("Posterior / refined / rank:", *posterior())
    print("Chain / negative part / binomial:", *joint_coin())
    print("Bridge / two-stage / TV:", *separator())
    print("Entropy / shares:", gain(), 9)
    if "--lean" in sys.argv:
        lean()
    print("RC1-33 OK; finite identities and stress tests only.")
