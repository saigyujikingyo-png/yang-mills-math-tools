"""Independent finite calculations for DAL231. No reads of prior round scripts."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 23120261227
RNG = np.random.default_rng(SEED)
COUNT = Counter()


def check_lean():
    release = "leanprover/lean4:v4.32.0"
    libs = [Path(p).resolve() for p in os.getenv("LEAN_PATH", "").split(os.pathsep) if p]
    roots = [Path(os.getenv("VERIFIED_CORE", ".")).resolve()]
    roots += [p / "VerifiedCore" for root in (HERE, Path.cwd()) for p in (root, *root.parents)]
    for root in roots:
        toolchain = root / "lean-toolchain"
        if toolchain.is_file() and toolchain.read_text().strip() == release:
            built = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
            if any((p / "Mathlib").is_dir() for p in built):
                libs = built + libs
                break
    if not any((p / "Mathlib").is_dir() for p in libs):
        raise RuntimeError("Set VERIFIED_CORE or LEAN_PATH to compiled Lean 4.32.0 Mathlib.")
    src = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(axiom|unsafe|admit|sorry|partial|native_decide|opaque)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names and len(set(names)) == len(names)
    assert names == re.findall(r"^#print axioms AreaLaw231\.(\w+)", src, re.M)
    proc = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
                           "Audit.lean"], cwd=HERE,
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    used = re.findall(r"'AreaLaw231\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    used.extend((x, "") for x in re.findall(
        r"'AreaLaw231\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(x for x, _ in used) == sorted(names), proc.stdout
    assert all(not v or set(v.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, v in used)
    print(release, "kernel checked", len(names), "theorems")


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2.e-10, rtol=2.e-10)


def prob(x):
    return x / x.sum()


def sub(p, cols):
    return p.sum(axis=tuple(i for i in range(p.ndim) if i not in cols), keepdims=True)


def kl(p, q):
    return float(np.sum(p * np.log(p/q)))


def score(p, a, b, c=()):
    return np.log(sub(p, a+b+c)*sub(p, c)/(sub(p, a+c)*sub(p, b+c)))


def info(p, a, b, c=()):
    return float((p*score(p, a, b, c)).sum())


def tc(p, parts):
    return kl(sub(p, sum(parts, ())), math.prod(sub(p, a) for a in parts))


def original_plaquettes():
    # Evaluate all positive plaquettes on a deterministic sample of SU(2) edge arrays.
    def mul(u, v):
        real = u[...,0]*v[...,0]-(u[...,1:]*v[...,1:]).sum(-1)
        imag = (u[...,0:1]*v[...,1:]+v[...,0:1]*u[...,1:]+
                np.cross(u[...,1:], v[...,1:]))
        return np.concatenate([real[...,None],imag],axis=-1)

    def work(field):
        out = []
        for i in range(4):
            for j in range(i+1,4):
                a,b = field[...,i,:], field[...,j,:]
                path1 = mul(a,np.roll(b,-1,axis=i))
                path2 = mul(b,np.roll(a,-1,axis=j))
                out.append(1-(path1*path2).sum(-1))
        return np.stack(out,axis=-1)

    def sphere(sh):
        arr = RNG.normal(size=sh+(4,))
        return arr/np.linalg.norm(arr,axis=-1,keepdims=True)

    lattice = (3,3,3,3)
    for _ in range(12):
        field = sphere(lattice+(4,))
        gauge = sphere(lattice)
        rotated = np.stack([mul(mul(gauge,field[...,i,:]),
                                np.roll(gauge,-1,axis=i)*[1,-1,-1,-1])
                            for i in range(4)],axis=-2)
        orig = work(field)
        close(work(rotated),orig)
        for axis in range(4):
            changed = field.copy()
            changed[1,1,1,1,axis,:] = sphere(())
            delta = work(changed)-orig
            assert (np.abs(delta)>1.e-10).sum() == 6
            assert abs(delta.sum()) <= 12
            COUNT["SU2单键六面振幅"] += 1


def rank_checks():
    # Ordinary positive transfers. Compare both traces and the entire path density.
    for d in (3, 4, 5):
        for _ in range(8):
            a = RNG.uniform(.1, .8, (d, d)) + 2*np.eye(d)
            S = a @ a.T
            vals, vec = np.linalg.eigh(S)
            S /= vals[-1]
            vals = (vals/vals[-1])[::-1]
            vec = vec[:, ::-1]
            power = lambda n: np.linalg.matrix_power(S, n)
            for h, g in ((1, 5), (2, 7), (3, 10)):
                Z = np.trace(power(h))
                for r in range(1, d):
                    cut = (vec[:, :r] * vals[:r]**g) @ vec[:, :r].T
                    tail = power(g) - cut
                    assert np.linalg.norm(tail) <= math.sqrt(Z)*(Z/r)**(g/h-.5) + 1.e-10
                    assert abs(tail).max() <= ((Z/r)**((g-2)/h) *
                                               np.sum(S**2, axis=1).max()) + 1.e-10
                    COUNT["空段谱截断"] += 1
                # Rank of every second variable versus the remaining two.
                r = min(d-1, 2)
                cut = (vec[:, :r] * vals[:r]**g) @ vec[:, :r].T
                def circle(t):
                    return np.einsum("ab,bc,cd,da->acbd", t,t,t,t).reshape(d*d, d*d)
                base, approx = circle(power(g)), circle(cut)
                close(base.sum(), np.trace(power(4*g)))
                assert np.linalg.matrix_rank(approx, tol=1.e-10) <= r**4
                assert np.abs(base-approx).sum() <= 4*Z**2*(Z/r)**(g/h-.5) + 1.e-10
                COUNT["四段闭合"] += 1
                x = prob(base)
                logi = np.log(x/(x.sum(0,keepdims=True)*x.sum(1,keepdims=True)))
                J = Z**4/np.trace(power(4*g))
                assert (x*np.exp(logi/2)).sum() <= math.sqrt(J)+1.e-10
                if np.abs(approx/base-1).max() <= .5:
                    assert (x*np.exp(logi)).sum() <= 9*np.linalg.matrix_rank(approx)+1.e-9
                    COUNT["相对秩一次矩"] += 1
                # Two empty arcs with one real arc and a single full endpoint.
                y = prob(np.einsum("ab,bc,ca->abc", power(g), power(2), power(g+2)))
                zz = np.trace(power(g))*np.trace(power(g+2))/np.trace(power(2*g+4))
                assert (y*np.exp(score(y,(0,),(1,2))/2)).sum() <= math.sqrt(zz)+1.e-10
                COUNT["真分母半次矩"] += 1


def comparison():
    # Two private groups and a common report, all with erased coordinates.
    for _ in range(26):
        n = RNG.integers(1, 18, size=(2,)*6)
        p = n.astype(object) * F(1,int(n.sum()))
        q = sub(p, (0,2,4)) * F(1,8) * np.ones(n.shape,dtype=object)
        bound = max(max((p/q).flat), max((q/p).flat))
        for c in product(range(2),repeat=2):
            u,v = (f[...,c[0],c[1]].reshape(4,4) for f in (p,q))
            u,v = u/u.sum(), v/v.sum()
            def first(t):
                return sum((t**2/(t.sum(axis=0)[None,:]*t.sum(axis=1)[:,None])).flat)
            assert max((u/v).flat) <= bound**2 and max((v/u).flat) <= bound**2
            assert 1 <= first(u) <= bound**8 * first(v)
            COUNT["分块条件比有理数"] += 1


def interpolation():
    # One oriented arc. L is generally incommensurate with the reference period.
    for p in range(8, 28, 2):
        theta = F(p,2*p-8)
        assert (1-theta)/4+theta/p == F(1,8)
        assert F(1,2) <= theta <= 1 and F(p**4, (p//2)**4) == 16
        th = float(theta)
        for length in (17, 22, 27, 29):
            f = RNG.normal(size=(4,4,4))
            t = RNG.uniform(.1, 1.0, (4,4))
            t = t @ t.T
            t = t / np.linalg.eigvalsh(t)[-1]
            def arc(z):
                return np.einsum("ab,bc,abc->ac", t,t,np.exp(z*f))
            def s(v):
                return np.log((np.linalg.eigvalsh(t)**v).sum())
            Z = np.einsum("ab,bc,ca->abc", t,t,np.linalg.matrix_power(t, length-2))
            actual = prob(Z)
            tilt = prob(actual*np.exp(RNG.normal(size=Z.shape)))
            d = kl(tilt,actual)
            closed = math.log(np.trace(np.linalg.matrix_power(arc(1) @ arc(1).T, p//2)))
            a1 = th*(tilt*f).sum()-d
            a2 = math.log((actual*np.exp(th*f)).sum())
            a3 = np.log((np.linalg.svd(arc(th), compute_uv=False)**8).sum())/8
            a4 = (1-th)*s(8)/4+th*closed/p
            assert min(np.diff([a1,a2,a3,a4])) > -1.e-9
            assert p*(tilt*f).sum()-closed+s(2*p) <= p/th*(d+(1-th)*s(8)/4)+s(2*p)+1.e-9
            COUNT["倾斜弧插值"] += 1


def shell():
    # Top A,B,C,D,F is a positive Markov path. U,G,Q are independently generated
    # coarse outputs from A, B and U. Given B,C,D, F is outside; tilts may break it.
    for _ in range(36):
        axes = np.indices((2,)*8)
        factor = lambda: RNG.uniform(.1, .9, (2,2))
        top = prob(math.prod(factor()[axes[i],axes[i+1]] for i in range(4))[...,0,0,0])
        tilted = prob(top*np.exp(RNG.normal(size=top.shape)))
        d = kl(tilted,top)
        output = np.ones((2,)*8)
        for a,b in ((0,5),(1,6),(5,7)):
            k = factor()
            k /= k.sum(1,keepdims=True)
            output *= k[axes[a],axes[b]]
        p = top[...,None,None,None]*output
        r = tilted[...,None,None,None]*output
        close(kl(r,p),d)
        u,g,q,far = (5,),(6,),(7,),(4,)
        T = [(1,), (2,), (3,)]
        c = q+g
        chain = info(r,u,g,q)
        for t in T:
            inc = info(r,u,t,c)
            chain += inc
            assert inc <= info(r,u+c[0:1]+c[2:]+g,t)+1.e-10
            c += t
        close(info(p,u,far,c),0.)
        assert info(r,u,far,c) <= d+1.e-10
        close(chain+info(r,u,far,c),info(r,u,g+sum(T,())+far,q))
        assert info(r,u,far,q) <= chain+d+1.e-10
        COUNT["壳与远端"] += 1


def grouped():
    # Three patches, each with retained, erased and noisy coarse data.
    for _ in range(50):
        p = prob(RNG.uniform(.15,1.,(2,)*9))
        z = prob(p*np.exp(RNG.normal(size=p.shape)))
        d = kl(z,p)
        keep = [(i,) for i in range(3)]
        pair = [(i,i+3) for i in range(3)]
        aux = [(i+6,) for i in range(3)]
        both = [(i,i+6) for i in range(3)]
        c = tc(z,aux)
        for i in range(3):
            others = tuple(range(i)) + tuple(j+6 for j in range(3) if j != i)
            c += info(z,keep[i],others,aux[i])
        close(c,tc(z,both))
        assert tc(z,keep) <= c+1.e-10
        cond = sub(p,tuple(range(6)))/sub(p,tuple(range(3)))
        assert tc(z,pair) <= tc(z,keep)+d+math.log((8*cond).max())+1.e-10
        for a,b,cnd in [((0,3),(1,4,2,5),()), ((0,3),(1,4),(2,5))]:
            i = score(p,a,b,cnd)
            assert (z*i).sum() <= info(z,a,b,cnd)+d+1.e-10
            assert info(z,a,b,cnd) <= tc(z,pair)+1.e-10
            opt = prob(p*np.exp(i/7))
            close(math.log((p*np.exp(i/7)).sum()), (opt*i).sum()/7-kl(opt,p))
            COUNT["真分数倾斜"] += 1
        COUNT["分块总相关"] += 1


def geometry():
    # Reduced cell radii, scaled-up spacing, under nondivisible target lengths.
    for k in (301, 359, 521, 649):
        for n in (1,3,9):
            assert k % 3 != 0
            L = 4*k
            frags = [(0, w, t, t+k) for w in (0,2*k) for t in range(0,4*k,k)]
            frags += [(1,w,x,x+k) for w in (0,2*k) for x in (0,k)]
            retained = []
            for index,(direction,w,lo,hi) in enumerate(frags):
                # Directions in this check are the varying axes.
                src = np.arange(lo+index%n,hi,n)
                inside = src[(src-lo >= 6*n) & (hi-src >= 6*n)]
                assert len(src)-len(inside) <= 13
                projection = np.stack([inside,np.full_like(inside,w)],axis=1)
                retained.append(projection if direction == 0 else projection[:,::-1])
            for i,s in enumerate(retained):
                for t in retained[:i]:
                    delta = abs(s[:,None,:]-t[None,:,:])
                    assert np.minimum(delta,L-delta).max(axis=2).min() >= 6*n
                    COUNT["方块余量"] += 1
    for r in range(1,80):
        assert (r**4)**2*r*r**3 == (r**4)**3
        assert (r**7)**2*r**4*r**3 == (r**7)**3
        assert (r**4)**2 == r**7*r
        COUNT["热长平衡"] += 1
    # Conditional information can grow on arbitrarily rare values of a report.
    for n in (4,8,16,32,64):
        small = np.full((n,n), 1/n**2)
        big = .99*np.eye(n)/n+.01*small
        field = np.stack([(1-1/n)*small,big/n],axis=2)
        close(info(field,(0,),(1,),(2,)),info(big,(0,),(1,))/n)
        assert info(big,(0,),(1,)) > .8*math.log(n)
        COUNT["稀有条件"] += 1


def forest():
    # Quaternion group tree, exact counting. The closing edge would be redundant.
    def multiply(x,y):
        a,b = x%4,y%4
        eps = (x//4+y//4) % 2
        if a and b:
            eps ^= int(a == b or (a-b)%3 == 1)
        return (a^b)+4*eps

    def inv(x):
        return x^4 if x%4 else x

    for x,y,z in product(range(8),repeat=3):
        assert multiply(multiply(x,y),z) == multiply(x,multiply(y,z))
    rng = np.random.default_rng(SEED+1)
    for _ in range(12):
        a,b,c = map(int,rng.integers(0,8,size=3))
        freq = Counter((multiply(multiply(i,a),inv(j)),
                        multiply(multiply(j,b),inv(l)),
                        multiply(multiply(i,c),inv(m)))
                       for i,j,l,m in product(range(8),repeat=4))
        assert len(freq) == 8**3 and set(freq.values()) == {8}
        obs = list(map(int,rng.integers(0,8,size=3)))
        weight = (9,2,2,2,1,2,2,2)
        f = lambda tup: math.prod(F(8*weight[multiply(g,inv(v))],sum(weight))
                                  for g,v in zip(tup,obs))
        assert sum(freq[t]*f(t) for t in freq) == 8**4
        COUNT["四元数森林"] += 1
    for n in range(1,18):
        p = prob(rng.uniform(.005,1.,(n,n))**4)
        assert 1-(p*p).sum() <= 2*(1-p.max())+1.e-12
        assert np.all(abs(score(p,(0,),(1,))) <= -np.log(p)+1.e-12)
        COUNT["真槽失配"] += 1


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("python3 -IB check.py [--lean]")
    print("DAL231, seed", SEED)
    for t in (original_plaquettes, rank_checks, comparison, interpolation, shell, grouped, geometry, forest):
        t()
        print(t.__name__, "ok")
    print(dict(COUNT), flush=True)
    if "--lean" in sys.argv:
        check_lean()


if __name__ == "__main__":
    main()
