"""NVS 224 原地离线核验。合成正表、四元数、确定性求积和标量 Lean。"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from math import ceil, exp, log, sqrt, erfc
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


def check_lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    toolchain = (core / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any((lib / "Mathlib/Tactic/Linarith.olean").is_file() for lib in libs)
    audit = here / "Audit.lean"
    source = audit.read_text()
    assert not re.search(r"\b(axiom|sorry|admit|unsafe|opaque|set_option|native_decide)\b", source)
    names = re.findall(r"^theorem (\w+)", source, re.M)
    assert len(names) == len(set(names)) == 42
    assert names == re.findall(r"^#print axioms Strip224\.(\w+)", source, re.M)
    proc = subprocess.run(["elan", "run", toolchain, "lean", "-j2", "-DwarningAsError=true", str(audit)],
                          cwd=here, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    report = re.findall(r"'Strip224\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    report += [(n, "") for n in re.findall(
        r"'Strip224\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(n for n, _ in report) == sorted(names)
    for _, a in report:
        assert not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
    print("Lean 4.32 逐名核查", len(report), "条")


def near(a, b, tol=5e-10):
    err = float(np.max(np.abs(np.array(a) - np.array(b))))
    assert err < tol, (err, tol)
    return err


def entropy():
    # A,B 和 4 个公号。枚举最左缺口归第一组的所有非平凡二分。
    rng = np.random.default_rng(224)
    ncheck = thermal = event = low = 0
    for _ in range(12):
        w = rng.integers(1, 40, (3, 3, 2, 2, 2, 2))
        total = int(w.sum())
        full = w.reshape(3, 3, -1)
        den = full.sum(axis=(0, 1))
        marg1, marg2 = full.sum(axis=1), full.sum(axis=0)
        l0 = full*den/(marg1[:, None, :]*marg2[None, :, :])
        overlap = 0.
        for n in range(len(den)):
            t = full[:, :, n]
            direct = np.einsum("ij,kl->ijkl", t, t)
            cross = direct.transpose(0, 3, 2, 1)
            overlap += np.minimum(direct, cross).sum()/(den[n]*total)
        for v in np.linspace(-2, 2, 25):
            prob = full[l0 <= exp(v)].sum()/total
            assert prob**4 <= exp(2*v)*overlap + 1e-13
            low += 1
        for bits in product((0, 1), repeat=3):
            if sum(bits) == 3:
                continue
            h = [2]+[i+3 for i, b in enumerate(bits) if b]
            t = [i+3 for i, b in enumerate(bits) if not b]
            a = w.transpose([0, 1]+h+t).reshape(3, 3, 2**len(h), 2**len(t))
            axes = {c: i for i, c in enumerate("abht")}
            masses = {k: a.sum(axis=tuple(i for c, i in axes.items() if c not in k),
                               keepdims=True)
                      for k in ["b", "h", "ab", "ah", "bh", "bt", "ht",
                                "abh", "abt", "aht", "bht", "abht"]}
            logm = {k: np.log(v) for k, v in masses.items()}
            i0 = logm["abht"]+logm["ht"]-logm["aht"]-logm["bht"]
            ii = logm["abh"]+logm["h"]-logm["ah"]-logm["bh"]
            jj = logm["abt"]+logm["b"]-logm["ab"]-logm["bt"]
            kk = logm["abht"]+logm["ab"]-logm["abh"]-logm["abt"]
            ll = logm["aht"]+logm["h"]-logm["ah"]-logm["ht"]
            mm = logm["bht"]+logm["b"]-logm["bh"]-logm["bt"]
            near(i0, ii+jj+kk-ll-mm, 1e-13)
            # 两边密度比直接按整数通分，避免只检验对数相消。
            def ratio(plus1, plus2, minus1, minus2, idx):
                def val(k):
                    arr = masses[k]
                    return int(arr[tuple(x if d != 1 else 0 for x, d in zip(idx, arr.shape))])
                return Fraction(val(plus1)*val(plus2), val(minus1)*val(minus2))
            for idx in np.ndindex(a.shape):
                lhs = ratio("abht","ht","aht","bht",idx)
                rhs = (ratio("abh","h","ah","bh",idx)*ratio("abt","b","ab","bt",idx)
                       *ratio("abht","ab","abh","abt",idx)
                       /ratio("aht","h","ah","ht",idx)/ratio("bht","b","bh","bt",idx))
                assert lhs == rhs
                ncheck += 1
            for z in (i0, ii, jj, kk, ll, mm):
                near((a*np.exp(-z)).sum()/total, 1., 2e-14)
            for sel in (i0 < 0, kk > 0, ll+mm < 0, a > 10):
                p = a[sel].sum()/total
                if p > 0:
                    score = (a[sel]*i0[sel]).sum()/total
                    assert score >= p*(.5*log(1/overlap)+2*log(p)-2)-1e-12
                    event += 1

    # 一张严格正对称转移，热迹和两端粗读数均非平凡。
    k = np.array([[12, 3, 2, 1], [3, 9, 2, 4], [2, 2, 11, 3], [1, 4, 3, 10]])/18
    near(k.sum(axis=1), np.ones(4))
    assert min(np.linalg.eigvalsh(k)) > 0
    for g in range(1, 10):
        p = np.linalg.matrix_power(k, g)/4
        z = np.trace(np.linalg.matrix_power(k, 2*g))
        near((p*p).sum()*16, z)
        for _ in range(120):
            a, b = rng.random((4, 4)), rng.random((4, 4))
            a /= a.sum(axis=1, keepdims=True)
            b /= b.sum(axis=1, keepdims=True)
            obs = (a.T @ p @ b).reshape(2, 2, 2, 2)  # U,F,V,L
            q = obs.sum(axis=(2, 3), keepdims=True)*obs.sum(axis=(0, 1), keepdims=True)
            assert (obs**2/q).sum() <= z+1e-14
            lr = (obs*obs.sum(axis=(0, 2), keepdims=True)
                  /obs.sum(axis=0, keepdims=True)/obs.sum(axis=2, keepdims=True))
            for sel in (lr > 1, obs > np.mean(obs), np.ones(obs.shape, dtype=bool)):
                prob = obs[sel].sum()
                if prob > 0:
                    assert (obs[sel]*np.log(lr[sel])).sum() <= prob*(log(z)-3*log(prob))+1e-13
                    thermal += 1
    print("NVS2–7 低尾", low, "精确密度链", ncheck, "事件", event, "热迹投影", thermal)


def magnetic():
    g = np.r_[np.eye(4), -np.eye(4)]
    def multiply(p, q):
        return np.r_[p[0]*q[0]-p[1:]@q[1:], p[0]*q[1:]+q[0]*p[1:]+np.cross(p[1:], q[1:])]
    frames = [np.array([multiply(multiply(v, x), w) for x in np.eye(4)])
              for v in g for w in g]
    ncheck = 0
    for u, p, q in product(g, repeat=3):
        h = p+q
        x = 2*u+h
        assert 4*(u@h)-(x@x) == -4-(h@h)
        for r in frames:
            assert (u@r)@(h@r) == u@h
            assert np.array_equal(x@r, 2*(u@r)+(p@r)+(q@r))
            ncheck += 1
    print("NVS8–9 Q8 同架换元与磁面消项", ncheck)


def finite_law():
    # 公号 a,b 与旁路私号 q,r。X,Y 以相应的高斯强度消去 a*q 与 b*r。
    a,b,q,r = np.array(tuple(product((-1., 1.), repeat=4))).T
    x, y = .39*(a+q), .43*(b+r)
    p = np.exp(.39**2*a*q+.43**2*b*r+1.25*q*r+.22*a-.19*r+.09*b)
    return p/p.sum(), x, y, a, b


def gaussian():
    p, x, y, a, b = finite_law()
    nodes, weights = np.polynomial.hermite_e.hermegauss(54)
    weights /= sqrt(2*np.pi)
    wg = np.outer(weights, weights)
    def integrand(t, s, endpoint=False):
        u = np.exp(sqrt(t)*np.outer(nodes, x)-.5*t*x*x)
        v = np.exp(sqrt(s)*np.outer(nodes, y)-.5*s*y*y)
        def moment(h):
            return (u*(p*h))@v.T
        z = moment(1.)
        m, n = moment(x)/z, moment(y)/z
        c = moment(x*y)/z-m*n
        if endpoint:
            near(moment(a*b)/z, (moment(a)/z)*(moment(b)/z), 5e-13)
            near(moment(a)/z, ((u@(p*a))/(u@p))[:, None], 5e-13)
            near(moment(b)/z, ((v@(p*b))/(v@p))[None, :], 5e-13)
            j = np.log(z/np.outer(u@p, v@p))
            return (wg*z*j).sum()
        return (wg*z*c**2).sum(), (wg*z*(m-((u@(p*x))/(u@p))[:, None])**2).sum()
    true = integrand(1., 1., True)
    raw = np.array([[(p*((a == i)&(b == j))).sum() for j in (-1, 1)] for i in (-1, 1)])
    raw_mi = (raw*np.log(raw/np.outer(raw.sum(axis=1), raw.sum(axis=0)))).sum()
    assert 0 < raw_mi < true
    absc, wt = np.polynomial.legendre.leggauss(14)
    absc, wt = (1+absc)/2, wt/2
    errors = []
    for tmax, smax in [(1., 1.), (.71, .63), (.06, .96)]:
        j = true if tmax == smax == 1 else None
        if j is None:
            u = np.exp(sqrt(tmax)*np.outer(nodes, x)-.5*tmax*x*x)
            v = np.exp(sqrt(smax)*np.outer(nodes, y)-.5*smax*y*y)
            joint = (u*p)@v.T
            j = (wg*joint*np.log(joint/np.outer(u@p,v@p))).sum()
        k = d = 0.
        for t, w in zip(absc*tmax, wt*tmax):
            d += w*integrand(t, smax)[1]
            for s, w2 in zip(absc*smax, wt*smax):
                k += w*w2*integrand(t, s)[0]
        errors.append(near([k,d],[2*j,2*j],1e-10))
    print("NVS9–17 高斯正表", nodes.size**2, "点，强度配对", 3*len(wt)**2,
          "角点互信息", f"{true:.10g}", "最大误差", f"{max(errors):.3g}")



def innovations():
    # 离散类比。两条二元观测链，固定另一组全程后分别重算创新。
    p, x, y, _, _ = finite_law()
    a, b = 4, 5
    rows = np.array(tuple(product((-1., 1.), repeat=a+b)))
    u, v = rows[:, :a], rows[:, a:]
    h, k = np.linspace(.33, .95, a), np.linspace(.83, .4, b)
    def likes(z, w, signal):
        l = (1+z[:, :, None]*w[None, :, None]*signal)/2
        return np.concatenate((np.ones((len(z),1,len(signal))),l.cumprod(axis=1)),axis=1)
    left, right = likes(u, h, x), likes(v, k, y)
    law = left[:, :, None, :]*right[:, None, :, :]*p
    total = law.sum(axis=-1)
    post = law/total[:, :, :, None]
    weight = total[:, -1, -1]
    near(weight.sum(), 1.)
    m, n = post@x, post@y
    c = post@(x*y)-m*n
    uu = m[:, :, -1:]-m
    vv = n[:, -1:, :]-n
    dx = u-h*m[:, :-1, -1]
    dy = v-k*n[:, -1, :-1]
    cy = c[:, :, :-1]*k/(1-(k*n[:, :, :-1])**2)
    cx = c[:, :-1, :]*h[:, None]/(1-(h[:, None]*m[:, :-1, :])**2)
    drift_y = cy*k*vv[:, :, :-1]
    drift_x = cx*h[:, None]*uu[:, :-1, :]
    def tails(a, axis):
        return np.flip(np.cumsum(np.flip(a, axis=axis),axis=axis),axis=axis)
    err = max(near(uu[:, :, :-1], tails(cy*dy[:, None, :]+drift_y, 2)),
              near(vv[:, :-1, :], tails(cx*dx[:, :, None]+drift_x, 1)))
    assert np.max(abs(drift_x)) > 1e-5 and np.max(abs(drift_y)) > 1e-5
    stoptests = 0
    # 下一步的条件方差已知，越界前停，绝不拿另一侧的截停事件作等距。
    for signal, innovation, predicted in [
            (cy, dy, k*n[:, -1, :-1]),
            (cx.transpose(0,2,1), dx, h*m[:, :-1, -1])]:
        var = 1-predicted**2
        rates = (signal**2).sum(axis=1)*var
        for threshold in np.linspace(.001, rates.sum(axis=1).max()*1.1, 31):
            alive = rates.cumsum(axis=1) <= threshold
            mart = (signal*(innovation*alive)[:, None, :]).cumsum(axis=2)
            bracket = ((rates*alive).sum(axis=1))@weight
            norm = (mart[:, :, -1]**2).sum(axis=1)@weight
            sup = (mart**2).max(axis=2).sum(axis=1)@weight
            near(norm, bracket)
            assert sup <= 4*bracket+1e-13 and bracket <= threshold+1e-13
            stoptests += 1
    print("NVS16–21 双向离散观测", len(rows), "条，反向漂移误差", f"{err:.3g}",
          "可预测截停", stoptests)


def volterra():
    # 两向反向有限和，创新增量可任意，带两侧不同线性坐标。
    rng = np.random.default_rng(470)
    trials = 168
    for k in range(trials):
        a, b = 2+k%6, 2+(k//6)%7
        c = rng.normal(size=(a,b,2,3))
        c *= (0.02+k%29/10)/np.linalg.norm(c)
        r, s = rng.normal(size=(a,b,2)), rng.normal(size=(a,b,3))
        u = np.zeros((a,b+1,2))
        v = np.zeros((a+1,b,3))
        for i in reversed(range(a)):
            for j in reversed(range(b)):
                u[i,j] = u[i,j+1]+r[i,j]+c[i,j]@v[i+1,j]
                v[i,j] = v[i+1,j]+s[i,j]+c[i,j].T@u[i,j+1]
        A = 4*(r.cumsum(axis=1)**2).sum(axis=2).max(axis=1).sum()
        B = 4*(s.cumsum(axis=0)**2).sum(axis=2).max(axis=0).sum()
        w = (c**2).sum(axis=(0,2,3))
        K, D = w.sum(), (u[:,0]**2).sum()
        assert D <= (exp(K)*sqrt(A)+sqrt((exp(2*K)-1)*B/2))**2
        assert D <= (3*exp(2*K)-1)*(A+B)/2
        assert np.prod(1+w) <= exp(K)+1e-12
        # 改各墙强度时长。矩阵同时乘两边相应速度，测度给倒数。
        h, k2 = rng.random(a), rng.random(b)
        h, k2 = h/h.sum(), k2/k2.sum()
        norm = np.sqrt(np.outer(h,k2))
        sped = c/norm[:, :, None, None]
        near(K, ((sped**2).sum(axis=(2,3))*np.outer(h,k2)).sum())
    print("NVS18–20、26 双向矩阵反向和与非匀速", trials)


def erasures():
    """两组各三只块。把两个保留率的多项式逐系数求导，再按真条件表独立计算。"""
    from math import comb
    rng = np.random.default_rng(11224)
    def mask_coeff(n, k):
        return np.array([0.]*k+[(-1.)**j*comb(n-k,j) for j in range(n-k+1)])
    checks = 0
    for _ in range(24):
        joint = rng.integers(1, 99, size=(2,)*6)
        p = joint/joint.sum()
        def marg(mask):
            return p.sum(axis=tuple(i for i in range(6) if not mask & (1 << i)),
                         keepdims=True)
        raw = np.zeros((4,4))
        local = np.zeros((3,3))
        for a, b in product(range(8), repeat=2):
            selected = a | (b << 3)
            val = np.sum(p*np.log(marg(selected)/marg(a)/marg(b << 3)))
            raw += val*np.outer(mask_coeff(3,a.bit_count()),mask_coeff(3,b.bit_count()))
            for e,f in product((1,2,4),(8,16,32)):
                if (e|f)&selected:
                    continue
                ratio = (marg(selected|e|f)*marg(selected)
                         /marg(selected|e)/marg(selected|f))
                cmi = np.sum(p*np.log(ratio))
                assert cmi >= -1e-14
                local += cmi*np.outer(mask_coeff(2,a.bit_count()),mask_coeff(2,b.bit_count()))
                checks += 1
        mult = np.outer(np.arange(1,4),np.arange(1,4))
        near(raw[1:,1:]*mult,local,1e-12)
        near(np.sum(local/mult),np.sum(p*np.log(p/marg(7)/marg(56))),1e-12)
    print("NVS29a–d 两组各三只块，条件表", checks, "项，混合导数逐系数相符")


def counterexample():
    # 严格正的重复公号、给首末号后的私号奇偶倾斜，直接积分校对 NVS34。
    m, n = 3, 2
    signs = np.array(tuple(product((-1., 1.), repeat=m)))
    states = np.array(tuple(product((-1., 1.), repeat=2*n)))
    align = n**(-10.*(signs[:, 1:] != signs[:, :-1]).sum(axis=1))
    rng = np.random.default_rng(817)
    count, peak = 0, 0.
    for _ in range(50):
        acc = rng.random(2*n)
        obs = rng.normal(size=(2*n, m))
        norm = np.zeros((2,2*n))
        pred = np.zeros((2,2*n,m))
        for k,q in enumerate((-1,1)):
            x = signs+q
            law = align*np.exp(q*signs.sum(axis=1))
            law /= law.sum()
            likelihood = np.exp(-.5*((obs[:, None, :]-np.sqrt(acc[:, None, None])*x)**2).sum(axis=2))
            w = law*likelihood
            norm[k] = w.sum(axis=1)
            pred[k] = (w@x)/norm[k,:,None]
        post = norm/norm.sum(axis=0)
        rho = post[1]-post[0]
        d = 2*(post[0]*post[1])[:,None]*(pred[1]-pred[0])
        cond = np.stack([np.where(row[:, None] > 0,pred[1],pred[0]) for row in states])
        for r in (1-2*n**-3, -1+2*n**-3):
            prob = np.prod(np.where(states>0,post[1],post[0]),axis=1)*(1+r*states.prod(axis=1))
            z = prob.sum()
            near(z, 1+r*rho.prod())
            prob /= z
            centered = cond-np.einsum("a,aij->ij",prob,cond)
            for i, j in product(range(n),range(n,2*n)):
                direct = (centered[:,i].T*prob)@centered[:,j]
                formula = r*np.delete(rho,[i,j]).prod()/z**2*np.outer(d[i],d[j])
                peak = max(peak,near(direct,formula))
                count += 1
    scales = 0
    for p in range(6, 95):
        n = 2**p
        m = ceil((log(n)+6*log(log(n)))/2)
        bad = exp(-2*m)+2.**m*n**-10
        # 精确的对齐链归一，组号 +1，首末公号均可自由。
        z = np.exp(np.array([-2.,0.]))
        for _ in range(m-1):
            z = np.array([(z[0]+z[1]*n**-10)*exp(-2), z[1]+z[0]*n**-10])
        assert 1-1/z.sum() <= bad+1e-13
        for t in (0., .01, .3, .65, .95, .995, 1.):
            x = 2*sqrt(t*m)
            overlap = erfc(x/sqrt(2))
            assert overlap >= .1*exp(-.5*x*x)/(1+x)
            scales += 1
    print("NVS30–35 直接积分的交叉块", count, "最大误差", f"{peak:.3g}",
          "对齐链与正态重合", scales)


def main():
    parser = ArgumentParser()
    parser.add_argument("--lean",action="store_true")
    args = parser.parse_args()
    entropy()
    magnetic()
    gaussian()
    innovations()
    volterra()
    erasures()
    counterexample()
    if args.lean:
        check_lean()


if __name__ == "__main__":
    main()

