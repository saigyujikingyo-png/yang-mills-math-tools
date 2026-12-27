"""NIN 225 有限正表、单边积分、谱滤波和 Lean 4.32。无外部数据或写盘。"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from math import cos, acos, pi, sqrt, log, exp, ceil
from pathlib import Path
import os
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


def verify_lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    toolchain = (core / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any((x / "Mathlib/Tactic/Linarith.olean").is_file() for x in libs)
    audit = here / "Audit.lean"
    s = audit.read_text()
    assert not re.search(r"\b(axiom|opaque|sorry|admit|native_decide|unsafe|set_option)\b", s)
    names = re.findall(r"^theorem (\w+)", s, re.M)
    assert names == re.findall(r"^#print axioms Interior225\.(\w+)", s, re.M)
    assert len(names) == len(set(names)) == 48
    proc = subprocess.run(["elan", "run", toolchain, "lean", "-j2", "-DwarningAsError=true", str(audit)],
                          cwd=here, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    report = re.findall(r"'Interior225\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    report += [(n, "") for n in re.findall(
        r"'Interior225\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(n for n, _ in report) == sorted(names)
    for _, a in report:
        assert not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
    print("Lean 4.32 逐名公理核查", len(report))


def near(a, b, tol=4e-11):
    err = float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    assert err < tol, (err, tol)
    return err


def masks():
    # A、B、H、T 用 1,2,4,8 表示，D 在本次表中固定。
    rng = np.random.default_rng(225)
    checks = 0
    for _ in range(24):
        w = rng.integers(1, 100, (2, 3, 4, 2))
        table = {}
        for s in range(16):
            axes = tuple(i for i in range(4) if not s & (1 << i))
            table[s] = np.broadcast_to(w.sum(axis=axes, keepdims=True), w.shape)
        vals = []
        for idx in np.ndindex(w.shape):
            a = [int(table[s][idx]) for s in range(16)]
            def i(x, y, d):
                return Fraction(a[d | x | y]*a[d], a[d | x]*a[d | y])
            j = i(1,2,12)
            g = j*i(1,2,0) / (i(1,2,4)*i(1,2,8))
            assert g == i(4,8,3)*i(4,8,0)/(i(4,8,1)*i(4,8,2))
            pred = Fraction(1)
            for s in (0,1,2,3,8,9,10,11):
                pred *= Fraction(a[s|4],a[s])**((-1)**(3-s.bit_count()))
            assert pred == g
            assert j == i(1,2,4)*i(1,8,2)*i(4,8,3)/(i(1,8,4)*i(4,8,2))
            vals.append([log(j),log(i(1,2,4)),log(i(1,8,2)),log(i(4,8,3)),log(g)])
            checks += 1
        mu = w.ravel()/w.sum()
        near(mu@np.exp(-np.asarray(vals)[:,:4]), np.ones(4))
        avg = mu@np.asarray(vals)
        assert avg[0] <= avg[1:4].sum()+1e-13
    print("NIN3–6 正表三种有理式", checks)


def entropy(x):
    return ((1+x)*np.log1p(x)+(1-x)*np.log1p(-x))/2


def rel(x,y):
    return entropy(x)-entropy(y)-np.arctanh(y)*(x-y)


def integral():
    grid, masses = np.polynomial.legendre.leggauss(96)
    x = np.linspace(-.96,.96,43)[:,None]
    y = np.linspace(-.95,.95,47)[None,:]
    a, b = 0., 0.
    for t, v in zip(grid,masses):
        r = (1+t)/2
        for s in (-1,1):
            a += v/4*(1-r)*x**2/(1+s*r*x)
            b += v/4*(1-r)*(x-y)**2/((1+s*r*x)*(1+s*r*y)**2)
    err = max(near(a,entropy(x)),near(b,rel(x,y)))
    print("NIN10–13 熵与切线求积", b.size, "最大残差", f"{err:.3g}")


def projector(p, ids):
    # 按坐标的位掩码分组。直接在相同的值上投影，无需热浴收敛。
    idx = np.arange(len(p), dtype=int) & ids
    den = np.bincount(idx, weights=p, minlength=len(p))[idx]
    def apply(f):
        return np.bincount(idx, weights=p*f, minlength=len(p))[idx]/den
    return apply


def heat_graph():
    # 3 条各长 4 的支臂，根 0，上游 1,2,3，远端 10,11,12。
    # 第 13 号为近处已知坐标。各边有非对称外场，传递为严格正表。
    n = 14
    states = np.arange(2**n, dtype=int)
    bits = (2*((states[:,None] >> np.arange(n)[None,:]) & 1)-1).astype(float)
    first = 1 << 13
    total = (1 << n)-1
    e1 = [0,4,5,6,10,11,12]
    colors = [sum(1 << u for u in e1)]
    colors.append(total ^ colors[0])
    rng = np.random.default_rng(22513)
    coupling = bits@rng.uniform(-.18,.18,n)
    for b in range(3):
        path = (0,1+b,4+b,7+b,10+b)
        for x,y in zip(path,path[1:]):
            coupling += rng.uniform(.40,.76)*bits[:,x]*bits[:,y]
    coupling += .12*bits[:,0]*bits[:,13]
    p = np.exp(coupling)
    p /= p.sum()
    z = bits[:,0]
    ms = projector(p, total-1)(z)
    mc = .22*bits[:,13]
    masks = [first | (a << 10) for a in range(8)]
    mu = [projector(p, ids)(z) for ids in masks]
    signs = np.array([(-1)**(3-i.bit_count()) for i in range(8)])
    ent = np.array([p@entropy(x) for x in mu])
    direct = np.array([p@np.log1p(z*x) for x in mu])
    near(ent, direct)
    assert direct[7]-direct[3] > 1e-6
    grid, weights = np.polynomial.legendre.leggauss(32)
    sums = np.zeros(8)
    filtered = np.zeros(8)
    missing = np.zeros(8)
    err = updates = 0.
    support = gram = 0
    for t,w0 in zip(grid, weights):
        t = (1+t)/2
        for v in (-t,t):
            weight = w0/4*(1-t)
            tilted = p*(1+v*z)
            f = ms/(1+v*ms)-mc/(1+v*mc)
            def norm2(q):
                return tilted @ (q*q)
            def averages(a):
                xx = [projector(tilted, (total^c)|a) for c in colors]
                return lambda w: (xx[0](w)+xx[1](w))/2
            proj = [projector(tilted,a) for a in masks]
            kf = [q(f) for q in proj]
            right = norm2(kf[7]-kf[3])
            for i, ids in enumerate(masks):
                err = max(err,near(kf[i], mu[i]/(1+v*mu[i])-mc/(1+v*mc)))
                step = averages(ids)
                u1 = step(f)
                u2 = step(u1)
                u4 = step(step(u2))
                u = 1.5*u2-.7*u1+.2*f
                if not i:
                    base = u.copy()
                    extra = u4.copy()
                    mat = np.column_stack([f-u1,f-u2,np.ones_like(f),bits[:,13]])
                    M = mat.T@(tilted[:,None]*mat)
                    h = mat.T@(tilted*f)
                    fit = np.linalg.pinv(M)@h
                    err = max(err,near(norm2(f)-h@fit,norm2(f-mat@fit),2e-9))
                    assert norm2(f-mat@fit) >= right-1e-11
                    gram += 1
                err = max(err,near(base,u),near(proj[i](u), kf[i]))
                updates = max(updates,float(np.max(np.abs(extra-u4))))
                sums[i] += weight*norm2(kf[i])
                filtered[i] += weight*norm2(u-kf[i])
                missing[i] += weight*norm2(u)
                assert norm2(u-proj[0](u)) >= right-1e-10
                support += 1
            square = norm2(base-kf[7])+norm2(kf[7]-kf[3])+norm2(kf[3]-kf[0])
            err = max(err,near(norm2(base-kf[0]),square))
    err = max(err,near(sums,[p@rel(x,mc) for x in mu]),
              near(filtered+sums,missing), near(-signs@filtered,signs@ent),
              near(filtered[3]-filtered[7],direct[7]-direct[3]))
    assert updates > 1e-5
    print("NIN14–22 分色投影", support, "局部 Gram 表", gram,
          "最大残差", f"{err:.3g}","越过传播半径后的差",f"{updates:.3g}")


def spectrum():
    # 独立构造热浴全矩阵并对角化。已知局部点和非平凡固定空间均保留。
    rng = np.random.default_rng(999)
    n = 6
    labels = np.arange(2**n)
    z = 2*((labels[:,None]>>np.arange(n))&1)-1
    c = z * np.roll(z,1,axis=1)
    counter = 0
    err = 0.
    for _ in range(7):
        p = np.exp(c@rng.uniform(-.9,.9,n)+z@rng.uniform(-.3,.3,n))
        p /= p.sum()
        root = np.sqrt(p)
        f = projector(p,62)(z[:,0]) - .25*z[:,-1]
        for mask in [0, 2, 16, 18, 24, 32]:
            L = np.zeros((len(p),len(p)))
            for keep in (21 | mask,42 | mask):
                a = labels & keep
                B = (a[:,None]==a[None,:])*p[None,:]
                L += .5*B/B.sum(axis=1,keepdims=True)
            K = root[:,None]*L/root[None,:]
            err = max(err,near(K,K.T))
            lam,V = np.linalg.eigh(K)
            assert min(lam) >= -1e-12 and max(lam) <= 1+1e-12
            top = lam > 1-1e-9
            assert int(top.sum()) == 1 << mask.bit_count()
            beta = V.T@(root*f)
            err = max(err, near((V[:,top]@beta[top])/root,projector(p,mask)(f)))
            for r in range(1,6):
                a = rng.uniform(-1,1,r)
                q = np.r_[1-a.sum(),a]
                fun = np.polynomial.polynomial.polyval(lam,q)
                u = np.zeros_like(f)
                for coef in q[::-1]:
                    u = L@u + coef*f
                err = max(err,near(p@(u*u)-p@(projector(p,mask)(f)**2),
                                   np.sum(fun[~top]**2*beta[~top]**2)))
                counter += 1
    print("NIN17、22 全矩阵谱余量", counter, "最大残差",f"{err:.3g}")


def cheb_peaks():
    # 检查区间上界、峰处零点、近端缩放和快谱衰减。
    tested = 0
    for k, power in product((128,256,512,1024,2048), (1,2,3)):
        d = k//2
        a = 2
        lim = d//(2*a)
        h = d//2
        delta = 576*log(k)**2/k**2
        assert delta < 1
        ell = a*max(0,power-2)
        centers = 1-np.array([1., 3.])/k**power
        def filt(x):
            ans = np.ones_like(x)
            degree = h
            for tau in centers:
                theta = acos(2*tau-1)
                m = min(lim,int(pi/theta))
                dd = 1-cos(m*theta)
                assert dd >= .001*min(1,k**2*(1-tau))
                factor = ((np.cos(m*np.arccos(2*x-1))-cos(m*theta))/dd)
                assert np.all(np.abs(factor) <= (
                    2020*k**max(0,power-2)*np.minimum(1,k*k*np.abs(x-tau))+1e-8))
                ans *= factor
                degree += m
            assert degree <= d
            y = 2*x/(1-delta)-1
            ans *= np.where(y<=1, np.cos(h*np.arccos(np.clip(y,-1,1))),
                            np.cosh(h*np.arccosh(np.maximum(y,1))))/np.cosh(
                                h*np.arccosh((1+delta)/(1-delta)))
            return ans
        xs = np.linspace(0,1-delta,1001)
        near(filt(np.array([1.])),1.,5e-9)
        near(filt(centers), 0.,5e-6)
        assert np.max(np.abs(filt(xs))) < k**-2
        grid = np.linspace(1-delta,1,1001)
        assert np.max(np.abs(filt(grid))) < (2.1e3)**2*k**ell
        tested += len(xs)+len(grid)+3
    print("NIN23–27 多项式和峰窗",tested)


def reports():
    # 四个正测度格各再分成 256 个原子。将实得原子地址读作确定字。
    # 条件下同一格的真实密度刻意有微小变化，核验实际前缀和余值。
    rng = np.random.default_rng(22529)
    nbits = 8
    raw = np.arange(1<<nbits)
    z = (2*((raw[:,None]>>np.arange(nbits))&1)-1).astype(float)
    c = z[[0,15,51,85]]
    h = np.sum(c[:,None,:]!=c[None,:,:],axis=2)
    assert min(h[~np.eye(4,dtype=bool)]) >= nbits//4
    a = np.prod((1+c[:,None,:]*z[None,:,:]/2)/2,axis=-1)
    near(a.sum(1),1.)
    # 同一 Haar 质量以整数计。
    ia = np.array([[3**int(np.sum(s==t)) for s in z] for t in c],dtype=int)
    assert np.all(ia.sum(1) == 4**nbits)
    near(a, ia/4**nbits)
    decoded = np.argmax(c@z.T,axis=0)
    count = 0
    for _ in range(14):
        # 另一缺口/已知条件/当前真格/格内原子
        w = rng.uniform(.1,4,(3,2,4,1))*a[None,None,:,:]
        w *= np.exp(rng.uniform(-.005,.005,w.shape))
        w /= w.sum()
        atom = w.sum(axis=2)
        cell = w.sum(axis=3)
        obs = np.zeros_like(atom)
        pred = np.zeros_like(atom)
        exact = np.log(w*w.sum(axis=(0,2,3),keepdims=True)/
                       (w.sum(axis=(2,3),keepdims=True)*w.sum(axis=0,keepdims=True)))
        for j in range(nbits):
            ids = raw & ((1<<j)-1)
            zi = z[:,j]
            for b in range(2):
                m0 = projector(atom[:,b,:].sum(axis=0), (1<<j)-1)(zi)
                for v in range(3):
                    law = atom[v,b]
                    m1 = projector(law,(1<<j)-1)(zi)
                    assert max(np.max(np.abs(m1)),np.max(np.abs(m0))) <= .75
                    obs[v,b] += np.log((1+zi*m1)/(1+zi*m0))
                    pred[v,b] += (m1-m0)**2
                    den = np.bincount(ids,weights=law)
                    for g in range(len(den)):
                        use = ids==g
                        x,y = m1[use][0],m0[use][0]
                        post = law[use]/den[g]
                        ratio = (1+zi[use]*x)/(1+zi[use]*y)
                        near(post@ratio,1+(x-y)**2/(1-y*y))
                        near(post@np.log(ratio),rel(x,y))
                        assert .5*(x-y)**2-1e-13 <= rel(x,y) <= 8/7*(x-y)**2+1e-13
                        count += 1
        residual = exact-obs[:,:,None,:]
        near(np.sum(w*np.exp(-residual)),1.)
        assert np.sum(atom*np.exp(obs-16/7*pred)) <= 1+1e-14
        err = np.sum(w*(np.arange(4)[None,None,:,None]!=decoded))
        h2 = -err*log(err)-(1-err)*log(1-err)
        assert 0 <= np.sum(w*residual) <= .02+h2+err*log(4)
        assert np.sum(atom*pred) <= 2*np.sum(w*exact)+1e-13
        assert np.all(cell>0)
    for p in range(1,150):
        L = ceil(4096*p*log(2))
        assert 96*p*log(2) < L/8 and 48*p*log(2)-L/32 <= -80*p*log(2)
    print("NIN29–35 确定位前缀、指数鞅",count)


def stars():
    # 原 SU(2) 三球上用球坐标求积。所有输入是合成旁路。
    rng = np.random.default_rng(22508)
    t,w = np.polynomial.legendre.leggauss(24)
    chi = (t[:,None,None]+1)*pi/2
    az = np.arange(32)*2*pi/32
    u = t[None,:,None]
    st = np.sqrt(1-u*u)
    coords = np.broadcast_arrays(np.cos(chi),np.sin(chi)*st*np.cos(az),
                                 np.sin(chi)*st*np.sin(az),np.sin(chi)*u)
    x = np.stack(coords,axis=-1).reshape(-1,4)
    haar = np.broadcast_to(w[:,None,None]*w[None,:,None]*np.sin(chi)**2/(2*32),
                           coords[0].shape).ravel()
    near(haar.sum(),1.)
    near((haar[:,None]*x).T@x,np.eye(4)/4)
    near(np.sum(x*x,axis=1),1.)
    tested = 0
    for beta in (.5,1.,2.,5.,8.):
        for _ in range(5):
            p = rng.normal(size=(6,4))
            p /= np.linalg.norm(p,axis=1,keepdims=True)
            weight = np.exp(beta*(x@p.T-1))
            q = haar*weight.prod(1)
            w0 = haar*weight[:,0]
            q /= q.sum()
            w0 /= w0.sum()
            cand = haar*np.exp(beta*x@p.sum(0))
            near(q,cand/cand.sum())
            full = q@np.log(q/w0)
            total = 0.
            labels = np.zeros(len(q),dtype=int)
            for j in range(4):
                z = np.where(x[:,j]>0,1.,-1.)
                d1,d2 = (np.bincount(labels,weights=h) for h in (q,w0))
                m1,m0 = (np.bincount(labels,weights=h*z)/d
                         for h,d in ((q,d1),(w0,d2)))
                total += d1 @ rel(m1,m0)
                labels = 2*labels + (z>0)
                tested += len(d1)
            assert -1e-11 <= total <= full+1e-10
            v,w = np.bincount(labels,weights=q),np.bincount(labels,weights=w0)
            near(total,v@np.log(v/w))
    print("NIN8、13 三球求积点",len(x),"单键位相对熵",tested)


def negative():
    # 严格正四号奇偶表，叠加与端点完全无关的公号对。
    states = np.array(list(product((-1,1),repeat=6)))
    a,b,h,t,u,v = states.T
    n = 0
    for rho, tau in product((.1,.3,.85,.99),(.03,.22,.66,.92)):
        p = (1+rho*a*b*h*t)*(1+tau*u*v)/64
        def mass(mask):
            labels = (((states+1)//2) * (1<<np.arange(6))).sum(1)&mask
            return np.bincount(labels,weights=p)[labels]
        def score(i,j,r):
            return np.log(mass(i|j|r)*mass(r)/(mass(i|r)*mass(j|r)))
        target = np.log(1+rho*a*b*h*t)
        near(score(1,2,60),target)
        near(score(1,2,20),0.)
        near(score(1,2,40),0.)
        near(score(20,40,0),np.log(1+tau*u*v))
        near(score(20,40,3)+score(20,40,0)-score(20,40,1)-score(20,40,2),target)
        n += len(p)
    for k in range(2,74):
        rho = 1-1/k**2
        x,y = np.array(list(product((-1.,1.),repeat=2))).T
        p = (1+rho*x*y)/4
        op = lambda f:(projector(p,1)(f)+projector(p,2)(f))/2
        q = rho*y
        lam = (1+rho)/2
        near(op(x+y),lam*(x+y))
        near(op(x-y),(1-lam)*(x-y))
        near(op(op(q))-op(q)+lam*(1-lam)*q,np.zeros_like(q))
        near((q@(p*(x+y)))**2/((x+y)@(p*(x+y))),rho**2*lam)
    print("NIN36–37 奇偶消项",n,"两自旋慢谱",72)


def main():
    cli = ArgumentParser()
    cli.add_argument("--lean", action="store_true")
    args = cli.parse_args()
    masks()
    integral()
    heat_graph()
    spectrum()
    cheb_peaks()
    reports()
    stars()
    negative()
    if args.lean:
        verify_lean()


if __name__ == "__main__":
    main()
