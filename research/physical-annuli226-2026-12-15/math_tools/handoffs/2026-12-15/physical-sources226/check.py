"""第226轮 NSR。离线、固定小表和有限线性代数，不运行 Wilson 生产链。"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from math import exp, factorial, log, sqrt
import os
from pathlib import Path
import re
import subprocess

for envkey in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[envkey] = "1"
import numpy as np


def verify_lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    lib = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any((p / "Mathlib/Tactic/Linarith.olean").is_file() for p in lib)
    path = here / "Audit.lean"
    src = path.read_text()
    assert not re.search(r"\b(axiom|unsafe|native_decide|admit|sorry|opaque|set_option)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names == re.findall(r"^#print axioms Sources226\.(\w+)", src, re.M)
    assert len(names) == len(set(names)) == 63
    proc = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
                          cwd=here, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, lib))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    report = re.findall(r"'Sources226\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    report += [(name, "") for name in re.findall(
        r"'Sources226\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(name for name, _ in report) == sorted(names)
    assert all(not deps or set(deps.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, deps in report)
    print("Lean 4.32 标量引理及逐名公理核查", len(names))


def near(a, b, tol=2e-11):
    a = np.asarray(a)
    b = np.asarray(b)
    err = float(np.max(abs(a-b)/(1+np.maximum(abs(a),abs(b)))))
    assert err < tol, err
    return err


def projection(weights, labels):
    # 矩阵作用在真实读数上，非对称时伴随按 weights 计算。
    block = (labels[:, None] == labels[None, :])*weights[None, :]
    return block/block.sum(axis=1, keepdims=True)


def quadrature(n=96):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x+1)/2, w/2


def kl(m, a):
    return m*np.log(m/a)-m+a


def tables():
    rng = np.random.default_rng(226001)
    states = np.arange(256)
    # D,H0,H1,H2,T,A,B,W 都是原值，前缀按确定次序读。
    mesh, mass = quadrature()
    checks, tilts, err = 0, 0, 0.
    for _ in range(5):
        raw = rng.integers(1, 29, size=states.size).astype(float)
        w = raw/raw.sum()
        def probs(mask):
            keys = states & mask
            return np.bincount(keys, weights=w)[keys]
        def info(a, b, c):
            return w@np.log((probs(a | b | c)*probs(c)) /
                            (probs(a | c)*probs(b | c)))
        left = info(14,16,97)
        right = 0.
        wall = 0.
        for e in (2,4,8):
            f = e-1
            r = f | 112
            right += info(e,16,f | 96)
            wall += info(e,128,f)
            pf = projection(w, states & f)
            pr = projection(w, states & r)
            po = projection(w, states & (255 ^ e))
            p = po@((states & e) != 0).astype(float)
            a = pf@p
            total = 0.
            for g in (p,1-p):
                mean = pf@g
                target = pr@g
                total += w@kl(target,mean)
                near(pr@mean,mean)
                integr = 0.
                for j,(t,b) in enumerate(zip(mesh,mass)):
                    rho = t/(1-t)
                    num = g/(g+rho)-mean/(mean+rho)
                    cond = (pr@((g+rho)*num))/(target+rho)
                    pred = target/(target+rho)-mean/(mean+rho)
                    err = max(err,near(cond,pred))
                    integr += b/t/(1-t)*(w@((g+rho)*cond**2))
                    if j % 16 == 0:
                        ptilt = projection(w*(g+rho), states & r)
                        near(ptilt@num,cond)
                        # 任意试词的投影余项和极值的平方分解。
                        z = rng.normal(size=len(w))
                        rem = num-(z-ptilt@z)
                        near(ptilt@rem,cond)
                        near((w*(g+rho))@(rem**2-(rem-cond)**2),
                             (w*(g+rho))@(cond**2))
                    tilts += 1
                err = max(err,near(integr,w@kl(target,mean)))
                checks += len(w)
            near(total,info(e,112,f))
            assert total+1e-12 >= info(e,16,f | 96)
            near(pf@a,a)
        near(left,right)
        near(wall,info(14,128,1))
        assert wall+2e-13 >= info(4,128,3)
    print("NSR1–11 正表配置",checks,"参数积分",tilts,"最大误差",f"{err:.2e}")


def exact_identities():
    vals = [Fraction(n,d) for n,d in ((1,1000),(1,11),(1,2),(1,1),(3,2),(9,1),(370,1))]
    def dens(x,a,r):
        return r*(x-a)**2/((x+r)*(a+r)**2)
    tests = 0
    for x,a,r in product(vals, repeat=3):
        lhs = (x+r)*(x/(x+r)-a/(a+r))**2/r
        assert lhs == dens(x,a,r)
        assert lhs == x*(1/(a+r)-1/(x+r))+(a-x)*a/(a+r)**2
        for R in (1,2,8,31,512):
            assert dens(x,a,r) <= (1+R)**2*dens(x,a,r+R*a)
            t = r+R*a
            deriv = t*(x+a+2*t)**2/(4*(a+t)**2*(x+t)**3)
            assert deriv <= Fraction(9,4)/(t*(x+t))
            tests += 1
    print("NSR7–8、25、29 精确分数",tests)


def sphere():
    # 以 (sqrt(u)exp(iθ),sqrt(1-u)exp(iφ)) 在 S³ 上作积求积。
    u, weights = quadrature(18)
    v = 2*np.pi*np.arange(28)/28
    q,theta,phi = np.meshgrid(u,v,v,indexing="ij")
    pts = np.stack([np.sqrt(q)*np.cos(theta),np.sqrt(q)*np.sin(theta),
                    np.sqrt(1-q)*np.cos(phi),np.sqrt(1-q)*np.sin(phi)],axis=-1)
    pts = pts.reshape(-1,4)
    near((pts**2).sum(axis=1),np.ones(len(pts)))
    haar = np.repeat(weights,len(v)**2)/len(v)**2
    rng = np.random.default_rng(226002)
    count = 0
    for beta in (0.1,1.,4.,11.):
        for _ in range(5):
            path = rng.normal(size=(6,4))
            path /= np.linalg.norm(path,axis=-1,keepdims=True)
            faces = np.exp(beta*(pts@path.T-1))
            prob = faces.prod(axis=1)
            a0 = faces[:,0]
            prob /= haar@prob
            a0 /= haar@a0
            cond = np.exp(beta*(pts@path.sum(axis=0)))
            cond /= haar@cond
            near(cond,prob)
            assert prob.min() >= exp(-12*beta)
            assert 0 <= haar@kl(cond,a0) <= 24*beta
            count += 1
    print("NSR4 三球求积点", len(pts), "六面外力",count)


def matrix_op(H, fn):
    lam, basis = np.linalg.eigh(H)
    assert lam.min() >= -2.e-10
    return (basis*fn(np.maximum(0.,lam)))@basis.T


def wave():
    rng = np.random.default_rng(226003)
    n, count, err = 13, 0, 0.
    for rate in (1.,7.,55.,300.):
        for _ in range(5):
            diag = rng.uniform(1.,2.,n)
            diag[0] *= rate
            D = np.diag(diag)+np.diag(rng.uniform(-.95,.95,n-1)/diag[1:],1)
            H = D.T@D
            H1 = D@D.T
            off = H1-np.diag(np.diag(H1))
            assert abs(off).sum(axis=0).max() <= 2
            x = np.eye(n)[0]
            near(D@x,diag[0]*x)
            for j in range(1,n):
                inside = D[:j,:]
                Hin = inside.T@inside
                for t in (j/16,j/5,j/2):
                    f = lambda z:np.cos(t*np.sqrt(z))
                    g = lambda z:t*np.sinc(t*np.sqrt(z)/np.pi)
                    whole = matrix_op(H,f)@x
                    part = matrix_op(Hin,f)@x
                    u = D@matrix_op(H,g)@x
                    assert np.linalg.norm(u) <= 1+1e-10
                    err = max(err,near(u,matrix_op(H1,g)@(D@x),2e-9))
                    # 异槽耦合上界取 2，适用于此矩阵族。
                    fac = 2**j*t**(2*j)/factorial(2*j)
                    tail = np.linalg.norm(u[j:])
                    der = np.linalg.norm(np.sqrt(np.diag(H1)[j:])*u[j:])
                    assert tail <= fac+2e-9
                    assert der <= fac*(2*j/t)+2e-9
                    bound = fac*(1+sqrt(2)*t/(2*j+1))
                    assert np.linalg.norm(whole-part) <= bound+2e-9
                    count += 1
    print("NSR12–16 一阶系统遮挡",count,"交织最大误差",f"{err:.2e}")


def phi(x):
    t = np.abs(x)
    return (1+t)*np.log1p(t)-t


def signed():
    rng = np.random.default_rng(226004)
    n = 18000
    t = np.concatenate([rng.uniform(-.999999,0.,n//2),np.exp(rng.uniform(-15.,12.,n//2))])
    value = (1+t)*np.log1p(t)-t
    assert np.max(phi(t)-value) <= 1e-12
    assert np.max(value-4*phi(t)) <= 1e-12
    a = np.exp(rng.uniform(-20.,7.,n))
    z, r = rng.normal(size=(2,n))
    diff = a*np.abs(phi((z+r)/a)-phi(z/a))
    assert np.all(diff <= abs(r)*(np.log1p((abs(z)+1)/a)+abs(r))+1e-11)
    assert np.all(phi(z+r) <= 2*phi(z)+2*phi(r)+1e-11)
    print("NSR21–23 实数校正",n)

def posterior():
    # 原 Laplace 半群作用在二维圆环，四个实读数分别用 x, y, x+y, x-y。
    n = 80
    x, z = np.meshgrid(2*np.pi*np.arange(n)/n,2*np.pi*np.arange(n)/n,indexing="ij")
    kx, kz = np.meshgrid(np.fft.fftfreq(n)*n,np.fft.fftfreq(n)*n,indexing="ij")
    energies = kx**2+kz**2
    walls = [kx==0,kz==0,kx==kz,kx==-kz]
    def kernel(u):
        b = .59*exp(-2*u)
        c = .15*exp(-4*u)
        d = .18*exp(-2*u)
        m = 1 + b*np.cos(x+z) + c*np.cos(2*x) + d*np.cos(x-z)
        dx = -b*np.sin(x+z)-2*c*np.sin(2*x)-d*np.sin(x-z)
        dz = -b*np.sin(x+z)+d*np.sin(x-z)
        du = -2*b*np.cos(x+z)-4*c*np.cos(2*x)-2*d*np.cos(x-z)
        return m, dx**2+dz**2, du
    p = kernel(0.)[0]
    times = (0.,.007,.035,.08,.2,.55,.92)
    err = 0.
    tests = 0
    t, w = quadrature(56)
    for u in times:
        m,grad2,du = kernel(u)
        near(m,np.fft.ifft2(np.fft.fft2(p)*np.exp(-u*energies)).real)
        near(1.,m.mean())
        fisher = np.mean(grad2/m)
        err = max(err,near(-np.mean(du*np.log(m)),fisher))
        entropy = kl(m,1.).mean()
        wall_kl = 0.
        for mask in walls:
            wall_kl += kl(np.fft.ifft2(np.fft.fft2(m)*mask).real,1.).mean()
        for R in (1.,8.,80.):
            totals = np.zeros(6)
            for v,wt in zip(t,w):
                r = R/v
                y = np.sqrt(r)*(m-1.)/((1.+r)*np.sqrt(m+r))
                dy = sqrt(r)*(m+1+2*r)/(2*(1+r)*(m+r)**1.5)
                # 常数、四带、正低频窗和高频余项。
                power = (np.abs(np.fft.fft2(y-y.mean()))/n**2)**2
                whole = np.mean(y**2)
                variance = power.sum()
                vis = sum(power[mask].sum() for mask in walls)
                low = (energies>0)&(energies<=5)
                hidden = low & (~np.logical_or.reduce(walls))
                rest = power[~low].sum()
                paid = np.mean(dy**2*grad2)
                observed = power[low].sum()-power[hidden].sum()
                assert observed <= vis+1e-13
                assert rest <= paid/5+1e-13
                assert variance >= whole*R/(1+R)-1e-13
                totals += wt*(R/v**2)*np.array([whole,variance,vis,rest,paid,observed])
                tests += 1
            Y, var, vis, rest, paid, _ = totals
            assert entropy/(1+(1+R)**2)-1e-12 <= Y <= entropy+1e-12
            assert var >= Y*R/(1+R)-1e-12
            assert vis <= 16*Y/R+2*wall_kl+1e-12
            assert paid <= 2.25*np.log1p(m.max())*fisher+1e-12
            assert rest <= paid/5+1e-12
    print("NSR18、24–34 双圆原扩散",tests,"熵耗散最大误差",f"{err:.2e}")


def rare():
    rng = np.random.default_rng(226005)
    t, w = quadrature(128)
    tests = 0
    # 单个条件上的 M/a 可远大于二，切换两个估计点。
    for ratio,R in product((.02,.5,1.,1.1,1.99,2.,2.01,4.,20.,70.,500.),(1.,5.,59.)):
        prob = rng.random(9)
        prob /= prob.sum()
        m = np.exp(rng.uniform(-2.,2.,9))
        m *= ratio/(m@prob)
        M = m@prob
        charge = 0.
        for tt,wt in zip(t,w):
            r = R/tt
            y = np.sqrt(r)*(m-1)/((1+r)*np.sqrt(m+r))
            b = np.sqrt((m+r)/(M+r))
            near(prob@(b*b),1)
            near(prob@(y*b),sqrt(r)*(M-1)/((1+r)*sqrt(M+r)))
            assert 1-(prob@b)**2 <= M/(M+r)+1e-12
            if M <= 2:
                assert (prob@y)**2 <= 2*(prob@(y*b))**2+4*(prob@(y*y))/R+1e-12
            else:
                assert (prob@y)**2 <= min(2*(M+1)*r,(M+1)**2)/(1+r)**2+1e-12
            charge += wt*R/tt**2*(prob@y)**2
            tests += 1
        if M>2:
            assert charge <= 2*(M+1)*np.log1p(M)+(M+1)+1e-8
            assert charge <= 40*kl(M,1.)
    print("NSR26–28 条件均值两区",tests)


def spectral():
    # 不对易的四个条件投影。同一张有限状态表中，H 由各单点条件投影生成。
    rng = np.random.default_rng(226006)
    n = 64
    basis = np.arange(n)
    tests = 0
    max_commutator = 0.
    for run in range(10):
        p = rng.random(n)+.05
        p /= p.sum()
        def op(mask):
            w = np.sqrt(p)
            return (w[:,None]*projection(p,basis & mask))/w[None,:]
        H = sum(rng.uniform(.2,1.)*(np.eye(n)-op(63 ^ (2**j))) for j in range(6))
        w = np.sqrt(p)
        near(H@w,0.)
        eig, base = np.linalg.eigh(H)
        assert -1e-12 < eig[0] < 1e-12 and eig[1]>1e-5
        walls = [op(j) for j in (3,12,48,21)]
        B = sum(walls)
        for cut in (8,19,28,43):
            el = base[:,1:cut+1]
            E = el@el.T
            visible,V = np.linalg.eigh(el.T@B@el)
            L = eig[cut]
            for theta in (.01,.1,.4):
                interior = el@V[:,visible<theta]
                Q = interior@interior.T
                near(E@Q,Q)
                near(Q@Q,Q)
                assert np.linalg.eigvalsh(Q@B@Q-theta*Q)[-1] < 1e-11
                max_commutator = max(max_commutator,np.linalg.norm(H@Q-Q@H))
                f = rng.normal(size=n)
                f -= w*(f@w)
                norm = lambda z: z@z
                tail = norm(f-E@f)
                assert L*tail <= f@(H@f)+1e-11
                assert norm((E-Q)@f) <= (2*sum(norm(P@f) for P in walls)+8*tail)/theta+1e-10
                tau = rng.uniform(.2,1.)
                K = matrix_op(H,lambda t:np.exp(-tau*t))
                assert norm((np.eye(n)-E)@K@f) <= exp(-2*tau*L)*norm(f)+1e-10
                if interior.shape[1]:
                    Z,_ = np.linalg.qr(K@interior)
                    assert norm(Q@K@f) <= norm(Z.T@f)+1e-10
                tests += 1
    assert max_commutator > .01
    print("NSR32–36 非对易压缩",tests,"最大交换子范数",f"{max_commutator:.5f}")


def filters():
    tests = 0
    for j in (32,68,100,199,418):
        d = j+2
        b = j/32
        for lam in np.geomspace(1.e-13,40,450):
            q = np.sinc(b*sqrt(lam)/np.pi)**2
            assert q**2 <= (1+(d/b)**2)**2/(1+d*d*lam)**2 + 2e-13
            t = min(j/32,np.pi/sqrt(lam))
            den = 2*np.sin(t*sqrt(lam)/2)**2
            assert 2/den <= 8192*max(1,1/(j**2*lam))
            tests += 1
    for eps in (.01,.15,.81,.99999):
        U,A,B = np.array(list(product((-1.,1.),repeat=3))).T
        weights = (1+eps*U*A*B)/8
        for value in (A,B):
            near(projection(weights,value)@U,0.)
        near(projection(weights,A+2*B)@U,eps*A*B)
        near(weights@np.log(8*weights),.5*((1+eps)*log(1+eps)+(1-eps)*log(1-eps)))
    print("NSR37–40 乘子",tests,"严格正三号表",4)



def paths():
    # 四个离散坐标 (T,H1,H2,V)，V 为未公开的公共隐变量。
    # 两次更新都先按给其余坐标重抽 V 的连续时间核，再按真条件报告 H。
    rng = np.random.default_rng(226007)
    states = np.arange(16)
    count = 0
    for repeat in range(9):
        w = rng.integers(1,45,len(states))
        # 当前两根所在两行同律。
        swap = (states & 9) | ((states & 2) << 1) | ((states & 4) >> 1)
        weights = (w+w[swap])/(2*w.sum())
        def cond(mask):
            return projection(weights, states & mask)
        def distribution(mask, root):
            prob = cond(mask)@((states & root)!=0).astype(float)
            return np.column_stack([1-prob,prob])
        def transition(root):
            c = exp(-(.2+repeat*.1))
            return (c*np.eye(len(states))+(1-c)*cond(7)) @ cond(15 ^ root)
        U, V = transition(2),transition(4)
        near(weights@U,weights)
        near(weights@V,weights)
        weights3 = weights[:,None,None]*U[:,:,None]*V[None,:,:]
        i,j,k = np.nonzero(weights3)
        probs = weights3[i,j,k]
        near(np.bincount(k,weights=probs),weights)
        assert np.all((states[i]&1)==(states[k]&1))
        assert np.all((states[j]&2)==(states[k]&2))
        count += len(i)
        first = np.zeros(len(i))
        second = first.copy()
        ell = first.copy()
        truth = first.copy()
        pieces = []
        for z,h,pref,mat in ((i,2,0,U),(j,4,2,V)):
            q = mat@np.eye(2)[((states&h)!=0).astype(int)]
            b = distribution(0,h)
            true = distribution(1|pref,h)
            less = distribution(pref,h)
            col = ((k&h)!=0).astype(int)
            at = lambda table:table[z,col]
            first += np.log(at(q)/at(true))
            second += np.log(at(less)/at(b))
            truth += np.log(at(true)/at(less))
            logratio = np.log(at(q)/at(b))
            charge = kl(q,b).sum(axis=1)[z]
            ell += logratio
            pieces.append((logratio,charge))
        near(ell-truth,first+second)
        near(probs@np.exp(-first),1.)
        near(probs@np.exp(-second),1.)
        near(probs@ell,sum(probs@c for _,c in pieces))
        near(probs@pieces[0][1],probs@pieces[1][1])
        for cap in (0.,.01,.04,.13,2.):
            opened = np.ones(len(i),dtype=bool)
            used = np.zeros(len(i))
            pay = used.copy()
            for lr,cost in pieces:
                opened &= used+cost <= cap
                used += opened*cost
                pay += opened*lr
            near(probs@np.exp(-pay),1.)
            near(probs@used,probs@pay)
            assert probs@np.maximum(pay,0) <= cap+exp(-1)+1e-13
    print("NSR41–44 穷举路径",count,"停止核查",45)


def scalarweight(a,r):
    # 积分的闭式，小 r/a 用二阶展开。
    a, r = np.broadcast_arrays(a,r)
    x = r/a
    out = 1/(2*a)
    return np.where(x < 1e-5, out*(1-x/3+x*x/6),
                    phi(x)/np.maximum(x*x,1e-24)/a)


def observation():
    t,mass = quadrature(144)
    rat = np.concatenate(([0.],np.geomspace(1e-4,200.,220)))
    a = 2.37
    r = a*rat
    rho = a*t/(1-t)
    integral = (mass*t)[:,None]/(a+(1-t[:,None])*r)
    near(integral.sum(axis=0),scalarweight(a,r),2.e-10)
    rng = np.random.default_rng(226008)
    checks = 0
    largest = 0.
    n = 64
    labels = np.arange(n)
    for _ in range(10):
        w = rng.uniform(.2,2,n)
        w /= w.sum()
        root = np.sqrt(w)
        def op(mask):
            return root[:,None]*projection(w,labels & mask)/root[None,:]
        H = sum(rng.uniform(.1,1.)*(np.eye(n)-op(63 ^ 2**j)) for j in range(6))
        walls = [op(mask) for mask in (9,17,37,41)]
        h,V = np.linalg.eigh(H)
        for cut in (9,21,46):
            el = V[:,1:cut+1]
            a = rng.uniform(.1,.75)
            z = el@rng.normal(size=cut)
            for cap in (.2,1.,40.):
                M = np.minimum(abs(z/root),cap)
                y = scalarweight(a,M)
                A = (el.T*y)@el
                B = np.zeros_like(A)
                for Pi in walls:
                    weight = scalarweight(a,(Pi@(root*M))/root)
                    compressed = Pi@el
                    block = (compressed.T*weight)@compressed
                    assert np.linalg.eigvalsh(A-block).min() > -1e-9
                    B += block
                assert np.linalg.eigvalsh(A)[0] >= .5/(a+cap)-1e-10
                sq = matrix_op(A,np.sqrt)
                inv = matrix_op(A,lambda t:t**(-.5))
                val,basis = np.linalg.eigh(inv@B@inv)
                assert val[0]>-1e-9 and val[-1]<4+1e-9
                c = el.T@z
                for theta in (.03,.2,.75):
                    retained = basis[:,val<theta]
                    Q = inv@retained@retained.T@sq
                    near(Q@Q,Q,2e-9)
                    near(Q.T@A,A@Q,2e-9)
                    largest = max(largest,float(np.linalg.norm(Q-Q.T)))
                    seen = c-Q@c
                    near(seen@A@(Q@c),0.,2e-9)
                    assert theta*(seen@A@seen) <= c@B@c+1e-8
                    assert np.linalg.eigvalsh(Q.T@(B-theta*A)@Q).max() < 2e-9
                    q = el@(Q@c)
                    z0 = el@seen
                    assert np.all(y*z*z <= 2*y*(q*q+z0*z0)+2e-9)
                    assert np.all(a*phi(z/root/a) <= y*(z/root)**2+2e-9)
                    checks += 1
    assert largest > .01
    print("NSR46–52 熵权求积",len(r),"加权压缩",checks,"投影非对称范数",f"{largest:.6f}")

def main():
    cli = ArgumentParser()
    cli.add_argument("--lean",action="store_true")
    args = cli.parse_args()
    tables()
    exact_identities()
    sphere()
    wave()
    signed()
    posterior()
    rare()
    spectral()
    filters()
    paths()
    observation()
    if args.lean:
        verify_lean()


if __name__ == "__main__":
    main()

