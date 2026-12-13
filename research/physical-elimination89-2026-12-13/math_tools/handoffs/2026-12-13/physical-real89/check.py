#!/usr/bin/env python3
"""第 89 轮独立复算。只用标准库，默认不写文件。"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import prod, cos, exp, fsum, isclose, log, pi, sin, sqrt
from pathlib import Path
from random import Random
import re

ROOT = Path(__file__).resolve().parent
rng = Random(890341)


def close(x, y, tol=2e-10):
    assert isclose(x, y, abs_tol=tol, rel_tol=tol), (x, y)


def at_most(x, y, tol=3e-10):
    assert x <= y + tol * (1 + abs(x) + abs(y)), (x, y)


def proof_inputs(tree):
    # sha256sum 输出按十月树的 YM/ 为根，不能改用同名文件的其他提交。
    hashes = {}
    for line in (ROOT / "sources.sha256").read_text().splitlines():
        digest, key = line.split("  ", 1)
        assert re.fullmatch(r"[0-9a-f]{64}", digest)
        assert key.endswith(".lean") and ".." not in Path(key).parts
        assert key not in hashes
        hashes[key] = digest
    assert len(hashes) == 74
    if tree:
        base = Path(tree)
        if (base / "YM").is_dir():
            base /= "YM"
        markers = {
            "Independent/ConstructionRun.lean": ["fundedRun", "constructionRun"],
            "R2I/Campaign/Accepted.lean": ["stoves", "lemma jewel"],
            "FullVolume/Finale/Program.lean": ["primary", "Jewel", "curves"],
            "FullVolume/Glide/Vac.lean": ["convergence", "alignment", "Winter"],
            "FullVolume/Gain/Rate.lean": ["lemma ticket", "lemma termsN"],
            "FullVolume/Table/Vola.lean": ["lemma register", "lemma passage"],
            "FullVolume/Table/Mirth.lean": ["lemma switchyard", "abbrev fn"],
            "FullVolume/Shroud/Script.lean": ["lemma sturdy"],
            "Progress/DIRECTED_RECIPE/Pellets.lean": [
                "sleepK", "tile_test", "tile_exact", "forced_zero"
            ],
            "RG/Activities.lean": ["vanish", "gas_one", "logHessian"],
            "RG/PathActions.lean": ["metric_zero", "loop_jets", "inChannels"],
            "RG/Patch.lean": ["frame_unique", "predictor_unique"],
            "RG/History.lean": ["def op", "def hatBeta", "adm m : 4 ≤ J m"],
        }
        stage = "PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/"
        markers.update({
            "FullVolume/C/Paint.lean": ["abbrev spatial", "retain:=fun", "lemma coating"],
            "FullVolume/C/Brawn.lean": ["lemma lavish", "Lives (Roof.spatial A).bake"],
            "FullVolume/C/Dart.lean": ["lemma masts", "(Boulevard.lays"],
            "FullVolume/C/Ribbon.lean": ["lemma at_turn", "def moment"],
            "FullVolume/Orbit/Stardust.lean": ["lemma gloss", "lemma savory"],
            stage + "Boulevard/Blue.lean": ["lemma lays", ".push u.beta u.eval", "Song.forward"],
            stage + "Trio/Panel.lean": ["lemma levy", "insight B"],
            stage + "Marlin/Foam.lean": ["lemma carries", "earlyValue (N)"],
            "AnalyticBridge/VERIFIED_RESET_STEP/Payment.lean": ["lemma settled", "scalar (target Q)"],
            "UVNext/PRICED_KERNELS/Tori.lean": ["def again", "exact_size=a.clock.op"],
            "Progress/DIRECTED_RECIPE/Recipe.lean": ["retain N m p := PeriodFuture"],
        })
        assert set(markers) <= set(hashes)
        for key, digest in hashes.items():
            data = (base / key).read_bytes()
            assert sha256(data).hexdigest() == digest, key
            for token in markers.get(key, ()):
                assert token in data.decode(), (key, token)
    links = 0
    for f in sorted(ROOT.glob("*.md")):
        t = f.read_text()
        assert t.count("\\[") == t.count("\\]"), f
        assert t.count("\\(") == t.count("\\)"), f
        for to in re.findall(r"\]\(([^)\s]+)\)", t):
            if to.startswith(("https://", "#")):
                continue
            target = ROOT / to.split("#")[0]
            assert target.is_file(), (f.name, target)
            links += 1
    return len(hashes), links


def arithmetic():
    a = Q(8, 256) / Q(17, 10)
    assert a == Q(5, 272) < Q(1, 50)
    assert Q(23, 17) / (1 - a) < 2
    assert Q(1, 10) + Q(31, 32) - 1 == Q(11, 160)
    assert Q(4) * Q(9, 8) / (Q(17, 10) - Q(1, 16)) < Q(8) / Q(17, 10)
    assert (Q(23, 10) + Q(1, 16)) / (Q(17, 10) - Q(1, 16)) / (1 - a) < 2
    assert Q(17, 20) ** 2 < Q(3, 4) < Q(5, 4) < Q(23, 20) ** 2
    # 对主张的有效范围用对数检验，不产生 exp(500000) 的浮点溢出。
    for y in (500000, 10**6, 10**12, 10**55):
        assert log(y) ** 2 < .01 * y
        assert log(17) + .01 * y < log(20) + y - log(y)
    v = [Q(1, 2), Q(-1, 2), Q(1, 2), Q(-1, 2)]
    assert sum(u*u for u in v) == 1
    assert 4 * sum((v[i]-v[j])**2 for i in range(4) for j in range(i)) == 16
    assert 16 * Q(3, 4) * 160 == 1920
    # C5 的两分支，允许初始温度差为零和活动差非零。
    for _ in range(300):
        n = 35
        gamma = [3 + i * .2 for i in range(n + 1)]
        f = [rng.random() * gamma[i+1] / 256 for i in range(n)]
        w = [rng.uniform(1.7, 2.3) for i in range(n+1)]
        D = rng.choice((0., rng.uniform(-1, 1)))
        xi0 = xi = rng.random()/4
        r = 1/16
        for t in range(n, 0, -1):
            u = abs(D)/gamma[t]/w[t]
            at_most(xi, max(u/8, r**(n-t)*xi0))
            d = 8*f[t-1]*max(u, xi)*rng.uniform(-1,1)
            at_most(abs(d), 8*f[t-1]*(abs(D)/1.7/gamma[t]+r**(n-t)*xi0))
            xi = r*max(u, xi)*rng.random()
            D += d
    # C13 按体积缩放以后，一次误差按单一指数累积。
    for k in range(1, 14):
        f = [Q(0)]
        p = Q(5001, 47)
        for _ in range(k):
            f.append(p * (1 + sum(f)))
        assert sum(f) + 1 == (1+p)**k


def response():
    # 一维横坐标上的平行链。正行、直接项、消二阶矩的额外刚度分开测。
    n = 33
    lift = lambda x: min(x, n-x)
    curl = [Q(-1), Q(1)]
    def conv(f, g):
        r = [Q(0)] * (len(f)+len(g)-1)
        for i,u in enumerate(f):
            for j,v in enumerate(g):
                r[i+j] += u*v
        return r
    row = conv(curl, [Q(1, 4), Q(1, 8), Q(5, 8)])
    high = conv(curl, curl)
    def hessian(f):
        g = [Q(0)] * n
        for i, u in enumerate(f):
            for j,v in enumerate(f):
                g[(j-i) % n] += u*v
        return g
    beta, a = Q(139, 7), Q(3, 10)
    H = [beta*(a*u+(1-a)*v)+Q(13, 5)*h for u,v,h in
         zip(hessian(curl), hessian(row), hessian(high))]
    assert sum(H) == 0
    assert -sum(lift(x)**2*val for x,val in enumerate(H))/2 == beta
    # 将两根边的稀疏扰动重复，验证对数价格的等比例恢复。
    def energy(active):
        return sum(H[(x-y)%n] for x in active for y in active) / 2
    for k in range(1,5):
        pair = [0,k]
        tiled = [11*m+i for m in range(3) for i in pair]
        assert energy(tiled) == 3*energy(pair)
        assert energy(pair)-energy([0])-energy([k]) == H[k]
    # D7 和 C11 的两边微分，三类随机预测器用同一后验。
    gamma = 2.73
    predictors = [(0.1, -0.8), (1.2, 1.8), (-0.4, 0.7)]
    weights = [.19, .24, .57]
    def log_density(x,y):
        return log(fsum(w * exp(gamma*(cos(x-u)+cos(y-v)))
                        for w,(u,v) in zip(weights,predictors)))
    posterior = [w * exp(gamma*(cos(u)+cos(v))-log_density(0,0))
                 for w,(u,v) in zip(weights,predictors)]
    close(sum(posterior),1)
    def avg(f):
        return fsum(w*f(u,v) for w,(u,v) in zip(posterior,predictors))
    cov = avg(lambda x,y:sin(x)*sin(y))-avg(lambda x,y:sin(x))*avg(lambda x,y:sin(y))
    def mixed(h):
        return fsum(i*j*log_density(i*h,j*h) for i,j in product((-1,1),repeat=2))/(4*h*h)
    close((4*mixed(.001)-mixed(.002))/3, gamma**2*cov, 2e-8)
    # 数值检验局部解析盘的三角多项式二导恢复。
    for deg in (3, 9, 18):
        a = [rng.uniform(-1, 1) for _ in range(deg+1)]
        size = 4*deg+1
        theta = [2*pi*u/size for u in range(size)]
        vals = [fsum(c*cos(t)**i for i,c in enumerate(a)) for t in theta]
        coeff = [fsum(w*cos(k*t) for w,t in zip(vals,theta))/size
                 for k in range(deg+1)]
        close(-2*fsum(k*k*coeff[k]*cos(k*pi/2) for k in range(1,deg+1)), 2*a[2])


def transpose(A):
    return list(zip(*A))


def mm(A,B):
    return [[fsum(x*y for x,y in zip(row,col)) for col in transpose(B)] for row in A]


def point(A, B, f):
    return [[f(x,y) for x,y in zip(r,s)] for r,s in zip(A,B)]


def scale(A,a):
    return [[a*x for x in row] for row in A]


def tr(A):
    return fsum(A[i][i] for i in range(len(A)))


def total(A):
    return fsum(map(fsum,A))


def power(A, k):
    B = [[float(i==j) for j in range(len(A))] for i in range(len(A))]
    while k:
        if k % 2:
            B = mm(B,A)
        k //= 2
        A = mm(A,A)
    return B


def kernel(t, q=.71, v=(.8, .6)):
    # 具有非均匀基态、最大根 1 和另一根 q 的真半群。
    w = (-v[1],v[0])
    return [[v[i]*v[j]+q**t*w[i]*w[j] for j in range(2)] for i in range(2)]


def op2(A):
    M = mm(A,transpose(A))
    return sqrt((tr(M)+sqrt((M[0][0]-M[1][1])**2+4*M[0][1]**2))/2)


def hs(A):
    return sqrt(total(point(A,A,lambda x,y:x*y)))


def density(P):
    u = [fsum(row) for row in P]
    w = [fsum(col) for col in transpose(P)]
    return [[x/(u[i]*w[j]) for j,x in enumerate(row)] for i,row in enumerate(P)]


def log_likelihood(P):
    return [[log(value) for value in row] for row in density(P)]


def inner(P,F):
    return total(point(P,F,lambda x,y:x*y))


def info(P):
    return inner(P, log_likelihood(P))


def markov():
    # P3 把一圆拆为两半，共同条件是对径两端。
    K = kernel(1)
    P = {x:prod(K[x[j]][x[(j+1)%4]] for j in range(4))/tr(kernel(4))
         for x in product(range(2),repeat=4)}
    close(fsum(P.values()),1)
    for x,prob in P.items():
        marg = lambda I:fsum(w for y,w in P.items() if all(y[i]==x[i] for i in I))
        close(prob*marg((0,2)),marg((0,1,2))*marg((0,2,3)))
    # W3 在同一弧上插入里侧指示，补距由 b 改 c。
    for a,b,c in [(2,2,1),(3,1,5),(2,6,4)]:
        ka,kb,kc=map(kernel,(a,b,c))
        P=scale(point(ka,kb,lambda x,y:x*y),1/tr(kernel(a+b)))
        G=point(kc,kb,lambda x,y:x/y)
        R=inner(P,G)
        close(R,tr(kernel(a+c))/tr(kernel(a+b)))
        H=[[kernel(1)[x][1]*kernel(a-1)[1][y]/ka[x][y] for y in range(2)]
           for x in range(2)]
        close(inner(point(P,G,lambda x,y:x*y),H)/R, kernel(a+c)[1][1]/tr(kernel(a+c)))
    # 有向局部价格正密度切成不同规模的矩形块，用一维投影核复核边费。
    J = [[1.,.2],[.7,.9]]
    model=scale(J,.5)
    for n,H in [(17,4),(37,7),(44,11)]:
        full=tr(power(model,n))
        block=total(power(model,H-1))/2
        removed=n-(n//H)*(H-1)
        delta=log(full)-(n//H)*log(block)
        at_most(removed*log(.2),delta)
        at_most(delta,0)


def cyclic_information():
    # I1、I2 按真实闭圈联合密度枚举。条件互信息另按三点定义复算。
    for q in (.17,.7,.94):
        K = lambda t:kernel(t,q)
        def ring(gaps):
            ks = [K(t) for t in gaps]
            z = tr(K(sum(gaps)))
            p = {x: prod(k[x[j]][x[(j+1)%len(gaps)]] for j,k in enumerate(ks))/z
                 for x in product(range(2),repeat=len(gaps))}
            close(fsum(p.values()),1)
            H = lambda d:-fsum(w*log(w) for w in d.values())
            def h(idx):
                out={}
                for w,v in p.items():
                    key=tuple(w[i] for i in idx)
                    out[key]=out.get(key,0)+v
                return H(out)
            n=len(gaps)
            val=H(p)+sum(h((i,)) - h((i,(i+1)%n)) for i in range(n))
            at_most(log(z),val)
            at_most(val,log(z)+sum(log(tr(K(sum(gaps)-t))/z) for t in gaps))
            return val,h
        val,_ = ring([6,6])
        step,h = ring([6,2,4])
        # 已有端点 0,1，在其余弧上以点 2 细分。
        cmi=h((0,2))+h((1,2))-h((2,))-h((0,1,2))
        close(val-step,cmi)
        fine,_=ring([2,2,2,2,2,2])
        at_most(fine,step)


def table():
    # T1 对任意内部试探。T7 到 T10 同步用非对径内片。
    count = 0
    for z in (.1,.51,.83,.97):
        for s,v in [(8,1),(20,2),(12,.15)]:
            b = s/2
            a = b-2*v
            kernel0 = lambda t:kernel(t,z)
            K, V, L, M = map(kernel0,(b,v,a,s-a))
            Z = tr(kernel0(s))
            S = log(Z)
            P = scale(point(K,K,lambda x,y:x*y),1/Z)
            P0 = scale(point(L,M,lambda x,y:x*y),1/Z)
            close(total(P),1)
            close(total(P0),1)
            at_most(info(P),info(P0))
            H = [[sqrt(x) for x in row] for row in P]
            close(op2(H),1/sqrt(Z))
            # 两端独立读出信道无需相同，测试交替转置的必要性。
            B = [[.82,.18],[.23,.77]]
            D = [[.95,.05],[.37,.63]]
            p = mm(mm(transpose(B),P0),D)
            alpha = max(0,info(P0)-info(p))
            logp = log_likelihood(p)
            at_most(info(p),info(P0))
            diag = list(map(fsum,P0))
            R = [[M[x][y]/sqrt(Z*diag[x]*diag[y]) for y in range(2)] for x in range(2)]
            eta = (hs(L)+hs(M))*hs(point(L,M,lambda x,y:x-y))/Z
            delta = alpha+sqrt(2*alpha)+eta
            E = lambda f:fsum(P0[x][y]*B[x][i]*D[y][j]*f(x,y,i,j)
                              for x,y,i,j in product(range(2),repeat=4))
            at_most(E(lambda x,y,i,j:abs(logp[i][j]-2*log(R[x][y]))),delta)
            def insert(J):
                return mm(mm(V,point(L,J,lambda x,y:x*y)),V)
            # v=0 的中间马氏核取等，有插入余量时 K_v 会缩小范数。
            close(op2(point(L,R,lambda x,y:x*y)),sqrt(Z))
            at_most(op2(insert(R)),sqrt(Z))
            for q in (4,8,16):
                for cap in (.01,.4,2):
                    J = [[min(exp(cap),exp(.5*t)) for t in row] for row in logp]
                    costs = [[max(0,x-2*cap) for x in row] for row in logp]
                    loss = inner(p,costs)
                    at_most(loss,delta+2*tr(kernel0(s-a))*exp(-cap)/sqrt(Z))
                    tilted = insert(mm(mm(B,J),transpose(D)))
                    target = insert([[min(exp(cap),x) for x in row] for row in R])
                    gap = hs(point(tilted,target,lambda x,y:x-y))
                    at_most(gap*gap,Z*exp(2*cap)*delta)
                    at_most(op2(target),sqrt(Z))
                    G = tr(power(mm(tilted,transpose(tilted)),q//2))/tr(kernel0(q*b))
                    U = (alpha+loss+2*log(G)/q)/(1-2/q)
                    at_most(S,U)
                    eps = (alpha+delta+2*tr(kernel0(s-a))*exp(-cap)/sqrt(Z)
                           +(2*S+4*cap)/q)/(1-2/q)+2*log(1+exp(cap)*sqrt(delta))
                    at_most(U,S+eps)
                    # 另取未截顶的非对称试探矩阵，独立枚举端片的传递闭圈。
                    f = [[rng.uniform(-2,2) for _ in range(2)] for _ in range(2)]
                    test = insert(mm(mm(B,[[exp(t) for t in row] for row in f]),transpose(D)))
                    T = tr(power(mm(test,transpose(test)),q//2))
                    if q == 4:
                        exact = fsum(test[x][y]*test[w][y]*test[w][r]*test[x][r]
                                     for x,y,w,r in product(range(2),repeat=4))
                        close(T,exact)
                    at_most((1-2/q)*S, info(P)-2*inner(p,f)+2*log(T/tr(kernel0(q*b)))/q)
                    count += 1
            # T13 的有限信道版。H0^B 是粗概率表逐点平方根。
            coarse = mm(mm(transpose(B),P),D)
            bound = max(0,info(P)-info(coarse))
            root = [[sqrt(x) for x in row] for row in coarse]
            at_most(op2(root),1/sqrt(Z)+sqrt(bound))
            # 归一化真核对单端条件提升的 Hellinger 误差。
            marg = list(map(fsum,P))
            u = list(map(fsum,coarse))
            w = list(map(fsum,transpose(coarse)))
            err2 = fsum((sqrt(P[x][y]*B[x][i]*D[y][j])
                      -sqrt(coarse[i][j]*B[x][i]*marg[x]/u[i]*D[y][j]*marg[y]/w[j]))**2
                         for x,y,i,j in product(range(2),repeat=4))
            at_most(err2,bound)
    return count


def holonomy():
    # 同一两态投影的半圈扭曲，以及 H3 的真实短长比值。
    V = (sqrt(.5),sqrt(.5))
    U = [[0.,1.],[1.,0.]]
    for z in (.19,.61,.9997):
        K = lambda t: kernel(t,z,V)
        for b in (.5,2.,6.):
            r = tr(mm(U,K(2*b)))/tr(K(2*b))
            close(r,(1-z**(2*b))/(1+z**(2*b)))
            P = scale(point(K(b),K(b),lambda x,y:x*y),1/tr(K(2*b)))
            d = [[K(b)[x][1-y]/K(b)[x][y]/r for y in range(2)] for x in range(2)]
            close(inner(P,d),1)
            close(inner(P,point(d,d,lambda x,y:x*y)),1/(r*r))
            for extra in (.3,2.,10.):
                h = b/2
                A = tr(K(h))
                T = scale(K(h),2)
                for i,j in product(range(2),repeat=2):
                    f = [min(T[i][u],T[j][u]) for u in range(2)]
                    sq = fsum(x*x for x in f)/2
                    c = K(b)[i][j]*2
                    at_most(c/A,fsum(f)/2)
                    at_most((c/A)**2,sq)
                    a = lambda t:fsum(f[x]*K(t)[x][y]*f[y]/2 for x,y in product(range(2),repeat=2))
                    at_most(sq*sq/A,a(h))
                    at_most(a(extra),K(b+extra)[i][j]*2)
                    theta = max(1,extra/h)
                    at_most(sq*(a(h)/sq)**theta,a(extra))


def charge_and_walk():
    # 真圆积分的离散求积只用作分部积分和收缩号数的复算。
    n = 1536
    theta = [2*pi*k/n for k in range(n)]
    for beta in (.1,.7,3,15):
        t = 6*beta
        w = [exp(t*(cos(x)-1)) for x in theta]
        norm = fsum(w)
        mean = lambda f:fsum(p*f(x) for x,p in zip(theta,w))/norm
        fisher = mean(lambda x:(t*sin(x))**2)
        close(fisher,t*mean(cos))
        at_most(fisher,6*beta)
        for l in range(1,10):
            v = mean(lambda x:cos(l*x))
            at_most(l*l*v*v,fisher*(1-v*v))
            for m in (4,12):
                at_most(abs(v)**(m//2),(1+l*l/t)**(-m/4))
    # R1、R6、R7 的概率代数。非平凡有序积分在小循环群上枚举。
    n = 9
    def conv(f,g):
        return [fsum(f[i]*g[(k-i)%n] for i in range(n)) for k in range(n)]
    f = [exp(1.5*cos(2*pi*i/n)) for i in range(n)]
    f = [x/fsum(f) for x in f]
    g = f
    for _ in range(8):
        g = conv(f,g)
    p = [n*x for x in g]
    eta = max(abs(t-1) for t in p)**2
    assert eta < 1
    marginal = [(.7*p[i]+.3*p[(i-1)%n]) for i in range(n)]
    gain = 0.
    for i,t in enumerate(marginal):
        post = .7*p[i]/t
        at_most(2*abs(post-.7),2*sqrt(eta)/(1-sqrt(eta)))
        gain += t/n*(post-.7)**2/(.7*.3)
    at_most(gain,eta/(1-sqrt(eta)))


def kernel_comparison():
    # K1–K3 里的离散点选取、Blaschke 因子和有限格余项。
    for n in (32, 133, 384, 767, 1425):
        grid = [i for i in range(n+1) if n <= 3*i <= 2*n]
        assert 4*len(grid) >= n
        for good in (grid[:(len(grid)+3)//4], grid[::4], grid):
            for m in (1, n//32):
                step = len(good)//m
                t = [Q(good[i*step], n) for i in range(m)]
                assert all(t[i+1]-t[i] >= Q(1,32*m) for i in range(m-1))
                d = Q(1,32)
                # 下界用 e<3 放宽，等式用有理数复算。
                for x in t:
                    b = prod(abs((x-y)/(x+y-2*d)) for y in t if y != x)
                    assert b >= Q(1,512)**(m-1)
                    assert m <= 1024**m * b
                # 整个 Blaschke 乘积本身在这些点为零，检验 K3 中保留项。
                for a in (Q(1,2),Q(2),Q(5)):
                    q = max(Q(1,2),*(abs((a/2-u)/(a/2+u-2*d))
                                      for u in (Q(1,3),Q(2,3))))
                    assert q < 1
                    assert prod(abs((a/2-u)/(a/2+u-2*d)) for u in t) <= q**m
    for q in (.5,.65,.94,.99):
        for n in (32,64,234,10000):
            for y in (.05,2,21,1e3,1e6):  # y = -log k_b
                m = min(n//32,max(1,int(y/(4*log(1024)))))
                at_most(m*log(1024)-y/2,log(1024)-y/4)
                gamma = min(.25,-log(q)/(4*log(1024)))
                at_most(m*log(q),log(2)+max(-y*gamma,n*log(q)/32))


def midpoint_and_cover():
    # (M2) 的一维高斯积分，含不同尺度与非对称两端。
    for beta in (.125, 1., 11.):
        for u,v in [(-1.,.7),(.37,.44),(.5,.5)]:
            delta = .002/sqrt(beta)
            val = fsum(sqrt(2*beta/pi)*exp(-beta*((i*delta-u)**2+(i*delta-v)**2))
                        for i in range(-8000,8001)) * delta
            close(val,exp(-.5*beta*(u-v)**2))
    # SU(2) 单位四元数的非交换方向。用有理球面参数精确核对两半步拼接。
    one = (Q(1),Q(0),Q(0),Q(0))
    def star(a):
        return (a[0], -a[1], -a[2], -a[3])
    def mul(*args):
        a,b,c,d = one
        for u,v,w,x in args:
            a,b,c,d = (a*u-b*v-c*w-d*x, a*v+b*u+c*x-d*w,
                       a*w-b*x+c*u+d*v, a*x+b*w-c*v+d*u)
        return (a,b,c,d)
    def quat():
        v = [Q(rng.randrange(-5,6),7) for _ in range(3)]
        z = sum(t*t for t in v)
        return tuple(t/(1+z) for t in [1-z]+[2*x for x in v])
    for _ in range(24):
        a,b,A,B,U,V,M = [quat() for _ in range(7)]
        assert mul(a,star(a)) == one
        r,l = [rng.choice((one,tuple(-x for x in one))) for _ in range(2)]
        u = mul(star(a),U,A,star(r))
        v = mul(star(b),V,B,star(l))
        g,G = mul(a,star(b)),mul(A,star(B))
        face = mul(g,V,star(G),star(U),r,star(l))
        assert mul(a,v,star(u),star(a)) == face
        f = mul(a,M,star(A),star(U),r)
        h = mul(star(b),V,B,star(M),star(l))
        assert mul(a,h,star(a),f) == face
    # C=Z/4, A=2C，半步标记在 C/A 上均匀，完整增量取两半之差。
    p = [Q(3,10),Q(1,10),Q(2,10),Q(4,10)]
    def conv(x,y):
        return [sum(x[j]*y[(i-j)%4] for j in range(4)) for i in range(4)]
    full = conv(p,[p[-i] for i in range(4)])
    B = [[p[(j-i)%4] for j in range(4)] for i in range(4)]
    T = mm(B,transpose(B))
    roots = (1,1j,-1,-1j)
    for n in (1,2,3,4,7):
        law = [Q(1),Q(0),Q(0),Q(0)]
        for _ in range(n):
            law = conv(law,full)
        assert law[0]+law[2] == law[1]+law[3] == Q(1,2)
        P = power(T,n)
        traces = [sum(P[(i-e)%4][i] for i in range(4)) for e in range(4)]
        for e in range(4):
            close(traces[e],4*float(law[e]))
        for e in product(range(4),repeat=3):
            close(prod(traces[i] for i in e), 2**3*float(prod(2*law[i] for i in e)))
        for j in range(4):
            coeff = sum(roots[-j*e%4]*traces[e] for e in range(4))/4
            amp = sum(roots[-j*e%4]*float(p[e]) for e in range(4))
            close(coeff.imag,0)
            close(coeff.real,abs(amp)**(2*n))
    # 半开胞 I 的面上传递。逐边取整，粗二上链与细拉回有同样周期。
    for n,L in [(3,3),(4,5)]:
        N = n*L
        x = [[rng.randrange(6) for _ in range(n)] for _ in range(n)]
        y = [[rng.randrange(6) for _ in range(n)] for _ in range(n)]
        def face(i,j):
            return (x[i][j]+y[(i+1)%n][j]-x[i][(j+1)%n]-y[i][j])%6
        X = lambda i,j:x[(i%N)//L][(j%N)//L] if i%L==L-1 else 0
        Y = lambda i,j:y[(i%N)//L][(j%N)//L] if j%L==L-1 else 0
        fine = []
        for i,j in product(range(N),repeat=2):
            lifted = (X(i,j)+Y(i+1,j)-X(i,j+1)-Y(i,j))%6
            assert lifted == (face(i//L,j//L) if i%L==j%L==L-1 else 0)
            fine.append((lifted+5*(i==j==N-1))%6)
        assert sum(fine)%6 == 5


def finite_branch():
    # S3 的同时共轭、斜基中的交换绕圈计数和左迹/右标签方向。
    from itertools import permutations
    F = list(permutations(range(3)))
    one = F[0]
    mul = lambda u,v:tuple(u[v[i]] for i in one)
    inv = lambda x:tuple(x.index(i) for i in one)
    conj = lambda u,v:mul(mul(u,v),inv(u))
    def commute(a,b):
        return mul(a,b)==mul(b,a)
    def orbit(triple):
        return min(tuple(conj(u,x) for x in triple) for u in F)
    triples = [t for t in product(F,repeat=3)
               if all(commute(a,b) for a,b in product(t,repeat=2))]
    reps = set(map(orbit,triples))
    assert len(reps)==21
    def central(t):
        return [u for u in F if all(commute(u,x) for x in t)]
    for t in reps:
        assert sum(len(central(x)) for x in triples if orbit(x)==t)==len(F)
        D = central(t)
        for h,theta in product(D,repeat=2):
            trace = sum(mul(mul(inv(h),u),theta)==u for u in D)
            orbit_h = {conj(u,h) for u in D}
            assert trace == sum(commute(u,h) for u in D)*(theta in orbit_h)
        for q in D:
            # 斜时间生成元乘空间绕圈，仍给 D 的双射。
            assert {mul(mul(q,x),t[0]) for x in D}==set(D)


def multiplicity():
    # F=Z/2 x Z/2，D={0,a,b}。J 位于 D^3 中但各坐标投影可不同。
    group = list(product(range(4),repeat=3))
    add = lambda p,q:tuple(x^y for x,y in zip(p,q))
    generators = [(1,0,2),(0,2,2)]
    J = {(0,0,0)}
    for g in generators:
        J |= {add(v,g) for v in J}
    assert len(J) == 4 and all(x!=3 for v in J for x in v)
    reps = {min(add(v,g) for g in J) for v in group}
    assert len(reps) == 16 and len(reps)%8 == 0
    for e in group:
        fixed = sum(min(add(add(x,e),g) for g in J)==x for x in reps)
        assert fixed == len(reps)*(e in J)
        odd = sum((-1)**sum((v&u).bit_count() for v,u in zip(x,e)) for x in J)
        assert odd in (0,len(J))
    # (V3) 到 (V4) 的整数推迟，允许 r 不是二的幂。
    for r,h in product((1,8,27,64,125,216),(2,7,18)):
        for q in (r.bit_length()+1,r.bit_length()+4):
            H = (1<<q)*h-1
            assert H-1 >= r*(h-1)
            j = q
            def budget(t,k):
                return (16*(1<<t)+6*t+96)*k
            while budget(j,h)-budget(j-q,H) <= r:
                j += 1
            assert j < q+64
            assert budget(j,h)-budget(j-q,H) > r >= log(r)
            assert Q(16*H,1<<q)==16*(h-Q(1,1<<q))
    assert 8**7==128**3


def pressure():
    # Y2 的反向费用，用相关的二元分箱标签独立检查。
    # 用确定标签 i = X xor V, j = Y xor W，V、W 可有联合噪声。
    for q,c,p in product((.22,.75,.95),(.1,.6,.98),(.1,.35)):
        K = kernel(1,q)
        Z = tr(kernel(2,q))
        P = scale(point(K,K,lambda x,y:x*y),1/Z)
        noise = [1-p,p]
        B = [[0.,0.],[0.,0.]]
        delta = 0.
        for x,y,v,w in product(range(2),repeat=4):
            joint = (1-c)*noise[v]*noise[w]+c*noise[v]*(v==w)
            B[x^v][y^w] += P[x][y]*joint
            delta += P[x][y]*joint*log(joint/(noise[v]*noise[w]))
        J = info(P)+delta
        root = [[sqrt(x) for x in row] for row in B]
        at_most(op2(root)-sqrt(max(0,J-info(B))),1/sqrt(Z))
        at_most(1/sqrt(Z),op2(root)+sqrt(delta))
    # X4 在取等的反长度 B(u)=c/u 上校验方向和物理长度因子。
    for v in (2,3,7,20):
        for t in range(1,v):
            assert Q(v,t)-Q(t,v)==(Q(v)-Q(t*t,v))/t


def threshold():
    # 所有取值改用 m^3 >= (2^19)^3 K^7，避免 K^{7/3} 浮点舍入。
    for K in (1,8,27,64,125):
        h = next(j for j in range(1,6) if j**3 == K)
        m = (1<<19)*h**7
        assert m**3 == (1<<57)*K**7
        assert (m-1)**3 < (1<<57)*K**7
        assert (24*h)**3 == 13824*K


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--october", help="十月源树根目录或其 YM 子目录")
    args = ap.parse_args()
    if not __debug__:
        raise RuntimeError("本脚本的复算使用 assert，请取消 -O")
    files, links = proof_inputs(args.october)
    arithmetic()
    response()
    markov()
    cyclic_information()
    cases = table()
    holonomy()
    charge_and_walk()
    kernel_comparison()
    midpoint_and_cover()
    finite_branch()
    multiplicity()
    pressure()
    threshold()
    print(f"通过，核验 {links} 个相对链接及 {files} 条来源记录")
    print(f"两态非均匀基态和有限分箱检验通过，共 {cases} 组参数")
    print("调参、平坦响应、弧替换与插值、中心缝、高斯半步、提升、有限分支、重数、双向热压、局部荷及阈值复算通过")
    print("已核对十月源树全部指纹" if args.october else "本次未传十月源树，不比较本地源文件内容")
    print("这些检验不代替纸面证明，不判定实际短迹条件是否通过。")


if __name__ == "__main__":
    main()

