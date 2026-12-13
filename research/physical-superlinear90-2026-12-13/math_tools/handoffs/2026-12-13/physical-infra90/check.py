"""有限代数、显式格点与独立数值对照。无写文件操作。
从项目根执行 python3 -B math_tools/handoffs/2026-12-13/physical-infra90/check.py
"""
from __future__ import annotations

from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, pi, prod
from pathlib import Path
import re

import numpy as np
from numpy.linalg import eigh, matrix_power
from scipy.special import ive


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def close(x, y, name, atol=3e-10, rtol=3e-10):
    check(np.allclose(x, y, atol=atol, rtol=rtol), f"{name} 偏差 {np.max(np.abs(x-y))}")


def entropy(p):
    p = np.asarray(p)
    a = p[p > 0]
    return -(a * np.log(a)).sum()


def mi(p):
    return entropy(p.sum(0)) + entropy(p.sum(1)) - entropy(p)


def z2_transfer():
    """空间 2×1×1。精确枚举 64 张片及每步四种时间边。"""
    pts = range(2)
    sp = np.array(list(product((0, 1), repeat=6)), dtype=int).reshape(-1, 2, 3)
    tmp = np.array(list(product((0, 1), repeat=2)), dtype=int)
    mag = np.zeros(len(sp), dtype=int)
    for u, (i, j) in product(pts, combinations(range(3), 2)):
        mag += sp[:, u, i] ^ sp[:, u ^ (i == 0), j] ^ sp[:, u ^ (j == 0), i] ^ sp[:, u, j]
    el = np.zeros((len(sp), len(sp), len(tmp)), dtype=int)
    for u, i in product(pts, range(3)):
        el += (sp[:, None, None, u, i] ^ sp[None, :, None, u, i]
               ^ tmp[None, None, :, u] ^ tmp[None, None, :, u ^ (i == 0)])
    full = 2 * el + mag[:, None, None] + mag[None, :, None]
    transfer = (0.57 ** full).mean(2) / len(sp)
    vals, vec = eigh(transfer)
    check(vals[0] > -1e-12, "Gauss 投影核负本征值")
    check(np.count_nonzero(vals > 1e-12) == 32, "Gauss 物理维数")
    phi = abs(vec[:, -1])
    transfer /= vals[-1]
    eigen = np.maximum(0.0, vals / vals[-1])
    close(transfer @ phi, phi, "基态")
    close(transfer, transfer.T, "对称")
    return transfer, phi, eigen, mag


def pressure_check():
    T, phi, eigen, mag = z2_transfer()
    K = lambda n: matrix_power(T, n)
    S = lambda t: np.log((eigen**t).sum())
    H = lambda t: entropy(eigen**t/(eigen**t).sum())
    check((phi > 0).all(), "地态非严格正")
    q = T * phi[None, :] / phi[:, None]
    close(q.sum(1), 1.0, "Doob 条件概率")
    close((phi**2) @ q, phi**2, "Doob 平稳")
    rng = np.random.default_rng(91)
    nu = rng.random((64, 64))
    nu /= nu.sum()
    g = 2
    dplus = (nu * np.log(nu / (nu.sum(1)[:, None] * matrix_power(q, g)))).sum()
    dminus = (nu * np.log(nu / (nu.sum(0)[None, :] * matrix_power(q, g).T))).sum()
    ref = K(g)**2 / np.exp(S(2*g))
    close(dplus+dminus, mi(nu) + (nu*np.log(nu/ref)).sum()-S(2*g), "F2 双向费用")
    for t in (4, 8, 12, 16):
        a = t//2
        z = np.exp(S(t))
        pi_t = np.diag(K(t))/z
        m = np.sqrt(np.outer(pi_t, pi_t))
        h = [np.nan] + [((K(u)*K(t-u)/z) * np.log(K(u)/m)).sum() for u in range(1, t+1)]
        close(h[t], S(t), "h_t")
        F = [((K(s)*K(t-s)/z)*np.log(K(t-s)/z/np.outer(phi, phi))).sum() for s in range(t)]
        info = mi(K(a)**2/z)
        close(2*F[a]-2*F[0], info-S(t), "F4 结算")
        close(info, 2*h[a]-S(t), "原片信息")
        check(max(np.diff(h[1:])) <= 3e-12 and min(np.diff(h[1:], n=2)) >= -3e-12, "h 方向")
        check(F[a+1]-F[1] >= F[a]-F[0]-3e-12, "重叠费用")
        close(F[a+1]-F[1], h[a-1]-h[t-1], "重叠精确式")
        check(S(t)-1e-12 <= H(t) <= 2*S(a)+1e-12, "S/H")
        for m_pow in (16, 24):
            A = T @ np.diag(np.exp(-.8*mag)) @ T
            ins = np.trace(A @ K(t-2))/z
            f_long = np.trace(matrix_power(A, m_pow))/np.exp(S(2*m_pow))
            check(np.log(ins) <= np.log(f_long)/m_pow + (4/t)*H(t/2)+1e-10, "M1")
    print("Z₂ Wilson 空间 2×1×1，64 张片，32 个正谱根，F2、F4、M1 通过")


def integrate(fun, lo, hi, n=144):
    x, w = np.polynomial.legendre.leggauss(n)
    return (hi-lo)/2 * np.dot(w, fun(lo+(x+1)*(hi-lo)/2))


def su2_link():
    # 六个钉值均为 1 的真实 SU(2) 单边分布，Haar 径向因子 2sin²/π。
    ratios = []
    for b in (10., 40., 160., 640.):
        def moment(p):
            def integrand(theta):
                a = 12*np.sin(theta/2)**2
                return 2/pi*np.sin(theta)**2 * a**p * np.exp(-b*a)
            return integrate(integrand, 0., pi, 240)
        m = [moment(j) for j in range(3)]
        close(m[0], 2*ive(1, 6*b)/(6*b), "SU2 Haar 归一", atol=1e-14)
        ratios.append(b*b*(m[2]/m[0]-(m[1]/m[0])**2))
    check(min(ratios)>1.4 and abs(ratios[-1]-1.5)<.001, "SU2 单边条件方差")
    print("SU(2) 六个平坦钉值，β²Var(A_e)", np.round(ratios, 8))


def entropy_map(samples, weights):
    shape = samples.max(0).astype(np.int64)+1
    @lru_cache(None)
    def memo(I):
        if not I:
            return 0.
        idx = np.ravel_multi_index(samples[:, list(I)].T, shape[list(I)])
        return entropy(np.bincount(idx, weights=weights))
    def H(*sets):
        return memo(tuple(sorted(set().union(*sets))))
    def I(X, Y, E=()):
        return H(X,E)+H(Y,E)-H(E)-H(X,Y,E)
    return H, I


def extension_check():
    # 不同两条半周及非平移不变的正概率表。每壁两个比特。
    rng = np.random.default_rng(311)
    probs = rng.lognormal(size=(4, 4, 2, 2))
    probs /= probs.sum()
    samples = np.indices(probs.shape).reshape(4,-1).T
    H,I = entropy_map(samples, probs.ravel())
    A, B, L, F = [{i} for i in range(4)]
    rate = H(A,L,B)+H(B,F,A)-H(A)-H(B)
    close(rate, H(A,B,L,F)-I(A,B)+I(L,F,A|B), "SC3 条件熵恒等式")
    q = 4
    dims = ([4,2]*q)+[4]
    x = np.indices(dims).reshape(len(dims), -1).T
    fwd = probs.sum(3).transpose(0,2,1)
    rev = probs.sum(2).transpose(1,2,0)
    weights = fwd.sum((1,2))[x[:,0]]
    for j in range(q):
        k = fwd if j%2==0 else rev
        cond = k/k.sum((1,2))[:,None,None]
        weights *= cond[x[:,2*j], x[:,2*j+1], x[:,2*j+2]]
    close(weights.sum(), 1.0, "非平稳延拓总质量")
    close(entropy(weights), H(A)+(q//2)*rate, "两周期条件熵")
    # 每壁保留低位，故遗漏的高位未必无代价。
    extra = x[:, ::2]%2
    X = np.hstack((x, extra))
    Hx, Ix = entropy_map(X, weights)
    W = [{2*i+1,len(dims)+i,len(dims)+i+1} for i in range(q)]
    O = [{len(dims)+i} for i in range(q+1)]
    selected = set().union(*W)
    gap = sum(Hx(w) for w in W)-sum(Hx(o) for o in O[1:-1])-Hx(selected)
    rhs = sum(Ix(W[i], {2*i}, O[i]) for i in range(1,q))
    check(0 < gap <= rhs+1e-12, "SC4 缺少交叉处余量")
    print(f"非对称壁延拓 {len(x)} 条路径，遗漏费用 {gap:.9f}，SC4 上界 {rhs:.9f}")
    # 条件信息的逐层拆分。在每层按两侧依次加条件。
    points = np.indices([2]*9).reshape(9,-1).T
    _, I = entropy_map(points, rng.dirichlet(np.ones(len(points))))
    A,D,E,a,d,X,Y,C,_ = [{i} for i in range(9)]
    for it in range(100):
        idx = rng.permutation(9)
        A,D,E,a,d,X,Y,C,_ = [{int(i)} for i in idx]
        step = I(A|a,D|d,E|X|Y|C)-I(A,D,E|C)
        bound = I(a,D,A|E|C)+I(d,A|a,D|E|C)+I(X,D|d,A|a|E|C)+I(Y,A|a,D|d|X|E|C)
        check(step <= bound+1e-12, "SC2 逐层加条件")


def geometry():
    # 每个直积在指定 x 截面取 y、z 的循环距离球。
    t, h, wx, wy = 256, 1, 4, 40
    y,z = np.indices((t,t))
    dist = lambda a,b: np.minimum((a-b)%t, (b-a)%t)
    for i,j in product((0,1), repeat=2):
        y0, y1 = i*t//2, (1-i)*t//2
        z0 = j*t//2
        for r in (0,wx):
            C = dist(y,y0)<=h+r
            D = dist(y,y1)<=h+r
            core = (dist(y,y0+t//4)<=t//4+h+r) & (dist(z,z0)<=h+r)
            mount = (C|D) & (dist(z,z0)<=h+wy+r)
            W = core|mount
            O = C & (dist(z,z0)<=h+wy+r)
            check(np.array_equal(W&C,O), "x 扩张后交集")
            check((dist(z,z0)[W&~O&~D] <= h+r).all(), "交会位置")
            far = C&~O
            check(not ((W&~O)&(dist(y,y0)<30)&(dist(z,z0)>h+r)).any(), "前壁与新增部分")
            check((dist(z,z0)[far]>h+wy+r).all(), "交叉余量")
            # 剩余相距至少 wy。新条另一端的增宽部分必须沿 y 分开。
            far_y = np.maximum(0,dist(y,y0)-(h+r))
            far_z = np.maximum(0,h+wy+r+1-dist(z,z0))
            check(np.min(np.maximum(far_y,far_z)[W&~O])>=wy, "新条与前壁差集距离")
    print("两种壁截面、各半条的循环交集与两种分离方向通过")


def permutation_check():
    total = 0
    n = 6
    for count in range(n+1):
        C = (1,)*count+(0,)*(n-count)
        for D in product((0,1),repeat=n):
            cd, c, d = Counter(zip(C,D)), Counter(C), Counter(D)
            born = prod(factorial(v) for v in c.values())*prod(factorial(v) for v in d.values())
            denom = prod(factorial(v) for v in cd.values())
            observed = sum(Counter(zip(C,p))==cd for p in permutations(D))
            check(born==observed*denom, "C1 排列概率")
            total += factorial(n)
    p = np.array([.05,.25,.70])
    D = 7
    close(((p**D)**(1/D)).sum(), 1., "O4 独立")
    check((p**(1/D)).sum()>2., "O4 完全锁定")
    print(f"排列数逐项核算 {total} 次，重复字母反向对照通过")
    rng = np.random.default_rng(479)
    for size in range(2,10):
        for D in range(2,15):
            r = rng.dirichlet(np.ones(size+1))[:-1]
            a = r**(1/D)
            v = a/a.sum()
            q = rng.dirichlet(np.ones(size))
            lookup = (r*q**(1-D)).sum()
            best = (r*v**(1-D)).sum()
            close(np.log(best)/D, np.log(a.sum()), "V10 取等")
            check(lookup >= best-1.e-11, "V10 单侧")
    print("V10 加权同字母期望及最优参考，共 104 组")


def discrete_check():
    xi = np.unique(np.r_[np.log(np.arange(1.,1001.)), np.sqrt(np.arange(1.,49.))])
    rng = np.random.default_rng(479)
    a = rng.lognormal(0.,1.8,len(xi))
    a[1::4] = np.inf
    z = a[0]
    for j, dt in enumerate(np.diff(xi),1):
        z = min(a[j],np.exp(4*dt)*z)
        direct = np.min(np.exp(4*(xi[j]-xi[:j+1]))*a[:j+1])
        close(z,direct,"D1 全历史最小值")
    print(f"D1 两套网格合并，核对 {len(xi)} 个点")


def links():
    root = Path(__file__).resolve().parent
    touched = 0
    for entry in sorted(root.glob("*.md")):
        doc = entry.read_text()
        check(chr(167)*2 not in doc, f"未替换记号 {entry.name}")
        for link in re.findall(r"\]\(([^)]+)\)",doc):
            if link.startswith(("http:","https:","#")):
                continue
            dest = root / link.split("#")[0]
            check(dest.is_file(), f"失效链接 {entry.name} {dest}")
            touched += 1
    print(f"本地 Markdown 链接通过 {touched} 处")


if __name__ == "__main__":
    pressure_check()
    su2_link()
    extension_check()
    geometry()
    permutation_check()
    discrete_check()
    links()
    print("仅检验有限算式和数值对照。没有用有限复算替代原群、热力学极限或质量隙证明。")
