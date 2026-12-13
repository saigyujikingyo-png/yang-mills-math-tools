"""多绕行高斯与 Fourier 常数的独立对照。只用有限矩阵和截断浮点积分。"""
from __future__ import annotations

from itertools import combinations, product
from math import pi

import numpy as np
from numpy.linalg import norm, slogdet, solve
from scipy.special import ive


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def logdet(mat):
    sign, value = slogdet(mat)
    check(abs(sign-1)<2e-10, "非正定行列式")
    return value


def lattice(k, n, angle, seed):
    """n^4 小格，前 k 轴扭曲周期，其余开边。保留所有完整面。"""
    vertices = list(product(range(n), repeat=4))
    root = (0,)*4
    idx = {x:i for i,x in enumerate(vertices)}
    def shift(x,i):
        return x[:i]+((x[i]+1)%n,)+x[i+1:]

    def twist(x,i):
        if i<k and x[i]==n-1:
            return np.exp(1j*angle[i])
        return 1.

    def available(x,i):
        return i<k or x[i]<n-1

    edges = [(x,i) for x in vertices for i in range(4) if available(x,i)]
    ex = {e:i for i,e in enumerate(edges)}
    m = len(edges)
    faces = [(x,i,j) for x in vertices for i,j in combinations(range(4),2)
             if available(x,i) and available(x,j)]
    P = np.zeros((m,len(vertices)), complex)
    for e,(x,i) in enumerate(edges):
        P[e,idx[x]] -= 1
        P[e,idx[shift(x,i)]] += twist(x,i)
    P = P[:,1:]
    D = np.zeros((len(faces),m),complex)
    for f,(x,i,j) in enumerate(faces):
        D[f,ex[x,i]] += 1.
        D[f,ex[shift(x,i),j]] += twist(x,i)
        D[f,ex[shift(x,j),i]] -= twist(x,j)
        D[f,ex[x,j]] -= 1.
    H = np.zeros((k,m),complex)
    starred = []
    for i in range(k):
        x = root
        for j in range(n):
            H[i,ex[x,i]] = 1.
            if j==n-1:
                starred.append(ex[x,i])
            x = shift(x,i)
    tree = []
    for x in vertices[1:]:
        i = max(j for j,v in enumerate(x) if v)
        parent = x[:i]+(x[i]-1,)+x[i+1:]
        tree.append(ex[parent,i])
    free = sorted(set(range(m))-set(tree)-set(starred))
    J = np.eye(m)[:,free]
    L = np.eye(m)[:,starred]
    change = np.column_stack((P,J,L))
    check(abs(slogdet(change)[1])<1e-10, "树坐标 Jacobian")
    check(norm(D@P)+norm(H@P)+norm(H@J)+norm(H@L-np.eye(k))<1e-10, "去根或跨边次序")
    rng = np.random.default_rng(seed)
    T = rng.normal(size=(9,len(faces))) / np.sqrt(len(faces))
    C = .41*np.eye(len(faces)) + T.T@T
    B0 = D.conj().T@C@D
    B = J.T@B0@J
    M1 = B0+P@P.conj().T+H.T@H
    cross = J.T@B0@L
    schur = np.eye(k)+L.T@B0@L-cross.conj().T@solve(B,cross)
    actual = logdet(B)
    required = logdet(M1)-2*logdet(P.conj().T@P)-logdet(schur)
    check(abs(required-actual)<3e-9, "W3 商行列式")
    return abs(required-actual), logdet(schur)


def bessel_mode(v):
    # -Fourier(log Δ)(v) = ∫ ∏ν ive(vν,2z) dz/z，z=|v|² exp(u)。
    v = np.asarray(v,dtype=float)
    r2 = v@v
    x,w = np.polynomial.legendre.leggauss(160)
    # 固定积分窗 [-10,10]，避免极大自变量上的特殊函数溢出。
    u = x*10.
    y = 2*r2*np.exp(u)
    values = ive(np.abs(v)[:,None],y[None,:]).prod(0)
    check(np.isfinite(values).all(), "Bessel 积分超出机器范围")
    return pi*pi*r2*r2*10.*(values@w)


def theta_sum(k):
    # c_k/d 由 theta 反演分到 [1,∞) 后积分。
    x,w = np.polynomial.legendre.leggauss(144)
    s = (x+1)*7.5+1.
    theta = 1.+2*np.sum(np.exp(-pi*np.arange(1,9)[:,None]**2 * s[None,:]),axis=0)
    return k/(2*(4-k))+7.5*w@((s+s**(k/2-3))*(theta**k-1))


def direct_cube(k, radius):
    # 逐层生成，正负方向对称。返回未含外部尾项的正和。
    i = np.arange(radius+1,dtype=float)
    m = 2-(i==0).astype(float)
    r = i*i
    s = 0.
    for _ in range(k-1):
        r = r[...,None]+i*i
        m = m[...,None]*(2-(i==0))
    mask = r>0
    s = (m[mask]/r[mask]**2).sum()
    return s/(pi*pi)


def phase_product(n, p2, theta):
    j = np.arange(n)
    lhs = np.sum(np.log(p2+2-2*np.cos((2*pi*j+theta)/n)))
    omega = 2*np.arcsinh(np.sqrt(p2)/2)
    rhs = np.log(2*(np.cosh(n*omega)-np.cos(theta)))
    return abs(lhs-rhs)


def main():
    for k in (1,2,3):
        errs = []
        corr = []
        for nt in (2,3):
            for angle in (np.zeros(k), np.arange(1,k+1)*.74):
                error, schur = lattice(k,nt,angle,101+nt+k)
                errs.append(error)
                corr.append(schur)
        if k == 1:
            check(max(abs(t) for t in corr)<1e-10, "单圈中性列")
        else:
            check(max(corr)>.1, "多圈 Schur 费用未参与")
        print(f"{k} 圈商行列式最大残差 {max(errs):.3g}，Schur 修正最大 {max(corr):.6f}")
    errors = [phase_product(n,p,theta) for n,p,theta in
              product((3,5,11,31),(.003,.1,3.,11.),(0.,.3,1.,pi))]
    check(max(errors)<1e-10, "扭曲 Laplace 乘积")
    print(f"扭曲 Laplace 乘积最大对数残差 {max(errors):.3g}")
    for v in ((1,0,0,0),(1,1,0,0),(1,1,1,0)):
        ans = [bessel_mode(n*np.array(v)) for n in (4,8,16,32)]
        check(abs(ans[-1]-1)<.006, "W4 常数")
        print("四维 Fourier 模，π²|ℓ|⁴ 归一", v, np.round(ans,8))
    for k in (1,2,3):
        c = theta_sum(k)
        direct = direct_cube(k,64)
        # |z|∞=m 的格点数至多 2k(2m+1)^{k-1} ≤ 2k·3^{k-1} m^{k-1}。
        bound = 2*k*3**(k-1)*64**(k-4)/((4-k)*pi*pi)
        check(0 < c-direct <= bound+1e-12, "Epstein 对照")
        if k==1:
            check(abs(c-pi*pi/45)<1e-11, "Stefan–Boltzmann 常数")
        print(f"每色 c_{k} 约 {c:.12f}，直接立方和 {direct:.12f}，尾界 {bound:.5g}")
    print("数值部分只检查有限恒等式及渐近首项，不提供连续极限或谱隙证书。")


if __name__ == "__main__":
    main()
