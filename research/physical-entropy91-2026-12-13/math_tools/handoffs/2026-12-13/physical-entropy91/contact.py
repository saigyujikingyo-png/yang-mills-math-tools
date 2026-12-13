"""厚带的代数与频率截断测试。保留正反跃迁和未反射带。"""
from fractions import Fraction as Q
from math import exp, pi
import numpy as np


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def ring():
    rng = np.random.default_rng(68431)
    largest = 0.0
    neq = hits = 0
    for n in range(4, 14):
        k = np.arange(n)
        fourier = np.exp(2j * pi * np.outer(k, k) / n) / np.sqrt(n)
        freq = 2 * pi * k / n
        delta = freq[:, None] - freq
        # 平移不变的实对称、正定且严格正核
        for r in (0.15, 0.84):
            energies = r * (1 - np.cos(freq))
            def P(l):
                return ((fourier * np.exp(-l * energies)) @ fourier.conj().T).real
            check(P(1).min() > 0, "支架不全")
            for D in (1, 3):
                R = 6 * D + 18
                Z = np.trace(P(R))
                C = P(D) * rng.uniform(-1, 1, (n,n))
                L = fourier.conj().T @ C @ fourier
                for b in (1, R // 2-D, R-2*D-1):
                    J = np.exp(-energies[:,None]*b - energies*(R-2*D-b))/Z
                    left, right = np.abs(L)**2 * J, np.abs(L.T)**2 * J
                    cross = L * L.T * J
                    check(min(left.min(),right.min())>=0, "镜谱负")
                    check(max(left.sum(),right.sum())<=1+1e-12, "镜谱超额")
                    check(np.all(np.abs(cross) <= (left+right)/2+1e-14), "交叉变差")
                    for d in (-3,-2,0,1,2):
                        Cd = np.roll(C,(-d,-d),axis=(0,1))
                        phase = np.exp(1j*delta*d)
                        for M, W in ((C.T,left), (C,cross)):
                            actual = np.trace(M@P(b)@Cd@P(R-2*D-b))/Z
                            target = np.sum(W*phase)
                            largest = max(largest,abs(actual-target))
                            hits += 1
                        if abs(np.sum((left-cross)*phase))>1e-5:
                            neq += 1
                    a = [0,1,2,3]
                    weights = np.array([1,-3,3,-1])/8
                    C1 = sum(w*np.roll(C,(-i,-i),axis=(0,1)) for w,i in zip(weights,a))
                    f = abs((1-np.exp(1j*delta))/2)**6
                    x = np.trace(C1@P(b)@C1@P(R-2*D-b))/Z
                    check(abs(x) <= np.sqrt((f*left).sum()*(f*right).sum())+1e-12, "切向差")
                    largest = max(largest,abs(x-(cross*f).sum()))
    check(neq >= 240 and largest < 1e-12, "误把同向配对视为镜配对")
    return hits, neq, largest


def frequencies():
    count=0
    for n in range(16,421,2):
        f=2*pi*np.arange(1,n//2+1)/n
        for m in (5,n//3,n//2,n):
            p=f[m*f>=8]
            # 等比和的实部形式，包含最高频
            avg=np.sin((m+1)*p/2)*np.cos(m*p/2)/((m+1)*np.sin(p/2))
            check(np.all(1-avg>=.5), "最高频逃逸")
            count+=len(p)
    # 接触处三项，正时间的谱权完全相同，反向只变平移相位。
    rng=np.random.default_rng(257)
    for _ in range(5000):
        D=rng.uniform(.00001,.4)
        w=rng.uniform(2*D,.98)
        h=rng.uniform(2.1,7)
        x=10**rng.uniform(-5,2)
        p=rng.uniform(-1,1,3)*x
        y=rng.uniform(-1,1,3)*w
        delta=p@y
        signed=sum(weight*np.exp(-(abs(t)-D)*x + np.sign(t)*1j*delta)
                   for t,weight in ((w,.5),(w+h,-.25),(w-h,-.25)))
        check(abs(signed) <= 12*exp(-w*x/2)*min(1,h*x)+1e-13, "常数项未消")
    return count


def kernel(i):
    return Q(1,2**(4*max(0,-i)+max(i,0)))


def discrete():
    for j in range(-32,33):
        for l in range(-32,33):
            check(kernel(j+l)>=kernel(j)*kernel(l), "核的方向")
    for i in range(81):
        b=kernel(-i)
        u=(i+1)*b
        T=sum(kernel(j-i)*(j+1)*kernel(-j) for j in range(i+1))
        check(T == (i+1)*(i+2)*b/2 and u*u <= 2*b*T, "四次端点")
    rng=np.random.default_rng(325)
    n=29
    K=np.array([[float(kernel(j-i)) for j in range(n)] for i in range(n)])
    starts=0
    for _ in range(512):
        u=10.**rng.uniform(-14,0,n)
        i0=int(rng.integers(1,n))
        u[:i0]=1.
        T=K@u
        b=u*u/T
        # 选择最小可能的右端，逐项检验
        check(np.all(np.sqrt(T) <= np.sqrt(K)@np.sqrt(b)+1e-13), "平方根解")
        check(np.all(u <= np.sqrt(b)*(np.sqrt(K)@np.sqrt(b))+1e-13), "终端乘子")
        starts+=1
    return starts


if __name__ == "__main__":
    hits,neq,largest=ring()
    print(f"方环谱迹 {hits}，正反异号或异值 {neq}，最大误差 {largest:.3g}")
    print(f"最高频及邻频 {frequencies()}，时间重叠分量 5000")
    print(f"正核与四次端点有理检查 4225+81，截断张表 {discrete()}")
