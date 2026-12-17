"""RI 的独立有限校验，原场不采样。"""
from collections import Counter
from fractions import Fraction as Q
from math import comb, exp, factorial, log, sqrt
from pathlib import Path
import os
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def sq(x):
    return x*x


def test(key, b):
    if not np.all(b):
        raise AssertionError(key)
    counts[key] += np.size(b)


def close(key, a, b, tol=4.e-11):
    test(key, np.isclose(a, b, rtol=tol, atol=tol))


counts = Counter()
rng = np.random.default_rng(1661201)


def selector():
    """在每个真实条件表上计算整算子。另故意去掉目标因子。"""
    lost = 0
    for n in range(2, 25):
        for _ in range(8):
            p = rng.exponential(size=n)
            p /= p.sum()
            d = 10.**rng.uniform(-3., -.2)
            h = d+(1.-d)*rng.random(n)**4
            u = np.sqrt(p)
            z = p@h
            # L 的共轭表示作用在欧氏空间。
            a = np.diag(h)-np.outer(h*u, h*u)/z
            c = np.eye(n)-np.outer(u, u)
            close("RI6 null", a@u, 0.)
            test("RI6 Loewner", np.linalg.eigvalsh(a) > -1.e-11)
            test("RI6 contraction", np.linalg.eigvalsh(c-a) > -1.e-11)
            w = np.diag(p*(1.-h))+np.outer(p*h, p*h)/z
            close("balance", w.sum(axis=0), p)
            f = rng.normal(size=(n, 7))
            m = (p*h)@f/z
            close("variance", ((a@(f*u[:, None]))*(f*u[:, None])).sum(),
                  p@(h*sq(f-m).sum(axis=-1)))
            test("RI12", z*sq(m) <= (p@sq(h))/z*(p@sq(f))+1.e-12)
            if np.linalg.norm(p*(1.-h)+z*p-p, ord=1) > 1.e-6:
                lost += 1
    test("one-sided activation loses the law", lost >= 175)


def torus():
    """RI9--12 按二维紧环面谱求导，两个坐标分别在盒内、盒外。"""
    def derivative(v, axis):
        n = v.shape[axis]
        k = np.fft.fftfreq(n, d=1./n)
        out = np.fft.ifft(np.fft.fft(v, axis=axis)*
                          (1j*k[:, None] if axis == 0 else 1j*k), axis=axis)
        return out.real
    n = 128
    x = np.arange(n)[:, None]*2*np.pi/n
    y = x.T
    lost = 0
    for beta in [.33, 1., 2.4, 4.]:
        for _ in range(8):
            a, b, c, u, v = rng.uniform(-1., 1., size=5)
            s = -.8*np.cos(x-y)-.45*np.cos(2*x+y+b)+.3*np.sin(y-u)
            f = np.sin(2*x+y+a)+v*np.cos(x-2*y)-c*np.sin(y)
            h = np.exp(-1.6+1.4*np.cos(x+u))
            p = np.exp(-beta*s)
            p /= p.sum()
            ph = p*h
            z = ph.sum(0)
            def mean(w):
                return (ph*w).sum(0)/z
            def e(w):
                return (p*w).sum()
            def eh(w):
                return (ph*w).sum()
            def D(w, i):
                return derivative(w, i)/sqrt(beta)
            m = mean(f)
            g = f-m
            bx, by = D(f, 0), D(f, 1)
            sx, sy = derivative(s, 0), derivative(s, 1)
            mprime = D(m[None, :], 1)[0]
            corr = sqrt(beta)*mean(g*sy)
            close("RI10", mprime, mean(by)-corr, 3.e-10)
            vol = eh(sq(g))
            y0 = eh(sq(bx))
            inner = e(bx*D(h, 0)*g)
            outer = (z*mean(by)*corr).sum()
            varout = eh(sq(by-mean(by)))
            hf = -D(bx, 0)-D(by, 1)+sqrt(beta)*(sx*bx+sy*by)
            vprime = -2*eh(g*hf)
            close("RI9 identity", -.5*vprime, y0+inner+outer+varout)
            if abs(outer) > 1.e-7:
                lost += 1
            price = (p*sq(h)).sum(0)/z
            test("RI11", sq(outer) <= beta*np.max(sq(sy))*vol*
                 price.max()*e(sq(by))+1.e-12)
            kappa = np.max(sq(D(h, 0)/h))
            test("RI9", vprime+y0 <= kappa*vol+
                 2*sqrt(beta*vol*price.max()*e(sq(by)))*np.max(abs(sy))+1.e-12)
            # 直接积分变动后的条件平方，不调用 m 的导数。
            dt = 2.e-5
            def energy(t):
                w = f-hf*t
                return eh(sq(w-mean(w)))
            close("RI9 variation", (energy(dt)-energy(-dt))/(2*dt), vprime,
                  3.e-9)
    test("missing derivative changes result", lost >= 26)


def analytic():
    """以分数矩阵核对多项式点值，再取不对易投影与时间带精确积分。"""
    c = Q(1)
    for j in range(1025):
        test("RI22 zero evaluation", (4*j+1)*c*c <= 2)
        c *= Q(2*j+1, 2*j+2)
    for n in range(1, 17):
        # 再生核在 0 处的单项式积分
        ker = [Q(0) for _ in range(n+1)]
        for j in range(n//2+1):
            q = Q((4*j+1)*(-1)**j*comb(2*j, j), 2*4**j)
            for k in range(j+1):
                ker[2*j-2*k] += q*Q((-1)**k*comb(2*j, k)*
                                        comb(4*j-2*k, 2*j), 4**j)
        for power in range(n+1):
            v = sum(Q(2, i+power+1)*x for i, x in enumerate(ker)
                    if (i+power) % 2 == 0)
            test("RI22 moments", v == (power == 0))
    for n in [3, 5, 13, 21]:
        for _ in range(12):
            r = int(rng.integers(1, n))
            a = np.linalg.qr(rng.normal(size=(n, n)))[0][:, :r]
            z = np.exp(rng.uniform(-10., 5., size=n))
            z[0] = 0.
            b = rng.normal(size=n)
            b /= np.linalg.norm(b)
            p = a@a.T
            test("noncommuting", np.linalg.norm(p*z-z[:, None]*p)>1.e-8)
            zz = z[:, None]+z[None, :]
            integral = np.ones_like(zz)
            ok = zz>0.
            integral[ok] = -np.expm1(-zz[ok])/zz[ok]
            integral *= 2*np.exp(-zz/2)
            ix = (np.outer(b, b)*p*integral).sum()
            test("positive band mass", ix > 0.)
            v = p@(b*np.exp(-z))
            for k in [1, 3, 8, 15, 25]:
                test("RI22", np.linalg.norm(v) <= 2.**(-k)+
                     sqrt(k+1)*(sqrt(ix)+sqrt(2.)*2.**(-k))+1.e-11)
                for u in [-1., -.5, .125, 1.]:
                    poly = sum((-u*z/2)**j/factorial(j) for j in range(k+1))
                    err = np.linalg.norm(p@(b*(np.exp(-(1+u/2)*z)-
                                                 np.exp(-z)*poly)))
                    test("Taylor tail", err <= 2.**(-k)+1.e-10)

def geometry():
    """按有向连乘及按越边计数独立校验，允许逐根选路。"""
    def random_rotations(m):
        z = np.linalg.qr(rng.normal(size=(m, 3, 3)))[0]
        z[:, 0] *= np.linalg.det(z)[:, None]
        return z
    for side in [3, 5]:
        v = side**4
        coords = np.arange(v).reshape([side]*4)
        head = np.stack([np.roll(coords, -1, axis=i).ravel() for i in range(4)], axis=1)
        prev = np.stack([np.roll(coords, 1, axis=i).ravel() for i in range(4)], axis=1)
        for _ in range(6):
            R = random_rotations(v*4).reshape(v, 4, 3, 3)
            b = rng.normal(size=(v, 3, 7))
            db = R@b[head]-b[:, None]
            energy = sq(db).sum()
            a = random_rotations(v)
            rh = a[:, None]@R@a[head].swapaxes(2, 3)
            close("gauge", rh@(a@b)[head]-(a@b)[:, None], a[:, None]@db)
            for size in [1, 3, 4, 8, 13, 25]:
                # 逐场选择使第一根的指向最大，可变拥堵。
                arg = sq(db).sum(axis=(2, 3)).argmax(axis=1)
                for fixed in [True, False]:
                    word = rng.integers(0, 8, size=size)
                    path = np.arange(v)
                    multiplicity = np.zeros((v, 4), int)
                    trans = np.broadcast_to(np.eye(3), (v, 3, 3)).copy()
                    inc = np.zeros_like(b)
                    for step in range(size):
                        idx = np.full(v, word[step]) if fixed else (arg[path]+word[step]) % 8
                        axis = idx % 4
                        sign = idx < 4
                        origin = np.where(sign, path, prev[path, axis])
                        hop = R[origin, axis]
                        dx = db[origin, axis]
                        inc += trans@np.where(sign[:, None, None], dx,
                                              -(hop.swapaxes(1, 2)@dx))
                        trans = trans@np.where(sign[:, None, None], hop,
                                                hop.swapaxes(1, 2))
                        np.add.at(multiplicity, (origin, axis), 1)
                        path = np.where(sign, head[path, axis], origin)
                    close("path telescopes", np.linalg.norm(trans@b[path]-b-inc), 0.)
                    congest = multiplicity.max()
                    if fixed:
                        test("RI28", congest <= size)
                    test("RI29", sq(inc).sum() <= size*congest*energy+1.e-10)


def powers():
    for a in range(20, 301):
        # (beta 的幂，log beta 的幂)，第二坐标只在第一坐标为零时起作用。
        def scale(*args):
            return tuple(sum(z) for z in zip(*args))
        def times(p, x):
            return tuple(p*z for z in x)
        r = Q(1, 4), -1
        t = 1, 0
        R = Q(1, 4), Q(-1, 2)
        test("RI3 order", scale(t, times(-2, r), (-1, 2)) <= (0, 0))
        test("RI3 force", scale(t, times(4, r), (-2, 4)) == (0, 0))
        test("RI26", scale(times(2, R), times(-1, t), (0, 1)) == (Q(-1, 2), 0))
        test("RI27", scale((1, -1), (Q(-3, 2), 1)) == (Q(-1, 2), 0))
        u = Q(a, 512)
        if Q(1, 6) < u < Q(2, 3):
            mass = scale((2*u, 0), (Q(-4, 3), 5))
            test("RI23", mass < (0, 0) and
                 scale((1-2*u, 0), mass) == (Q(-1, 3), 5))
        # 区分 beta² r^-4 与 beta r² 的共同时间约束
        exponent = min(2-4*u, 1+2*u)
        test("RI3 optimum", exponent <= Q(4, 3))
    for n in range(1, 17):
        rng0 = rng.integers(2, 24, size=7)
        d = np.arange(7)*0.
        for j, m in enumerate(rng0):
            proj = 2*Q(n+7, 50)
            h = rng.uniform(.01, 1., m)
            # exp 选择权在任意单一满分锚下的下端。
            h[0] = 1.
            a = 1e2*float(proj)
            z = 1.+log(np.exp(a*a*(h-1.)).mean())/(a*a)
            d[j] = exp(-a*(1.-z))
            test("RI18", d[j] >= exp(-log(m)/a)-1.e-12)


if __name__ == "__main__":
    selector()
    torus()
    analytic()
    geometry()
    powers()
    print("RI", dict(sorted(counts.items())), sum(counts.values()), flush=True)
    subprocess.run([sys.executable, "-I", "-B", str(Path(__file__).with_name("distance.py"))],
                   check=True)
