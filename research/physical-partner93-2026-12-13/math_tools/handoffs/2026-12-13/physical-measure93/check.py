"""第 93 轮正测度构造的有限复算。只读，Python 标准库。"""
from fractions import Fraction as F
from itertools import product
from math import exp, factorial, isqrt, pi, sin, sqrt


def atan_bounds(k):
    v = sum(F((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(24))
    return v, v + F(1, 49*k**49)


def threshold():
    # 第 92 轮 LIMIT §2 的两段正项级数，余项至多下一项两倍。
    scale = 10**24
    a, b = F(4), F(2)
    sa = sb = 0
    for n in range(80):
        sa += a
        sb += b
        a *= F((2*n+1)*(4*n+1), (4*n+4)*(4*n+5))
        b *= F((4*n+3)*(2*n+1), (8*n+8)*(2*n+3))
    u = F(isqrt(isqrt(scale**4//2)), scale)
    v = F(isqrt(scale**2//2), scale)
    beta_lo = sa*u + sb*v
    beta_hi = (sa+2*a)*(u+F(1, scale)) + (sb+2*b)*(v+F(1, scale))
    p, q = atan_bounds(5), atan_bounds(239)
    return (3*(16*p[0]-4*q[1])/beta_hi, 3*(16*p[1]-4*q[0])/beta_lo)


lo, hi = threshold()
assert F("1.797210352103") < lo < hi < F("1.797210352104")
ps, p0, p1, p, rho = map(F, ("1.7975", "1.798", "1.7985", "1.799", "1.8"))
j, kap, eps, s = F("3.0001"), F("0.0002"), F("1e-10"), 10000
omega = F("0.99995")
qs = F(4*(s-1), 4*(s-1)-3)
assert hi < ps < p0 < p1 < p < rho < 3 and p1+kap < p and p+kap < rho
assert 3 < j < ps*(3/hi-13*F("1e-7")) and ps+j*(1-omega) < p0
assert 27*j**4 > 256*p*(3-p)**3 and qs*p0 < p1 and 6*qs < 7
assert eps*(6*s+100) < min(j-3, kap)
assert 400*eps < min(p1-p0, j-3, 1)
assert F("1.49")*(3/lo-1) < 1
print("临界幂的 10^12 倍上下整", int(lo*10**12), 1+int(hi*10**12))
print("ρ=1.8 的竖缝、背景、热谱、离散余量及交换缝 α=1.49 通过")

# β(1/2,1/5) 两侧正项级数，根式和余项都向上取。
u, v = F(871, 1000), F(708, 1000)
assert 2*u**5 > 1 and 2*v**2 > 1
a, b, bound = F(5), F(2), F(0)
for n in range(16):
    bound += u*a+v*b
    a *= F((2*n+1)*(5*n+1), (4*n+4)*(5*n+6))
    b *= F((5*n+4)*(2*n+1), (10*n+10)*(2*n+3))
assert bound+2*(u*a+v*b) < F(628, 100)
print("1<c≤4 的 A(1/(1+c))<2 通过")
for power in (2, 3, 4):
    for i in range(101):
        # t=v/u=w^c，(H6)、(W3) 的上下界。
        w = F(i, 101)
        k = (power*(1-w**(power+1))/((power+1)*(1-w**power)))**power
        assert w**power <= k*k <= 1
for n in range(2, 50):
    # 2 sin(kθ) sin(lθ)=cos((k-l)θ)-cos((k+l)θ)。
    # 对 θ_j=(2j-1)π/(2n)，非 2n 倍的余弦和为零。
    def c(m):
        return 0 if m % (2*n) else n*(-1)**(m//(2*n))
    for k in range(1, n+1):
        for l in range(1, n+1):
            assert c(k-l)-c(k+l) == ((2*n if k == n else n) if k == l else 0)
assert (F(1, 2)+F(1, 16))**2 < F(1, 2)-F(1, 16)
for B in (4, 11):
    pseq, qseq = [0, 1], [1, B]
    for k in range(40):
        for seq in (pseq, qseq):
            seq.append(B*seq[-1]+seq[-2])
    N = 40
    u = F(pseq[N+1], qseq[N+1])
    for k in range(1, N+1):
        d = abs(qseq[k]*u-pseq[k])
        assert d == F(qseq[N-k], qseq[N+1]) and B*qseq[k]*d <= 1
        assert F(1, (B+1)**(2*N+1)) < d/qseq[k] < 1
print("Volterra 核、正弦正交、两时刻整数矩及有理剪切通过")


# LOCAL (L5) 每个三维余类的一周期表及整数残差。
for q in (3, 5, 7):
    for r in product(range(q), repeat=3):
        weights = [x*y*z for x, y, z in product(*((q-a, a) for a in r))]
        sequence = sorted((F(k*q**3, w), i) for i, w in enumerate(weights)
                          for k in range(1, w+1))
        assert len(sequence) == q**3
        seen = [0]*8
        for K, (_, i) in enumerate(sequence, start=1):
            seen[i] += 1
            assert max(abs(q**3*z-K*w) for z, w in zip(seen, weights)) <= 9*q**3
        assert seen == weights
    # (C7) 中 Fejér 系数按根单位指数作精确的模 q 合并。
    for J in range(2, q+1):
        a, b = [0]*q, [0]*q
        for i, k in product(range(J), repeat=2):
            a[(i-k) % q] += 1
        for k in range(1-J, J):
            b[k % q] += J-abs(k)
        assert a == b and sum(a) == J**2
print("整数余类周期表、前缀余量与交换缝 Fejér 系数通过")


# L10 的导数矩阵去行因子后为 Vandermonde 阵。
for n in (4, 9, 16):
    nodes = [F(999, 1000)**i for i in range(1, n+1)]
    for i, node in enumerate(nodes):
        col = [F(1)]
        for other in nodes:
            if node != other:
                col = [(a-other*b)/(node-other)
                       for a, b in zip([0]+col, col+[0])]
        for k, s0 in enumerate(nodes):
            assert sum(v*s0**j for j, v in enumerate(col)) == int(k == i)
print("普通换轴幂和的 Vandermonde 逆阵通过")


# C14 的峰多项式直接按幂基递推，核验系数及隔离余量。
for eta in (F(1, 8), F(1, 3), F(1, 2)):
    for s0 in (F(0), F(1, 2), F(1)):
        a = [(1+eta**2-2*s0**2)/(1-eta**2), 4*s0/(1-eta**2), -2/(1-eta**2)]
        p0, p1 = [F(1)], a
        for i in range(1, 13):
            den = sum(v*s0**j for j, v in enumerate(p1))
            h = ((1+eta)/(1-eta))**i
            assert den == (h+1/h)/2 and sum(map(abs, p1)) <= den*21**i
            p2 = [-v for v in p0]+[F(0)]*4
            for j, k in product(range(3), range(len(p1))):
                p2[j+k] += 2*a[j]*p1[k]
            p0, p1 = p1, p2
print("谱点错位的 Chebyshev 检验通过")


# WRIGHT (R8) 的两组幂级数、Beta 矩及平方差恒等式。
a, b = (F(3, 4), F(5, 4), F(3, 2)), (F(4, 3), F(5, 3), F(2))
sa = sb = moment = F(1)
for n in range(32):
    assert sa == F(2*256**n, factorial(4*n+2))
    assert sb == F(2*27**n, factorial(n+1)*factorial(3*n+2))
    assert sa*moment == sb
    sa /= n+1
    sb /= n+1
    for v, w in zip(a, b):
        sa /= v+n
        sb /= w+n
        moment *= (v+n)/(w+n)
for t in map(F, range(12)):
    assert (1+t*t)**3+4*(1-3*t*t) == (t*t-1)**2*(t*t+5)
    for u in (F(-1), F(-1, 3), F(0), F(1, 4), F(1)):
        assert (t-u)**2-(t*t-1)*(1-u*u) == (t*u-1)**2
print("Wright 负端点、两组级数与最优整数 4 的比较通过")


def simpson(f, length, n=4096):
    return length/(3*n)*(f(0)+f(length)+sum(
        (4 if i % 2 else 2)*f(length*i/n) for i in range(1, n)))


# H2 与绕负实轴所得的反演因子独立对照。
A, Y = 1.5, 0.4
g = A/sqrt(2)
def phase(v):
    if not v:
        return 3/4**(4/3)
    return sin(3*v/4)*sin(v/4)**(1/3)/sin(v)**(4/3)


v1 = simpson(lambda v: exp(-(A**4/Y)**(1/3)*phase(v)), pi)/pi
v2 = 1-4/pi*simpson(lambda u: exp(-Y*u**4-g*u)*sin(g*u)/u if u else g, 6)
assert abs(v1-v2) < 5e-11
print("四次根反演两路差", format(abs(v1-v2), ".3g"))

# G7, G9 在 t=q=c=n=1 的实径向积分与等相位曲线。
def deformed(x):
    if not x:
        return 0., 0.
    left, right = 0., 20.
    for _ in range(55):
        y = (left+right)/2
        if -((1+(x-1j*y)**2)**(2/3)).imag < x:
            left = y
        else:
            right = y
    z = x-1j*y
    D = 1+z*z
    R = (D**(2/3)+1j*z).real
    d = 4*z*D**(-1/3)/3+1j
    Rp = abs(d)**2/d.real
    return 4*pi*x*y*exp(-R)*Rp, 2*pi*(1/D).imag*exp(-R)*Rp


for i, order in enumerate((0, 2)):
    v1 = simpson(lambda x: 4*pi*x*sin(x)*exp(-(1+x*x)**(2/3))/(1+x*x)**order, 18)
    v2 = simpson(lambda x: deformed(x)[i], 18)
    assert v1 > 0 and abs(v1-v2) < 5e-10
    print("径向核 I"+str(order), format(v1, ".12g"), "两路差", format(abs(v1-v2), ".3g"))

# R12 最低热原子在 c=3 的实积分，先除去已知的指数衰减。
for i in (92, 93):
    s = (pi/8+pi/2+i*pi)/(2*sqrt(2))
    def saddle(u):
        if not u:
            return 0.
        H = u+3*u**(-1/3)
        return exp(-s*(H-4)/sqrt(2))*sin(pi/4-s*H/sqrt(2))
    value = simpson(saddle, 12)*sqrt(4*s/(6*pi))
    assert abs(value-(-1)**(i+1)) < 0.01
    print("孤立热原子的负谱尾归一读数", format(value, ".8g"))
