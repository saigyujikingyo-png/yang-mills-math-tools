#!/usr/bin/env python3
"""第 93 轮局部磁面与普通热迹。只用标准库，不读写外部数据。"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import isclose, log, sqrt

def equal(a, b):
    if isinstance(a, float) or isinstance(b, float):
        assert isclose(a, b, rel_tol=2e-12, abs_tol=2e-12), (a, b)
    else:
        assert a == b, (a, b)


# 有限支架的离散形式。坐标 0 是时间。
def shift(x, i, j=1):
    return tuple(v + (a == i) * j for a, v in enumerate(x))


def pack(d):
    return {k: v for k, v in d.items() if v}


def combine(*terms):
    out = defaultdict(int)
    for scale, a in terms:
        for k, v in a.items():
            out[k] += scale * v
    return pack(out)


def inner(a, b):
    return sum(v * b.get(k, 0) for k, v in a.items())


def lap(a, axes=range(4)):
    out = defaultdict(int)
    for (x, i), v in a.items():
        out[x, i] += 2 * len(axes) * v
        for j in axes:
            out[shift(x, j), i] -= v
            out[shift(x, j, -1), i] -= v
    return pack(out)


def curl(a):
    out = defaultdict(int)
    for (x, i), v in a.items():
        for j in range(4):
            if i == j:
                continue
            lo, hi = sorted((i, j))
            s = 1 if i < j else -1
            out[x, lo, hi] += s * v
            out[shift(x, j, -1), lo, hi] -= s * v
    return pack(out)


def codiff(p):
    out = defaultdict(int)
    for (x, i, j), v in p.items():
        out[x, i] += v
        out[shift(x, i), j] += v
        out[shift(x, j), i] -= v
        out[x, j] -= v
    return pack(out)


def divergence(a):
    out = defaultdict(int)
    for (x, i), v in a.items():
        out[shift(x, i)] += v
        out[x] -= v
    return pack(out)


def evaluate_lap(a, coeffs):
    out = {}
    for c in reversed(coeffs):
        out = combine((1, lap(out)), (c, a))
    return out


def probe():
    # M=3, p=1 的缩小实例。q=(192-32μ+μ²)²/192²。
    w0 = lap(codiff({((0, 0, 0, 0), 1, 2): 1,
                      ((0, 1, 0, 0), 1, 2): 2}), range(1, 4))
    D = 192**2
    q = [D, -2 * 32 * 192, 32**2 + 384, -64, 1]
    v, dv, rhs = [], [], []
    for b in (0, 1):
        w = {(shift(x, 0, b), i): y for (x, i), y in w0.items()}
        a = evaluate_lap(w, [-x for x in q[1:]])
        r = evaluate_lap(w, q)
        equal(divergence(a), {})
        target = combine((D, w), (-1, r))
        equal(codiff(curl(a)), target)
        equal(lap(a), target)
        v.append(a)
        dv.append(curl(a))
        rhs.append(target)
    c, z = inner(dv[0], dv[0]), inner(dv[0], dv[1])
    equal(c, inner(dv[1], dv[1]))
    assert 0 < z < c
    # 任意外场。只在 v 的支架内改动，改变后的积分二次型用同一分母。
    field = {(x, i): (sum((a + 7) * t**3 for a, t in enumerate(x)) + i) % 11 - 5
             for x in product(range(-3, 4), repeat=4) for i in range(4)}
    d0 = curl(field)
    y = [inner(p, d0) for p in dv]
    equal(y, [inner(t, field) for t in rhs])
    def score(u):
        return F(c * (u[0]**2 + u[1]**2) - 2 * z * u[0] * u[1], c*c-z*z)
    for a, b in [(-4, 1), (0, -2), (3, 2)]:
        d1 = curl(combine((1, field), (a, v[0]), (b, v[1])))
        y1 = [inner(p, d1) for p in dv]
        equal(y1, [y[0] + c*a + z*b, y[1] + z*a + c*b])
        equal(inner(d1, d1) - inner(d0, d0), score(y1) - score(y))
    print("G3–G9  d*d、残差、条件配方，缩小多项式的交叉比", F(z, c))


# 单位四元数。所有 Fricke 检验用有理数。
def qm(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f)


def qi(x):
    return (x[0], -x[1], -x[2], -x[3])


def qc(g, x):
    return qm(qm(g, x), qi(g))


def qn(x, s):
    return tuple(a*s for a in x)


def qu(a, b, c):
    n = a*a + b*b + c*c
    return tuple(F(x, n+1) for x in (1-n, 2*a, 2*b, 2*c))


def seven(x, y, z):
    return tuple(t[0] for t in (x, y, z, qm(x,y), qm(x,z), qm(y,z), qm(qm(x,y),z)))


def fricke(a, b, c, d, e, f, u):
    A, B, C = 1-a*a, 1-b*b, 1-c*c
    x, y, z = a*b-d, a*c-e, b*c-f
    det = A*B*C + 2*x*y*z - x*x*C - y*y*B - z*z*A
    return (u - a*f - b*e - c*d + 2*a*b*c)**2 - det


def su2():
    e, i, j = (1,0,0,0), (0,1,0,0), (0,0,1,0)
    equal(qc(j, i), qn(i, -1))
    equal(qc(i, j), qn(j, -1))
    pts = [qu(*x) for x in ((1,2,3), (3,1,-1), (-3,-1,5),
                              (1,4,7), (3,-2,6), (5,-3,2))]
    for x in pts:
        equal(qm(x, qi(x)), e)
    a,b = seven(*pts[:3]), seven(*pts[3:])
    hits = [u for u in product((0,1), repeat=7)
            if fricke(*[p[r] for p,r in zip(zip(a,b),u)]) == 0]
    equal(hits, [(0,)*7,(1,)*7])
    # 令无误差时间面 U0 gw U1^-1 gv^-1 等于单位。
    gv, gw, U, x, y, z = pts
    V = qm(qm(qi(gv), U), gw)
    for a,b,u,v in product((-1,1), repeat=4):
        U0 = qn(qm(qm(x,U), qi(y)), a)
        U1 = qn(qm(qm(z,V), qi(i)), b)
        gv1 = qn(qm(qm(x,gv), qi(z)), u)
        gw1 = qn(qm(qm(y,gw), qi(i)), v)
        equal(qm(qm(qm(U0, gw1), qi(U1)), qi(gv1)), qn(e, a*b*u*v))
    print("G13、G36、G39  SU(2) 16 组有序提升，128 份混合七元恰有 2 份通过")


def cylinder(relative=False):
    # 3×3 圆柱。环向周期或两端常数的相对竖向周期。
    n, h = 3, 3
    edges = []
    for y in range(h):
        for x in range(n):
            v = x + n*y
            edges.append((v, n*y + (x+1)%n, int(x == n-1)))
            if y+1 < h:
                edges.append((v, v+n, 0))
    code = {}
    for mask in range(1 << (n*h-1)):
        p = [0] + [(mask >> u)&1 for u in range(n*h-1)]
        if relative and (len(set(p[:n])) > 1 or len(set(p[-n:])) > 1):
            continue
        for wind in ((0,) if relative else (0,1)):
            bit = p[-1] if relative else wind
            word = sum((p[i]^p[j]^(z*wind)) << k for k,(i,j,z) in enumerate(edges))
            code[word] = bit
    # 线性码的平移消去真实词。枚举全部严格小于半最小非平凡支撑的坏边。
    d = min(w.bit_count() for w,b in code.items() if b)
    equal(d, 3)
    for r in range((d+1)//2):
        for bad in combinations(range(len(edges)), r):
            err = sum(1 << i for i in bad)
            m = min((err^w).bit_count() for w in code)
            equal({b for w,b in code.items() if (err^w).bit_count()==m}, {0})
    print("G14–G15、G35  3×3 圆柱", "相对时间" if relative else "空间绕圈",
          "有效词",len(code),"非平凡最小支撑", d)

def mm(a,b):
    bt = list(zip(*b))
    return [[sum(x*y for x,y in zip(r,c)) for c in bt] for r in a]


def trace(a):
    return sum(r[i] for i,r in enumerate(a))


def mp(a,n):
    assert n >= 1
    if n == 1:
        return a
    b = mp(a,n//2)
    b = mm(b,b)
    return mm(a,b) if n%2 else b


def ch(u,c):
    return (-1)**((u&c).bit_count())


def ent(v):
    return -sum(x*log(x) for x in v if x)


def thermal():
    H = range(8)
    I = range(2)
    # 每个扇区 [[a,b],[b,a]]，显式正谱，公共真空归一。
    ab = [(20,4)] + [(1+(k%2), (k%3 == 0)) for k in H if k]
    def w(i,j,c):
        return sum(ch(k,c)*ab[k][i^j] for k in H)
    mw = [[[w(i,j,c) for c in H] for j in I] for i in I]
    assert min(w(i,j,c) for i,j,c in product(I,I,H)) > 0
    idx = list(product(I,H))
    a = [[w(i,j,l^m) for j,m in idx] for i,l in idx]
    signs = [8*(u + s*v) for u,v in ab for s in (1,-1)]
    assert min(signs) >= 0
    lam = max(signs)
    equal({sum(r) for r in a},{lam})
    aa = mm(a,a)
    Z = trace(aa)
    equal(sum(v*v for v in signs), Z)
    K = F(Z,lam**2)
    p = {(i,j,c): F(8*w(i,j,c)**2,Z) for i,j,c in product(I,I,H)}
    b = {(i,j): sum(p[i,j,c] for c in H) for i,j in product(I,I)}
    equal(sum(b.values()), 1)
    r = []
    for k in H:
        # Bχ √Z 的每个矩阵元由 h 个相对号的平方根经相位求和。
        z = {(i,j): sum(ch(k,c)*sqrt(p[i,j,c]/8) for c in H)
             for i,j in product(I,I)}
        for i,j in z:
            equal(z[i,j]*sqrt(Z), 8*ab[k][i^j])
        r.append(sum(x*x for x in z.values()))
        equal(r[-1], (signs[2*k]**2+signs[2*k+1]**2)/Z)
    equal(sum(r),1)
    sq = sum(sqrt(b[0,j]) for j in I)
    assert sq**2 * K >= 1 and sq**2 * K <= 8
    d0 = None
    for resolution in (1,2,4,8):
        def D(i,j):
            return sum(sqrt(sum(p[i,j,c] for c in H if c%resolution==a)/8)
                       for a in range(resolution))
        op = sum(D(0,j) for j in I)
        hs2 = sum(D(i,j)**2 for i,j in product(I,I))
        assert op**2*K <= 1+1e-13 and hs2 <= r[0]+1e-13
        if d0 is not None:
            assert op >= d0-1e-13
        d0 = op
    equal(op**2*K,1.0)
    equal(hs2,r[0])
    # 有噪声独立双弧。原有中心标选择概率 3/4，否则均匀。
    def noisy(i,j):
        return sum(sqrt(sum(p[i,j,c]*(F(3,4)*(c==a) + F(1,32))**2
                            for c in H)/8) for a in H)
    assert sum(noisy(0,j) for j in I)**2*K <= 1+1e-13
    full = [F(x*x,Z) for row in a for x in row]
    ic = 2*log(2)-ent(b.values())
    iuv = 2*log(16)-ent(full)
    hc = ent(p.values())-ent(b.values())
    equal(iuv-ic, log(8)-hc)
    assert iuv >= log(K)-1e-13
    # 有平移或无平移时，扭曲迹是所有非归一片积的同一组卷积。
    twist = []
    for shift0 in I:
        z = [sum(aa[8*i+l][8*(i^shift0)+(l^d)] for i,l in idx) for d in H]
        A = sum(sqrt(b[i,j]*b[i,j^shift0]) for i,j in product(I,I))
        assert z[0]/Z <= A+1e-13 and A <= sum(z)/Z+1e-13
        assert max(z) <= Z and min(z)>0
        if not shift0:
            twist = z
    equal(sum(twist)/8/Z,r[0])
    cyclic = [0]*8
    wrong = 0
    for i,j,d,e in product(I,I,H,H):
        u = w(i,j,d)*w(j,i,e)
        cyclic[d^e] += 8*u
        wrong += 8*u*(d!=0 or e!=0)
    equal(cyclic,twist)
    for k in H:
        ratio = F(sum(ch(k,c)*twist[c] for c in H),sum(twist))
        equal(float(ratio),r[k]/r[0])
        # 常值估计器，使用两段至少一段错的并事件。
        assert abs(1-ratio) <= F(2*wrong,sum(twist))
    # 热时间为二步的谱，对整数倍精确核对三圆差。
    om = [F(x*x,Z) for x in signs]
    for k in (2,3,5):
        def heat(j):
            return sum(F(x,lam)**(2*j) for x in signs)
        R = heat(1)*heat(2*k-1)/heat(k)**2
        equal(R, sum(v**(2*k-1) for v in om)/sum(v**k for v in om)**2)
        long = [v**(2*k-1) for v in om]
        assert log(R) <= ent(om)-ent([v/sum(long) for v in long])+1e-13
    print("G18–G31  16 维正转移例，K =", K, "中性权 =", F(sum(twist),8*Z))


def pin_tests():
    # F=Z2^3，一条自由轨道，另三条轨道分别有一根轴作稳定子。
    L = [(d,x) for d in (0,1,2,4) for x in range(8) if (x&d)==0]
    def row(det):
        d,x = det
        return [0 if d==i else ch(i,x) for i in (1,2,4)]
    T = [[4 + int(x==y) + sum(a*b for a,b in zip(row(x),row(y)))
          for y in L] for x in L]
    equal({sum(r) for r in T}, {4*len(T)+1})
    def block(i,j):
        return [[T[a][b] for b,y in enumerate(L) if y[0]==j]
                for a,x in enumerate(L) if x[0]==i]
    Z = {j:trace(mp(T,4*j)) for j in range(1,8)}
    for word in [(1,2,4,2),(1,2,1,2),(0,0,0,0)]:
        a,b,c,d = word
        M = mm(mm(block(a,b),block(b,c)), mm(block(c,d),block(d,a)))
        s = {j:trace(mp(M,j)) for j in Z}
        p = {j:F(s[j],Z[j]) for j in Z}
        for j in range(2,8):
            D = p[j]/p[1]**j
            high = F(Z[1]**j,Z[j])
            assert D <= high <= D*8**(j-1)
            equal(D==high,word==(1,2,4,2))
        for k in range(2,5):
            B = p[k]**2/p[1]/p[2*k-1]
            high = F(Z[1]*Z[2*k-1],Z[k]**2)
            assert B <= high <= B*8
            equal(B==high,word==(1,2,4,2))
    # 只在第 0 个自由轨道上给定 E，段长 4。
    M = [r[:8] for r in mp(T,4)[:8]]
    p = {j:F(trace(mp(M,j)),Z[j]) for j in Z}
    bound = F(Z[1]**2,Z[2])
    assert p[2]/p[1]**2 <= bound <= 8*p[2]/p[1]**2
    print("G37–G41  20 维自由与稳定子轨道，完整四次插入取等，删去第三轴严格有损")

def sieve():
    primes = (2,3,5)
    for p,q,r in permutations(primes):
        for a, b, c in product(range(1,p), range(1,q), range(1,r)):
            for x,y,z in product(range(p), range(p), range(q)):
                u = F(a,p)
                v = F(b,q)+F(x,p)
                w = F(c,r)+F(y,p)+F(z,q)
                equal((u.denominator,(p*v).denominator,(p*q*w).denominator),(p,q,r))
    # 穷举 3×3 个整除指标。零坐标一定被三个因子都整除。
    for bits in product((0,1),repeat=9):
        D = [[bits[i*3+j] for j in range(3)] for i in range(3)]
        ok = [int(all(row)) for row in D]
        for zero in product(*[range(v+1) for v in ok]):
            point = 1 - sum(zero)
            for i in range(3):
                j,k = (i+1)%3, (i+2)%3
                point += zero[j]*zero[k]
                if zero[k]:
                    equal(D[k][i]*D[k][j],1)
                mask = D[j][i]*D[k][i]*(D[k][j]+D[j][k]-1)
                if zero[j] and zero[k]:
                    equal(mask,1)
                elif zero[k]:
                    equal(mask,D[j][i]*D[j][k])
                elif zero[j]:
                    equal(mask,D[k][i]*D[k][j])
                else:
                    assert abs(mask)<=D[j][i]
            equal(point,int(sum(zero) in (0,3)))
    print("G42–G46  2、3、5 全排列及前置分母，512 组整除图与容许的坐标零值")



def KL(a,b):
    return sum(x*log(x/y) for x,y in zip(a,b) if x)


def affinity(a,b):
    return sum(sqrt(x*y) for x,y in zip(a,b))


def simpson(fn,a,b,n):
    assert n%2 == 0
    step = (b-a)/n
    return step/3 * (fn(a)+fn(b) + sum((2 if j%2==0 else 4)*fn(a+step*j)
                                             for j in range(1,n)))


def three():
    from math import exp, pi, tanh, comb
    # t=2，R=4，l=6。第一位表示未被 F 消掉的坐标，第二位为平坦号。
    F0 = range(4)
    C = [[6,2],[2,9]]
    A = [[2,1],[1,3]]
    T = [[C[u//2][v//2]+A[u//2][v//2]*ch(u^v,1) for v in F0] for u in F0]
    L = mp(T,3)
    z1,z2,z3 = [trace(mp(T,j)) for j in (2,4,6)]
    J = log(F(z1*z3,z2**2))
    pairs = list(product(F0,F0))
    p = [F(T[u][v]**2,z1) for u,v in pairs]
    q = [F(T[u][v]*L[u][v],z2) for u,v in pairs]
    l = [F(L[u][v]**2,z3) for u,v in pairs]
    equal([sum(p),sum(q),sum(l)],[1]*3)
    equal(KL(q,p)+KL(q,l),J)
    equal(-2*log(affinity(p,l)),J)
    equal(sum(x*x/y for x,y in zip(q,l)),F(z1*z3,z2**2))
    small = list(product(range(2),repeat=2))
    def collapse(w):
        return [sum(w[4*u+v] for u,v in pairs if (u//2,v//2)==ij) for ij in small]
    p0,q0,l0 = map(collapse,(p,q,l))
    h = 2
    z0 = sum(mp(T,4)[u][u^d] for u in F0 for d in range(2))//2
    H = affinity(p0,l0)
    cost = KL(q0,p0)+KL(q0,l0)
    assert J-2*log(h*z0/z2) <= -2*log(H)+1e-13 <= cost+2e-13 <= J+3e-13
    # 单个 ±1 字母的高斯评分。分别以两个网格复核，与末端 KL 做数值比较。
    prob = [float(w[0]+w[3]) for w in (p0,q0,l0)]
    def density(p,y,g):
        s = sqrt(g)
        return (p*exp(-0.5*(y-s)**2)+(1-p)*exp(-0.5*(y+s)**2))/sqrt(2*pi)
    def endpoint(y):
        p,q,l = [density(v,y,1) for v in prob]
        return q*log(q*q/(p*l))
    def rate(g,steps):
        def point(y):
            a,b,c = [tanh(sqrt(g)*y+.5*log(v/(1-v))) for v in prob]
            return density(prob[1],y,g)*.5*((a-b)**2+(b-c)**2)
        return simpson(point,-11.,11.,steps)
    end = simpson(endpoint,-11.,11.,640)
    coarse = simpson(lambda x:rate(x,320),0.,1.,48)
    fine = simpson(lambda x:rate(x,640),0.,1.,128)
    assert abs(coarse-end)<2e-7 and abs(fine-end)<1e-8 and 0 < end < J
    print("G47–G55  4 维三圆差 %.9f，单字高斯积分与末端 KL 差 %.3g"
          % (J,abs(fine-end)))
    # 来源标号的逐对公式。独立条件热浴作核，2、4、8、32 次。
    ans = []
    for m in (2,4,8,32):
        total = 0.
        for i,j in pairs:
            a,b = p0[i]*l0[j], p0[j]*l0[i]
            x = float(a/(a+b))
            total += float((a+b)/2)*sum(comb(m,k)*x**k*(1-x)**(m-k)
                                         *2*sqrt(k*(m-k))/m for k in range(m+1))
        ans.append(total)
    assert ans==sorted(ans) and 0 < ans[0] and ans[-1] <= H*H
    equal(sum(sqrt(p0[i]*l0[j]*p0[j]*l0[i]) for i,j in pairs),H*H)
    for k in (2,3,4):
        # 每处只记二元事件。用交换对称只验第一处，固定来源总数以后仍按真后验。
        pp,ll = [prob[0],1-prob[0]],[prob[2],1-prob[2]]
        tot = 0.
        for ys in product((0,1),repeat=k):
            weights = [[0.,0.] for _ in range(k+1)]
            for labels in product((0,1),repeat=k):
                w = 2.**(-k)
                for y,c in zip(ys,labels):
                    w *= (pp if c else ll)[y]
                weights[sum(labels)][labels[0]] += w
            tot += sum(2*sqrt(x*y) for x,y in weights)
        assert 0 < tot <= affinity(pp,ll)+1e-12
        assert affinity(pp,ll)-tot <= 2*sqrt(log(k+1)/k)
    print("G57–G58  标签平衡核的两份下端",",".join("%.6f"%x for x in ans),
          "极限 %.6f"%(H*H))

    # 非平坦边翻动 u 的第一位，不与 T 对易。该小模型只有一份非平坦标志。
    xi = F(1,2)
    flip = F(1,1000)
    def K(y,u):
        return 1-flip if y==u//2 else flip
    def c0(X,u,v):
        return F(X[u][v]+X[u][v^1],2)
    def D(X,u,v):
        return sum(xi**(i+j)*c0(X,u^(2*i),v^(2*j))/(1+xi)**2
                   for i,j in small)
    def mass(X,y,y1):
        return sum(K(y,u)*K(y1,v)*X[u][v]**2 for u,v in pairs)
    # 此处用未归一核同时验双方，去掉相同分母 sqrt(z1 z3)。
    lhs = sum(D(T,u,v)*D(L,u,v) for u,v in pairs)
    equal(sum(c0(T,u,v)*c0(L,u,v) for u,v in pairs),z0)
    assert lhs < z0
    def ay2(y):
        return sum(K(y,u)*xi**(-2*int(u//2!=y)) for u in F0)
    for X in (T,L):
        for y,y1 in small:
            for u,v in pairs:
                f = xi**(-int(u//2!=y)-int(v//2!=y1))
                bd = h*ay2(y)*ay2(y1)*((1+xi)**2*f*D(X,u,v))**2
                assert mass(X,y,y1) <= bd
    Hminus = sum(sqrt(mass(T,y,j)*mass(L,y,j))/(1+xi)**4 for y,j in small)
    eG = 1-flip+flip/xi**4
    assert Hminus < h*eG**2*z0
    print("G59–G66  不对易边平移的带权核内积",lhs,"严格小于中性未归一迹",z0)



def color():
    # 二维子格的非交换 Weitzenböck 混合项与有序面速度。
    grid = list(product(range(3), repeat=2))
    def tr(x,i,k=1):
        y = list(x)
        y[i] = (x[i]+k)%3
        return tuple(y)
    U = {(x,i):qu(1+x[0],1+2*x[1],i+2) for x in grid for i in (0,1)}
    V = [{x:(0,x[0]+j+1,x[1]-j, 2*x[0]*x[1]-1+j) for x in grid} for j in (0,1)]
    def plus(*parts):
        return tuple(sum(c*y[i] for c,y in parts) for i in range(4))
    def tau(i,v,adj=False):
        if adj:
            return {x:qc(qi(U[tr(x,i,-1),i]),v[tr(x,i,-1)]) for x in grid}
        return {x:qc(U[x,i],v[tr(x,i)]) for x in grid}
    def add(a,b,s=1):
        return {x:plus((1,a[x]),(s,b[x])) for x in grid}
    def d(i,v,adj=False):
        return add(tau(i,v,adj),v,-1)
    def dot(a,b):
        return sum(sum(r*s for r,s in zip(a[x],b[x])) for x in grid)
    def sq(a):
        return dot(a,a)
    c = add(d(0,V[1]),d(1,V[0]),-1)
    div = add(d(0,V[0],True),d(1,V[1],True))
    H = sum(sq(d(i,v)) for i in (0,1) for v in V)
    comm = add(tau(0,tau(1,V[1],True)),tau(1,tau(0,V[1]),True),-1)
    equal(sq(c)+sq(div)-H,2*dot(V[0],comm))
    assert dot(V[0],comm) != 0
    for x in grid:
        w,g = (1,0,0,0),(0,0,0,0)
        for e,j,sign in ((x,0,1),(tr(x,0),1,1),(tr(x,1),0,-1),(x,1,-1)):
            u,a = U[e,j],V[j][e]
            der = qm(a,u)
            if sign<0:
                u,der = qi(u),qi(der)
            g,w = plus((1,qm(g,u)),(1,qm(w,der))), qm(w,u)
        head = plus((1,V[0][x]),(1,tau(0,V[1])[x]))
        tail = plus((1,tau(1,V[0])[x]),(1,V[1][x]))
        equal(qm(g,qi(w)),plus((1,head),(-1,qc(w,tail))))
    # 两个不共轴的单位四元数，在伴随空间上没有共同不动方向。
    def n2(y):
        return sum(x*x for x in y)
    for xyz in product(range(-2,3), repeat=3):
        y=(0,)+xyz
        r=sum(n2(plus((1,y),(-1,qc(q,y)))) for q in ((0,1,0,0),(0,0,1,0)))
        assert r >= 4*n2(y)
    print("G67–G72  9 张非交换面的实速度、协变交换子恒等式与两个伴随标架")


def boxes():
    # 四维中点为半整格，权的整数分子统一按 4M² 缩放。
    def box4(M):
        D=4*M*M
        first,second,opp,adj=0,0,0,0
        def b(u):
            return min(u,2*M-u)
        def weight(s):
            return max(0,s*(2*M-s))
        multiplicity=defaultdict(int)
        for u,v in product(range(1,M),repeat=2):
            multiplicity[min(b(2*u),b(2*v))]+=1
        for i,j in product(range(-1,M+2),repeat=2):
            x,y=2*i+1,2*j
            for part,mult in multiplicity.items():
                w=weight(min(part,b(x),b(y)))
                s=weight(min(part,b(x),b(y+2)))
                a=weight(min(part,b(x-1),b(y+1)))
                first+=mult*w
                second+=mult*w*w
                opp+=mult*(w-s)**2
                adj+=mult*(w-a)**2
        return (F(M*M*(3*opp+6*adj),D*first),F(D*first,second))
    def bridge(M):
        def w(x):
            return max(0,x*(1-x))
        J=list(range(-1,M+1))
        s={j:w(j/M) for j in J}
        t={j:w((j+.5)/M) for j in J}
        c=sum(v*v for v in s.values())
        norm=sqrt(c/sum(v*v for v in t.values()))
        t={j:v*norm for j,v in t.items()}
        b=min(sum(s.values()),sum(t.values()))
        d1=sum((s[j]-s.get(j+1,0))**2 for j in J)
        d2=sum((s[j]-t[j])**2 for j in J)
        return M*M*max(d1+2*d2,6*d2)/b, b/c
    small=box4(9)
    large=box4(96)
    assert abs(large[0]-12)<abs(small[0]-12) and abs(large[0]-12)<.1
    assert abs(large[1]-8)<abs(small[1]-8) and abs(large[1]-8)<.1
    t=bridge(1024)
    assert abs(t[0]-3)<.01 and abs(t[1]-5)<.001
    # 预解式幂的恒等式，任意正实参数。
    for s,x,k in product((F(1,17),F(3,10)),(F(0),F(2,5),F(12)),(1,5,9)):
        equal(1-(s/(s+x))**k, sum(s**j*x/(s+x)**(j+1) for j in range(k)))
    print("G75、G77–G83  四盒 M=96 门槛 %.6f、系数 %.6f，时间桥 M=1024 门槛 %.6f、系数 %.6f"
          % (float(large[0]),float(large[1]),t[0],t[1]))



def finite_markers():
    # 三阶中心和反演外标号的半直积。检测相对号的左右次序。
    H=list(product(range(3),range(2)))
    def mul(x,y):
        z,a=x
        w,b=y
        return ((z+(-1)**a*w)%3,a^b)
    def inv(x):
        z,a=x
        return ((-(-1)**a*z)%3,a)
    def rel(x,y):
        return mul(x,inv(y))
    assert mul((1,0),(0,1))!=mul((0,1),(1,0))
    for x,y,z in product(H,repeat=3):
        equal(mul(rel(x,y),rel(y,z)),rel(x,z))
        equal(rel(mul(x,z),mul(y,z)),rel(x,y))
        c,e=rel(x,y)
        equal(c,(x[0]-(-1)**e*y[0])%3)
    def k(g):
        return 1+6*int(g==(0,0))+2*int(g==(0,1))
    a=[[k(rel(x,y)) for y in H] for x in H]
    equal(a,[list(r) for r in zip(*a)])
    total=trace(mm(a,a))
    q={g:F(len(H)*k(g)**2,total) for g in H}
    equal(sum(q.values()),1)
    for i,x in enumerate(H):
        for j,y in enumerate(H):
            equal(q[rel(x,y)]/len(H),F(a[i][j]**2,total))
    # 三角形附一条尾边。删边后固定一份根标号，穷举剩余分量的外作用总权。
    edge=[(0,1),(1,2),(2,0),(2,3)]
    for r in (F(1,2),F(1,10)):
        mass=0
        for cut in range(16):
            num=sum(1 for z in product(range(2),repeat=4) if z[0]==0 and
                    all(z[x]==z[y] or (cut>>j)&1 for j,(x,y) in enumerate(edge)))
            assert num<=2**cut.bit_count()
            mass+=num*r**cut.bit_count()/(1+2*r)**4
        assert mass<=1
    # SU(2) 的一个酉基，二项、三项迹固定有序乘法表。
    unit=[tuple(int(i==j) for i in range(4)) for j in range(4)]
    f=qu(1,3,4)
    primed=[qc(f,x) for x in unit]
    def structure(B):
        return tuple(qm(qi(x),qm(y,z))[0] for x,y,z in product(B,repeat=3))
    equal(structure(unit),structure(primed))
    assert structure(unit)!=structure(unit[:2]+unit[2:][::-1])
    print("G84–G90  基的有序三迹，非交换六元标号共 216 个三元组、16 份删边图")



    aa=mm(a,a)
    Z={g:sum(aa[i][H.index(mul(x,g))] for i,x in enumerate(H)) for g in H}
    for x,y in product(H,repeat=2):
        equal(Z[x],Z[mul(mul(y,x),inv(y))])
    projections=[]
    for dim,chi in ((1,lambda x:1),(1,lambda x:(-1)**x[1]),
                    (2,lambda x:0 if x[1] else (2 if x[0]==0 else -1))):
        # 右正则作用，三种实特征标对求逆不变。
        proj=[[F(dim*chi(mul(inv(x),y)),len(H)) for y in H] for x in H]
        equal(mm(proj,proj),proj)
        projections.append(proj)
        equal(trace(mm(proj,aa)),F(dim*sum(chi(g)*Z[g] for g in H),len(H)))
    for i,j in product(range(len(H)),repeat=2):
        equal(sum(P[i][j] for P in projections),int(i==j))
    print("G91  六元群三份等型投影、全部共轭类闭合配分")


def electric():
    # 小二维 Z3 规范模型上的实际面权 w=(4,1,1)。Fourier 权为 (2,1,1)。
    # 时间缝可带反演。以 z 穿缝的中心因子只放一张末层电面。
    def part(t,n,shift,outer):
        cells=list(product(range(t),range(n)))
        tw=[]
        for k in product(range(3),repeat=len(cells)):
            def idx(i,j):
                return i*n+j%n
            # 每个面 U_t(i,j)+U_x(i+1,j)-U_t(i,j+1)-U_x(i,j)
            if any((k[idx(i,j)]-k[idx(i,j-1)])%3 for i,j in cells):
                continue
            if any((k[idx(i,j)]-(k[idx(i-1,j)] if i else
                    outer*k[idx(t-1,j-shift)]))%3 for i,j in cells):
                continue
            tw.append((k[idx(t-1,0)],2**k.count(0)))
        return [sum(F(val*(2 if (b*flux)%3==0 else -1),2) for flux,val in tw)
                for b in range(3)]
    ordinary=part(4,2,0,1)
    shear=part(2,4,2,1)
    mixed=part(2,4,2,-1)
    equal(ordinary,shear)
    equal(mixed,[256,256,256])
    equal(shear,[258,255,255])
    assert max(mixed+shear)<=ordinary[0]
    print("G92  二维 Z3 小格上普通、带中心及带反演的扭曲配分 258、255、256")



def tilt():
    # 对有理平方误差逐项解析积分。平衡比任取，回正段负数的分布是几何律。
    from math import comb
    def avg(a,b):
        if not a:
            return F(0)
        u=min(F(1),b/a)
        return a*a*u+(b*b*(1/u-1) if u>0 else F(0))
    for i,j in product(range(13),repeat=2):
        a,b=F(i,9),F(j,7)
        equal(avg(a,b)+avg(b,a),2*a*b)
    for r in [F(1,8),F(1,2),F(1),F(3),F(12)]:
        vals=[]
        for m in (1,2,4,8):
            # m 次回正前负号计数，截到 m。条件独立热浴。
            v=1-sum(F(m-j,m)*comb(m+j-1,j)*r**j/(1+r)**(m+j) for j in range(m))
            vals.append(v)
        equal(vals[0],r/(1+r))
        assert vals==sorted(vals) and vals[-1]<=min(1,r)
    print("G93  169 组有理平方的双向随机票权、五份正负比的返回计数")


if __name__ == "__main__":
    probe()
    su2()
    cylinder()
    cylinder(True)
    thermal()
    pin_tests()
    sieve()
    three()
    color()
    boxes()
    finite_markers()
    electric()
    tilt()
    print("全部有限复算通过")

