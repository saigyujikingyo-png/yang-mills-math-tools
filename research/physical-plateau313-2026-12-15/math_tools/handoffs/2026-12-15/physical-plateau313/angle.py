"""有限核算。只用 Python 标准库，不读入原研究代码。"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil, floor
from pathlib import Path
import re


def check_basis():
    """N11，N14 和指定真位移，直接以斜边 U 为坐标单位。"""
    checks = 0
    for T, x, h in product([Q(t, 3) for t in range(50, 171, 7)],
                           [Q(i, 8) for i in range(5, 17)],
                           [Q(j, 97) for j in range(0, 15)]):
        q = ceil(T / (x + h))
        s = T / q - h
        assert s > h and 0 <= x - s <= (x + h) ** 2 / T
        c2 = s*s - h*h
        r = s*T / c2
        phi = -1 / (2*r)
        assert phi == -c2 / (2*s*T)
        left, right = floor(r) - 1, ceil(r) + 1
        assert 1 <= r-left <= 2 and 1 <= right-r <= 2
        for j in [left, right, q]:
            a = 2*r/j - 1                    # exp(2 tau)
            assert a > 0 and (a-1)*(r-j) >= 0
            u2 = c2*a
            v_over_u = 2*r/a
            assert u2*v_over_u/2 == s*T
            # u=t+xi, v=xi-t. 以 U 作长度单位。
            t1 = (1 - phi*v_over_u)/2
            h1 = (1 + phi*v_over_u)/2
            t2, h2 = -v_over_u/2, v_over_u/2
            assert t2 + j*t1 == 0
            assert h2 + j*h1 == j
            assert (t1*t1 - h1*h1)*u2 == c2
            assert (t1*h2 - t2*h1)*u2 == s*T
            assert j*j*u2 == (s*T)**2/(t1*t1*u2)
            if j == q:
                assert u2 == (s+h)**2
                assert (s+h)*t1 == s and (s+h)*h1 == h
                assert (s+h)*j == T and (s+h)*v_over_u == 2*q*s
            checks += 1
    return checks


def spins(first, second):
    """按整格商的伴随矩阵枚举顶点。两个正向键分开计数。"""
    a, b = first
    c, d = second
    area = a*d - b*c
    assert 0 < area <= 16
    def vertex(t, x):
        return ((d*t-c*x) % area, (-b*t+a*x) % area)
    vertices = {vertex(t, x): (t, x) for t in range(area) for x in range(area)}
    assert len(vertices) == area
    labels = {w: i for i, w in enumerate(vertices)}
    edges = [[(labels[w], labels[vertex(t+dt, x+dx)]) for w, (t,x) in vertices.items()]
             for dt, dx in [(1,0), (0,1)]]
    histogram = Counter()
    for mask in range(1 << area):
        term = tuple(sum(((mask >> i) ^ (mask >> j)) & 1 for i, j in oriented)
                     for oriented in edges)
        histogram[term] += 1
    return histogram


def check_seam():
    """有限 Ising 权作为正权测试。各方向权任意，逐项核整张计数表。"""
    count, defects = 0, 0
    for s, h, q in [(2,1,1), (2,-1,2), (3,1,1), (3,-1,2),
                    (2,1,2), (3,-2,3), (4,-1,1), (3,0,1)]:
        t = q*(s+h)
        true_slant = spins((s,h), (-q*s,q*s))
        assert true_slant == spins((s,h), (0,t))
        assert true_slant == spins((s,-h), (0,t))
        if true_slant != spins((s,0), (0,t)):
            defects += 1
        count += 1
    assert defects > 0
    return count, defects


def powers(matrix, n):
    a,b,d = matrix
    # 特征多项式递推，含重数和零根。
    trace, det = a+d, a*d-b*b
    assert min(a,d,det) >= 0 and max(a,d) <= 1 and (1-a)*(1-d) >= b*b
    u, v = Q(2), trace
    for _ in range(1,n):
        u, v = v, trace*v-det*u
    return v


def check_operator():
    """N4 的非对易、碰撞和不同重数测试。"""
    count,Holder = 0,0
    for a,d,i,n,multiplicity in product(range(1,5),range(1,5),range(-2,3),
                                         range(5,13),[1,7]):
        u,v,w = Q(a,6), Q(d,6), Q(3,7)
        h = Q(i,10)
        A = (u+h/8-h*h/4, h/7, v-h/9+h*h/8)
        w1 = w+h/10-h*h/5
        base = u**n + v**n + multiplicity*w**n
        moved = powers(A,n) + multiplicity*w1**n
        lin = u**(n-1)*A[0]+v**(n-1)*A[2]+multiplicity*w**(n-1)*w1
        assert moved*base**(n-1) >= lin**n
        if n % 2 == 0:
            short = u**(n//2)+v**(n//2)+multiplicity*w**(n//2)
            almost = u**(n-1)+v**(n-1)+multiplicity*w**(n-1)
            assert almost**n <= short**2 * base**(n-2)
            Holder += 1
        count += 1
    return count,Holder


def check_tilt():
    """S3 的二次项。所有变量为形式化有限有理实例。"""
    count=0
    for b,H,T,delta,side in product([Q(1,5),Q(4,3),Q(7,2)], [5,17],
                                    [10**5,10**8],[Q(1,10),Q(1,99)],[-1,1]):
        h = Q(H, T//1000)
        a,v = Q(1,7), -Q(1,3)-b*delta
        I = b*delta**2/2
        A = a-delta*v-I
        def leading(z):
            return T*(A+v*z+b*z*z/2)
        lam = side*h/2
        cumulant = leading(-h+lam)-leading(-h)+lam*(-T*v+b*T*h)
        assert cumulant == b*T*h*h/8
        assert cumulant-abs(lam)*b*T*h/2 == -b*T*h*h/8
        for width in [Q(1,2),1,Q(3,2)]:
            mu = T*v-width*b*T*h
            correction = leading(-h)-T*a+(delta+h)*mu
            assert correction == -T*I + b*T*h*h/2 - width*b*T*h*(delta+h)
        assert leading(0)-T*a+delta*T*v == -T*I
        count += 1
    return count


def check_cutoff():
    """N9 单独不足以控制完整二阶矩。双方等权 ±K 总质量 T/K。"""
    count=0
    for T,p in product([8,37,197,1024],[3,4,6]):
        K = T**p
        mass = Q(T,K)
        assert mass*min(K*K,T**4) <= T**3
        assert mass*K*K == T**(p+1) and mass*K*K > T**3
        # 1-cos(2πr) <= min(2,20r²) <= 20|r|。
        for h in [Q(1,T**k) for k in range(10)]:
            assert mass*min(2,20*(K*h/T)**2) <= 20*h
        count += 1
    return count


def check_odd():
    """O3 的长弧端点和反对称消项。直接遍历三状态圆。"""
    patterns, circles, triples = 0, 0, 0
    for diag,r in product([2,4],range(1,5)):
        p = 2*r+1
        def kernel(i,j,steps):
            return ((diag+2)**steps+(2 if i==j else -1)*(diag-1)**steps)//3
        def skew(i,j):
            return (0,1,-1)[(j-i)%3]
        def vel(i,j):
            return Q(3,4)*skew(i,j)
        def grad(i,j):
            return Q(3,5)*skew(i,j)
        def phi(i,j):
            return Q(1) if i==j else Q(5,4)
        def A(i,j):
            return kernel(i,j,r)*vel(i,j)
        histogram = Counter()
        for xs in product(range(3),repeat=p):
            pairs = sum(xs[i]==xs[(i+1)%p] for i in range(p))
            histogram[xs[0],xs[r],xs[2*r]] += diag**pairs
            # 分母乘五，检验奇圈恒等式和平方下界。
            mark = [3*skew(xs[j*r%p],xs[(j+1)*r%p]) for j in range(p)]
            both = [mark[j]+mark[(j+1)%p] for j in range(p)]
            assert sum((-1)**j*v for j,v in enumerate(both)) == 2*mark[0]
            assert 4*mark[0]**2 <= p*sum(v*v for v in both)
            circles += 1
        lhs=Q(0)
        for a,b,c in product(range(3),repeat=3):
            W = kernel(a,b,r)*kernel(b,c,r)*kernel(c,a,1)
            assert histogram[a,b,c] == W
            F = phi(b,c)-phi(a,b)+grad(a,b)*(vel(a,b)+vel(b,c))
            H = phi(a,b)-phi(b,c)+grad(b,c)*(vel(a,b)+vel(b,c))
            assert min(F,H)>=0 and (grad(a,b)+grad(b,c))**2<=F+H
            lhs += W*F
            triples += 1
        rhs=Q(0)
        for a,b in product(range(3),repeat=2):
            ak = sum(A(b,c)*kernel(c,a,1) for c in range(3))
            rhs += grad(a,b)*(kernel(a,b,r)*(ak-A(b,a))
                        +A(a,b)*(kernel(a,b,r+1)-kernel(a,b,r)))
        assert lhs == rhs
        patterns += 1
    # 若换成偶数段，非零交替符号可使邻和全零。
    marks = [(-1)**j for j in range(6)]
    assert all(marks[j]+marks[(j+1)%6]==0 for j in range(6))
    return patterns, circles, triples


def check_compression():
    """U4–5 的三点条件不能仅凭二差将 3/2 改成 2。"""
    count=0
    for m in range(10,170):
        d=Q(1,m*m)
        block=[]
        for j in range(4):
            t=(2-j)*d
            a,b,c=t*t,t/(2*m),2*d-t
            block.append((a,b,c))
            # I-G 正，G2 第一列为零，两邻点 G1,G3 正。
            assert min(1-a,1-c,(1-a)*(1-c)-b*b)>0
            if j>0:
                assert min(a,c,a*c-b*b)>=0
            if j==2:
                assert a==b==0
        for j in (1,2):
            assert [block[j-1][i]-2*block[j][i]+block[j+1][i]
                    for i in range(3)]==[2*d*d,0,0]
        a,b,c=block[0]
        def determinant(u):
            return (a-u)*(c-u)-b*b
        # 两个端点本征值各在 |u| 属于 [d^(3/2)/2,2d^(3/2)]。
        scale=Q(1,m**3)
        for sign in [-1,1]:
            assert determinant(sign*scale/2)<0<determinant(2*sign*scale)
        count+=1
    return count


def check_cold():
    """C5 的标量、面积因子、两种伸缩历程。全部精确有理数。"""
    ladders = 0
    for p,q,m,h in product(range(1,9),range(1,6),[1,7,10000],[1,5,9999]):
        # r 是一个实热根，D 是面积项，r<=D*E 为首根上端。
        r=Q(p,q)
        D=max(Q(1),r*Q(3,4))
        E=max(Q(1),r/D)
        roots=[Q(1,2),Q(1,3),r]
        z=[sum(x**j for x in roots)+m for j in range(5)]
        de=z[4]-2*z[3]+z[2]
        assert 0<=de<=D*E*(z[3]-2*z[2]+z[1])
        norms=[abs(z[j]-h)/D**j for j in range(5)]
        assert norms[4] <= (3+4*E)*max(norms[1:4])
        ladders+=1
    paths=0
    for t,u,seed in product([2,4,7,16,53,10**4,10**8],[1,2,5,12,137],range(15)):
        a,b=sorted([Q(t),Q(u)],reverse=True)
        maximum=a
        original=a/b
        total=0
        steps=0
        while a>4:
            j=(seed + steps*steps + steps//3)%3+1
            ratio=a/b
            total+=ratio
            v,w=sorted([a*j/4,b],reverse=True)
            assert v*w <= 3*a*b/4 and w>=1
            if ratio<=4:
                assert v/w<=4
            else:
                assert v/w<=3*ratio/4
            a,b=v,w
            steps+=1
        assert total<=4*original+4*steps
        assert steps<=8*int(maximum).bit_length()
        paths+=1
    cases=0
    for T,q,v,b in product(range(2,18),range(1,8),[Q(i,40) for i in range(11)],
                            [Q(0),Q(1,5),Q(5,3)]):
        t=Q(T,q)
        V=2*T*(1+v)
        s=t*(1+v)
        assert b*T*s == b*t*V/2
        assert 1-1/(2*(1+v)**2)>=Q(1,2)
        assert 1/(1+v)**3>=Q(64,125)
        cases+=1
    return ladders,paths,cases


def check_links():
    directory = Path(__file__).resolve().parent
    links = 0
    for page in directory.glob('*.md'):
        for path in re.findall(r'\]\(([^)\s]+\.md)\)', page.read_text(encoding='utf-8')):
            assert (directory/path).is_file(), (page, path)
            links += 1
    return links


if __name__ == '__main__':
    assert __debug__, "请勿使用 -O"
    print('N11 斜轴整换基', check_basis())
    print('Ising 商格逐项相同及删缝改变', check_seam())
    print('N4 正算子和半时 Hölder', check_operator())
    print('S3 倾斜和撤回', check_tilt())
    print('仅截断矩的反查', check_cutoff())
    print('O3 奇圈、整圆和三点边缘', check_odd())
    print('U5 三点压缩精度', check_compression())
    print('C5–9 二差、路径与面积抵消', check_cold())
    print('本地文档链接', check_links())
