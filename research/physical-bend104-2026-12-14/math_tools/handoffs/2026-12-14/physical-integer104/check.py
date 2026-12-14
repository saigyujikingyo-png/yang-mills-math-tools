#!/usr/bin/env python3
"""第104轮。只使用本文件所列有理数和整数证书。无需联网或第三方库。"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as multisets
from math import comb

if not __debug__:
    raise RuntimeError("本脚本需要启用 assert")

# 数学证明中所有有限小数均按十进制有理数读。
def q(t):
    return F(str(t))


def V(x):
    return 2*x - x*x


def phi(x):
    return x*(1-x)**2*(x+2)


def geom(x):
    return sum(x**i for i in range(16))


# §1　非零标记上端。矩形下界只用单调区间，保留 x=1 的零点。
U0, H0 = q(".13001"), q(".2001")
z0, bmax = q(".488"), q("1.29")


def double_power():
    assert bmax*bmax*(bmax-1)**2 > U0
    assert z0*bmax**3 < q("1.02")**4
    todo = [(F(1), bmax, z0, q("1.02"), 0)]
    leaves = depth = 0
    while todo:
        a, b, x, y, k = todo.pop()
        depth = max(k, depth)
        assert k < 40
        t = x**4/b**3
        if t > z0:
            leaves += 1
            continue
        w = 0 if x <= 1 <= y else min(x*(1-x), y*(1-y))
        if a*a*(a-1)**2 + 2*w*w + 2*t*t*(1-t)**2 > U0:
            leaves += 1
            continue
        if b-a > y-x:
            c = (a+b)/2
            todo.extend(((a,c,x,y,k+1), (c,b,x,y,k+1)))
        else:
            c = (x+y)/2
            todo.extend(((a,b,x,c,k+1), (a,b,c,y,k+1)))
    assert 1/bmax**2 > q(".6")
    assert U0/(1-z0)**2 < q(".496")
    assert 2*U0/(1-z0)**2 < q(".992")
    return leaves, depth


def starting_bounds():
    h = q(".992")
    g = h*(h/4)**31
    assert g < q(".001")
    assert H0 < h and h*h/4 < F(1,4)
    assert q("1.02")**15 > F(4,3)
    assert h*q("1.02")/4 < q(".268")
    assert 4*q(".268")**2 < q(".30")
    assert q("1.30")**16 < q("1.4")**15


# §2　未除首指数的整数障碍和 G 的谱分离。
def cluster():
    l = q(".76")
    u = l**16
    a, c = V(u), V(l)-V(u)
    assert min(c/a, c/(1-a)) > q(".9")
    assert q(".30") < q(".45")
    assert q("1.12") > F(10,9)
    assert 1/geom(l)**2 < q(".06")
    assert V(u)/V(l) < q(".027")
    assert c/(1-a) > q(".94")
    assert q(".94")-q(".06")*q("1.12")*q(".3") > q("2.12")*q(".3")
    assert c/a*(1-q("1.12")*q(".3")) > q("3.24")*q(".3")
    assert 1/(1-q(".06")-q(".027")) < q("1.1")
    assert (1-q(".947")**16)**2 > q(".33")
    assert (q("1.03")**16-1)**2 > q(".33")
    assert V(q(".183")) > q(".33")
    assert 1/geom(q(".947"))**2 < q(".0086")
    assert V(q(".183")**16)/V(q(".183")) < q(".0001")
    assert 1/(1-q(".0086")-q(".0001")) < q("1.01")
    assert q("1.01")/(2-q(".183")) < q(".56")
    assert q(".947")**4/q("1.03")**3 > q(".183")
    assert 2*(q(".56")*q(".3"))**16 < q("1e-11")


# §3　分母 2、4、8、16 的格基和余类。s 的逆仍是有理平移。
def geometry():
    xs = (4,8)
    for s in range(1,16):
        theta = F(s,16)
        d, a = theta.denominator, theta.numerator
        b = pow(a, -1, d)
        # (1, aX/q),(0,X) -> (b,X/q),(q,0) 的换基
        c = (1-a*b)//d
        assert a*b + c*d == 1 and b*(-a)-d*c == -1
        assert sorted((32//d,d,*xs)) == ([2,4,8,16] if d in (2,16)
                                         else [4,4,8,8])
    # 用模 16 约化后的形式符号核对每列正弦余弦的符号。
    def cosine(k):
        j = k % 16
        j = min(j,16-j)
        return [1,2,3,4,0,-4,-3,-2,-1][j]  # 2=A、3=1/sqrt(2)、4=B
    odd = [1,3,5,7]
    assert [[cosine(s*j) for j in odd] for s in (1,3,2)] == [
        [2,4,-4,-2], [4,-2,2,-4], [3,-3,-3,3]]
    for s in (1,2,3):
        for j in range(16):
            assert cosine((8-s)*j) == (-1)**j*cosine(s*j)
    # X -> C 的两次方形比较。这里用的是绝对下标，不动体积。
    a = [1,2,3,4]
    for i in [1,2]:
        a.remove(i)
        a.remove(i+2)
        a.extend([i+1,i+1])
    assert sorted(a) == [2,2,3,3]
    # 各行去缝上端对应的时间与空间轴。
    for t in (1,2,4,8,16,32):
        assert sorted((32//2,2*t,*xs)) == sorted((2*t,4,8,16))
    assert sorted((32,2,4,8)) == sorted((2,4,8,32))
    assert sorted((16,2,4,8)) == sorted((2,4,8,16))


def residues():
    e = q("1e-10")
    assert q(".496")/2 < F(1,4)
    assert F(15,32)*q("1e-11")/q(".6") < e
    assert 2/(1-U0) < 3
    # 若 P >= .06，正反总价严格超过 U0。
    p = q(".06")
    assert q(".245")**2 > p and q(".230")**2 > F(7,8)*p
    k = 2*((1-q(".245"))**2+F(7,8)*(1-q(".230"))**2)
    assert k*p-2*e > U0
    assert q("1.02")*(U0+3*e)/k < q(".065")
    assert q("1.02")*H0/4 < q(".065")
    for a,b in [(".30",".037"), (".037",".009")]:
        assert 2*q(".065")**2+(q(".56")*q(a))**2 < q(b)
    d = q(".009")
    assert V(q(".006")) > q("1.01")*d
    assert q("1.01")/(2-q(".006")) < q(".52")
    assert q(".096")**2 > q("1.01")*d
    # 线性中心 G(1)-m 的上下界及三个中间值。
    for a,b in [(".009",".63"),(".0026",".57")]:
        D,B = q(a),q(b)
        h = q(".096") if D == d else q(".052")
        assert h*h > q("1.01")*D
        assert q("1.01")/(2*(1-h)**2) < B
        assert (q(".52")*D)**16/D < q("1e-12")
        assert F(16,15)*(F(15,256)*B+q("1e-12")) < q(".04")
        assert F(16,15)*q(".52") < q(".559")
        for t,lo,hi in [(2,".075",".073"), (4,".130",".141"), (8,".179",".281")]:
            r = F(t,16)
            assert q(".041")*r + B*r*(1-r) < q(lo)
            assert q(".559")*r + (q(".52")*D)**t/D < q(hi)
        if D != d:
            for t,lo,hi in [(2,".068",".071"), (4,".117",".141"), (8,".163",".281")]:
                r = F(t,16)
                assert q(".040001")*r + B*r*(1-r) < q(lo)
                assert q(".559")*r + (q(".52")*D)**t/D < q(hi)
        assert 2*q(".559")+q("1.01")+q("1e-12") < q("2.13")
    assert q(".075")+2*q(".52")**2*d < q(".08")
    assert (3*q(".08")+q(".141"))/2 < q(".191")
    assert 2*q(".281")+3*q(".191")+q(".073") < q("1.5")
    assert min(map(phi, map(q, [".008",".5",".92","1.08"]))) > q("1.5")*d
    assert q(".92")**4/q("1.08")**3 > q(".008")
    assert q("1.5")/((1-q(".008"))**2*2) < q(".8")
    def refined(p,d):
        return p*p + (q(".52")*d)**2 + (q(".8")*d)**4/2
    assert refined(q(".065"),d) < q(".0044")
    d = q(".0044")
    assert (1+q("2.13")*d)/(1-q(".04")*d-q("1e-11")) < q("1.01")
    assert (q(".52")*d/2+(q(".8")*d)**2/4)/(q("1.4")*q(".6")) < q(".0014")
    p = q(".05")
    assert q(".118")**2 > p/4+q(".0014")
    assert q(".21")**2 > F(7,8)*p
    k = 2*((1-q(".118"))**2+F(7,8)*(1-q(".21"))**2)
    assert p*k-2*e > U0
    assert q("1.01")*(U0+3*e)/k < q(".0506")
    assert q("1.01")*H0/4 < q(".0506")
    assert refined(q(".0506"),d) < q(".0026")
    assert q(".141")+q(".003") == q(".144")
    assert q(".281")+q(".001") == q(".282")
    assert 2*q(".52")**2 < q(".55")


# §4　倍时长判据。
def two_units():
    d = q(".0026")
    h = q(".002592")
    def small(k):
        return h*(h/4)**(k-1)
    assert q(".00259") < h
    assert (q(".0044")*(1-small(2))/h)**15 > F(4,3)**2
    for k,factor in [(1,"1"), (2,".003"), (4,".001")]:
        assert q("1.003")**15*(1-small(2*k))**15 > q("1.0044")**(2*k)
        assert small(k)*q("1.003") < q(factor)*d
        assert (d/4)**(k-1) <= q(factor)


# §5　在充分迟的尾段逐个形状减去共同的 m，分别传递上下端。
def shape(s):
    lo = min(s)
    return "".join(str(x-lo) for x in sorted(s))


def parts(s):
    return tuple(map(int,s))


def bounds():
    d = q(".0026")
    lo, hi = {}, {}
    for s,l,h in [("0123",".04",".56"), ("0012",".068",".071"),
                  ("0112",".117",".141"), ("0122",".163",".281"),
                  ("0124",".081","2.13")]:
        lo[s],hi[s] = -q(l)*d,q(h)*d
    hi["0013"],hi["0113"] = q(".144")*d,q(".282")*d
    def upper(s,x):
        hi[s] = min(hi.get(s,x),x)
    def lower(s,x):
        lo[s] = max(lo.get(s,x),x)
    for _ in range(12):
        for triple in multisets(range(6),3):
            for j in range(4):
                if min(j,min(triple)) != 0:
                    continue
                x,y,z = (shape(triple+(i,)) for i in [j,j+1,j+2])
                if x in hi and z in hi:
                    upper(y,(2*hi[x]+hi[z])/3)
                if y in lo and z in hi:
                    lower(x,(3*lo[y]-hi[z])/2)
                if y in lo and x in hi:
                    lower(z,3*lo[y]-2*hi[x])
        for pair in multisets(range(6),2):
            for j in range(4):
                if min(j,min(pair)) != 0:
                    continue
                x,y = shape(pair+(j,j+2)),shape(pair+(j+1,j+1))
                if x in hi:
                    upper(y,hi[x])
                if y in lo:
                    lower(x,lo[y])
        lower("0111",lo["0012"]-q(".55")*d*d)
    # 用三点的权和把第四点的上端延长一次。
    for s,cut,extent,cap in [("002",".002",".027",".0045"),
                             ("003",".01",".075",".046"),
                             ("023",".01",".071",".048")]:
        a,b,c,e = (shape(parts(s)+(i,)) for i in range(4))
        m = 2*hi[a]-3*lo[b]+hi[c]
        t = max(2*hi[a]-lo[b],hi[b]-2*lo[a])
        u,h = q(cut),q(extent)
        assert 0 < m < min(phi(F(1,2)),phi(u),3*h*h)
        assert t+F(12,5)*m < 1
        r = (1+h)**2-1
        tail = m/(2*(1-u)**2)
        pred = 6*hi[c]-8*lo[b]+F(4,3)*(r+4)*r*m+8*u*tail
        assert pred < q(cap), (s,pred)
        upper(e,q(cap))
    assert all(lo[s] <= hi[s] for s in lo.keys() & hi.keys())
    return lo,hi


# 行号、尾部热权上端、高权与一的距离上端、权系数。
ROWS = {
"000": (".045",".005",[434480,-7067688,40000000140,0,-17858327321,3930626100,-517152]),
"001": (".007",".005",[149804820,-21345264668,17858327321,-4004035548,174649066,10791080]),
"002": (".003",".015",[12185912,-3930626100,2266740740,-188,-76118448]),
"003": (".011",".09",[517152,-11187040,7684392,-1110080]),
"011": (".04",".005",[400480,-927832,4004035548,-40000000140,27887849580,-4444383724]),
"012": (".0014",".004",[13664412,-2441389806,-6542584912,4443528512,79759320,-180778824]),
"013": (".003",".03",[395960,-642556,259280,-18496]),
"022": (".007",".016",[394088,188,-9760312,7067688,-1118420]),
"023": (".011",".085",[68434056,-93683012,38918608,-4592808]),
"033": (".10",".30",[1110080,-7201776,4192328,-434480])
}
STEPS = {"000":(1,3), "001":(0,3), "002":(0,1), "003":(0,0), "011":(1,3),
         "013":(0,1), "022":(0,2), "023":(0,0), "033":(0,0)}


def line(s,i):
    return shape(parts(s)+(int(s[-1])-3+i,))


def windows():
    lo,hi = bounds()
    gates = []
    for s,(l,w,_) in ROWS.items():
        l,w = q(l),q(w)
        if s == "012":
            assert q(".52")*q(".0026") < l
            assert min((1-(1-w)**16)**2,((1+w)**16-1)**2) > q("1.01")*q(".0026")
            continue
        for side,k in enumerate(STEPS[s]):
            a,b,c = (line(s,j) for j in range(k,k+3))
            t = 2*hi[a]-3*lo[b]+hi[c]
            v = max(2*hi[a]-lo[b], hi[b]-2*lo[a])
            assert 0 <= t < phi(F(1,2)) and v+F(12,5)*t < 1
            h = 2**k
            if side:
                assert (1-w)**h > F(1,2)
                top = min(phi((1-w)**h),phi((1+w)**h))
            else:
                assert l**h < F(1,2)
                top = phi(l**h)
            gates.append(top-t)
    assert min(gates) > F(1,10000)
    return len(gates)


# §6　有理系数的正号。t = (a+b y)/(1+y)，直接计算消分母后的各项。
def positive_coefficients(P,a,b):
    assert a < b
    n = len(P)-1
    out = [F(0)]*(n+1)
    for j,c in enumerate(P):
        if not c:
            continue
        for i in range(j+1):
            v = c*comb(j,i)*a**(j-i)*b**i
            if not v:
                continue
            for k in range(n-j+1):
                out[i+k] += v*comb(n-j,k)
    # 逐项比较 (1+y)^n 还给出正的绝对下界。
    return min(x/comb(n,j) for j,x in enumerate(out))


def positive_rows():
    total = Counter()
    floors = []
    for s,(l,w,coeff) in ROWS.items():
        l,w = q(l),q(w)
        powers = [2**j for j in range(len(coeff))]
        assert sum(c*t for c,t in zip(coeff,powers)) == 0
        low = [0]*powers[-1]
        high = [0]*(powers[-1]-1)
        for j,(c,t) in enumerate(zip(coeff,powers)):
            total[line(s,j)] += c
            low[t-1] += c
            for i in range(t-1):
                high[i] += (t-1-i)*c
        floors += [positive_coefficients(low,F(0),l),
                   positive_coefficients(high,1-w,1+w)]
    for s,i,v in [("0113",1,4432840368), ("0124",2,180778824), ("0133",1,187605008)]:
        a = list(parts(s))
        a.remove(i)
        a.remove(i+2)
        square = shape(tuple(a)+(i+1,i+1))
        assert v>0
        total[s] += v
        total[square] -= v
    assert all(x == 0 for x in total.values())
    assert min(floors) > 383720
    return len(total),min(floors)//1


# §7　紧形状上二次收缩所需的系数。
def contraction():
    # p-1 = sum a_i (p^i-1) + O((p-1)^4).
    a = {2:F(45,56), 4:-F(5,32), 16:F(1,896)}
    assert sum(abs(v) for v in a.values()) == F(123,128)
    assert [sum(comb(k,j)*v for k,v in a.items()) for j in (1,2,3)] == [1,0,0]
    assert [6*comb(4,j)-8*comb(2,j) for j in (1,2)] == [8,28]
    # (v-1)^3(v+3)=v^4-6v^2+8v-3.
    assert [(-1)**(3-i)*3*comb(3,i)+(-1)**(4-i)*comb(3,i-1)
            if 1<=i<=3 else (-3 if i==0 else 1) for i in range(5)] == [-3,8,-6,0,1]


def controls():
    # 无动量的任意多重理想平台。单截面 U=0 不能确定重数。
    for m in [1,2,10**9]:
        X,Q = F(m*m,m),F(m*m,m*m)
        assert X*(1-Q) == 0 and X == m
    # p(m)=p(-m)=1/16，m=1。只保留一对奇标时，四分之一缝小于半缝。
    p = F(1,16)
    assert 2*p < 4*p
    # 9999 单点与圆热半群的直和，单截面排除常数的上限。
    x = F(61,125)
    price = 2*sum(x**(2*j*j)*(1-x**(j*j))**2 for j in (1,2,3))
    price += 2*x**32/(1-x*x)
    assert price*(1+2*x*x/(10**4*(1-x*x))) < q(".1306")
    # 光子形状 (4,8,32) 的最短正反两根及指数函数的前三项。
    assert F(2*4*8*32,4**4) == 8 and F(22,7)**2 < 10
    assert (1+q(".8"))*(q(".4")+q(".4")**2/2)**2 > q(".2")


def main():
    a,b = double_power()
    starting_bounds()
    cluster()
    geometry()
    residues()
    two_units()
    n = windows()
    boxes,minimum = positive_rows()
    contraction()
    controls()
    print(f"倍乘排除通过，{a} 片，最深 {b} 次。")
    print("整数稳定、换基和余类通过。h(2) 上端 0.30 -> 0.037 -> 0.009 -> 0.0044 -> 0.0026。")
    print(f"{n} 次三点检验通过。10 行和 {boxes} 个形状完全消元，正下界至少 {minimum}。")


if __name__ == "__main__":
    main()
