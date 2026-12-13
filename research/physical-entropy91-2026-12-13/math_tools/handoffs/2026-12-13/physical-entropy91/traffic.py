"""尺度流与四轴比较。只作有理有限检查，完整证明在 TRAFFIC、VELOCITY、FOUR。"""
from fractions import Fraction as F
from itertools import product
from math import factorial


def lower(x,n=80):
    x=F(x)
    if x<0:
        raise ValueError("只接收非负指数")
    return sum((x**i/factorial(i) for i in range(n+1)),F())


def upper(x,n=80):
    x=F(x)
    if not 0<=x<n+2:
        raise ValueError("尾项比较超界")
    return lower(x,n)+x**(n+1)/factorial(n+1)/(1-x/F(n+2))


def arithmetic():
    t=F(6,5)
    A=F(750000,750001)
    assert F(3,4)/A == F(750001,10**6)
    assert (t-1)**4/(3*t**4+1)==F(1,4513)
    # 取最有利于满足 (53) 的许可端点
    lo=A/4513
    hi=upper(F(9,2))*(1-A)+19683/lower(F(39,2))/(1-1/lower(24))
    if not lo>F(221,10**6)>F(188,10**6)>hi:
        raise ValueError("第四幂的余量不足")
    print(f"r=6/5，下端 >{(10**12*lo)//1}/10^12，上端 <{(10**12*hi)//1+1}/10^12")
    for t in (F(n,d) for d in range(1,41) for n in range(d+1,2*d+2)):
        assert 2-4*t/3+t**2/3-4/(3*t)+1/(3*t**2)==(t-1)**4/(3*t*t)


def velocities():
    # 给定正能窗内的流量，检查基准扣除的两端和锐例。
    n=0
    for r in range(1,41):
        for l in range(2*r+1):
            # ν=r，λ=l，∂_x E 平均 -l，∂_v E 平均 j。
            for j in range(-r,r-l+1):
                assert abs(F(j)+F(l,2))<=r-F(l,2)
                # 反解相应横向速度，附两根等长边同时伸缩。
                v=F(j,r)
                yz=-1-F(l,r)-v
                assert abs(v)<=1 and abs(yz)<=2
                n+=1
    print(f"速度锥两端及内点 {n} 组，第四幂恒等式 860 组")


def continuous_model():
    # 离散剩余谱的实际变形，先移动三根轴，再变换其共同尺度
    # 频率 e_L=e∏ L_j^(-a_j) 以平方根为最小单位的有理点测试
    from math import exp
    n=0
    for u,v in product(range(-2,3),repeat=2):
        w=2-u-v
        if not -2<=w<=2:
            continue
        for t,s,e in product((1.,1.2,1.5,3.,5.),(.5,1.125,3.),(.02,.4,1.,4.,20.,40.)):
            move=lambda a,b,c:e*a**(-u/2)*b**(-v/2)*c**(-w/2)
            d=move(t,1,1)
            assert abs(move(t*s,s,s)*s-d) < 1e-12
            assert e/t-1e-13 <= d <= e*t+1e-13
            assert d*(exp(-d)-exp(-t*d))<=t*e*exp(-e/t)+1e-14
            n+=1
    print(f"形状传送和热差 {n} 组")


if __name__=="__main__":
    arithmetic()
    velocities()
    continuous_model()
