"""给定正增长幂与长时长，寻找阶梯，再以有理上下端认证全部不等式。"""
from fractions import Fraction as R
from math import isqrt


def upper_power(val, nu):
    """nu 为正二进有理数。每个二进幂和乘积都朝上取整。"""
    assert 0 < val <= 1 and 0<nu<=2
    d=nu.denominator
    assert d & (d-1) == 0
    S=10**20
    x=S*val
    assert x.denominator==1
    x=int(x)
    y=S
    p=nu.numerator
    for _ in range(p//d):
        y=(y*x+S-1)//S
    p%=d
    while d>1:
        x=1+isqrt(S*x-1)
        d//=2
        if p>=d:
            y=(y*x+S-1)//S
            p-=d
    return R(y,S)


def shape_band(L,nu,pi_bounds,segments):
    # 求解点态极值只负责提议 10^-6 阶梯，所有实际结论由下方有理数判断。
    pi_lo,pi_hi=pi_bounds
    growth=1+(4-nu)/(L*nu)
    d=klo=khi=thi=R(0)
    S=10**6
    P=10**18
    for sample,h,c0,c1 in segments:
        w=sample**2/2-sample**4/24+sample**6/720-sample**8/40320
        denom=4-nu-3*w
        if denom<=0:
            v=R(1)
        else:
            proposal=float(3*growth*(3-nu)*w/denom)**(1/float(4-nu))
            v=R(min(S,max(1,round(S*proposal))),S)
        assert 0<v<=1
        d+=h*(1-v)
        klo+=c0*(1-v)
        khi+=c1*(1-v)
        m=upper_power(v,nu)/v**3-1
        assert m>=0 and h>c1>=c0>0
        thi+=R(1+(P*(h-c0)*m)//1,P)
    rmin,rmax=1-d/pi_lo,1-d/pi_hi
    kmin,kmax=klo/pi_hi,khi/pi_lo
    assert 0<3*kmin<=3*kmax<rmin<=rmax<=1
    Smin=4-nu+min((nu-1)*rmin,(nu-1)*rmax)+3*kmin
    Smax=4-nu+max((nu-1)*rmin,(nu-1)*rmax)+3*kmax
    Tmax=3+3*thi/pi_lo
    assert 12>nu*Smax
    assert Smin>growth*Tmax, (L,nu,float(Smin-growth*Tmax))
    print("L",L,"nu",str(nu),"margin >",((Smin-growth*Tmax)*10**9)//1,"* 1e-9")


def validate(pi_bounds,sin_interval,n=256):
    segments=[]
    for j in range(n):
        a,b=R(j,n)**2,R(j+1,n)**2
        sa,sb=sin_interval(a),sin_interval(b)
        segments.append((R(2*j+1,2*n)**2,b-a,sb[0]-sa[1],sb[1]-sa[0]))
    for L,nu in [(15,R(2047,1024)),(16,R(31,16)),(24,R(3,2)),
                 (40,R(1)),(90,R(1,2)),(188,R(1,4)),(385,R(1,8))]:
        shape_band(L,nu,pi_bounds,segments)
