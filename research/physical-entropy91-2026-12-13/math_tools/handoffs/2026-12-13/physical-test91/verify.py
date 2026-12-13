"""Standalone certificate for SLIT (31)-(39), Python >=3.9, stdlib only.

All inequalities determining acceptance are rational. Floating point only
suggests candidates for exact lower-bound certificates and formats output.
The entries are transcribed from SLIT.md, not the author's check.py.
"""
from fractions import Fraction as Q
from math import atan, pi, sqrt, factorial, isqrt
from functools import lru_cache

ROWS = """1 .15 1.8882 .5486 .82 .65 .09873 1.02839
1.02839 .17 1.8516 .6014 .80 .71 .12026 1.03994
1.03994 .18 1.8308 .6242 .79 .72 .13107 1.04558
1.04558 .17 1.8987 .6357 .785 .74 .13666 1.04853
1.04853 .20 1.7599 .6418 .78 .74 .14118 1.05046
1.05046 .21 1.7229 .6458 .775 .74 .14529 1.05199
1.05199 .21 1.7267 .6490 .775 .749 .14601 1.05265"""
ROWS = [tuple(map(Q,row.split())) for row in ROWS.splitlines()]
ONE = Q(1)
P, B, B2, QMIN = map(Q, ('1.18001','1.81998','.81998','.999998'))
LOW_PI = Q('3.141592653589793')
HIGH_PI = Q('3.141592653589794')
D = 10**15

def down(x, units=D):
    return Q(int(x*units//1),units)

def up(x,units=D):
    return -down(-x,units)

def root(x,k=2):
    # Floating candidates are certified by bracketing via integer powers.
    n = int(float(x)**(1/k)*D)
    if k == 2:
        n = isqrt((x*D**2)//1)
    while Q(n,D)**k > x:
        n -= 1
    while Q(n+1,D)**k <= x:
        n += 1
    return Q(n,D),Q(n+1,D)

def pi_check():
    # tan(atan(1/2)+atan(1/3)) = 1.
    s = sum((-1)**j * (Q(1,2)**(2*j+1)+Q(1,3)**(2*j+1))/(2*j+1)
            for j in range(32))
    assert LOW_PI < 4*s < 4*(s+(Q(1,2)**65+Q(1,3)**65)/65) < HIGH_PI

def series(x,p,d,n=180):
    # integral_0^1 (1-x r^d)^(-p) dr, tail ratio <= x.
    assert 0 < p < 1 and 0 < x < 1
    acc,term=Q(0),Q(1)
    for j in range(n):
        acc += term/(1+d*j)
        term *= x*(j+p)/(j+1)
    return down(acc), up(acc+term/((1+d*n)*(1-x)))

def beta_constants():
    # r=s^3 on the first interval, r=1-u^2 on the second.
    cut=Q(4,5)
    l1,h1=series(cut**3,Q(1,2),3)
    l2,h2=series(1-cut**3,Q(2,3),2)
    sl,sh=root(1-cut**3)
    bl=3*cut*l1+2*sl*l2
    bh=3*cut*h1+2*sh*h2
    Hlo,Hhi=(bl/HIGH_PI)**4/3,(bh/LOW_PI)**4/3
    tlo,thi=(LOW_PI/bh)**3,(HIGH_PI/bl)**3
    assert Q('1.07147')<Hlo<Hhi<Q('1.07148')
    assert Q('.416')<tlo<thi<Q('.417')
    return down(tlo), up(thi), down(Hlo), up(Hhi)

def filter_point(v,g):
    # Directly bracket Z/g^3 and f_g(Z/g^3).
    tl,th,_,_=CONSTANTS
    u,w=series(v,Q(1,2),3)
    zl=down(v*u/(HIGH_PI*th*g**3))
    zh=up(v*w/(LOW_PI*tl*g**3))
    svl,svh=root(v)
    _,s=series(v,Q(1,2),2)
    fl=down(4*tl*g**3*zl/svh-2*svh*s/LOW_PI)
    return zl,zh,fl

def point_below(z,g):
    # f_g increases. Use a point strictly below each target, no slope-ratio test.
    t=float(CONSTANTS[0])
    lo,hi=0.,.85
    for _ in range(46):
        v=(lo+hi)/2
        s=0.
        a=1.
        for j in range(220):
            s+=a/(3*j+1)
            a*=v*(j+.5)/(j+1)
        if v*s/(pi*t*float(g)**3) < float(z):
            lo=v
        else:
            hi=v
    v=Q(int(lo*10**9)-1,10**9)
    zl,zh,fl=filter_point(v,g)
    assert 0 < v < Q('.834') and 0 < zl < zh < z
    return fl

@lru_cache(maxsize=None)
def tan2(q):
    # tan^2(pi*q/2) from an enclosure of sin(pi*q/2).
    assert 0 <= q < Q('.99')
    def sin_bound(x, upper):
        z=up(x) if upper else down(x)
        assert 0 <= z < LOW_PI/2
        z2=z*z
        # 11 terms is an upper bound on [0,pi/2), 10 a lower bound.
        poly=0
        for i in reversed(range(11 if upper else 10)):
            poly=Q((-1)**i,factorial(2*i+1))+poly*z2
        val=z*poly
        assert 0 <= val < 1
        return val**2/(1-val**2)
    return down(sin_bound(LOW_PI*q/2,False)),up(sin_bound(HIGH_PI*q/2,True))

def cdf(y,R,r,h):
    # For a slit point y, A_s=tan^2(pi*s/(2h)).
    # omega([y,R])>=k iff (A_r-A_R)*tan^2(pi*k/2)<=A_R-A_y.
    if y == R:
        return Q(0),Q(0)
    al,ah=tan2(R/h)
    yl,yh=tan2(y/h)
    rl,rh=tan2(r/h)
    assert al>yh and rl>ah
    ratios=((al-yh)/(rh-al),(ah-yl)/(rl-ah))
    k=Q(int(2*atan(sqrt(float(ratios[0])))/pi*10**8)-1,10**8)
    l=k+Q(3,10**8)
    assert 0<k<l<Q('.99') and tan2(k)[1]<ratios[0]<=ratios[1]<tan2(l)[0]
    return k,l

def integral(g,ell,h,z,r,R,n=512):
    # Discrete summation by parts with lower bounds on omega([0,jR/n]).
    whole=cdf(Q(0),R,r,h)[0]
    total=Q(0)
    below=Q(0)
    for j in reversed(range(1,n+1)):
        x=R*j/n
        rate=min(g/root(x,3)[1]-1,ell*(h-x),z*(1-x))
        rate=down(rate)
        assert rate>=below>=0
        total+=(rate-below)*max(0,whole-cdf(x,R,r,h)[1])
        below=rate
    return total

def contour():
    _,thi,Hlo,Hhi=CONSTANTS
    cap=Q('1.053')
    s=Hlo/cap**3
    j=4*root(3*Hhi,4)[1]/3
    assert P<B*s<B*Hhi<3
    assert cap**3*thi<Q('.49')
    short=root(Q(4,3),3)[0]+Q('.75')*s-j
    long=B*(s-j+1)-P+1
    assert short>Q('.00359') and long>Q('.06091')
    print("minimum contour margins (short, long)",float(short),float(long))
    assert Q('.99')*B2>Q('.6') and Q('.3333')*B>Q('.6')
    assert Q('.08')**99*11**100<1 and Q('.97')**100<Q('.08')
    hp=Q('24.99999')
    assert 10*B2>Q('7.4') and (Q('7.4')+B2)**2<4*Q('.97')*B2*hp
    assert hp-P+1>Q('7.4')>Q('4.5')*HIGH_PI/2+Q('.00001')*25+Q('.004')
    for x in (Q('.5'),P):
        assert Q('4.5')**2 *2*x/25 > (x+Q('.005'))**2

def main():
    if not __debug__:
        raise RuntimeError("Do not use -O")
    pi_check()
    global CONSTANTS
    CONSTANTS=beta_constants()
    contour()
    d2,d3=2*QMIN-P-B2,3*QMIN-P-B
    assert d2==Q('.000006') and d3==Q('.000004')
    print("Fourier margins",d2,d3)
    print("j   f(ell)-h*ell    f(z)-z         int. lower     int.-delta    H(r)-delta     next margin")
    # Lower bounds printed in AUDIT.md, in units of 1e-8.
    integral_table=(9916809,12083543,13176278,13741460,14201014,14549293,14683117)
    gain_table=(1047,1726,1905,1513,1491,1071,1207)
    cap_table=(1800,2000,1200,1550,1600,1500,1500)
    current=ONE
    for j,(g,ell,h,z,r,R,delta,gnext) in enumerate(ROWS,1):
        assert current==g<gnext<Q('1.053')
        assert 0<ell<z and 0<R<Q('.75')<r<1<h<2
        ml=point_below(ell,g)-ell*h
        mz=point_below(z,g)-z
        val=integral(g,ell,h,z,r,R)
        cap=min(ell*(h-r),z*(1-r))
        step=(1+delta)*root(r,3)[0]-gnext
        assert (1+delta)**3*r>gnext**3 and B*(1+delta)<3
        assert min(ml,mz,val-delta,cap-delta,step)>Q('0.0000001')
        print(j,*[f"{float(x):.10f}" for x in (ml,mz,val,val-delta,cap-delta,step)])
        assert val>Q(integral_table[j-1],10**8)
        assert step>Q(gain_table[j-1],10**8)
        assert cap-delta==Q(cap_table[j-1],10**8)
        current=gnext
    zl,zh,fl=filter_point(Q('.833'),current)
    assert B*zl>Q('1.18085850')>P and fl>Q('1.00124768')*zh
    print("end(0.833), f/z lower",float(B*zl),float(fl/zh))
    print("PASS")

if __name__ == '__main__':
    main()
