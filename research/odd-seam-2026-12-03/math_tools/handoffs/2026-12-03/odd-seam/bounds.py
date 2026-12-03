"""Two-edge electric lower bound. Full intervals, no floating decisions."""
from fractions import Fraction as Q
from math import isqrt
import json


def upper_sqrt(x):
    t=10**16
    return Q(1+isqrt(x.numerator*t*t//x.denominator),t)


def floor_r(b,depth=12):
    # I_{n+1}/I_n = b/(2(n+1)+ b I_{n+2}/I_{n+1})
    assert depth%2==0 and depth>=2
    f=Q(0)
    for n in range(depth,0,-1):
        f=b/(2*(n+1)+b*f)
    return max(f,1-Q(3,2)/b)


def ceil_r(b,depth=25):
    assert depth%2 and depth>0
    f=Q(0)
    for n in range(depth,0,-1):
        f=b/(2*(n+1)+b*f)
    return f


def lam(b,mode):
    assert mode in (0,1)
    return b/(b+2)*(1-Q(3,2)/b if mode==0 else max(Q(68,157),1-Q(3,2)/b))


def cap(l,b,mode):
    assert 2<=l<=b
    U=floor_r(l)
    a,v=lam(l,mode),lam(b,mode)
    r=min(1-1/(4*b)+1/(32*b*b),ceil_r(6*b)) if b<=6 else 1-1/(4*b)+1/(32*b*b)
    y=Q(2,3)/b
    q=upper_sqrt(1+y*y)-y
    assert 0<U<q and 0<a<=v<=1
    # Split the two single-factor second derivatives at the crossing pair.
    I=b*(3*q-100*q*q/(62*q+2))
    h=upper_sqrt(I/(3+I))
    d=3/(3+Q(4,3)*b*(U+q))
    slope=4*b*d*d/9
    def line(k):
        return d+k*a*U+min(0,(k*a-slope)*(q-U))
    g=8*b*(2+v*v-line(2)-U*U)
    alt=2*b*(3+2*v*v-line(4)-U*U)
    assert min(g,alt)>=0
    N=g+16*v*v+48+128/l+128/(l*l)
    B=r*g+16*v*v+32*min(h,r*r)+16*r*r+128*q/l+128/(l*l)
    C=r*alt+8*v*v+16*min(h,r*r)+8*r*r+64*q/l+64/(l*l)
    return N,B,N+B,2*B,C


def up(x):return -((-x*10**9)//1)
def heat(b):
    B=cap(b,b,1)[1]
    s=1/(4+6*b)
    L=2*(2*s+3*s/(3+12*b))/(3+12*b)
    t=10**16
    lo,hi=0,t
    def ok(i):return Q(i,t)*(B/b**2+Q(i,t))<=L**2
    while hi-lo>1:
        k=(hi+lo)//2
        if ok(k):lo=k
        else:hi=k
    assert ok(lo) and not ok(hi)
    return lo


def main():
    pts=[Q(2),Q(2299188,10**6),Q(2510363,10**6)]
    result={'columns_e9':['N','B','N+B','2B','C_pi'],'beta':[str(b) for b in pts],
            'r_lower_e12':[floor_r(b)*10**12//1 for b in pts],
            'cross_lower_e12':[floor_r(b)**2*10**12//1 for b in pts],
            'heat_mode_1_e16':[heat(b) for b in pts[1:]],'certificates':[]}
    grid=[(Q(k,s),Q(k+1,s)) for x,y,s in ((2,3,1000),(3,6,250),(6,20,100),(20,60,40)) for k in range(x*s,y*s)]
    # For the analytic tails at b>=60 simply drop the negative fractions.
    assert 103+Q(81,489)+Q(110,60)+Q(128,60**2)<106
    assert Q(191,4)+Q(81,4*489)+Q(119,120)+Q(64,60**2)<49
    assert len(grid)==4750 and grid[0][0]==2 and grid[-1][1]==60
    assert all(b==c for (_,b),(c,_) in zip(grid,grid[1:]))
    for mode in (0,1):
        rows=[cap(a,b,mode) for a,b in grid]
        hi=[max(col) for col in zip(*rows)]
        assert hi[0]<164 and hi[1]<Q(257,2) and hi[2]<293-mode
        assert hi[3]<257 and hi[4]<(Q(632,10) if mode==0 else Q(6304,100))
        result['certificates'].append(dict(mode=mode,count=len(grid),
            upper_e9=list(map(up,hi)),argmax=[str(grid[col.index(max(col))][0]) for col in zip(*rows)],
            points_e9=[list(map(up,cap(b,b,mode))) for b in pts]))
    return result


if __name__=='__main__':print(json.dumps(main(),indent=2))
