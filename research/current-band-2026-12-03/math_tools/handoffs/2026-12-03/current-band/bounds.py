"""Rational interval checks of radial, mixed, noise, cutoff and separator constants."""
from fractions import Fraction as Q
from math import isqrt,comb
import json


def up(x):
    n=10**13
    y=Q(isqrt(x.numerator*n*n//x.denominator)+1,n)
    assert y*y>=x
    return y


def round6(x):
    n=10**6
    z=-(-x.numerator*n//x.denominator)
    return f'{z//n}.{z%n:06d}'


def r(b):
    return b/(4+b*b/(6+b*b/(8+b*b/10)))


def cost(b):
    w=max(1-3/(2*b),Q(68,157),r(b))
    m=16*b*(1-b*w*w/(b+2))
    k1=4*b*(9/(9+8*b)+12/(6+7*b))
    k2=Q(349,23)*w*w
    q,s=up(3*b/(3*b+4)),up(2*b/(2*b+1))
    d=m-max(k1,k2)
    return dict(beta=str(b), radial=str(b*w/(b+2)), paired_debit_exact=str(max(k1,k2)),
                single_edge_sum=round6(d+6*(1+s)+32*(1+q)/(3*b)+16/b**2),
                one_block=round6(d+12*(1+s)+32*(1+q)/b+64/b**2))


def small():
    out=[]
    for l,h,s,q in [(2,Q('2.1'),Q('.9'),Q('.783')),
                    (Q('2.1'),3,Q('.926'),Q(5,6)),
                    (3,Q(7,2),Q('.936'),Q('.852'))]:
        assert s*s>=Q(2*h,2*h+1) and q*q>=Q(3*h,3*h+4)
        for b in [Q(l),Q(h)]:
            cap=16*b*(1-b*Q(68,157)**2/(b+2))+12*(1+s)+32*(1+q)/b+64/b**2
            cap-=4*b*(9/(9+8*b)+12/(6+7*b))
            assert cap<Q(2043,23)
            out.append([str(b),round6(cap)])
    return out


def shifted(b,l,h):
    # x^2(x+2) * [196/(x+2) - l/x - h/x^2 - K*(3/x-9/(4x^2))]
    K=Q(349,23)
    v=[-2*h+K*Q(9,2),-2*l-h-K*Q(15,4),196-l-3*K]
    t=[sum(v[i]*b**(i-j)*comb(i,j) for i in range(j,3)) for j in range(3)]
    assert min(t)>0
    return list(map(str,t))


def other():
    # pi in (3.14,22/7), logs and square roots bounded by rational arithmetic.
    def atan(q,n):
        return sum((-1)**i * q**(2*i+1)/(2*i+1) for i in range(n))
    low=16*atan(Q(1,5),6)-4*atan(Q(1,239),3)
    high=16*atan(Q(1,5),7)-4*atan(Q(1,239),2)
    assert Q('3.14')<low<high<Q(22,7)
    log4_lo=4*sum(Q(1,3)**(2*j+1)/(2*j+1) for j in range(8))
    assert log4_lo>Q('1.3862')
    a=Q('1.4143')
    assert a**2>2 and Q('1.8613')**4>12 and Q('1.9')**4>13
    assert Q('3.86')**2>12+2*a
    assert Q(9,7)**21*(Q(27,5)/Q('3.14'))**6<Q('2.91')**8
    B=2*Q('2.91')*Q(4,3)*Q('1.8613')*Q(22,7)*a/Q('1.3862')
    assert B*Q('3.86')<180 and B*16*a/9*30*Q('1.9')<6700
    assert Q('1.818')**3>6 and Q('.63')**3>Q(1,4)
    assert 8*Q('1.818')/(1-Q('.63'))<40
    return dict(gaussian=round6(B*Q('3.86')),original=round6(B*16*a/9*30*Q('1.9')))


def run():
    assert r(Q(2))==Q(68,157)
    assert 2*(4*Q(9,8)+2*Q(24,23)+1)==Q(349,23)
    assert 92-Q(349,23)==Q(1767,23) and 104-Q(349,23)==Q(2043,23)
    a=Q(5,16)
    assert 1+5*(2*a*a+(1-2*a)**2)+2*a*a==Q(23,8)
    return dict(production=[cost(Q(x)) for x in ['2.299188','2.510363']],
                uniform=['1767/23','2043/23'], small=small(),
                weighted=shifted(Q(2),Q(64,3),Q(16)),
                block=shifted(Q(7,2),Q(64),Q(64)), noise=other())


if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True,indent=2))
