"""Independent directed bounds. Arithmetic on integer multiples of 10^-30."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

S = 10**30


def up(x, y):
    return -((-x)//y)


def rat(x):
    if isinstance(x, float):
        raise TypeError("use decimal strings")
    y = F(x)
    return (y.numerator*S//y.denominator, up(y.numerator*S,y.denominator))


@lru_cache(maxsize=8192)
def ex(n):
    if n < 0:
        a,b = ex(-n)
        return S*S//b, up(S*S,a)
    m = max(0,(4*n//S).bit_length())
    d = S << m
    assert 4*n <= d
    lo = hi = A = B = S
    for j in range(1,21):
        lo = lo*n//(d*j)
        hi = up(hi*n,d*j)
        A += lo
        B += hi
    # All ratios after the 20th are <=1/84, so tail < one last term.
    B += hi
    for _ in range(m):
        A,B = A*A//S,up(B*B,S)
    return A,B


def arctanh2(n,d):
    assert 0 <= 3*n <= d
    lo,hi = S*n//d, up(S*n,d)
    a,b = lo*lo//S, up(hi*hi,S)
    A = B = 0
    for j in range(1,64,2):
        A += lo//j
        B += up(hi,j)
        lo,hi = lo*a//S,up(hi*b,S)
    # Tail of powers 65 and above, without the 1/j, is <= 9/8 of term 65.
    return 2*A,2*(B+2*hi)


LN2 = arctanh2(1,3)


@lru_cache(maxsize=8192)
def logp(n):
    assert n > 0
    i = n.bit_length()-S.bit_length()
    if (n << max(0,-i)) < (S << max(0,i)):
        i -= 1
    p,q = n << max(0,-i), S << max(0,i)
    assert q <= p < 2*q
    a,b = arctanh2(p-q,p+q)
    return a+i*LN2[i<0],b+i*LN2[i>=0]


class Box:
    __slots__ = ('a','b')
    def __init__(self,lo,hi=None):
        if isinstance(lo, Box):
            self.a,self.b = lo.a,lo.b
        elif isinstance(lo,int) and hi is None:
            self.a = self.b = S*lo
        else:
            self.a,self.b = rat(lo)
            if hi is not None:
                self.b = rat(hi)[1]
        assert self.a <= self.b

    @classmethod
    def raw(cls,a,b=None):
        x = cls.__new__(cls)
        x.a,x.b = a,a if b is None else b
        assert x.a <= x.b
        return x

    def __neg__(x):
        return Box.raw(-x.b,-x.a)

    def __add__(x,y):
        if isinstance(y,int):
            return Box.raw(x.a+y*S,x.b+y*S)
        if not isinstance(y,Box):
            y = Box(y)
        return Box.raw(x.a+y.a,x.b+y.b)

    __radd__ = __add__

    def __sub__(x,y):
        return x + (-y)
    def __rsub__(x,y):
        return (-x)+y

    def __mul__(x,y):
        if isinstance(y,int):
            return Box.raw(x.a*y,x.b*y) if y>=0 else Box.raw(x.b*y,x.a*y)
        if not isinstance(y,Box):
            y = Box(y)
        z = (x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b)
        return Box.raw(min(z)//S,up(max(z),S))

    __rmul__ = __mul__

    def inv(x):
        assert x.a>0
        return Box.raw(S*S//x.b,up(S*S,x.a))

    def __truediv__(x,y):
        if isinstance(y,int) and y>0:
            return Box.raw(x.a//y,up(x.b,y))
        return x*Box(y).inv()

    def __rtruediv__(x,y):
        return y*x.inv()

    def exp(x):
        return Box.raw(ex(x.a)[0],ex(x.b)[1])

    def log(x):
        return Box.raw(logp(x.a)[0],logp(x.b)[1])

    def sqrt(x):
        assert x.a>=0
        return Box.raw(isqrt(x.a*S),isqrt(x.b*S)+1)

    def __pow__(x,p):
        if isinstance(p,int) and p>=0:
            if p==0:
                return Box(1)
            if p==1:
                return x
            z = x**(p//2)
            return z*z if p%2==0 else z*z*x
        return (x.log()*p).exp()

    def point_lo(x):
        return Box.raw(x.a)
    def point_hi(x):
        return Box.raw(x.b)
    def low(x):
        return F(x.a,S)
    def high(x):
        return F(x.b,S)
    def __float__(x):
        return (x.a+x.b)/(2*S)
    def __repr__(x):
        return f"[{x.a/S:.12g},{x.b/S:.12g}]"

