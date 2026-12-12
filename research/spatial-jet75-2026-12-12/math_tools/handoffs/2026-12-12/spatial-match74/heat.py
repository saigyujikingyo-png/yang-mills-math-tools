"""Rational enclosures for four-dimensional bulk terms and the shape finite part."""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from decimal import Decimal, localcontext

S = 10**130


def pretty(x):
    with localcontext() as ctx:
        ctx.prec = 43
        return str(Decimal(x.numerator)/Decimal(x.denominator))


class I:
    """Fixed-point, outward rounding, including for negative operands."""
    def __init__(self, a, b=None):
        assert isinstance(a,int)
        self.a=a
        self.b=a if b is None else b
        assert isinstance(self.b,int) and self.a<=self.b

    @staticmethod
    def rat(v):
        if isinstance(v, I):
            return v
        v = F(v)*S
        return I(v//1,-((-v)//1))

    @staticmethod
    def sqrt(v):
        v=F(v)
        k=isqrt((v*S*S)//1)
        return I(k,k+1)

    def __neg__(self):
        return I(-self.b,-self.a)

    def __add__(self,y):
        y=I.rat(y)
        return I(self.a+y.a,self.b+y.b)

    __radd__=__add__

    def __sub__(self,y):
        return self+(-y)

    def __rsub__(self,y):
        return -self+y

    def __mul__(self,y):
        y=I.rat(y)
        p=[i*j for i in (self.a,self.b) for j in (y.a,y.b)]
        return I(min(p)//S,-(-max(p)//S))

    __rmul__=__mul__

    def __truediv__(self,y):
        y=I.rat(y)
        assert y.a>0
        return self*I(S*S//y.b,-((-S*S)//y.a))

    def __rtruediv__(self,y):
        return I.rat(y)/self

    def __pow__(self,n):
        assert isinstance(n,int) and n>=0
        if n==0:
            return I(S)
        t=self**(n//2)
        return t*t if n%2==0 else t*t*self

    def both(self):
        return F(self.a,S),F(self.b,S)

    def __repr__(self):
        return '['+', '.join(pretty(x) for x in self.both())+']'


def pi_bound():
    def f(n):
        p=sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(96))
        err=F(1,193*n**193)
        return I.rat(p)+I(0,I.rat(err).b)
    return 16*f(5)-4*f(239)


pi=pi_bound()


def log_from_y(y):
    x=I.rat(y)
    assert 0<=x.a and 500*x.b<=167*S
    t=x*x
    a=I(0)
    for j in reversed(range(146)):
        a=a*t+F(2,2*j+1)
    assert 3*F(167,500)**293<F(1,S)
    return a*x+I(0,1)


LN2=log_from_y(F(1,3))


def logv(r):
    r=I.rat(r)
    assert r.a>0
    n=0
    while r.a>=2*S:
        r=r/2
        n+=1
    assert S<=r.a and r.b<=2*S
    return n*LN2+log_from_y((r-1)/(r+1))


def exp512():
    # Relative precision is preserved by dividing B by this enclosure last.
    p=sum(F(1,factorial(j)) for j in range(121))
    assert F(2,factorial(121))<F(1,S)
    return (I.rat(p)+I(0,1))**512


def central(T=64,N=490):
    assert T==64 and N==490
    x=8*T
    a=[F(0),F(0)]
    b=[F(0),F(0)]
    p=F(1)
    t=F(1)
    for j in range(N):
        co=sum(comb(j,k)**2*comb(2*k,k)*comb(2*(j-k),j-k) for k in range(j+1))
        for l in (0,1):
            m=2*j+l
            if m:
                t*=F(x,m)
                p+=t
            w=F(co*comb(2*j,j)*(2*j+1)**l,8**(m+1))
            a[l]+=w
            b[l]+=w*p
    elo,ehi=exp512().both()
    assert elo>10**222
    tail=F((4*T)**(2*N)*T**2,factorial(N)**2)/(elo*(1-F(4*T,N+1)**2))
    assert tail<F(1,10**60)
    return [I(I.rat(v-u/elo).a,I.rat(v-u/ehi+tail).b) for v,u in zip(a,b)]


def tail_coeff(T=64,J=24):
    # h(t)*sqrt(4*pi*t) is bounded by two polynomials in T/t.
    assert T==64 and J==24
    c=[F(factorial(2*j)**2,factorial(j)**3*(64*T)**j) for j in range(J+1)]
    assert sum(v*2**i for i,v in enumerate(c))<2
    # (sqrt(4*pi*t)+2)exp(-2t)*(t/T)^J is decreasing for t>=T.
    assert F(32,1)/Iexp128_lower()<F(1,10**53)
    e=2*c[-1]+F(1,10**53)
    assert e<F(1,10**34)
    a=[I.rat(y) for y in c[:-1]]+[I(-I.rat(e).b,I.rat(e).b)]
    def square(p):
        q=[I(0) for _ in range(2*len(p)-1)]
        for i,x in enumerate(p):
            for j,y in enumerate(p):
                q[i+j]=q[i+j]+x*y
        return q
    return square(square(a))


def Iexp128_lower():
    return sum(F(128**i,factorial(i)) for i in range(180))


def bulk():
    c0,c1=central()
    tail=tail_coeff()
    norm=16*pi*pi
    z0=c0+sum(y/(j+1) for j,y in enumerate(tail))/(64*norm)
    f0=norm*c1-6*LN2+sum(y/j for j,y in enumerate(tail) if j)
    return z0,f0


def expint(n,J=640):
    # Antiderivatives divided by y**(3/2), and with log y subtracted.
    z=-pi*n
    t=I(S)
    a=I.rat(F(2,3))
    b=I(0)
    for j in range(1,J+1):
        t=t*z/j
        a+=t*2/(2*j+3)
        b+=t/j
    return a,b


def theta(K=40,J=640):
    assert (K,J)==(40,640)
    reps=[0]*(K+1)
    for a in range(-isqrt(K),isqrt(K)+1):
        for b in range(-isqrt(K),isqrt(K)+1):
            for c in range(-isqrt(K),isqrt(K)+1):
                n=a*a+b*b+c*c
                if 0<n<=K:
                    reps[n]+=1
    assert pi.b*K<126*S and pi.a>3*S
    ev=F(126**(J+1),factorial(J+1))
    # sqrt(y)+1/y <= 2y on y>=1 and 27 n^2 bounds the multiplicity.
    err=2*K*K*sum(reps)*ev+F(54*(K+1)**4,20**K)
    assert err<F(1,10**41)
    a0,b0=expint(K)
    total=I.rat(F(-2,3))
    for n,co in enumerate(reps):
        if not co:
            continue
        u=F(K,n)
        a,b=expint(n)
        total+=co*(I.sqrt(u**3)*a0-a+logv(u)+b0-b)
    return total+I(-I.rat(err).b,I.rat(err).b)


def parameters():
    z,f=bulk()
    theta0=theta()
    e=(f-logv(4*pi)+theta0)/(16*pi*pi)
    b=F(5,36)*z-F(1,16)+F(11,3)*e
    return z,f,theta0,e,b


def main():
    z,f,t,e,b=parameters()
    table = ('0.15493339023106021408483720810','4.36922523387475871800217674767',
             '-0.49996189409957454381698306348','0.00847449805497133895548814726',
             '-0.00990831404412450520698273667','0.67073348764700395834413810666')
    for name,v,left in zip(('Z0','F0','shape','finite E','common','W SU2 sym'),
                           (z,f,t,e,b,F(3,4)+8*b),table):
        print(name,v)
        assert v.b-v.a<10**97
        l,h=v.both()
        assert F(left)<l<=h<F(left)+F(1,10**29)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions are required')
    main()
