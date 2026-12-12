"""A dimensional recurrence for the cubic finite part. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from math import comb, factorial, gcd, isqrt


S = 10**60


class Box:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        assert self.lo <= self.hi

    @classmethod
    def of(cls, x):
        if isinstance(x, Box):
            return x
        z = F(x)*S
        return Box(z//1,-(-z//1))

    def __neg__(self):
        return Box(-self.hi,-self.lo)

    def __add__(self, x):
        x = Box.of(x)
        return Box(self.lo+x.lo,self.hi+x.hi)

    __radd__ = __add__

    def __sub__(self, x):
        return self+(-Box.of(x))

    def __rsub__(self, x):
        return (-self)+x

    def __mul__(self, x):
        x = Box.of(x)
        a,b,c,d = self.lo,self.hi,x.lo,x.hi
        vals = (a*c,a*d,b*c,b*d)
        return Box(min(vals)//S,-(-max(vals)//S))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = Box.of(x)
        assert x.lo>0
        return self*Box(S*S//x.hi,-(-S*S//x.lo))

    def __rtruediv__(self,x):
        return self.of(x)/self

    def sqroot(self):
        return Box(isqrt(S*self.lo),isqrt(S*self.hi)+1)

    def expneg(self):
        assert 0 <= self.lo <= self.hi <= 2048*S
        b = self.lo//8192
        v = S
        for j in range(36,0,-1):
            v = S-b*v//(S*j)
        for _ in range(13):
            v = v*v//S
        e = 65536+self.hi-self.lo
        return Box(max(0,v-e), min(S,v+e))

    def enlarge(self,x):
        e = Box.of(x).hi
        return Box(self.lo-e,self.hi+e)

    def check(self, lo, hi):
        assert F(lo)*S<self.lo<=self.hi<F(hi)*S, self.show()

    def show(self, places=19):
        unit = S//10**places
        def decimal(x):
            return ("-" if x<0 else "")+f"{abs(x)//10**places}.{abs(x)%10**places:0{places}d}"
        return "["+decimal(self.lo//unit)+", "+decimal(-(-self.hi//unit))+"]"


def pi_enclosure():
    def atan_inv(q):
        x = sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(50))
        return Box.of(x).enlarge(F(1,101*q**101))
    return 16*atan_inv(5)-4*atan_inv(239)


pi = pi_enclosure()


def log_small(x):
    x = Box.of(x)
    t = (x-1)/(x+1)
    assert 0<=t.lo<=t.hi<=(S+2)//3+5
    u = Box(0)
    for j in range(69,-1,-1):
        u = u*t*t+F(2,2*j+1)
    return (u*t).enlarge(F(3,3**141))


ln2 = log_small(2)
ln4pi = 3*ln2+log_small(pi/2)


def euler_gamma():
    bernoulli = [F(1,6),-F(1,30),F(1,42),-F(1,30),F(5,66),-F(691,2730)]
    n = 256
    harm = sum(F(1,j) for j in range(1,n+1))
    t = [b/(2*j*n**(2*j)) for j,b in enumerate(bernoulli,1)]
    return (harm-8*ln2-F(1,2*n)+sum(t)).enlarge(abs(t[-1]))


def zeta3():
    terms = 90
    s = sum(F(1,2**(j+1))*sum(F((-1)**k*comb(j,k),(k+1)**3)
             for k in range(j+1)) for j in range(terms))
    return F(4,3)*Box.of(s).enlarge(F(1,2**terms))


def costs():
    def ex(x):
        return sum(F(x**j,factorial(j)) for j in range(100))
    assert S < 4**37*factorial(37)
    assert pi.lo>F(314,100)*S and ex(3)>20 and ex(4)>50
    assert ex(50)>10**21
    q = F(1,50)
    assert 8*F(1,20)/(1-F(1,20))**2 < F(1,2)
    # For k>=16 the ratio of successive k^2 q^k is at most 1/40.
    missing = 18*16**2*q**16*F(40,39)
    alias = F(3,10**21-1)
    # For 12 a >=72 r, r>=1, 8*k points per square shell.
    nodes = 2*8*F(1,20**24)/(1-F(1,20**24))**2
    eta = 4*17*F(1,400**17)*F(200,199)
    assert missing+alias+nodes+eta < F(1,10**20)


def values():
    costs()
    shells = Counter()
    for i in range(-16,17):
        for j in range(-16,17):
            m = i*i+j*j
            if 0<m<=256:
                d = gcd(i,j)
                shells[m] += sum(n*n for n in range(1,d+1) if d%n == 0)
    third = Box(0)
    for m,weight in sorted(shells.items()):
        r = Box.of(m).sqroot()
        a = 2*pi*r
        f = a.expneg()
        for k in range(1,193):
            f += 2*(a*Box.of(1+F(k*k,256)).sqroot()).expneg()
        third += 4*weight*f/(32*r)
    second = 4*sum(sum(F(1,j) for j in range(1,k+1) if k%j==0)*
                   (2*pi*k).expneg() for k in range(1,17))
    gamma = euler_gamma()
    s1 = gamma-ln4pi
    s2 = s1+pi/3+second
    s3 = (s2+zeta3()/pi+third).enlarge(F(1,10**20))
    return gamma,s1,s2,s3


def compare():
    gamma,s1,s2,s3 = values()
    # The two independent bulk inputs are certified in spatial-match74/HEAT.
    P1 = Box.of(".15493339023106021408483720810").enlarge(F(1,10**29))
    F0 = Box.of("4.36922523387475871800217674767").enlarge(F(1,10**29))
    P2 = (F0-gamma)/(16*pi*pi)
    k1 = 4*pi*(5*P1/36+11*P2/3+F(1,16)-1/(48*pi*pi))
    L = -s3-F(1,11)
    # SU(2) in the normalized fundamental representation.
    W = -F(1,4)+8*(k1/(4*pi)-11*(L+ln4pi-gamma)/(48*pi*pi))
    # B is bounded in the previous independent shape certificate (1081).
    B = Box.of(".006395043028028025").enlarge(F(1,10**16))
    radial = W-32*B/3
    for name,v,lo,hi in (
         ("Euler",gamma,".577215664901532860",".577215664901532861"),
         ("S3",s3,"-.499961894099574544","-.499961894099574543"),
         ("Luscher (4b)",L,".409052803190483634",".409052803190483635"),
         ("P2",P2,".02401318111946488",".02401318111946491"),
         ("k1",k1,"2.135730074078455","2.135730074078459"),
         ("SU2 symmetric",W,".670733487647003958",".670733487647003959"),
         ("SU2 radial",radial,".60251969534803",".60251969534805")):
        v.check(lo,hi)
        print(name,v.show())
    return s3,W


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    compare()
