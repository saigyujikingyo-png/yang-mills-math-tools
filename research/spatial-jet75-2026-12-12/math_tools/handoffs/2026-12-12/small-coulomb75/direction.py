"""Exact interval proof of the directional kinetic bound in DIRECTION.md."""
from fractions import Fraction as R
from math import comb, isqrt


def require(flag, message):
    if not flag:
        raise ArithmeticError(message)


class Poly:
    def __init__(self, values):
        self.c = tuple(R(v) for v in values)

    def __add__(self, other):
        y = other if isinstance(other,Poly) else Poly([other])
        a = [R(0)]*max(len(self.c),len(y.c))
        for p in (self.c,y.c):
            for j,v in enumerate(p):
                a[j] += v
        return Poly(a)

    __radd__ = __add__

    def __neg__(self):
        return Poly(-v for v in self.c)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return (-self)+other

    def __mul__(self, other):
        y = other if isinstance(other,Poly) else Poly([other])
        a = [R(0)]*(len(self.c)+len(y.c)-1)
        for i,u in enumerate(self.c):
            for j,v in enumerate(y.c):
                a[i+j] += u*v
        return Poly(a)

    __rmul__ = __mul__

    def __truediv__(self, n):
        return self*(R(1)/n)

    def __pow__(self, n):
        a = Poly([1])
        for _ in range(n):
            a = a*self
        return a

    def diff(self):
        return Poly(j*v for j,v in enumerate(self.c) if j)

    def bernstein(self):
        n = len(self.c)-1
        return tuple(sum(R(comb(j,k),comb(n,k))*self.c[k] for k in range(j+1))
                     for j in range(n+1))


def bisect(coeff):
    c = coeff
    left, right = [c[0]], [c[-1]]
    while len(c)>1:
        c = tuple((x+y)/2 for x,y in zip(c,c[1:]))
        left.append(c[0])
        right.append(c[-1])
    return tuple(left),tuple(reversed(right))


def root(q):
    require(q>=0,"negative radical")
    b=10**18
    return R(isqrt(q*b*b//1),b)


def data():
    t=Poly((0,1))
    z=1-t
    a=R(1,2)
    b=R(25,23)-a
    F=z*Poly([1012,-188,-1392,7879,-27584,42250,-24331])/1000-t/50
    P=z*F.diff()+F
    C=F+t*P
    D=15*P+t*z*(2*t-3)*P.diff()-t**2*z**2*P.diff().diff()
    A=a*z-C/6
    B=b*z-(C+F)/6
    X=t*z*(C-z)-z**3*D/48
    Y=z**3*X-t**5*(2*F+C)/48
    U=C+t*root(a*b)-z
    return tuple(p.bernstein() for p in (-P,A,B,U,X,Y,z**3*X+Y))


def certify(polys,l,r,depth):
    # Bernstein convex hull and lower endpoints of the nonnegative factors.
    p,a,b,inf,x,y,both=map(min,polys)
    if min(p,a,b,inf)>0:
        z=1-r
        g=root(a*b)
        delta=R(118,1000)
        c=root(8*delta*p*g*z/6)
        e0=x+l*l*g+l*z*c
        e1=y+R(1207,1000)*l*l*z**3*g+l*z**4*c
        e2=both+R(2207,1000)*l*l*z**3*g
        if min(e0,e1,e2)>0:
            return 1,depth,min(p,a,b,inf,e0,e1,e2)
    require(depth<22, "failed interval "+str((l,r)))
    left,right=zip(*[bisect(p) for p in polys])
    m=(l+r)/2
    a,d,h=certify(left,l,m,depth+1)
    b,e,k=certify(right,m,r,depth+1)
    return a+b,max(d,e),min(h,k)


def check():
    # Bounds for the quadratic interpolation from below of the angular frequency.
    require(1414**2<2*1000**2,"sqrt(2)")
    require(R(207,1000)-R(1000,8*1414)>R(118,1000),"slope")
    n,depth,lower=certify(data(),R(0),R(1),0)
    require(lower>0,"positive lower bound")
    print("directional kinetic bound 23/25, leaves, depth, minimum scaled slack")
    print(n,depth,lower, float(lower))
    e0=R("4.11671973489")
    require(R("6.0144991505")>6 and R(2,9)*e0 < R(183,200),"round 72")
    require(R(23,25)-R(2,9)*e0>R(1,200),"absolute directional gap")


if __name__=="__main__":
    check()
