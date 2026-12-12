"""Exact quaternion and Laurent polynomial verification of SYMBOL. Standard library."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial, gcd

ORIGIN = (0, 0, 0)
UNIT = ((1,0,0),(0,1,0),(0,0,1))


def require(flag, label):
    if not flag:
        raise ArithmeticError(label)


def neg(k):
    return tuple(-x for x in k)


def add(k, t):
    return tuple(a+b for a,b in zip(k,t))


class Laurent:
    """Sparse matrix with Laurent polynomial entries and a common denominator.

    Keys are (row, column, powers). Scalars have both matrix indices -1.
    """
    def __init__(self, data, den=1):
        g = gcd(den, *data.values())
        self.terms = {key:v//g for key,v in data.items() if v}
        self.den = den//g

    def __add__(self, other):
        x = scalar(other) if isinstance(other, int) else other
        out = defaultdict(int)
        for k,v in self.terms.items():
            out[k] = v*x.den
        for k,v in x.terms.items():
            out[k] += v*self.den
        return Laurent(out, self.den*x.den)

    __radd__ = __add__

    def __neg__(self):
        return Laurent({k:-v for k,v in self.terms.items()}, self.den)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return (-self)+other

    def __truediv__(self, n):
        require(type(n) is int and n>0, "positive denominator")
        return Laurent(self.terms,self.den*n)

    def __mul__(self, other):
        if type(other) is int:
            return Laurent({k:v*other for k,v in self.terms.items()},self.den)
        left, right = self, other
        if not left.terms or not right.terms:
            return Laurent({})
        if next(iter(right.terms))[0]<0:
            left,right = right,left
        out = defaultdict(int)
        if next(iter(left.terms))[0]<0:
            for (_,_,s),x in left.terms.items():
                for (a,b,t),y in right.terms.items():
                    out[a,b,add(s,t)] += x*y
        else:
            rows = defaultdict(list)
            for (a,b,t),y in right.terms.items():
                rows[a].append((b,t,y))
            for (a,b,s),x in left.terms.items():
                for c,t,y in rows[b]:
                    out[a,c,add(s,t)] += x*y
        return Laurent(out,left.den*right.den)

    __rmul__ = __mul__

    def star(self):
        return Laurent({(j,i,neg(k)):v for (i,j,k),v in self.terms.items()},self.den)

    def trace(self):
        out = defaultdict(int)
        for (i,j,k),v in self.terms.items():
            if i==j:
                out[-1,-1,k] += v
        return Laurent(out,self.den)

    def lift(self):
        return Laurent({(i+u,j+u,k):v for (i,j,k),v in self.terms.items()
                        for u in (0,3,6)}, self.den)


def scalar(n, z=ORIGIN):
    return Laurent({(-1,-1,z):n})


def eye(n):
    return Laurent({(i,i,ORIGIN):1 for i in range(n)})


def qmul(x,y):
    a,i,j,k=x
    b,r,s,t=y
    return (a*b-i*r-j*s-k*t, a*r+i*b+j*t-k*s, a*s-i*t+j*b+k*r, a*t+i*s-j*r+k*b)


def gen(n):
    if n==0:
        return (0,0,0,0)
    return (0,)+(UNIT[n-1] if n>0 else neg(UNIT[-n-1]))


def ad(n):
    data = {}
    for j in range(3):
        a,b = gen(n), gen(j+1)
        for i,c in enumerate(add(qmul(a,b),neg(qmul(b,a)))[1:]):
            data[i,j,ORIGIN]=c
    return Laurent(data)


@lru_cache(maxsize=None)
def jet(n, sign, colors):
    """Coefficient t^r times (r + number of derivatives)!"""
    A = []
    for r in range(5):
        value = (0,0,0,0)
        for loc in permutations(range(r+len(colors)), len(colors)):
            factors=[gen(sign*n)]*(r+len(colors))
            for j,k in enumerate(loc):
                factors[k] = gen(sign*(colors[j]+1))
            term=(1,0,0,0)
            for v in factors:
                term=qmul(term,v)
            value=add(value,term)
        A.append(value)
    return len(colors), A


def product_jet(X,Y):
    n,A=X
    m,B=Y
    C=[]
    for r in range(5):
        z=(0,0,0,0)
        for j in range(r+1):
            f=comb(r+n+m,j+n)
            z=add(z,tuple(f*v for v in qmul(A[j],B[r-j])))
        C.append(z)
    return n+m,C


def hessian(Q):
    D=[defaultdict(int) for _ in range(5)]
    for i,j in combinations(range(3),2):
        axes=(i,j,i,j)
        shifts=(ORIGIN,UNIT[i],UNIT[j],ORIGIN)
        for l in range(12):
            for t in range(12):
                a,b=l//3,t//3
                row,col=3*axes[a]+l%3,3*axes[b]+t%3
                z=add(neg(shifts[a]),shifts[b])
                P=[]
                for h in range(4):
                    cols=tuple(s%3 for s in (l,t) if s//3==h)
                    P.append(jet(Q[axes[h]],1 if h<2 else -1,cols))
                n,J=product_jet(product_jet(P[0],P[1]),product_jet(P[2],P[3]))
                require(n==2, "two insertions")
                for k,v in enumerate(J):
                    D[k][row,col,z] -= v[0]
    return [Laurent(x,factorial(i+2)) for i,x in enumerate(D)]


def gauge_blocks(Q):
    C,L=[],[]
    diag={}
    for j in range(4):
        c,l=defaultdict(int),defaultdict(int)
        for i,n in enumerate(Q):
            x=eye(3)
            for _ in range(j):
                x=x*ad(n)
            for (a,b,_),v in x.terms.items():
                c[a,b+3*i,ORIGIN] += v
                c[a,b+3*i,neg(UNIT[i])] -= (-1)**j*v
                if j>0:
                    l[a,b,UNIT[i]] -= v
                    l[a,b,neg(UNIT[i])] -= (-1)**j*v
                if j==2:
                    diag[a+3*i,b+3*i,ORIGIN] = v
        C.append(Laurent(c,factorial(j+1)))
        L.append(Laurent(l,factorial(j)))
    return C,L,Laurent(diag)


def parts(Q,r):
    D=hessian(Q)
    C,L,T2=gauge_blocks(Q)
    P=r*eye(9)-C[0].star()*C[0]
    M=L[1].lift()
    require(not (D[0]-P).terms, "zero symbol")
    require(not (P*D[1]*P-r*P*M).terms, "first derivative")
    require(all(not (d.star()-d).terms for d in D), "Hermitian Hessian")
    cs=[c.star() for c in C]
    g2=r*T2/12-cs[1]*C[1]
    g3=cs[1]*L[1]*C[1]-r*(cs[2]*C[1]+cs[1]*C[2])
    g4=(r*r*r*T2*T2/360+r*(cs[1]*L[1]*C[2]+cs[2]*L[1]*C[1]+cs[1]*L[2]*C[1])
        -r*r*(cs[2]*C[2]+cs[3]*C[1]+cs[1]*C[3])-cs[1]*L[1]*L[1]*C[1])
    B2,B3,B4=D[2]-g2,r*D[3]-g3,r*r*D[4]-g4
    PM,PB=P*M,P*B2
    a=(P*B4-P*g2*PB-PM*g3).trace()
    b=(PM*B3-PM*M*g2).trace()
    b2=(PB*PB).trace()/2
    c=(PM*M*B2).trace()/2
    d=(M*M*M*M).trace()/36  # trace over two of three spatial polarizations
    return a,b,b2,c,d


def run():
    a,b,c=[2-scalar(1,x)-scalar(1,neg(x)) for x in UNIT]
    r=a+b+c
    u=a+b
    v=a*b
    vals=[parts(q,r) for q in ((1,2,0),(1,1,0),(1,-1,0))]
    actual=[(2*x-y-z)/8 for x,y,z in zip(*vals)]
    expected=[
        r*r*(3*u*r-8*u-32*r+96)/6,
        r*(u*u*u+(u*u-2*v)*c-8*u*u-8*v-4*u*c+16*u),
        -2*r*(u*v-2*u*u+2*u*c+4*u-12*c),
        -2*r*(u-4)*(v-2*u),
        -8*v*(a-4)*(b-4)/3]
    for name,x,y in zip(("A","B13","B22","C","D4"),actual,expected):
        require(not (x-y).terms, name+" Laurent identity")
        print(name, "Laurent monomials",len(x.terms), "denominator", x.den)
    require(not (actual[1]+actual[2]-r*((r+4)*(a*a+b*b)-8*(r+2)*u+24*r)).terms, "B")
    print("all quaternion and Laurent identities verified")


if __name__=="__main__":
    run()
