"""Second SU(2) kernel certificate. No character expansion, Bessel ratios or floating roots.

Integrate out one link and the perpendicular two-sphere, followed by 127 positive
nodes in the last scalar. The quadrature remainder is bounded before marginalizing.
"""
from fractions import Fraction as F
from math import factorial,isqrt

M=10**82


class Real:
    __slots__=('a','b')
    def __init__(self,a,b):
        self.a,self.b=a,b
    def __add__(self,x):
        y=R(x)
        return Real(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __neg__(self):
        return Real(-self.b,-self.a)
    def __sub__(self,x):
        return self+(-x)
    def __rsub__(self,x):
        return -self+x
    def __mul__(self,x):
        y=R(x)
        w=(self.a*y.a,self.a*y.b,self.b*y.a,self.b*y.b)
        return Real(min(w)//M,-((-max(w))//M))
    __rmul__=__mul__
    def __truediv__(self,x):
        y=R(x)
        assert y.a>0
        return self*Real(M*M//y.b,-((-M*M)//y.a))
    def root(self):
        assert self.a>=0
        return Real(isqrt(self.a*M),1+isqrt(self.b*M))
    def pos(self):
        assert self.b>=0
        return Real(max(0,self.a),self.b)


def R(x):
    if isinstance(x,Real):
        return x
    u=F(x)*M
    return Real(u//1,-((-u)//1))


def series(z,kind):
    # Positive Taylor series in z, coefficients generated using integer ratios.
    # 'S3prime' and 'S2prime' return twice the derivative in squared norm.
    z=R(z)
    assert 0<=z.a<=z.b<=M*(34 if kind=='exp' else 34**2)
    n=228 if kind=='exp' else 101
    den={'exp':lambda j:j, 'S3':lambda j:4*j*(j+1),
         'S3prime':lambda j:4*j*(j+2),'S2':lambda j:2*j*(2*j+1),
         'S2prime':lambda j:2*j*(2*j+3)}[kind]
    a={'S2prime':3,'S3prime':4}.get(kind,1)
    l,h=M//a,-((-M)//a)
    p,q=l,h
    for i in range(1,n+1):
        m=den(i)*M
        l=l*z.a//m
        h=-((-h*z.b)//m)
        p+=l
        q+=h
    assert 2*z.b<den(n+1)*M
    return Real(p,q+h)


def exponential(x):
    assert -17*M<=x.a<=x.b<=17*M
    if x.a>=0:
        return series(x,'exp')
    if x.b<=0:
        return R(1)/series(-x,'exp')
    return series(1+x,'exp')/series(1,'exp')


def nodes():
    out=[R(0)]
    for _ in range(6):
        z=[((1+w)/2).root() for w in out]
        out=z+[R(0)]+[-w for w in z]
    assert len(out)==127
    for x in out:
        yield x,(1-x*x)/64


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def direct(beta,a,b,gamma,d,e,sigma):
    assert 0<=beta<=F('2.52') and abs(gamma)<=beta
    assert dot(a,a)<=(6*beta)**2 and dot(b,b)<=(6*beta)**2
    assert dot(d,d)<=1 and dot(e,e)<=1 and abs(sigma)<=1
    q=dot(b,b)
    # Any polar axis is valid if the second pin vanishes.
    n=[R(x)/R(q).root() for x in b] if q else list(map(R,[1,0,0,0]))
    alpha,db,eb=dot(n,a),dot(n,d),dot(n,e)
    av=R(dot(a,a))-alpha*alpha
    dv=dot(a,d)-alpha*db
    ev=dot(a,e)-alpha*eb
    norm=R(q).root() if q else R(0)
    den,num=R(0),R(0)
    for x,wt in nodes():
        w=1-x*x
        l=(av*w).pos()
        t=(q+gamma*gamma+2*gamma*norm*x).pos()
        c,cp=series(l,'S2'),series(l,'S2prime')
        r,rp=series(t,'S3'),series(t,'S3prime')
        weight=wt*exponential(alpha*x)
        den+=weight*c*r
        num+=weight*((db*x*c+dv*w*cp)*r+
              ((sigma*(norm*x+gamma)+dot(b,e)+gamma*eb*x)*c+gamma*ev*w*cp)*rp)
    # Degree 252 in the exponent plus one in u for the observable.
    # Both positive rules see a pointwise remainder at most exp(33) 33^253/253!.
    rest=R(2*F(68,25)**33*33**253/factorial(253))
    radius=Real(-rest.b,rest.b)
    ans=(num+3*radius)/(den+radius)
    return F(ans.a,M),F(ans.b,M)


def verify():
    import harmonic,archive
    z=(F(0),)*4
    e=(F(1),)+z[1:]
    def pins(x):
        return (F(x),)+z[1:]
    test=list(archive.rows())
    for b in (F(0),F('2.299188'),F('2.510363')):
        test.extend([(b,z,z,-b,e,e,-1),(b,pins(6*b),pins(-6*b),b,e,e,1),
                     (b,z,pins(-2*b),0,z,e,0),(b,pins(5*b),z,b,e,z,1)])
    count=0
    for row in test:
        fine=direct(*row)
        box,_=harmonic.adapt(row[0],12,*row[1:])
        assert max(box[0],fine[0])<=min(box[1],fine[1]),(row,box,fine)
        assert fine[1]-fine[0]<F(1,10**48)
        if row[0]>0:
            assert box[0]<=fine[0]<=fine[1]<=box[1]
        count+=1
    return dict(compared=count,positive_nodes=127,denominator='10^82',width='below 1e-48')


if __name__=='__main__':
    print(verify())
