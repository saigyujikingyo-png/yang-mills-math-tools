"""Small exact tests of the local Wilson readout and a growing-time two-branch model."""
from fractions import Fraction as Q
from itertools import product
from math import cos, sin, pi, exp, sqrt, log
from random import Random


def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h, b*e+a*f+c*h-d*g, c*e+a*g+d*f-b*h, d*e+a*h+b*g-c*f)


def add(*args):
    return tuple(map(sum,zip(*args)))


def scale(c,q):
    return tuple(c*x for x in q)


def compose(x,y):
    return [add(*(mul(x[i],y[n-i]) for i in range(n+1))) for n in range(6)]


E=(1,0,0,0)
O=(0,0,0,0)


def face(x,y,z,t):
    result=[E]+[O]*5
    for n, field in enumerate((x,y,x,y)):
        c = 1 if n < 2 else -1
        a = scale(c,field)
        b = scale(c*8*t,z[n])
        term=[E,O,a,b,scale(Q(1,2),mul(a,a)),scale(Q(1,2),add(mul(a,b),mul(b,a)))]
        result=compose(result,term)
    return result


def local():
    rng=Random(216)
    for _ in range(128):
        x,y,*z=[(0,)+tuple(rng.randint(-5,5) for _ in range(3)) for _ in range(6)]
        a,b=[face(x,y,z,t) for t in (1,-1)]
        assert a[:3]==[E,O,O]
        assert a[3]==scale(8,add(z[0],z[1],scale(-1,z[2]),scale(-1,z[3])))
        assert a[4]==b[4]==add(mul(x,y),scale(-1,mul(y,x)))
        assert a[5]==scale(-1,b[5])
        assert a[5]==scale(-1,face(scale(-1,x),scale(-1,y),z,1)[5])
    assert Q(928,1000)**2/Q(9,2) > Q(19,100)
    assert Q(928,1000)**2*Q(2,3)/Q(9,2) > Q(127,1000)
    print('local SU(2) four-edge expansion through degree five, 128 checks')


def curl():
    # Real-space zero-shift product, including the off-diagonal signs.
    for dims in ((4,4,4),(5,6,9),(7,7,7)):
        area = dims[0]*dims[1]*dims[2]
        cov=[[0j]*3 for _ in range(3)]
        raw=[[0j]*3 for _ in range(3)]
        for p in product(*(range(n) for n in dims)):
            if sum(p)==0:
                continue
            x=[complex(cos(2*pi*i/n)-1,sin(2*pi*i/n)) for i,n in zip(p,dims)]
            a,b,c=x
            z=[[0,-c,b],[c,0,-a],[-b,a,0]]
            assert all(abs(sum(v*u for v,u in zip(row,x)))<1e-14 for row in z)
            ell=sum(abs(t)**2 for t in x)
            for i,j in product(range(3),repeat=2):
                val=sum(v*u.conjugate() for v,u in zip(z[i],z[j]))/area
                raw[i][j]+=val
                cov[i][j]+=val/sqrt(ell*(4+ell))
        for i,j in product(range(3),repeat=2):
            assert abs(raw[i][j]-(4 if i==j else -1))<1e-12
            assert abs(cov[i][j].imag)<1e-13
        print('curl covariance',dims, [round(z.real,9) for z in cov[0]])


def time():
    # Exactly rotated two-mode example. The same sign in the observable and
    # column rotation is needed to retain the desired slow component.
    for L in (4,12,24):
        for beta in (1e12,1e15,1e18):
            V=L**3
            k=(V*beta)**(-1/3)
            m=int(L*(log(beta)+1)**2)+1
            c,s=cos(k),sin(k)
            # A fast wave in dressed coordinates plus the weak slow response.
            x,y=(c*k/V-s, s*k/V+c)
            amp=c*x+s*y
            fast=-s*x+c*y
            assert abs(amp*V/k-1)<1e-10
            for n in (2*m,int(1/k),int(10/k)):
                scaled=(V/k)**2*((amp**2)*exp(-n*k)+(fast**2)*exp(-n/L))
                assert abs(scaled-exp(-n*k))<1e-9
            assert abs(x*V/k-1)>L
    print('two-mode normalization and unresolved fast orientation control passed')


def main():
    local()
    curl()
    time()
