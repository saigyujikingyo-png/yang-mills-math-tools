"""Rational determinant improvements, far two-face layout and triangular pricing controls."""
import json
from math import isqrt
from fractions import Fraction as Q
from rational import matrix, mul, tr, require, sc
from price import eye


def sci(x,places=7):
    assert x>0
    e=0
    while x<1:
        x*=10
        e-=1
    while x>=10:
        x/=10
        e+=1
    a=int(x*10**places)
    return str(a//10**places)+'.'+str(a%10**places).zfill(places)+'e'+str(e)


def root_floor(x):
    # Absolute precision for the finite set below. Always verify the bracket.
    k=10**220
    t=Q(isqrt(int(x*k*k)),k)
    assert 0<t and t*t<=x<(t+Q(1,k))**2
    return t


def exact_bounds():
    A=Q(5,2)
    N=Q(319,4)
    J=2*(N+A*A)
    gamma=Q(1,36)
    rho=Q(1,2870)
    c=gamma**2/(4*A**4)
    C=gamma**4*(1-rho**4)/(2*A**6)
    out=[]
    for n in [1,2,3,4,6,10]:
        K=c*c*rho**(4*n)
        new=root_floor(2*C*rho**(4*n)/J)
        alpha=3*K/4
        assert new>K
        if n==3:
            assert new>Q(67378,10**31)
            assert new>10**26*alpha
        out.append([n,sci(alpha),sci(new),sci(root_floor(new/alpha))])
    return out


def cone():
    # Test the norm-vs-primitive envelope at cone saturation, including b>1.
    n=0
    for j in range(1,100):
        s=Q(j,100)
        u=(1-s)**2/s
        if u>4:
            continue
        for b in range(1,10):
            t=s**b
            assert (2/(1-t)-1)**2<=1+4/(u*b*b)
            for a in (Q(1),Q(3,2),Q(2),Q(5)):
                assert 1/(1-t)<=(2+a+1/a)/4+1/(a*b*b*u)
            n+=1
    return n


def triangle():
    # Deliberately large entries below diagonal. Scaling is used solely to prove rank.
    ntests=0
    for n in range(1,10):
        for delta in (Q(1,3),Q(1,4),Q(1,16)):
            z=[Q(1)]*n
            L=[Q(100+i**2) for i in range(n)]
            for i in range(n-1,0,-1):
                z[i-1]=min(z[i],delta*z[i]/(2*n*L[i]))
            for seed in range(3):
                B=matrix([[(2*delta if j==i else 0)+(-1)**(i+j+seed)*
                           (L[i] if j<i else delta*z[i]/(2*n)) for j in range(n)] for i in range(n)])
                for i in range(n):
                    for j in range(n):
                        assert abs(B[i][j]*z[j]/z[i]-(2*delta if i==j else 0))<=delta/(2*n)
                require(mul(tr(B),B),sc((3*delta*z[0]/2)**2,eye(n)))
                ntests+=1
    return ntests


def far():
    # First distance sufficient for the analytic inequality, not a simulated box size.
    A=Q(5,2)
    beta=Q(5,2)
    gamma=Q(1,36)
    rho=Q(1,2870)
    M=Q(1)
    N=Q(319,4)
    p=beta/(4+6*beta)
    out=[]
    for d in range(4):
        n=d+1
        mu=gamma**4*(1-rho**4)*rho**(4*d)/(2*A**6*beta**2)
        # 2 n M^2 sqrt(N)/(beta sqrt(4l+1)) <= p mu / 6
        needed=144*n*n*M**4*N/(beta**2*p*p*mu**2)
        l=max(1,-((1-needed)//4))
        assert 4*l+1>=needed and (l==1 or 4*l-3<needed)
        gain2=p**2*mu/(36*n*M**2)
        loss2=gain2/(1+(d+1)**2)
        out.append([d,l,sci(gain2),sci(loss2)])
    return out


def test():
    return dict(unit_step_columns=['n','old alpha','new alpha lower','sqrt(new/old) lower'],
                unit_step=exact_bounds(),bounded_cone=cone(),triangle=triangle(),
                far_columns=['d','buffer','space lower','one step lower'],far=far(),
                far_parameters='basic, beta=5/2, h=1, consecutive times from zero',
                production=False)


if __name__=='__main__':
    print(json.dumps(test(),indent=2,sort_keys=True))
