"""Independent polynomial identities for the return arc and time reversal."""
from fractions import Fraction as F
from math import comb
import json
from row import coeff, gamma, space, value, conv


def bern(p):
    n = len(p)-1
    return [sum(F(comb(k,j),comb(n,j))*p[j] for j in range(k+1)) for k in range(n+1)]


def check_pair(m,M):
    N, c, w = 2*M-1, coeff(m), space(m)
    b = [0]*(N+1)
    for j,a in enumerate(c):
        b[j] += (-1)**j*a
        b[N-j] += (-1)**j*a
    # Form the actual alternating sum minus both displaced partial sums.
    diff = [F(0)]*N
    for k in range(1,N+1):
        v = (-1)**k - (w[min(k,2*M-k)] if min(k,2*M-k)<=m else 0)
        diff[k-1] -= v
        diff[N-k] -= v
    assert [2*t for t in b] == [t*sum(c) for t in conv(diff,[1,1])]
    den = [0]*(N+1)
    for k in [0,1,N-1,N]:
        den[k] += 1
    if M==3:
        for sign in [1,-1]:
            assert min(bern([u+sign*v for u,v in zip(den,b)])) >= 0
    z = F(m,N)
    B = (1-z)**(N-m)*(1+z)**(N+m)
    assert B <= F(27,16)**m
    for j in range(17):
        s = F(j,16)
        x = 1-s*s
        assert abs(value(b,x))<=gamma(m,M)*sum(c)*value(den,x)
        refl = sum((-1)**k*t*x**(N-k) for k,t in enumerate(c))
        assert 2*(-1)**m*refl == ((1-s)**(N-m)*(1+s)**(N+m)
                             +(1+s)**(N-m)*(1-s)**(N+m))
    return b,den


def test():
    n = 0
    for M in range(2,19):
        for m in range(1,M):
            b,den = check_pair(m,M)
            n += 1
            if (M,m)==(5,4):
                x=F(3,5)
                miss=abs(value(b,x))/value(den,x)
                assert miss == F(647881,397186)>1
    count=0
    for s in range(3,21):
        for i in range(65):
            y=F(i,64)
            bound=F(4*(s-2)**(s-2),s**s)
            assert y**(s-2)*(1-y)**2<=bound
            if y:
                x=1/y
                for R in [[1], [2,-3,1],[3,1,-4,-2]]:
                    q=F(1,5)
                    signed=(1-x/q)*(1-x)**2*value(R,x)**2
                    assert -sum(map(abs,R))**2*bound*x**(2*len(R)-1+s)/q<=signed<=0
                    count+=1
    return dict(pairs=n,kernel_points=17*n,reverse=count,
                ratio_m4_M5=str(miss),six_cell_bernstein=4)


if __name__=='__main__':
    print(json.dumps(test(),indent=2))
