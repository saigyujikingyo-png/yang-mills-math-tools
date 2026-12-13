"""Independent rational axis schedule and one-circle input checks, standard library."""
from fractions import Fraction as F

S = 10**20
Q = 10**11


def up(a, b):
    return -((-a)//b)


def negative_exp(x):
    # Return an upper bound using (1+x/2^32)^(-2^32)
    assert x >= 0
    t = x/(1 << 32)
    z = up(S*t.denominator, t.denominator+t.numerator)
    for _ in range(32):
        z = up(z*z, S)
    return F(z, S)


def cost(y, q):
    x = y/q
    assert 1 < q <= 2 and x >= 4
    r = negative_exp(x)
    v = negative_exp(y-x)
    assert 0 <= r < 1 and 0 <= v < 1
    # increasing upper bound for (1+r)log(1+r)/r
    a = 1 + r/2-r*r/6+r**3/3
    return 3*q*(a*(1+r*v)+(1+r)*x*v)/(1-v)


def integrate(m=1000):
    # atanh lower sum for 4 log 8
    y = F(83177661,10**7)
    assert y < 24*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(16))
    B = 1 + F(1,m)
    q = F(169,100)
    nodes = set()
    for i in range(5*m+1):
        z = cost(y,q)
        while q > F(51,50):
            q1 = q - F(1,1000)
            z1 = cost(y,q1)
            if z1 >= z:
                break
            q, z = q1,z1
        assert z < y
        nodes.add(q)
        if i == 5*m:
            rate = (y-z)/B**i
            assert rate > F(779,250)
            return (i+1, len(nodes), q, (10**9*rate).__floor__())
        l = B*y-z/m
        y1 = F((Q*l).__floor__(),Q)
        assert y <= y1 <= l
        y = y1


def thresholds():
    a = F(11,90)
    assert 8*a*a+(1-8*a)**2 == F(3,25)
    assert 3*F(9,8)/8 < F(400,169)-1
    for m,p,r,d,c in [
        (4,a,F(11,640),F(16,125),F(101,1125)),
        (9,F(1,10),F(11,640),F(14,100),F(19,100)),
        (12,F(3,32),F(9,512),F(15,100),F(1,5)),
        (24,F(2,25),F(109,6400),F(16,100),F(1,4)),
    ]:
        assert 4096*(8*r/p-1)**m <= 1
        assert 4096*(8*d/(1-c)-1)**m <= 1
    e = 7*(F(1,50)+F(1,1000))+49*F(1,1000)
    assert e == F(49,250)
    assert 4096*((1+e)/F(4,5)-1)**12 < 1
    assert (1+56*F(1,280))/F(4,5) == F(3,2)
    for c0,m in ((F(1,9),4),(F(1,3),12)):
        assert 4096*(c0/(1-c0))**m == 1
    print("single-circle, quotient, and lift thresholds passed")


if __name__ == "__main__":
    thresholds()
    print("nodes, distinct exponents, last q, floor(1e9 rate)", *integrate())
