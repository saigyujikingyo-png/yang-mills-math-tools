"""SG checks. Exact rational power series, forest incidence and finite constants."""
from fractions import Fraction as Q
from math import factorial
from itertools import product, combinations


def sharp():
    # Degree below 28 in t=kappa^2. Numerators of 1-4Qx,1-4Qz.
    N = 28
    def A(n):
        return [Q(n+1, 2**(n+2*k)*factorial(k)*factorial(n+k+1)) for k in range(N)]
    def mul(a,b):
        return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(N)]
    D = A(0)
    d2 = mul(D,D)
    x = [3*a for a in d2]
    z = mul(d2,d2)
    for n in range(1,N+1):
        a = A(n)
        h = [sum((n+4*i-2*k)*a[i]*D[k-i] for i in range(k+1)) for k in range(N)]
        for i,(u,v) in enumerate(zip(mul(a,a),mul(h,h)), n-1):
            if i >= N:
                break
            x[i] -= 4*(n+2)*u
            z[i] -= Q(4,n)*v
    assert x[:3]==[0,0,Q(1,576)] and min(x[2:])>0
    assert z[:2]==[0,Q(1,8)] and min(z[1:])>0
    assert 100*3**30 < 10**17
    assert Q(10**17,8**N) < Q(25,576)


def alpha(b):
    r = 5*b
    assert (6*b)**2 < 5 and b > 0
    w = b*b*r*r/96
    assert w < 1 and Q('.288676')**2*12>1 and Q('.577351')**2*3>1
    s = Q(1,4)+(1/(1-w)-1)*Q('.288676')
    c = b*r*s/(4+r*r/(6+r*r/8))+w*Q('.577351')/(1-w/2)
    assert c < 1
    return 10*b*(1+b/4)*s/(1-c)


def forest():
    dirs = range(4)
    index = {}
    for d,words in enumerate(["0000 1000 0111 1111","0001 0101 1010 1110",
                              "0100 0110 1001 1011","0010 0011 1100 1101"]):
        for word in words.split():
            index[tuple(map(int,word))] = d

    def step(x,d,m=1):
        return x[:d]+(x[d]+m,)+x[d+1:]
    def fixed(x,d):
        return index[tuple(y%2 for y in x)]==d
    def face(x,a,b):
        return {(y,d) for y,d in [(x,a),(x,b),(step(x,a),b),(step(x,b),a)]
                if not fixed(y,d)}
    def partners(e):
        x,a = e
        return [(face(y,a,b)-{e}) for b in dirs if a!=b for y in (x,step(x,b,-1))]

    for x in product(range(2),repeat=4):
        d = index[x]
        assert fixed(step(x,d,1),d) and fixed(step(x,d,-1),d)
        for a,b in combinations(dirs,2):
            block = face(x,a,b)
            assert len(block)==3
            for e in block:
                p = partners(e)
                assert len(p)==6 and sum(map(len,p))==len(set.union(*p))==12
                assert len(set.union(*p)-block)==10
                assert all(max(abs(u-v) for u,v in zip(i,f))<=2
                           for i,_ in block for f,_ in set.union(*p))


if __name__=="__main__":
    sharp()
    forest()
    print("SG: 2 x 28 exact coefficients plus tail, 96 face classes, 288 block rows.")
    for beta,cap,j in [(".300",".831",2048),(".350",".993",65536),(".352",".999",524288)]:
        b,a = Q(beta),Q(cap)
        assert alpha(b)<a
        t = j//2
        depth = (t-2)//4
        # Cap both early and full exponents. Larger j are treated by
        # the separate analytic limit, not assumed in this comparison.
        assert 36*b*(2*j)**3*a**depth < Q(1,10**6)
        print(f"beta<={beta}, alpha<{cap}, j={j}: B and A_j <1e-6.")
