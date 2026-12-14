"""Offline exact checks. Python 3.10+, no dependencies, no writes."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, isqrt, gcd
from pathlib import Path
import runpy


def numerical():
    # One centered trace, (N79)--(N81). log(3/2)>2/5 from the
    # first term in the positive series for 2atanh(1/5).
    alpha=F(17,16)
    cstar=F(47,64)*(alpha-1/alpha)
    assert cstar>F(1,12)
    assert (4*alpha-1)/3==F(13,12)
    assert 16**2<7**3
    assert F(9,2)/cstar<54
    assert F(27,100)**32 * 2**58<1
    assert (1+F(27,100))**2 > F(3,2)*(1+F(27,100)**2)
    assert 135**13<2*128**13
    assert 54**13*2**1300*5**13 < 2**(1392+13)
    assert 65536*24**3 < 2**30
    assert F(52,2)/cstar<512
    assert 65536*2**3<2**20
    assert 2**60*512*512*4==2**80
    assert 8>2**2  # sqrt(8)/2^30 > 1/2^29 in physical u units
    # K <= X holds already as an inequality on nonnegative heat lists.
    # For the joint-zero trace include every conjugate pair explicitly.
    for k0 in range(1,6):
        for m1 in range(1,5):
            for m2 in range(1,5):
                blocks = [[F(1),F(k0,6)], [F(m1,6),F(m2,6)], [F(m1,6),F(m2,6)]]
                single=sum(y*y for block in blocks for y in block)
                pair=sum(sum(block)**2 for block in blocks)
                pair2=sum(sum(y*y for y in block)**2 for block in blocks)
                assert single<=pair<=pair*pair/pair2
    print("N79-N82 one-shot seed all constants and 80 joint-zero lists passed")
    # (N21), including the strict margins after deleting the top root and both signs.
    u, z, R = F(27, 5000), F(7,125), F(219,100)
    assert (R-1)**4 > 4**4 * (3/(7*R))**3
    assert 2*z*z*(1-z)**2 > u
    assert F(8,100)**2 > u
    assert (1-z)**4 > z * F(108,100)**3
    xl,xr=F(152,10000),F(153,10000)
    assert 4*xl**2+xl < 3*u < 4*xr**2+xr
    g = 14*R*(1+xr)**6*(u-xl**2)/((1-z)**2*(1-u)**3)
    assert g < F(198,1000) < F(2001,10000)
    print("N21 bound",g,round(float(g),10))
    pair=F(267,50000)
    assert pair*(1+2*pair)<u
    print("N39 pair bound",pair*(1+2*pair))
    # Finite difference and tensor-product factors, (N13)--(N19).
    assert F(65,64)**3 < F(8,7)
    L,R = F(2),F(129,64)
    assert max(L+R,L**2+R**2)/(L*R*(R-L)) < 2**8
    assert 3*(1+2+4+8) < 2**6
    ext=sum((2**i)*comb(768,i) for i in range(4))+16*27*comb(768,4)
    assert ext < 2**46
    assert 16*5**8 < 2**23
    assert 2**28 * F(16,15) < 2**29
    assert 9*(2**52+1) < 2**56
    rho=F(1,2**797)
    assert rho*(2**23+2**32)/(1-rho) < F(1,2**760)
    assert (F(1,16)+F(1,64)+F(1,2**789))/(1-F(1,2**732)) < F(1,4)
    print("N16 polynomial prolongation",ext,"< 2^46")
    # General pressure constants. All right sides beyond these checks have
    # strictly positive spare powers of M or of 2^m0.
    for p,nu in [(2,1),(2,8),(3,27),(5,125),(10,1000),(17,17**3)]:
        j=(16*p-1).bit_length()
        V=2**20
        A=2**(24+4*j)*(1+nu)
        M=2**(100+4*j)*(1+nu)
        W=V*A
        L=16*(1+nu)
        assert 16*p<=2**j
        assert M>64*2*p*L and M>10000*(L+1)
        assert 31**3+31**2+31+1<V
        assert M>5*V*W and M//(4*V)>1000+24+4*j
        assert A > L+2*nu+4*(32*16**3)*16**j*L
    print("N8-N12 constants grid passed")


def twists():
    n=0
    # Powers of two, odd cyclic groups and several non-divisible failures.
    for k in range(2,12):
        for q in range(2,34):
            for r in range(1,q):
                if gcd(q,r)>1:continue
                ri=pow(r,-1,q)
                assert ri*(-r) - q*((1-r*ri)//q) == -1
                same = (q%k==0)
                if same:
                    assert len(set((ri*b)%k for b in range(k)))==k
                assert all((q*b)%k==0 for b in range(k)) == same
                n+=1
    print("N4 finite cycle tests",n)


def arctan_bounds(d):
    m=18
    s=sum(F((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(m))
    return s,s+F(1,(2*m+1)*d**(2*m+1))


def pi_bounds():
    a,b=arctan_bounds(5)
    c,d=arctan_bounds(239)
    assert 16*a-4*d>F(333,106) and 16*b-4*c<F(355,113)
    return F(333,106),F(355,113)


def expneg(x):
    # Strict enclosure of exp(-x), including a rational geometric tail.
    assert 0<x<4
    n=28
    D=10**14
    f=sum(x**j/factorial(j) for j in range(n))
    g=f+x**n/factorial(n)/(1-x/(n+1))
    return F(D//g,D),F(D//f+1,D)


def bounds(xl,xu):
    yl=expneg(xu)[0]
    yu=expneg(xl)[1]
    al=(1-yu**2)/(1+yu**2)
    au=(1-yl**2)/(1+yl**2)
    v=(1+yu)/(1-yu)
    vu=F(18,7)*v*v-F(68,21)*v*al+F(8,7)*al**2
    return al,au,vu


def photons():
    P,Q=pi_bounds()
    ks=[(1,k) for k in range(-5,6)]+[(0,k) for k in range(4,8)]
    extended={(r*j,r*k) for j,k in ks for r in (1,-1,2,-2)}
    assert len(extended)==4*len(ks)
    costs=[]
    for j,k in ks:
        n=16*j*j+k*k
        d=10**9
        root=isqrt(n*d*d)
        xl,xu=P*F(root,16*d),Q*F(root+1,16*d)
        _,au,v=bounds(xl,xu)
        al,_,w=bounds(2*xl,2*xu)
        assert al>au
        score=(al-au)**2/(v+w)
        assert score>F(1,500)
        costs.append(float(score))
    assert 1-(1-F(3,406))**2 > F(1,100)
    assert F(3,406)>F(1,200)
    print("N36 15 independent pairs, minimum",round(min(costs),8),"sum",round(sum(costs),8))
    # Second moment of F_k, with chi-square shape 6 and scale 1/6.
    a2,a3,a4=F(7,6),F(7*8,36),F(7*8*9,216)
    b1,b2=F(6,5),F(36,5*4)
    h=F(5,7)
    assert h*a2*b1==1
    assert 4*a2 - 8*h*a3*b1+4*h*h*a4*b2 ==F(18,7)
    assert 4*h*a3*b1-4*h*h*a4*b2==-F(68,21)
    assert h*h*a4*b2-1==F(8,7)
    a,b=F(45,100),F(46,100)
    assert expneg(Q/4)[0] > a and expneg(P/4)[1] < b
    assert 36*a*a*(1-b)**2/(1+36*b**4)>F(8,10)
    assert 3*(a-F(1,2**24))**2>F(3,5)
    print("three photons with joint projection U > 4/5 and J > 3/5")


def matmul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def trace(a):
    return sum(r[i] for i,r in enumerate(a))


def polynomial_product(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c


def spin():
    # A transverse spin factor of the four-dimensional Z/2 Wilson example.
    configs=list(product((-1,1),repeat=4))
    z=[configs.index(tuple(-i for i in x)) for x in configs]
    g=[configs.index(x[1:]+x[:1]) for x in configs]
    k=[sum(a!=b for a,b in zip(x,x[1:]+x[:1])) for x in configs]
    T=[[2**(8-k[i]-k[j]+2*sum(a==b for a,b in zip(x,y))) for j,y in enumerate(configs)]
       for i,x in enumerate(configs)]
    # S=2 Pi T, powers have a scalar common at each total time.
    S=[[r[j]+r[z[j]] for j in range(len(z))] for r in T]
    A=matmul(S,S)
    B=matmul(A,A)
    C=matmul(B,B)
    assert sum(x*x for row in A for x in row)==trace(B)
    assert sum(A[i][j]*A[i][g[j]] for i in range(16) for j in range(16))==sum(B[i][g[i]] for i in range(16))
    assert sum(A[i][j]*B[i][j] for i in range(16) for j in range(16))==trace(matmul(A,B))
    assert trace(B)**2>=trace(C)
    # Direct swap and inversion on Z/4. For fixed g the trace is a sum
    # of 16^2 products, with no use of the algebraic trace identity.
    def move(x,r,rev=1):
        return tuple(x[(rev*i+r)%4] for i in range(4))
    for t in range(4):
        target=sum(B[i][configs.index(move(x,t))] for i,x in enumerate(configs))
        for r in range(4):
            p=[configs.index(move(x,r+t,-1)) for x in configs]
            q=[configs.index(move(x,r,-1)) for x in configs]
            assert sum(A[p[i]][j]*A[q[j]][i] for i in range(16) for j in range(16))==target
    print("N40 swap and inversion 16/16 exact")
    pol=[]
    for shift in (list(range(16)),g):
        pol.append([sum(B[i][shift[i]] for i in range(16) if k[i]==j) for j in range(0,5,2)])
    p,q=pol
    assert p[0]==q[0] and sum(q)<sum(p)
    # b(s)=log p(z)-log q(z), z=exp(-2s). Exact response numerator.
    def energy(p):
        return [2*i*v for i,v in enumerate(p)]
    def euler(p):
        return [i*v for i,v in enumerate(p)]
    def sub(p,q):
        return [x-y for x,y in zip(p,q)]
    assert sub(polynomial_product(energy(p),q),polynomial_product(energy(q),p)) == [
        2*x for x in sub(polynomial_product(euler(p),q),polynomial_product(euler(q),p))]
    print("N32-N34 exact spin shift",F(sum(q),sum(p)),"strong endpoint",F(q[0],p[0]))


if __name__=="__main__":
    runpy.run_path(str(Path(__file__).with_name("certificate.py")))["verify"]()
    twists()
    numerical()
    photons()
    spin()
    runpy.run_path(str(Path(__file__).with_name("window_check.py")))["verify"]()
