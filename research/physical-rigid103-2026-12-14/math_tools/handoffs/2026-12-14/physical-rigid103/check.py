"""Round 103. Exact scalar, symmetry and graph checks plus labelled diagnostics."""
from fractions import Fraction as Q
from itertools import product
from math import exp, log, cos, pi, sqrt, asinh, comb
from collections import Counter
from random import Random

RNG = Random(54103)


def sq(x):
    return x*x


def V(x):
    return 2*x-x*x


def check_motion():
    # Exact rational constants in ROWS (3) and the equatorial bound at (4).
    t = Q(12, 25)
    assert (1+t)/2 == Q(37, 50) < sq(Q(31,36))
    assert t*(1-Q(31,36)) == Q(1,15)
    m = 0
    for i in range(1,129):
        r = Q(i,128)
        for j in range(129):
            a = Q(j,128)
            # Monotonicity of (s²-s)/(s²-1+r²), s=1+a.
            s=1+a
            assert sq(s)-(2*s-1)*(1-r*r) >= 0
            # Pure phase and two-amplitude Cauchy inequality.
            A = 1+sq(a)
            assert (1-r)*(1+a*a-2*r*a) >= 0 and A >= 2*a
            m += 1
    print("Rows, phase polynomial comparisons",m)
    # Unitary Fejer/Poisson-normalized cycle, positive convolution kernel.
    # The squared phase estimate uses |sin(k x)| <= k |sin x|.
    n=0
    for den in range(2,65):
        for i in range(den):
            z = complex((1-i*i)/(1+i*i),2*i/(1+i*i))
            a,b=i+1,den+1
            for k in range(1,12):
                lhs = abs(a-b*z**k)**2
                rhs = k*k*abs(a-b*z)**2-(k*k-1)*(a-b)**2
                assert lhs <= rhs+2e-8
                n+=1
    print("Power (2) floating diagnostics",n)


def check_short():
    def P(x):
        return sq(x*(1-x))
    t=Q(169,500)
    assert 2*P(t)>Q(1,10) and P(Q(63,50))>Q(1,10)
    assert t*Q(63,50)**3<1
    rect=[]
    for i,j in product(range(7),repeat=2):
        a,b = 1+Q(13*i,350),1+Q(13*(i+1),350)
        u,v = 1-t+t*j/7,1-t+t*(j+1)/7
        low = u**4/b**3
        if low <= t:
            rect.append(P(a)+2*P(v)+2*P(low))
            assert P(a)+2*P(v)+2*P(low)>Q(119,1000)
    h=Q(1,5)/sq(1-t)
    assert h==Q(50_000,109561)<Q(229,500)
    c=V(Q(19,25))-V(Q(19,25)**16)
    assert c>Q(917,1000)
    def g(u):
        return u*(u/4)**31
    H=Q(229,500)
    assert 2*H+g(H)/(1-g(H))<c
    assert 2*Q(1,2**197)/sq(1-t)<Q(1,2**194)
    print("Short circle (25)-(28), 49 rational boxes, active, minimum",
          len(rect), min(rect), "movement <=",h)
    assert V(Q(19,25))>V(Q(19,25)**16)
    n=0
    for _ in range(180):
        w = [Q(1)]*RNG.randrange(1,8)+[Q(RNG.randrange(1,32),32)
                                         for _j in range(RNG.randrange(1,21))]
        k=lambda a: sum(x**a for x in w)
        X,Q0=k(2)**2/k(4), k(3)**2/(k(2)*k(4))
        a=k(3)/k(4)
        x=[a*y for y in w]
        assert Q0*X==sum(map(sq,x)) and Q0*X*(1-Q0)==sum(P(i) for i in x)
        b = k(32)/k(64)
        assert sum(V(b*y**32) for y in w)==k(32)**2/k(64)
        for dilution in [Q(1,2),Q(1),Q(3,2),Q(2),Q(3)]:
            assert sum(V(dilution*y*y) for y in w)<=X
            n+=1
    # Purity first-crossing, avoid floating 16th roots on the two pieces.
    l=Q(19,25)
    u=l**16
    for j in range(2049):
        z=Q(j,1000); y=z**16
        assert V(z)-V(y) >= (c*V(y)/V(u) if y<u else c*(1-V(y))/(1-V(u)))
    print("Thermal trace identities and threshold V",n,2049,"c",float(c))


def check_shape():
    # Half-shift change of basis (T, X/2), (0,X) ->
    # (X/2,T), (0,2T).  Durations are the first coordinates.
    axes=[((2,64,8,16),(32,4,8,16)),((32,32,4,8),(16,64,4,8))]
    for (t,x,y,z),out in axes:
        assert out==(x//2,2*t,y,z)
    assert sorted(axes[0][1])==sorted((16,4,8,32))
    assert sorted(axes[1][1])==sorted((4,8,16,64))
    assert Q(15,11)*Q(11,15)==1
    assert Q(17,4)<Q(102514,23955)
    # The argument in SMALL uses Abelian orthogonality of integer labels.
    # A finite cyclic group can violate (25) if substituted for this input.
    c=Q(99,100)
    K=lambda j: 1+c**j
    X=K(2)**2/K(4)
    U=X*(1-K(3)**2/(K(2)*K(4)))
    H=X*2*c*c/K(2)
    assert U<Q(1,1000) and H>1
    print("Seam geometry 2, alias control U,H",float(U),float(H))


def check_bounds():
    m=0
    for n in range(2,81):
        for p in range(120):
            def tr(q):
                return q*(comb(2*p,p)+2*sum(comb(2*p,p+i*q)
                                             for i in range(1,p//q+1)))
            B=tr(n+1)+tr(n-1)-2*tr(n)
            assert B==0 if p<n-1 else B>=2*(n-1)
            if p==n-1:
                assert B==2*(n-1)
            def b(j):
                return j*comb(2*p,p+j)
            j=n
            if j<=p:
                assert (b(j+1)+b(j-1)-2*b(j))*((p+1)**2-j*j)==(
                    2*j*(2*j*j-3*p-2)*comb(2*p,p+j))
            if n>=3: assert 4*n*n-7>=(n+1)**2
            m+=1
    print("Lazy circle trace and second-difference checks",m)
    # Verify all integer transitions of 2p steps with a Markov recurrence.
    for p in range(9):
        cnt=Counter()
        for w in product([-1,1], repeat=2*p):
            x=a=b=0
            for i in w:
                x+=i
                a,b=min(x,a),max(x,b)
            if not x:
                cnt[b-a]+=1
        for n in range(2,p+3):
            assert cnt[n-1]==tr(n+1)+tr(n-1)-2*tr(n)
    def logring(t,x):
        r=2*asinh(sqrt(x)/2)
        return log(1-exp(-t*r))
    tests=0
    for t,l in product(range(1,10),range(3,20)):
        # Ring of length l with a sign across one seam. No zero-mode limit.
        def h(x):
            return logring(Q(33,2)*t,x)-(logring(t,x)+logring(32*t,x))/2
        def price(theta):
            return sum(h(Q(3,17)+2-2*cos(2*pi*(k+theta)/l)) for k in range(l))
        assert price(0)+1e-12>=price(.5)
        for x in (Q(1,11), Q(1,3), Q(4), Q(12)):
            for p in (2*t,64*t,33*t):
                logdet=sum(log(x+2-2*cos(2*pi*k/p)) for k in range(p))
                expected=p*2*asinh(sqrt(x)/2)+2*logring(p,x)
                assert abs(logdet-expected)<1e-9
                tests+=1
    print("Ring determinant diagnostics, floating",tests)


def check_lifshitz():
    for d in range(1,32):
        for gamma in [Q(0), Q(1,8),Q(2,7),Q(49,100)]:
            A=2*pi**4*d/3*float(1-2*gamma)
            z=sqrt(3*A)
            c=(4*pi/3)*(2*d*float(1-2*gamma))**.25
            assert abs(A*z**(-1.5)+sqrt(z)-c)<1e-10
            for r in [Q(3,4),Q(99,100),Q(1),Q(11,10)]:
                assert (r-1)**2*(3*r*r+2*r+1)==3*r**4-4*r**3+1
    # Exact oriented lattice-ball counts and coordinate paths to the root.
    for r in range(1,20):
        cells=set(x for x in product(range(-r,r+1),repeat=3)
                     if sum(map(sq,x))<=r*r)
        links=tree=0
        for x in cells:
            if any(x):
                k=next(i for i in range(3) if x[i])
                y=list(x)
                y[k]+=(-1 if y[k]>0 else 1)
                assert tuple(y) in cells
                tree+=1
            for i in range(3):
                y=list(x);y[i]+=1
                if tuple(y) in cells:
                    links+=1
        assert tree==len(cells)-1 and 3*len(cells)-links<=3*(2*r+1)**2
        assert links-tree==2*len(cells)+1-(3*len(cells)-links)
    print("Dirichlet ball counts and Laplace stationary points",19,124)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check_motion()
    check_short()
    check_shape()
    check_bounds()
    check_lifshitz()
    print("Main checks passed. These do not establish the physical low-temperature input.")
