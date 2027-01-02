"""Rational checks for TH, plus a finite geometry and Fourier audit."""
from fractions import Fraction as Q


def exp_bounds(x):
    assert 0 <= x <= 12
    s = t = Q(1)
    for k in range(1, 81):
        t *= x / k
        s += t
    r = x / 81
    return s, s + t*r/(1-r)


def sphere_bounds(x):
    """D0 and D0' bounds for one value."""
    assert 0 < x <= 16
    s = t = Q(1)
    ds = Q(0)
    for k in range(1, 71):
        t *= x*x/(4*k*(k+1))
        s += t
        ds += 2*k*t/x
    r = x*x/(4*70*72)
    return s, s+t*r/(1-r), ds, ds+(2*70*t/x)*r/(1-r)


def haar_series(x):
    assert 0 <= x < 1
    return (1+x)/(1-x)**3-1


def constants():
    a, step, c = Q(9,4), Q(1,8), Q(17,50)
    assert sphere_bounds(a)[0] > exp_bounds(a/4)[1]
    n = 0
    while a < 32:
        b = a+step
        z = b/(b+Q(3,2))
        assert 1+haar_series(z**4) < exp_bounds(c*a)[0]
        a, n = b, n+1
    assert a == 32 and n == 238
    assert 2*(1+2*a/3)**3 < exp_bounds(c*a)[0]
    assert 2/(1+2*a/3) < c
    assert Q(2,3)*Q(7,8)/4-c/4 > Q(3,50)
    for x in (Q(1,20),Q(1),Q(9,4),Q("2.299188")*6,Q(16)):
        lo,hi,dlo,dhi = sphere_bounds(x)
        assert 0 < dlo/hi <= dhi/lo < x/(x+Q(3,2))
        z = x/(x+Q(3,2))
        assert sum(d*d*z**(d-1) for d in range(2,40)) < haar_series(z)
    return n


def examples():
    beta = Q("2.299188")
    rho = 4*beta/(1+4*beta)
    cost = 6*8**3*Q(9,4)*(Q(3,50)-rho**(4*(8-1)))
    assert cost > Q(3062,100)
    s = haar_series(rho**(2*(64-2)))
    k = 36*s
    assert 0 < k < 1
    eps = 8**3*k**4/(1-k)
    assert eps < Q(13,10**12)
    assert Q(99,100)*exp_bounds(Q(2,1000))[1] < 1
    return cost, eps


def geometry(J,r):
    """Check all incident 4D faces of selected positive links on both slices."""
    L = 2*J
    lengths = (r*L,)*3+(r*J,)
    def move(x,d,step):
        return x[:d]+((x[d]+step)%lengths[d],)+x[d+1:]

    def check(links):
        faces = set()
        for x,d in links:
            for e in range(4):
                if d == e:
                    continue
                for origin in (x,move(x,e,-1)):
                    face = (origin,min(d,e),max(d,e))
                    assert face not in faces
                    faces.add(face)
        assert len(faces) == 6*len(links)

    links = []
    for i in range(L):
        for j in range(L):
            for k in range(L):
                for t in (0,r*J//2):
                    x = (r*i,r*j,r*k,t)
                    for d in range(3):
                        links.extend((move(x,d,s),d) for s in range(1,r-1))
    assert len(links) == 6*L**3*(r-2)
    check(links)
    # A coarse loop crossing two periodic cuts. Omit the final link of each side.
    start = ((L-1)*r,(L-1)*r,0,0)
    x = start
    loop = []
    for d,step in ((0,1),(1,1),(0,-1),(1,-1)):
        for i in range(r):
            y = move(x,d,step)
            if i < r-1:
                loop.append((x if step > 0 else y,d))
            x = y
    assert x == start and len(loop) == 4*(r-1)
    check(loop)
    return len(links)


if __name__ == "__main__":
    count = constants()
    cost, eps = examples()
    checked = sum(geometry(4,r) for r in (3,4,5,8))
    print(f"TH: {count} beta intervals, {checked} selected links, 4 crossing loops.")
    print(f"beta=2.299188: r=8 KL lower >{int(100*cost)/100:.2f}, r=64 information upper <1.3e-11.")
