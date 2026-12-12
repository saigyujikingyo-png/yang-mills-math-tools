"""Offline rational checks for Wilson electric kernels in three space axes.
Only Python's standard library is used. Floating point provides proposals
for the growth part. All acceptance conditions use integer comparisons.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, log1p, isqrt

DEN = 2**64
V = 64
B = Q(63, 100)
U = Q(29, 25)
SHIFT = Q(5, 4)


def upper(x, den=DEN):
    return Q(-(-x*den//1), den)


def sqrt_upper(x, den=10**11):
    return Q(isqrt(x*den**2//1)+1, den)


def series(x, kind="C", n=14):
    """Positive series with a geometric tail, including C' and exp."""
    def ratio(j):
        if kind == "exp":
            return x / j
        return x / (4*j*(j+(2 if kind == "D" else 1)))
    assert x >= 0
    term = acc = Q(1, 8 if kind == "D" else 1)
    for j in range(1, n+1):
        term *= ratio(j)
        acc += term
    r = ratio(n+1)
    assert r < 1
    return acc, acc + term*r/(1-r)


def edges():
    for i in range(V):
        for k, d in enumerate((1,4,16)):
            seam = (i//d)%4 == 3
            j = i + (-3*d if seam else d)
            yield i, j, k, seam


def geometry():
    """Verify the actual 4^3 toroidal adjacency and seam conventions."""
    step = {(i,d):j for i,j,d,_ in edges()}
    seam = {(i,d):s for i,j,d,s in edges()}
    partners = {e:set() for e in step}
    faces = set()
    for i in range(V):
        near = set()
        for d in range(3):
            j = step[i,d]
            near.add(j)
            near.add(step[step[j,d],d])
        assert len(near)==6
        for d,f in combinations(range(3),2):
            square = frozenset(((i,d),(i,f),(step[i,d],f),(step[i,f],d)))
            faces.add(square)
            for axis in range(3):
                assert sum(seam[e] for e in square if e[1]==axis)%2==0
            for e in square:
                partners[e].update(square-{e})
    assert len(faces)==len(step)==192
    for e,peers in partners.items():
        assert all(sum(f[1]==axis for f in peers)==4 for axis in range(3))
        opposites = {f for f in peers if f[1]==e[1]}
        assert all(not partners[f] & opposites for f in opposites)
    print("geometry",len(faces),"faces,",len(step),"links")


def signed_upper(b, tilt, mask):
    """Signed O(4) integral with rational tangent and paid rounding."""
    couplings = (b*tilt, b, b)
    J = [[0]*V for _ in range(V)]
    logerr = Q(0)
    for i,j,k,seam in edges():
        value = couplings[k]*(-1 if seam and mask & (1<<k) else 1)
        J[i][j] = J[j][i] = round(value*DEN)
        logerr += abs(value-Q(J[i][j], DEN))
    factor = Q(1)
    active = set(range(V))
    while len(active)>1:
        vsq, i = min((sum(J[i][j]**2 for j in active), i) for i in active)
        active.remove(i)
        if vsq == 0:
            continue
        js = sorted(j for j in active if J[i][j])
        v = Q(vsq, DEN**2)
        y = upper(SHIFT*v)
        cl, cu = series(y)
        dl, du = series(y, "D")
        a = 2*dl/cu
        coef = upper(2*du/cl)
        # The slope is multiplied by a nonpositive term in the exponent.
        offset = (y-v)*a/2
        offset_lower = Q(int(offset*DEN), DEN)
        factor = upper(factor*cu/series(offset_lower,"exp")[0])
        err = (coef-a)*sum(abs(J[i][j]) for j in js)**2/(2*DEN**2)
        logerr += upper(err)
        for h,j in enumerate(js):
            for k in js[:h]:
                num = coef.numerator*J[i][j]*J[i][k]
                den = coef.denominator*DEN
                val = (2*num+den)//(2*den)
                J[j][k] = J[k][j] = J[j][k]+val
        logerr += Q(comb(len(js),2),2*DEN)
    assert logerr < Q(1,10**10)
    for x in couplings:
        factor = upper(factor / series(x*x)[0]**V)
    return upper(factor/(1-logerr))-1


def signed_lower(b, tilt):
    # Checkerboard, Jensen, log C(x) >= x/8 - x^2/384
    a = (b*tilt,b,b)*2
    m1 = sum(x*x for x in a)
    m2 = m1**2+(m1**2-sum(x**4 for x in a))/2
    per = series(m1/8-m2/384, "exp")[0]
    for x in a:
        per /= series(x*x)[1]
    return 1-(Q(int(per*DEN),DEN))**32


def rms(b, tilt):
    ub = [signed_upper(b,tilt,h) for h in range(8)]
    if tilt == 1:
        ub = [min(ub[j] for j in range(8) if j.bit_count()==h.bit_count())
              for h in range(8)]
    else:
        ub = [min(ub[j] for j in range(8) if j.bit_count()==h.bit_count()
                  and j%2 == h%2) for h in range(8)]
    lo = signed_lower(b, tilt)
    squared = sum(max(z,lo)**2 for z in ub)/8
    print("tilt",tilt,"signed + caps",*[round(float(z),7) for z in ub],
          "negative cap", round(float(lo),7))
    return sqrt_upper(squared)


def angular(b):
    # Fundamental contractible plaquettes contribute to the zero-winding sector.
    d = 2*b*series(b*b,"D")[0]/series(b*b)[1]
    return 192*4*d**4


def mean2(y):
    return y*(48+y)**2/(192+12*y)**2


def magnetic(b):
    a = Q(0)
    for _ in range(16):
        a = upper(b*b*(4+12*mean2(a)))
    a = upper(a+Q(1,1000000),10**6)
    assert 0<a<3 and b*b*(4+12*mean2(a)) < a and 12*b*b<16
    assert 8+(4*b)**2/10<9
    return a, upper(mean2(a)), upper(Q(1,4)+3*a/(4*(24+Q(13,9)*a)))


def exceptional(b):
    c = series(b*b)[0]
    v = upper(series(4*b*b)[1]-4*b*b*series(b*b,"D")[0]+b*b/4-c*c)
    eta = b*b/(2*(1-b/3))
    def poly(x):
        return sum(comb(6,j)*x**(j-2) for j in range(2,7))
    t = v*v*poly(v)*poly(v*poly(eta))/4
    eps = Q(26,10000)
    assert (1+t)**16 < (1+eps)**3
    return eps


def all_compact():
    """The input dim bounds all nontrivial irrep dimensions from below."""
    def poly(x):
        return sum(comb(6,j)*x**(j-2) for j in range(2,7))
    eps = Q("0.1624")
    assert (1+eps**2)**-2 > Q("0.94924896")
    for dim, cap in enumerate((99,233,368,488,590,678,754,821,880,
                               934,982,1026), 1):
        b = Q(cap,1000)
        e = series(b,"exp")[1]
        eta = upper(e-1)
        v = upper(min(((e-1/e)/2)**2, (eta/dim)**2))
        cost = v*v*poly(v)*poly(v*poly(eta))/(dim**2)
        assert (1+cost)**16 < (1+eps)**3
        print("d >=",dim,"b <=",b,"one-step tail <",eps)


def negative_cycle():
    """A Wilson O(4) four-cycle with one minus sign has Z<1."""
    lo = angular(B)/192
    t = (B/4)**4
    hi = 9*t*t/(1-2*t)
    assert lo-hi>Q(2,1000)
    print("four-cycle twisted deficit >",Q(2,1000))


def estimate(b=B,u=U):
    r = rms(b,Q(1))
    ru = rms(b,u)
    c = series(b*b)[1]
    factor = upper((1+(u-1)*(1-1/c))**V)
    assert (1+u)*(8+b*b)<24
    j = 1//(u-1)+1
    assert (j+1)<=j*u and j>=(j-1)*u
    k = j/u**j
    w = angular(b)
    assert 0<w<r
    collision = upper(k*factor*ru*sqrt_upper(3*r*r-2*w*w)/V)
    a,o,q = magnetic(b)
    hsq = (o*o+(q*o-o*o)/16)*r*r+(q*q-o*o)*collision
    eps = exceptional(b)
    hs = sqrt_upper(hsq)+eps
    purity = 1/(1+hs*hs)**2
    for label,val in (("R",r),("R_tilt",ru),("tilt factor",factor),("k",k),
                      ("w0 floor",w),("I",collision),("A",a),("o",o),("q",q),
                      ("HS",hs),("p",purity)):
        print(label, round(float(val),11))
    return hs,purity



def warm(L):
    return (25*L+22)//44


def next_axis(L,m,q):
    """The binary64 bisection only proposes an endpoint."""
    def rhs(s,z):
        return m*log1p(z**s)-s*log1p(z**m)
    target = rhs(L+1,float(q))
    left, right = 0.,1.
    for _ in range(48):
        mid = (left+right)*.5
        if rhs(L,mid)>target:
            left=mid
        else:
            right=mid
    den = 10**9
    x = Q(int(right*den)+2,den)
    assert q < x < 1
    # F_{L/m}(x^m)^m <= F_{(L+1)/m}(q^m)^m. Clear all denominators.
    a,b = x.numerator,x.denominator
    c,d = q.numerator,q.denominator
    assert ((a**L+b**L)**m*(c**m+d**m)**(L+1)
            < (c**(L+1)+d**(L+1))**m*(a**m+b**m)**L)
    return x


def growth(p):
    q = Q(164,1000)
    assert p>Q("0.94924")>(1+q**4)/(1+q**2)**2
    N = 64
    for L in range(4,N):
        m=warm(L)
        assert m<=warm(L+1)<=L
        for _ in range(3):
            q=next_axis(L,m,q)
    print("q_64",q)
    assert q<Q("0.788")
    y=Q("0.2375")*64
    assert q*series(y/64,"exp")[1]<1
    assert (Q(25,44)-Q(1,2*N))>Q(5,9)
    assert (Q(25,44)+Q(1,2*N))<Q(10,17)
    assert y*Q(5,9)-3*Q(10,9)/N>7
    assert series(Q(7),"exp",36)[0]>1000
    assert series(Q(49,10),"exp",28)[0]>125
    # Simultaneous bound on k_s for s>=1.7 and x>=7
    k=(1+Q(1,1000))*(1+Q(1,1000)+Q(7,125))/(1-Q(1,125))
    assert k<Q(10,9)
    c=3*Q(9,5)*Q(10,9)
    assert c==6 and (y-c*(1+Q(1,N)))/N>Q(14,100)
    print("axis comparisons",3*(N-4),"tail lattice gap >",Q(14,100))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    geometry()
    all_compact()
    negative_cycle()
    hs,p = estimate()
    assert hs<Q("0.16244") and p>Q("0.94924896")
    growth(p)
