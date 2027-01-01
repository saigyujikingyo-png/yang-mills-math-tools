"""R1-R9: finite algebra and scalar diagnostics. No 4D scaling claim."""
from fractions import Fraction as Q
from itertools import product
from math import exp, factorial, isclose
from random import Random


def rational(x):
    if type(x) not in (int, str, Q):
        raise ValueError("exact input required")
    return Q(x)


def secant_upper(volume, h, last, rows):
    """Rows = (axis, level, upper on full logZ second difference).

    Require all six orientation/layer axes (0..5) and levels 0..last.
    The user must verify simultaneous coverage and the radius used in R6.
    """
    if type(volume) is not int or volume<1 or type(last) is not int or last<0:
        raise ValueError("geometry")
    h = rational(h)
    if h<=0:
        raise ValueError("width")
    seen = set()
    result = Q(0)
    for row in rows:
        if type(row) not in (tuple,list) or len(row)!=3:
            raise ValueError("triples required")
        i,r,y = row
        if type(i) is not int or type(r) is not int or not 0<=i<6 or not 0<=r<=last:
            raise ValueError("bad axis or scale")
        y = rational(y)
        if y<0 or (i,r) in seen:
            raise ValueError("negative or duplicate")
        seen.add((i,r))
        result=max(result, y/(volume*(2**r*h*h)**2))
    if len(seen)!=6*(last+1):
        raise ValueError("missing axis or scale")
    return result


def cycle(B,F,G):
    """Exact test allowing negative entries and signed multipliers."""
    m,n=len(B),len(B[0])
    s=sum(x*x for row in B for x in row)
    p=[[Q(x*x,s) for x in row] for row in B]
    l=list(map(sum,p))
    r=list(map(sum,zip(*p)))
    tau=odd=even=err=dev=Q(0)
    idx=list(product(range(m),range(n)))
    for (i,j),(k,t) in product(idx,repeat=2):
        w=Q(B[i][j]*B[k][j]*B[k][t]*B[i][t],s*s)
        u=p[i][j]*p[k][t]
        a=F[i][k]*G[j][t]
        tau+=w
        odd+=w*a
        even+=u*a
        err+=u*(a-1)**2
        dev+=u*abs(a-1)
    assert 0<tau<=1 and abs(odd-tau)<=dev and abs(even-1)<=dev and dev**2<=err
    def moments(p,A,k):
        return sum(x*y*A[i][j]**k for i,x in enumerate(p) for j,y in enumerate(p))
    assert odd**4<=moments(l,F,2)**2*tau*moments(r,G,4)
    assert even**2<=moments(l,F,2)*moments(r,G,2)
    d=Q(0)
    for j,t in product(range(n),repeat=2):
        def entry(a,b):
            return sum(Q(row[j]*row[t]*row[a]*row[b],s*sum(x*x for x in row))
                       for row in B if any(row))
        e=sum(entry(a,b)**2 for a,b in product(range(n),repeat=2))
        assert e<=r[j]*r[t]
        d+=e
    assert d<=tau


def eigen(k,t):
    a=(t/2)**(k-1)/factorial(k)
    x=y=0.
    for m in range(180):
        x+=a
        y+=(k-1+2*m)*a/t
        a*=t*t/(4*(m+1)*(m+1+k))
    return x,y/x



def signs():
    # Two correlated electric coordinates; last atom is outside the truncation.
    from math import comb, log
    a=(Q(1,15),Q(1,11))
    prior={(1,-2):Q(1,3),(-2,1):Q(1,3),(2,3):Q(1,4),(17,0):Q(1,12)}
    p={g:w for g,w in prior.items() if max(map(abs,g))<=3}
    T=Q(0)
    for g,r in p.items():
        for v,s in p.items():
            T+=r*s*(1+a[0]**2*g[0]*v[0])**8*(1+a[1]**2*g[1]*v[1])**8
    z={}
    total=Q(0)
    entropy=0.
    mean=Q(0)
    for k in product(range(9),repeat=2):
        def weight(g):
            u=p[g]
            for i in range(2):
                u*=(1+a[i]*g[i])**k[i]*(1-a[i]*g[i])**(8-k[i])
            return u
        s=sum(map(weight,p))
        z[k]=s
        u=Q(comb(8,k[0])*comb(8,k[1]),2**16)
        mean+=u*s
        total+=u*s*s
        entropy+=float(u*s*s/T)*log(float(s*s/T))
    assert total==T and mean==sum(p.values())
    assert 2*log(float(mean))+entropy+1.e-12>=log(float(T))
    upper=0.
    for i in range(2):
        for k in product(range(8),range(9)):
            neg=k if i==0 else k[::-1]
            pos=(neg[0]+(i==0),neg[1]+(i==1))
            r,s=z[pos]**2,z[neg]**2
            avg=(r-s)/(r+s)
            coeff=Q(comb(7,k[0])*comb(8,k[1]),2**16)
            upper+=8*float(coeff*(r+s)*avg**2/T)
            # Conditional sign mean by averaging y_e over both latent labels.
            both=Q(0)
            for g,x in p.items():
                for v,t in p.items():
                    y=a[i]*(g[i]+v[i])/(1+a[i]**2*g[i]*v[i])
                    w=2*x*t*(1+a[i]**2*g[i]*v[i])
                    for e in range(2):
                        u,b=a[e]*g[e],a[e]*v[e]
                        w*=((1+u)*(1+b))**neg[e]*((1-u)*(1-b))**(8-pos[e])
                    both+=y*w
            assert both==r-s
    assert entropy<=upper+1.e-12
    print("R8 eight-sign product, entropy and conditional identities PASS")
    for roots in ((8,4,3,1),(1,1,1),(3,0,0),(13,12,11,10)):
        for m,j in ((11,4),(23,12),(6,6)):
            def tr(l):
                return sum(x**l for x in roots)
            assert tr(m)**j<=tr(j)**m
            assert tr(j)*max(roots)**j>=tr(2*j)
    print("R9 short/long pressure ordering and principal-root test PASS")



def tests():
    signs()
    rng=Random(5101)
    for m,n in ((2,3),(3,4),(4,2)):
        for it in range(12):
            def mat(m,n):
                return [[rng.randint(-5,5) for j in range(n)] for i in range(m)]
            cycle(mat(m,n),mat(m,m),mat(n,n))
    print("R5 signed four-cycle and diagonal majorants: 36 rational cases PASS")
    for x,y,c in product(range(5),repeat=3):
        l,w=Q(1,400),Q(1,20)
        assert (w+l*c)*(x+y)+l*(x-c)*(y-c)-l*c*c==w*(x+y)+l*x*y
        z=float(l*(x-c)*(y-c))
        assert 0 <= exp(z)-(1+z) <= z*z+1.e-14
    for k,t in product(range(1,21),(.5,4.,16.,48.)):
        a,f=eigen(k,t)
        assert abs(t*(1-f))<=5*(1+k*k/t)
        eps=1.e-5
        assert isclose((eigen(k,t+eps)[0]-eigen(k,t-eps)[0])/(2*eps*a),f,rel_tol=2.e-7)
        for u in (-.05,.07):
            assert exp(-u*t*f)*a<=eigen(k,t*exp(-u))[0]*(1+1.e-12)
    print("R2, R4, R7 centering, Bessel and Jensen checks PASS")
    # Ordinary Z2 gauge theory in 2D on a torus. Character expansion leaves
    # empty or full plaquette set. x=exp(t) gives a rational partition.
    def Z(weights):
        a=b=Q(1)
        for x in weights:
            a*=(x+1/x)/2
            b*=(x-1/x)/2
        return a+b
    for side in (3,4,5):
        fixed=[Q(3)]*(side*3)
        shift=[Q(2+i) for i in range(side)]
        lhs=Z(fixed+shift)**side
        rhs=Q(1)
        for x in shift:
            rhs*=Z(fixed+[x]*side)
        assert lhs<=rhs
    print("R6 chessboard on 2D Z2 torus, side lengths 3..5 PASS")
    rows=[(i,r,4**r) for i in range(6) for r in range(6)]
    assert secant_upper(64**3,Q(1,64),5,rows)==64
    for bad in (rows[:-1],rows+rows[:1],["000"],[(0,0,-1)]):
        try:
            secant_upper(64**3,Q(1,64),5,bad)
        except ValueError:
            continue
        raise AssertionError("malformed secant rows accepted")
    print("R6 exact secant budget and invalid inputs PASS")


if __name__=="__main__":
    tests()
