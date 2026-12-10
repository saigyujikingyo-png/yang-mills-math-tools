"""Continuous SU(2) on adjacent squares and on a two-loop torus, all Gauss states."""
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, lcm

H = 6
N = 32
B = F(2299188,10**6)
S = 10**50

def ceil(q):
    return -(-q.numerator // q.denominator)

def floor(q):
    return q.numerator // q.denominator

def bessel(n):
    # I_{n+1}(B), positive series with a geometric bound on omitted terms.
    s = t = (B/2)**(n+1) / factorial(n+1)
    for j in range(1,21):
        t *= (B/2)**2 / (j*(n+j+1))
        s += t
    q = (B/2)**2 / (21*(n+22))
    return s, s+t*q/(1-q)

def kinetic():
    I0,J0 = bessel(0)
    c = [(F(1),F(1))]
    for i in range(1,2*H+1):
        I,J = bessel(i)
        c.append((F(floor(S*I/J0),S), F(ceil(S*J/I0),S)))
    u = [r for _,r in c]
    assert B/4 < 1 and max(u) == 1
    # a >= H+1; for b >= H+1 use c_b <= c_{H+1}, c_c <= 1.
    tail = 100*u[H+1]**3*max(u[b]**3*u[H+1-b] for b in range(H+2))
    return c,tail

@cache
def sphere(d):
    if d%2:
        return F(0)
    return F(comb(d,d//2), (1+d//2)*2**d)

@cache
def radial(d,w):
    if not w:
        return sphere(d)
    return sum(B**j/factorial(j)*sphere(d+j) for j in range(N+1))

@cache
def aux(d,t,w):
    return sum((-1)**k*comb(t,k)*radial(d+2*k,w) for k in range(t+1))

@cache
def moment(i,j,n,w):
    return sum(F(comb(n,2*t),2*t+1)*aux(i+n-2*t,t,w)*aux(j+n-2*t,t,w)
               for t in range(n//2+1))

def gram(basis,w,get):
    return [[get(i+p,j+q,n+r,w) for p,q,r in basis] for i,j,n in basis]

def orthogonal(basis,get=moment):
    R = gram(basis,False,get)
    rows,dual,norms = [],[],[]
    for i in range(len(R)):
        v = {i:F(1)}
        for row,d,h in zip(rows,dual,norms):
            if d[i]:
                a = d[i]/h
                for j,t in row.items():
                    v[j] = v.get(j,0)-a*t
        scale = lcm(*(a.denominator for a in v.values()))
        v = {j:int(a*scale) for j,a in v.items() if a}
        d = [sum(t*r[j] for j,t in v.items()) for r in R]
        assert all(x==0 for x in d[:i])
        h = d[i]*v[i]
        assert h>0
        rows.append(v)
        dual.append(d)
        norms.append(h)
    return rows,norms

def form(basis,rows,get=moment):
    R = gram(basis,True,get)
    den = lcm(*(x.denominator for r in R for x in r))
    R = [[int(x*den) for x in r] for r in R]
    D = [[sum(t*r[j] for j,t in v.items()) for r in R] for v in rows]
    return [[F(sum(t*d[j] for j,t in v.items()),den) for v in rows] for d in D]

def matrices():
    basis = sorted(((a-n,b-n,n) for a in range(H+1) for b in range(H+1)
                    for n in range(min(a,b)+1)),key=lambda t:(sum(t),t))
    assert len(basis)==sum(k*k for k in range(1,H+2))
    rows,norms = orthogonal(basis)
    W = form(basis,rows)
    c,tail = kinetic()
    labels = [(i+n,j+n,i+j) for i,j,n in basis]
    D = [tuple(h/(c[a][q]**3*c[b][q]**3*c[f][q]) for q in (1,0))
         for h,(a,b,f) in zip(norms,labels)]
    return W,D,tail

def inertia(W,D,t):
    # Store intervals [l/S,h/S] in the lower triangle.
    L = []
    for i,r in enumerate(W):
        row = [(floor(S*x),ceil(S*x)) for x in r[:i]]
        row.append((floor(S*(r[i]-t*D[i][1])),ceil(S*(r[i]-t*D[i][0]))))
        L.append(row)
    count = 0
    for k in range(len(L)):
        a,b = L[k][k]
        assert a>0 or b<0, (k,a,b)
        count += a>0
        for i in range(k+1,len(L)):
            x,y = L[i][k]
            for j in range(k+1,i+1):
                u,v = L[j][k]
                p = (x*u,x*v,y*u,y*v)
                l,h = min(p),max(p)
                if b<0:
                    l,h = -h,-l
                    c,d = -b,-a
                else:
                    c,d = a,b
                lo,hi = L[i][j]
                L[i][j] = (lo + (-h)//(c if h>=0 else d),
                           hi - l//(c if l<=0 else d))
    return count

def exponential(b,n):
    p = sum(b**j/factorial(j) for j in range(n+1))
    assert b < n+2
    return p, b**(n+1)/factorial(n+1)/(1-b/(n+2))

E, err = exponential(B,N)
R = 36
J = 11

@cache
def tor_moment(i,j,k,w):
    if i%2 or j%2 or k%2:
        return F(0)
    p,q,l = i//2,j//2,k//2
    base = aux(i,l,False)*aux(j,l,False)/(k+1)
    if not w:
        return base
    v = 1
    for s in reversed(range(R)):
        z = p+2+l+s
        y = q+2+l+s
        v = 1-v*B*F(2*(l+s)+3,z*y)
    return E*v*base

def torus(e,f):
    basis = sorted(((a-n,b-n,n) for a in range(e,J+1,2) for b in range(f,J+1,2)
                    for n in range(min(a,b)+1)),key=lambda t: (t[0]+t[1]+2*t[2],t))
    rows,norms = orthogonal(basis,tor_moment)
    W = form(basis,rows,tor_moment)
    c,_ = kinetic()
    D = [tuple(h/(c[i+n][u]*c[j+n][u]) for u in (1,0))
         for h,(i,j,n) in zip(norms,basis)]
    return W,D,10*c[J+1][1]

def fixed(a,digits):
    b = 10**digits
    return f'{a//b}.{a%b:0{digits}d}'

def bracket(W,D,index,lo,hi,extra,digits):
    b = 10**digits
    signs = (inertia(W,D,F(lo,b)),inertia(W,D,F(hi,b)))
    assert signs == (index+1,index),signs
    print(f'  j={index} finite ({fixed(lo,digits)}, {fixed(hi,digits)})',
          f'inertia={signs} full ({fixed(lo-1,digits)}, {fixed(hi+extra,digits)})')
    return F(lo-1,b),F(hi+extra,b)

def ratio(x,y,digits):
    b = 10**digits
    lo = floor(b*y[0]/x[1])
    hi = ceil(b*y[1]/x[0])
    assert 0 < lo < hi < b
    print(f'  normalized ({fixed(lo,digits)}, {fixed(hi,digits)})')

def main():
    if not __debug__:
        raise RuntimeError('run without -O')
    assert E+err < 10
    W,D,tail = matrices()
    assert len(W) == 140
    assert tail < F(304,10**18) and tail+20*err < F(1,10**15)
    print('Open adjacent squares, physical dimension retained',len(W))
    x = bracket(W,D,0,3672105686033730,3672105686033735,1,15)
    y = bracket(W,D,1,111982922868682,111982922868686,1,15)
    z = bracket(W,D,2,103802067112663,103802067112668,1,15)
    assert x[0]>y[1] and y[0]>z[1]
    ratio(x,y,15)
    _,err2 = exponential(2*B,R)
    mag = err+10*err2
    assert mag < F(3,10**18)
    print('Periodic single site, two loops; one representative per exchange orbit')
    total = 0
    for e,f in [(0,0),(0,1),(1,1)]:
        W,D,tail = torus(e,f)
        total += (1 if e==f else 2)*len(W)
        assert tail+mag < F(516,10**11)
        print(' sector', '+-'[e]+'+-'[f],len(W))
        if e==f==0:
            g = bracket(W,D,0,334393442951,334393442953,516,11)
            h = bracket(W,D,1,81650608588,81650608590,516,11)
        elif e!=f:
            m = bracket(W,D,0,217066328635,217066328637,516,11)
            assert inertia(W,D,F(45,100)) == 1
            assert F(45,100)+tail+mag < F(451,1000)
        else:
            r = bracket(W,D,0,130686905279,130686905281,516,11)
    assert total == sum(k*k for k in range(1,J+2)) == 650
    assert g[0]>m[1] and m[0]>r[1] and r[0]>max(h[1],F(451,1000))
    print(' total',total,'; first excitation has multiplicity exactly two')
    ratio(g,m,9)
    # Without relative orientations, this magnetic coupling to the constant is lost.
    test = 3*tor_moment(0,0,2,True)-tor_moment(0,0,0,True)
    test += 2*tor_moment(2,0,0,True)-tor_moment(2,2,0,True)
    assert test-2*mag>F(1,10)
    assert 3*tor_moment(0,0,2,False)-tor_moment(0,0,0,False) + \
           2*tor_moment(2,0,0,False)-tor_moment(2,2,0,False)==0
    print(' angular coupling > 0.1; all rational certificates passed')

if __name__ == '__main__':
    main()
