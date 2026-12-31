"""Independent exact three-state tests and complex multiplier checks. No writes."""
from fractions import Fraction as F
from itertools import product
from math import sqrt, log, exp
from cmath import exp as cexp

if not __debug__:
    raise SystemExit("assertions required")
exact = numeric = 0
max_error = 0.0
def equal(x, y):
    global exact
    assert x == y, (x, y)
    exact += 1

def close(x, y):
    global numeric, max_error
    err = abs(x-y)/(1+abs(x)+abs(y))
    assert err < 5e-10, (x, y, err)
    numeric += 1
    max_error = max(err, max_error)

def sorted_cost(mu, nu):
    a = sorted(mu)
    b = sorted(nu)
    i = j = 0
    v = F()
    x = a[0][1]
    y = b[0][1]
    while i < len(a) and j < len(b):
        t = min(x, y)
        v += t*(a[i][0]-b[j][0])**2
        x -= t
        y -= t
        if not x:
            i += 1
            if i < len(a):
                x = a[i][1]
        if not y:
            j += 1
            if j < len(b):
                y = b[j][1]
    equal((i, j), (len(a), len(b)))
    return v

def flat(n):
    # M-state constant projection with a degenerate second eigenvalue.
    t = 2**n
    m = 1+t*t
    r = F(1, t)
    a = F(1, m)+r*(1-F(1, m))
    b = (1-r)/m
    d1 = -r*(1-F(1, m))/a
    d2 = r/m/b
    u = m*a*a/2
    w = m*(m-1)*b*b/2
    equal(u+w, 1)
    equal(d1, -F(t, t+1))
    equal(d2, F(1, t-1))
    equal(u*d1+w*d2, -F(1, 2))
    equal(u*d1*d1+w*d2*d2, F(1, 2))
    equal(u*(d1+F(1, 2))**2+w*(d2+F(1, 2))**2, F(1, 4))
    # Independent quantile formula, exact W2^2=1/(t+1).
    cost = sorted_cost([(d1, u), (d2, w)], [(-1, F(1, 2)), (0, F(1, 2))])
    equal(cost, F(1, t+1))
    return cost

states = range(3)
pairs = list(product(states, repeat=2))
vectors = [(1, 1, 1), (1, -1, 0), (1, 1, -2)]
proj = {(i, j): tuple(F(v[i]*v[j], sum(t*t for t in v)) for v in vectors)
        for i, j in pairs}

def three(n):
    N = 2*n*log(2)
    r = F(1, 2**n)
    Z = sum(r**(2*j) for j in states)
    p = [r**(2*j)/Z for j in states]
    def raw(pair, order=0, shift=F(1)):
        return sum(proj[pair][j]*(-j)**order*(r*shift)**j for j in states)
    Q = {a: raw(a) for a in pairs}
    assert min(Q.values()) > 0
    P = {a: Q[a]**2/Z for a in pairs}
    D = {a: [raw(a, k)/Q[a] for k in range(5)] for a in pairs}
    for k, l in product(range(5), repeat=2):
        equal(sum(P[a]*D[a][k]*D[a][l] for a in pairs),
              sum(p[j]*(-j)**(k+l) for j in states))
    for i, k in product(states, range(5)):
        equal(sum(P[i, j]*D[i, j][k] for j in states),
              sum(p[j]*(-j)**k*proj[i, i][j] for j in states))
    spectral = [(-j,p[j]) for j in states]
    full = [(D[a][1],P[a]) for a in pairs]
    W = sorted_cost(full, spectral)
    assert W > 0
    # Every binary public record on the nine ordered pairs.
    mean = sum(-j*p[j] for j in states)
    var = sum((-j-mean)**2*p[j] for j in states)
    for mask in range(1<<len(pairs)):
        groups = [[], []]
        for i, pair in enumerate(full):
            groups[(mask>>i)&1].append(pair)
        projected = []
        lost = F()
        for group in groups:
            if not group:
                continue
            mass = sum(w for x, w in group)
            avg = sum(x*w for x, w in group)/mass
            lost += sum(w*(x-avg)**2 for x, w in group)
            projected.append((avg, mass))
        equal(lost+sum(w*(x-mean)**2 for x,w in projected),var)
        wlocal = sorted_cost(projected,spectral)
        # Triangle inequality without roundoff.
        assert wlocal <= lost+W or (wlocal-lost-W)**2 <= 4*lost*W
    # Weighted overlap identity around the midpoint, all endpoints genuine.
    for a0, b0 in product((F(1,2),F(1),F(3,2)),repeat=2):
        if r*max(a0,b0)>=1:
            continue
        left = {x:raw(x,shift=a0**2) for x in pairs}
        right = {x:raw(x,shift=b0**2) for x in pairs}
        mid = {x:raw(x,shift=a0*b0) for x in pairs}
        za, zb, zr = (sum(z*z for z in a.values()) for a in (left,right,mid))
        equal(sum(left[x]*right[x] for x in pairs),zr)
        for u,v in [(F(1),F(1)),(F(3,2),F(1,7))]:
            actual = sum(min(u*left[x]**2/za,v*right[x]**2/zb) for x in pairs)
            c = log(float(u*zb/v/za))
            ratio = sum(float(mid[x]**2/zr)*float(left[x]*right[x]/mid[x]**2)*
                        exp(-abs(c+2*log(float(left[x]/right[x])))/2) for x in pairs)
            close(float(actual),ratio*sqrt(float(u*v*zr*zr/(za*zb))))
    for u in (0.02,0.20,0.35,-0.17,-0.25):
        model = sum(float(p[j])*cexp(-1j*u*j) for j in states)
        def g(x,w):
            return sum(float(proj[x][j]*r**j/Q[x])*cexp(-w*sqrt(N)*j/2)
                       for j in states)
        v = (1/sqrt(3)+1j)*u/sqrt(N)
        close(sum(float(P[x])*g(x,v)*g(x,-v.conjugate()) for x in pairs),model)
        reconstructed = 0j
        for i,x in enumerate(pairs):
            B = 1+(i%3)+n/11
            d = float(D[x][1])
            t = u*B/sqrt(N)
            ratio = g(x,2j*t/B)*cexp(-1j*u*d)
            b = -(ratio-1)/(t*t)
            term = cexp(1j*u*d)*(1-(u*u)*B*B/N*b)
            reconstructed += float(P[x])*term
            close(term,g(x,2j*u/sqrt(N)))
            close(abs(g(x,v)*g(x,-v.conjugate())),abs(g(x,v)*g(x,-v)))
        close(reconstructed,model)
    return W

def zeros():
    # The small-root removal, analytic logarithm and exterior Blaschke factor.
    for den in (1, 7, 41, 257):
        near = [1j/den,-1j/den,2+1j,2-1j]
        far = [5+3j,5-3j,-9+4j,-9-4j]
        roots = near+far
        R = 16
        def poly(w,aa):
            value = 1+0j
            for a in aa:
                value *= 1-w/a
            return value
        for i in range(60):
            w = R*cexp(2j*3.141592653589793*i/60)
            for a in roots:
                close(abs((1-a.conjugate()*w/R**2)/(1-w/a)),abs(a)/R)
            v = (i-30)*1j/30
            close(abs(poly(v,roots))**2,poly(v,roots)*poly(-v,roots))
        for j in range(1,17):
            rhs = -sum((a.conjugate()/R**2)**j for a in roots)/j
            rhs -= sum(a**(-j) for a in far)/j
            rhs += sum((a.conjugate()/R**2)**j for a in roots)/j
            close(rhs,-sum(a**(-j) for a in far)/j)

if __name__=='__main__':
    a = [flat(n) for n in range(1,65)]
    b = [three(n) for n in range(2,14)]
    zeros()
    print("constant projection cases",len(a),"first W2^2",a[0],"last",a[-1])
    print("three-state cases",len(b),"binary subrecords",len(b)*512,"max W2^2",max(b))
    print("exact identities",exact,"complex or real float identities",numeric)
    print("maximum scaled residual",format(max_error,".4g"))
