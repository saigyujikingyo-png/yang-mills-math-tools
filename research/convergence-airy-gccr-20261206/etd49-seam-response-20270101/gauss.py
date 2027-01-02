"""ETD49 GC. Exact finite Gaussian checks. Other tables are floating diagnostics."""
from fractions import Fraction as Q
from itertools import product
from math import asinh, atanh, cosh, fsum, log1p, sinh, sqrt, tanh


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def inverse(matrix):
    """Rational Gauss-Jordan on a positive-definite precision matrix."""
    n = len(matrix)
    a = [list(row)+[Q(i==j) for j in range(n)] for i,row in enumerate(matrix)]
    for i in range(n):
        h = a[i][i]
        check(h>0, "pivot")
        a[i] = [v/h for v in a[i]]
        for j in range(n):
            if i != j:
                a[j] = [x-a[j][i]*y for x,y in zip(a[j],a[i])]
    out = [row[n:] for row in a]
    check(all(sum(matrix[i][k]*out[k][j] for k in range(n))==(i==j)
              for i in range(n) for j in range(n)),"inverse identity")
    return out


def full_cov(b,r,s,t):
    n = 2*b
    g = [[Q(0)]*n for _ in range(n)]
    for i in range(n):
        g[i][i] = r+1/r
        g[i][i-1] = g[i-1][i] = 2*s-1 if i==0 else (2*t-1 if i==b else Q(-1))
    x = inverse(g)
    return 4*(x[0][b]*x[n-1][b-1]+x[0][b-1]*x[n-1][b])


def response(c,q,s,t):
    return 2*q*q*(1/((c+2*s)*(c+2*t)-q*q)**2 +
                  1/((c+2*(1-s))*(c+2*(1-t))-q*q)**2)


def panel(c,q,u,v):
    """Integral of C+ over [u,v]^2."""
    z = 2*q*(v-u)/((c+2*u)*(c+2*v)-q*q)
    return -.5*log1p(-z*z)


def rational():
    cases = 0
    for b,r in product(range(2,7), (Q(1,3),Q(2,3),Q(31,32))):
        def sh(k):
            return (r**(-k)-r**k)/2
        c = sh(b)/sh(b-1)-1
        q = sh(1)/sh(b-1)
        check(0<q<c, "positive endpoint")
        check(2*q/(c*(c+2)-q*q)==2/(r**b+r**(-b)), "integrated cross ratio")
        for s,t in product((Q(0),Q(1,7),Q(1,2),Q(1)),repeat=2):
            check(full_cov(b,r,s,t)==response(c,q,s,t),"Wick covariance")
            cases += 1
    return cases


def shot(a,omega=1.,d=1.,kappa=1.,n=16):
    """One zero-spatial-momentum oscillator of fixed positive mass omega."""
    b = round(d/a)
    check(b>=2 and abs(b*a-d)<1e-12,"grid")
    gamma = 2*asinh(a*omega/2)
    z = (b-1)*gamma
    c = 2*sinh(gamma/2)**2+sinh(gamma)/tanh(z)
    q = sinh(gamma)/sinh(z)
    z0 = 1/cosh(b*gamma)
    charge = -.5*log1p(-z0*z0)
    check(abs(panel(c,q,0.,1.)-charge)<1e-12,"total mass")

    def pull(x):
        h = 1-x+a*kappa*x
        return (a*kappa/2)*x/h,(a*kappa/2)/(h*h)

    def terms(x,y):
        s,ds = pull(x)
        t,dt = pull(y)
        return tuple(2*q*q*ds*dt/((c+2*S)*(c+2*T)-q*q)**2
                     for S,T in product((s,1-s),(t,1-t)))

    # Reflection gives D = contributions of four C+ charts, with no factor two.
    nodes = [(i+.5)/n for i in range(n)]
    flat_nodes = [(i+.5)/(2*n) for i in range(2*n)]
    flat = fsum(response(c,q,x,y) for x,y in product(flat_nodes,repeat=2))/(8*n*n)
    mapped = fsum(fsum(terms(x,y)) for x,y in product(nodes,repeat=2))/(n*n)
    corners = [[terms(i/n,j/n) for j in range(n+1)] for i in range(n+1)]
    lower,upper = 0.,0.
    for i,j in product(range(n),repeat=2):
        for v in zip(corners[i][j],corners[i+1][j],corners[i][j+1],corners[i+1][j+1]):
            lower += min(v)
            upper += max(v)
    check(lower/n**2 <= charge <= upper/n**2,"transformed enclosure")
    h = a/2
    frac = (panel(c,q,0.,h)+panel(c,q,1-h,1.))/charge
    gl = [pull((i+.5)/4096) for i in range(4096)]
    arc = fsum(sqrt(response(c,q,s,s))*ds for s,ds in gl)/2048
    diag = a*fsum(response(c,q,s,s)*ds for s,ds in gl)/2048
    return charge, flat, mapped, frac, arc, diag


def continuum(omega=1.,d=1.):
    c,q = omega/tanh(d*omega),omega/sinh(d*omega)
    D = -.5*log1p(-(q/c)**2)
    m = -.5*log1p(-(q/(omega**2+c))**2)
    return D, m/D, sqrt(2)*atanh(q/c), c/omega**2-atanh(q/c)/q


if __name__ == "__main__":
    print("GC exact rational covariance checks",rational())
    print("n, D, uniform32, chart16, corner_share, arc, a*diag")
    for n in (4,16,64,256,1024,4096):
        row = shot(1/n)
        print(n,*(format(v,".8f") for v in row))
    D,frac,arc,diag = continuum()
    check(abs(row[0]-D)<1e-7 and abs(row[1])<2e-4
          and abs(row[2]-D)<.002 and abs(row[3]-frac)<.001
          and abs(row[4]-arc)<.001 and abs(row[5]-diag)<.001,
          "continuum diagnostic")
    print("limits D, corner_share, arc, a*diag",*(format(v,".8f") for v in continuum()))
