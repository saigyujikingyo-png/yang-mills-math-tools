"""No files or network.  Exact Wick tests and a finite SU(2) spectral test."""
from fractions import Fraction as F
from itertools import product
from math import fsum, log, pi, sin, cos, sqrt, atan, asinh, log1p, exp as rexp
from math import prod, gamma, ceil, comb
from cmath import exp

def check(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


# Nodes stand for 0 and +/-sqrt(3), with exact fourth Gaussian moments.
nodes = [(0,F(2,3)),(1,F(1,6)),(-1,F(1,6))]

def masses(n):
    for entries in product(nodes,repeat=n):
        prob = F(1)
        for _,p in entries:
            prob *= p
        yield [F(x) for x,_ in entries],prob


def square_test():
    n = 4
    h = [[F([5,2,1,2][(i-j)%4],7) for j in range(n)] for i in range(n)]
    g0 = sum(x*x for x in h[0])
    gram = [[sum(x*y for x,y in zip(hi,hj)) for hj in h] for hi in h]
    fourth, sq = F(0), F(0)
    for z,p in masses(n):
        l = [[z[i]*x for x in row] for i,row in enumerate(h)]
        for i,j in product(range(n),repeat=2):
            sq += p*9*sum(l[i][k]*l[k][j] for k in range(n))**2
            fourth += p*9*sum(l[k][i]*l[k][j] for k in range(n))**2
    sq0 = n*(g0**2+2*h[0][0]**2*g0)
    fourth0 = sum(x*x for row in gram for x in row)+2*n*g0**2
    check(sq0 == sq and fourth0 == fourth, "Wick ordering")
    check(sq < fourth, "strict nonnormality")
    print("squared matrix Wick:",sq,"vs. singular fourth moment:",fourth)


def cubic_test():
    n = 5
    proj = [[F(i==j)-F(1,n) for j in range(n)] for i in range(n)]
    d = [[[sum(row[i]*row[j]*row[k] for row in proj)
           for k in range(n)] for j in range(n)] for i in range(n)]
    for i in range(n):
        check(sum(d[i][j][j] for j in range(n)) == 0, "harmonic cubic")
    hs = sum(x*x for slab in d for row in slab for x in row)
    total,raw = F(0),F(0)
    for z,p in masses(n):
        mean = sum(z)/n
        u = [(x-mean)**2 for x in z]
        avg = sum(u)/n
        total += p*81*sum((x-avg)**2 for x in u)
        raw += p*81*sum(x**4 for x in z)
    check(total == 18*hs, "cubic derivative constant")
    check(raw == 27*n and raw != 18*n, "constant mode must be removed")
    print("harmonic cubic:",total,"tensor HS^2",hs,"full-space counterexample",raw)


def lattice_test():
    # Diagonal noise times (discrete Laplacian + m^{-2})^{-1/2}.
    # Sum equal one-dimensional eigenvalues before forming all 4D frequencies.
    previous = None
    for m in [4,8,16,32,64]:
        a = [(4*sin(pi*i/m)**2,2 if 0<i<m//2 else 1) for i in range(m//2+1)]
        b = [(x+y,i*j) for x,i in a for y,j in a]
        g0=h0=second=0.
        for x,i in b:
            for y,j in b:
                w = i*j
                g = 1/(x+y+1/(m*m))
                g0 += w*g
                h0 += w*sqrt(g)
                second += w*g*g
        n = m**4
        g0 /= n
        h0 /= n
        second /= n
        sq = g0*g0+2*h0*h0*g0
        fourth = second+2*g0*g0
        check(0<sq<=3*g0*g0<fourth, "scalar four-dimensional model")
        print("massive torus m=%2d   squared/N=%.9f   fourth/N=%.9f" % (m,sq,fourth))
        if previous is not None:
            check(second>previous, "finite sequence of critical sums")
        previous = second


def dot(u,v):
    return sum(a.conjugate()*b for a,b in zip(u,v))

def det(a):
    b = [row[:] for row in a]
    value = 1+0j
    for j in range(len(a)):
        i = max(range(j,len(a)),key=lambda k:abs(b[k][j]))
        if i!=j:
            b[i],b[j] = b[j],b[i]
            value = -value
        c = b[j][j]
        check(abs(c)>1e-13,"singular matrix")
        value *= c
        for row in b[j+1:]:
            factor = row[j]/c
            for k in range(j,len(a)):
                row[k] -= factor*b[j][k]
    return value

def orthogonal(d):
    basis = [[x/sqrt(dot(d,d).real) for x in d]]
    for i in range(4):
        v = [complex(i==j) for j in range(4)]
        for w in basis:
            factor = dot(w,v)
            v = [x-factor*y for x,y in zip(v,w)]
        norm = sqrt(dot(v,v).real)
        if norm>1e-10:
            basis.append([x/norm for x in v])
    check(len(basis)==4,"transverse rank")
    return basis[1:]

def flat_color(p,t,charge):
    v = charge*t
    d0 = [1-exp(1j*x) for x in p]
    d = [1-exp(1j*(x+(v if j==0 else 0))) for j,x in enumerate(p)]
    lam = dot(d,d).real
    left = exp(.5j*v)*sin(.5*v)/(.5*v) if v else 1
    # The exponent derivative J_B multiplies the first direction.
    je = [[left*x[0],*x[1:]] for x in orthogonal(d0)]
    volume = abs(det([d,*je]))
    hess = [[lam*dot(x,y)-dot(x,d)*dot(d,y) for y in je] for x in je]
    g = det(hess)
    check(abs(g.imag)<1e-8 and g.real>0, "positive Gram")
    return log(volume)-.5*log(g.real),-log(lam)

def ward_test():
    err,count = 0.,0
    for grid in product(range(4),repeat=4):
        if sum(grid)==0:
            continue
        p = [2*pi*i/4 for i in grid]
        for charge in [-2,0,2]:
            for t in [-.09,0,.17]:
                w,k = flat_color(p,t,charge)
                err = max(err,abs(w-k))
                count += 1
    check(err<1e-11,"flat colour cancellation")
    print("SU(2) transverse determinant:",count,"blocks, max log error",err)
    for m in [4,8,16,32]:
        coords = [(x,4*sin(x/2)**2) for x in [2*pi*i/m for i in range(m)]]
        pairs = [u+v for _,u in coords for _,v in coords]
        values = []
        for x,a in coords:
            for _,b in coords:
                for c in pairs:
                    if a+b+c:
                        h = 1/(a+b+c)
                        values.append(2*cos(x)*h-4*sin(x)**2*h*h)
        v = fsum(values)
        check(abs(v)<2*m*m, "zero-mode derivative sum")
        print("scalar second derivative m=%2d   sum/m^2=%.9f   sum/N=%.9g" %
              (m,v/(m*m),v/(m**4)))


def simpson(fn, lo, hi, steps):
    check(steps%2==0 and steps>=2,"even Simpson grid")
    h = (hi-lo)/steps
    return h/3*fsum((1 if i==0 or i==steps else (4 if i%2 else 2))*fn(lo+i*h)
                    for i in range(steps+1))


def centre_test():
    # Integrate the third slope coordinate analytically and the other two
    # independently of the S^3 surface area formula.
    def third(x,y):
        a = 1+x*x+y*y
        return 1/(a*(a+1))+atan(1/sqrt(a))/(a*sqrt(a))
    cube = 4*simpson(lambda x:simpson(lambda y:third(x,y),0.,1.,120),0.,1.,120)
    check(abs(cube-pi*pi/4)<1e-8,"SU(2) sphere patch")
    su2 = (16*pi/4)*(2*pi/4)**3*cube
    check(abs(su2/(pi**6/8)-1)<1e-8,"SU(2) logarithmic coefficient")
    raw = su2*2**4/(2*pi*pi)/(2*pi)**4.5
    check(abs(raw/(pi**4/(2*pi)**4.5)-1)<1e-8,"SU(2) centre volume")
    print("C1: slope integral %.12f, SU(2) log beta coefficient %.10f, exp(C_G) %.10f" %
          (cube,su2,raw))
    for m,lens in [(6,(6,8,12,14)),(10,(10,16,24,32))]:
        N = F(prod(lens))
        for d,z in [(1,1),(3,0),(4,1),(8,0),(15,0)]:
            n = d-z
            centre_squared = prod((N/(l*l))**z for l in lens)
            semisimple_squared = (N/(m*m))**(4*n)
            nu = N/m**4
            value = N**(-d)*centre_squared*semisimple_squared*nu**(-2*n)
            check(value==N**d,"C6: space-time volume scaling")
            check(F(3*d,2)-n==F(d,2)+z,"C7: beta scaling")


def spectrum_data(l):
    return [(sin(pi*j/l)**2,1 if j==0 or 2*j==l else 2) for j in range(l//2+1)]


def direct_det(lens):
    return fsum(prod(w for u,w in s)*log(4*sum(u for u,w in s))
                for s in product(*(spectrum_data(l) for l in lens))
                if any(u for u,w in s))


def temporal_det(t,lens):
    def val(i,j,k):
        a = i[0]+j[0]+k[0]
        if a==0:
            return 2*log(t)
        x = 2*t*asinh(sqrt(a))
        return (x+2*log1p(-rexp(-x)))*i[1]*j[1]*k[1]
    return fsum(val(i,j,k) for i,j,k in product(*(spectrum_data(l) for l in lens)))


def epstein(a,p):
    # Independently evaluate sum_{q != 0}|a q|^{-p} by a split theta integral.
    # The parameters in these tests satisfy 1 <= a_i <= 2 and p > dim.
    v,d = prod(a),len(a)
    inv = [1/x for x in a]
    def theta_minus_one(s,axis):
        w = 0.
        for x in axis:
            y = 2*fsum(rexp(-pi*s*(x*j)**2) for j in range(1,11))
            w = w+(1+w)*y
        return w
    def fn(y):
        s = rexp(y)
        return (s**(p/2)*theta_minus_one(s,a)
                +s**((d-p)/2)*theta_minus_one(s,inv)/v)
    return pi**(p/2)/gamma(p/2)*(2/(v*(p-d))-2/p+simpson(fn,0.,log(100),640))


def vacuum_coef(a):
    return prod(a)/pi**2*epstein(a,4)


def thermal_coef(a):
    # K=1. Pair positive and negative integer momenta.
    axes = [[((j/x)**2,(2 if j else 1)) for j in range(ceil(9*x)+1)] for x in a]
    if len(a)==3:
        return -2*fsum(r*s*u*log1p(-rexp(-2*pi*sqrt(i+j+k)))
                     for (i,r),(j,s),(k,u) in product(*axes) if i+j+k)
    return -2*fsum(r*s*log1p(-rexp(-2*pi*sqrt(i+j)))
                   for (i,r),(j,s) in product(*axes) if i+j)


def shape_test():
    v = (4,6,8,10)
    d0 = direct_det(v)
    for j in range(4):
        val = temporal_det(v[j],v[:j]+v[j+1:])
        check(abs(val-d0)<1e-9,"C11: temporal product")
    a,b = (4/3,1.5,2.),(1.,2.,2.)
    # Equal four-volumes cancel the uncomputed bulk Brillouin integral.
    expected = vacuum_coef(b)-vacuum_coef(a)+thermal_coef(b)-thermal_coef(a)
    errors = []
    differences = []
    for r in [2,4,8]:
        t = 6*r
        d1 = temporal_det(t,(8*r,9*r,12*r))
        d2 = temporal_det(t,(6*r,12*r,12*r))
        err = d1-d2-expected
        errors.append(abs(err))
        differences.append(err)
        print("C11-C12: m=%d, equal-volume logdet contrast %.10f, error %.6g" %
              (t,d1-d2,err))
    check(0<errors[2]<errors[1]<errors[0] and abs(4*differences[2]-differences[1])<1e-4,
          "C12: determinant shape and m^-2 extrapolation")
    print("C12: limiting contrast %.10f" % expected)
    lattice = vacuum_coef((1.,1.,1.))
    cstar = epstein((1.,1.),3)/(2*pi)+thermal_coef((1.,1.))
    print("C14: Lambda_0=%.12f, c_*=%.12f" % (lattice,cstar))
    for a in (2,4,8):
        first = thermal_coef((a,a,a))+1.5*log(a)
        target = pi*pi*a**3/45-.5*log(a)+cstar-lattice/a
        second = 2*first-(thermal_coef((a/2,)*3)+1.5*log(a/2))
        target2 = pi*pi*a**3/24-.5*log(2*a)+cstar
        print("C14: A=%d, log trace remainder %.6g, collision remainder %.6g" %
              (a,first-target,second-target2))
        if a==8:
            check(abs(first-target)<1e-8 and abs(second-target2)<1e-7,"C14: fixed shape")


def counting_test():
    # Test C15-C16 with d=2, a cubic spatial torus, and just its first
    # nonzero momentum shell.  There are six momenta with four labels each.
    freq = 2*pi
    counts = [(freq*n,comb(23+n,23)) for n in range(11)]
    def fn(x):
        return rexp(-x)*fsum(w*(x-e)**3/6 for e,w in counts if e<x)
    numerical = simpson(fn,0.,100.,16000)
    target = (1-rexp(-freq))**(-24)
    check(abs(numerical-target)<1e-9,"C15-C16: first-shell integral")
    print("C15-C16: first-shell integral %.12f, product %.12f" % (numerical,target))


if __name__ == "__main__":
    square_test()
    cubic_test()
    lattice_test()
    ward_test()
    centre_test()
    shape_test()
    counting_test()
