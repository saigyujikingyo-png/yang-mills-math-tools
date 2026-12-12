"""Offline checks for the finite-volume ghost expansion. Standard library only."""
from cmath import exp as cexp
from fractions import Fraction
from itertools import product
from math import factorial, fsum, log, pi, prod, sin, sqrt, tan
from random import Random


def verify(condition, what):
    if not condition:
        raise ArithmeticError(what)


def series_check():
    # Coefficients of J=(exp(x)-1)/x, its inverse, and log J.
    one = Fraction(1)
    j = [one/factorial(k+1) for k in range(7)]
    inverse = [one]
    for n in range(1,7):
        inverse.append(-sum(j[i]*inverse[n-i] for i in range(1,n+1)))
    log_j = [0]+[sum(i*j[i]*inverse[n-i] for i in range(1,n+1))/n
                 for n in range(1,7)]
    verify(inverse[:5]==[1,-one/2,one/12,0,-one/720],"G1 inverse")
    verify(log_j[:5]==[0,one/2,one/24,0,-one/2880],"G1 Haar")
    print("G1 rational coefficients:",inverse[1:5],log_j[1:5])


def dot(u,v):
    return sum(x*y for x,y in zip(u,v))


def mm(a,b):
    cols = list(zip(*b))
    return [[dot(row,col) for col in cols] for row in a]


def tr(a):
    return fsum(row[i] for i,row in enumerate(a))


def trprod(a,b):
    return fsum(dot(row,col) for row,col in zip(a,zip(*b)))


def logdet_plus_i(a):
    mat = [row[:] for row in a]
    for i in range(len(a)):
        mat[i][i] += 1.
    out = 0.
    sign = 1
    for j in range(len(mat)):
        i = max(range(j,len(mat)),key=lambda k:abs(mat[k][j]))
        if i!=j:
            mat[i],mat[j] = mat[j],mat[i]
            sign = -sign
        root = mat[j][j]
        verify(abs(root)>1e-13,"singular test matrix")
        sign *= (1 if root>0 else -1)
        out += log(abs(root))
        for row in mat[j+1:]:
            scale = row[j]/root
            for k in range(j+1,len(mat)):
                row[k] -= scale*mat[j][k]
    verify(sign==1,"test determinant orientation")
    return out


def su2_ghost_check():
    # The 2^4 torus is only for testing finite algebra, not an asymptotic sample.
    # Vertices are bit vectors, positive directed bonds are retained separately.
    n = 16
    edges = [(x,x^(1<<j),j) for x in range(n) for j in range(4)]
    def laplace_inverse(a,b):
        return fsum((-1)**((q&(a^b)).bit_count())/(4*q.bit_count()*n)
                    for q in range(1,n))
    h = [[laplace_inverse(x,u)-laplace_inverse(x,v) for u,v,j in edges]
         for x in range(n)]
    rng = Random(2026121269)

    def transverse():
        data = [[rng.uniform(-.32,.32) for c in range(3)] for e in edges]
        potential = mm(h,data)
        avg = [[fsum(row[c] for row in data[j::4])/n for c in range(3)]
               for j in range(4)]
        out = [[row[c]-avg[j][c]-potential[u][c]+potential[v][c]
                for c in range(3)] for row,(u,v,j) in zip(data,edges)]
        verify(max(abs(x) for row in mm(h,out) for x in row)<1e-13,"Landau constraint")
        return out

    def evaluate(x,degree):
        # det(I+HU) on all vertices equals the one on W since H lands in W.
        m = [[0.]*(3*n) for i in range(3*n)]
        haar = 0.
        for index,((u,v,j),vec) in enumerate(zip(edges,x)):
            a,b,c = vec
            ad = [[0.,-2*c,2*b],[2*c,0.,-2*a],[-2*b,2*a,0.]]
            sq = mm(ad,ad)
            size = dot(vec,vec)
            if degree==0:
                radius = sqrt(size)
                haar += 2*log(sin(radius)/radius)
                odd,even = -.5,(1-radius/tan(radius))/(4*size)
            elif degree==1:
                odd,even = -.5,0.
            elif degree==2:
                odd,even = 0.,1/12
                haar += tr(sq)/24
            elif degree==4:
                odd,even = 0.,4*size/720
                haar -= trprod(sq,sq)/2880
            else:
                raise ArithmeticError("unsupported test degree")
            for z in range(n):
                for i in range(3):
                    row = m[3*z+i]
                    for k in range(3):
                        first = h[z][index]*odd*ad[i][k]
                        second = h[z][index]*even*sq[i][k]
                        row[3*u+k] += first+second
                        row[3*v+k] += first-second
        return m,haar

    def polys(x):
        a,_ = evaluate(x,1)
        b,u = evaluate(x,2)
        c,w = evaluate(x,4)
        aa = mm(a,a)
        return (u+tr(b)-tr(aa)/2,
                -trprod(a,b)+trprod(a,aa)/3,
                w+tr(c)-trprod(b,b)/2+trprod(aa,b)-trprod(aa,aa)/4)

    z,y = transverse(),transverse()
    def field(s,t):
        return [[s*i+t*j for i,j in zip(a,b)] for a,b in zip(z,y)]
    j,k = polys(z),polys(y)
    plus,minus = polys(field(1,1)),polys(field(1,-1))
    d2 = j[0]
    d3 = j[1]+plus[0]-j[0]-k[0]
    d4 = j[2]+(plus[1]-minus[1])/2-k[1]+k[0]
    verify(abs(d3)>1e-5 and abs(d4)>1e-5,"nonzero mixed corrections")
    even_errors,odd_errors = [],[]
    for step in [.16,.08,.04]:
        both = []
        for t in (step,-step):
            mat,haar = evaluate(field(t,t*t),0)
            raw = haar+logdet_plus_i(mat)
            both.append(raw-(d2*t**2+d3*t**3+d4*t**4))
        odd_errors.append((both[0]-both[1])/2)
        even_errors.append((both[0]+both[1])/2)
    def ratios(err):
        return [s/t for s,t in zip(err,err[1:])]
    odd_ratios,even_ratios = ratios(odd_errors),ratios(even_errors)
    verify(28<odd_ratios[-1]<36,"SU(2) fifth order remainder")
    verify(58<even_ratios[-1]<70,"SU(2) sixth order remainder")
    print("G6 SU(2) coefficients:",d2,d3,d4)
    print("G12 SU(2) odd and even remainder ratios:",odd_ratios,even_ratios)


def transverse_check():
    # One charged pair interacting with a neutral transverse colour.
    # For p=q+r vary the neutral r, holding a small charged q fixed.
    angle = [1.38,-.76,.44,.81]
    background = [-.13,.08,.09,.07]
    for m in [4,8,16]:
        eq = [cexp(1j*x/m) for x in angle]
        eb = [cexp(1j*x/m) for x in background]
        q2 = sum(abs(1-x)**2 for x in eq)
        modes = [cexp(2j*pi*i/m) for i in range(m)]
        good = raw = 0.
        bound = 0.
        for r in product(modes,repeat=4):
            dr = [1-x for x in r]
            r2 = sum(abs(x)**2 for x in dr)
            if not r2:
                continue
            dp = [1-e*x for e,x in zip(eq,r)]
            p2 = sum(abs(x)**2 for x in dp)
            vec = [x*(1+(e*f).conjugate()) for x,e,f in zip(dp,eq,eb)]
            norm = sum(abs(x)**2 for x in vec)
            lost = abs(sum(d.conjugate()*x for d,x in zip(dr,vec)))**2/r2
            proj = norm-lost
            verify(proj>=-1e-10,"transverse projection")
            bound = max(bound,proj/min(p2,q2))
            good += proj/(4*p2*q2*r2*m**4)
            raw += norm/(4*p2*q2*r2*m**4)
        verify(bound<25 and raw>good,"G3 transverse gain")
        print("G3 m=%2d projected=%.9g unconstrained=%.9g max gain ratio=%.7g" %
              (m,good,raw,bound))


def mixed_check():
    # Toy scalar displaced Fourier grids. Two antiperiodic inputs have a
    # periodic output. Confirm both factors of two by direct Gaussian cubature.
    m = 5
    nodes = [(0.,2/3),(sqrt(3.),1/6),(-sqrt(3.),1/6)]
    theta = [pi*(2*j+1)/m for j in range(m)]
    phase = [2*pi*j/m for j in range(m)]
    k = [abs(1-cexp(1j*x)) for x in theta]
    x,y,z = 1,3,6
    entries = []
    for i,j in product(range(m),repeat=2):
        s = (i+j+1)%m
        ks = abs(1-cexp(1j*phase[s]))
        if ks>max(k[i],k[j])+1e-10:
            entries.append((i,j,s,1/(k[i]*k[j]*ks)))
    def line(i,u):
        return cexp(1j*theta[i]*u)
    def phase_pair(i,u):
        return cexp(1j*phase[i]*u)
    expected = [
        2*sum(b*b*phase_pair(s,x-z) for i,j,s,b in entries)/m**2,
        2*sum(line(i,x-z)*line(j,y-z)*b/(k[i]*k[j]) for i,j,s,b in entries)/m**2]
    sums = [0.,0.]
    for sample in product(nodes,repeat=m):
        g = [sum(v*line(i,-a) for a,(v,prob) in enumerate(sample))/sqrt(m)
             for i in range(m)]
        mass = prod(p for v,p in sample)
        def first(u):
            val = sum(line(i,u)*g[i]/k[i] for i in range(m))/sqrt(m)
            verify(abs(val.imag)<1e-10,"real first chaos")
            return val.real
        def second(u):
            val = sum(phase_pair(s,u)*b*g[i]*g[j] for i,j,s,b in entries)/m
            verify(abs(val.imag)<1e-10,"real second chaos")
            return val.real
        sums[0] += mass*second(x)*second(z)
        sums[1] += mass*first(x)*first(y)*second(z)
    for got,wanted in zip(sums,expected):
        verify(abs(wanted)>1e-5 and abs(got-wanted)<1e-10,"G10 shifted grids")
    print("G10 direct finite Gaussian moments:",sums)


def weighted_tie_check():
    # Histogram the three squared chordal lengths one axis at a time.
    # Integer rounding (per component) only identifies equal length classes.
    from collections import Counter
    unit = 10**12
    for m in [4,6,8]:
        eig = [round(unit*4*sin(pi*j/m)**2) for j in range(m)]
        one = Counter((eig[i],eig[j],eig[(i+j)%m])
                      for i,j in product(range(m),repeat=2))
        hist = Counter({(0,0,0):1})
        for _ in range(4):
            new = Counter()
            for (a,b,c),n in hist.items():
                for (x,y,z),r in one.items():
                    new[(a+x,b+y,c+z)] += n*r
            hist = new
        verify(sum(hist.values())==m**8,"four-dimensional pair count")
        nonzero = [(a,b,c,n) for (a,b,c),n in hist.items() if a*b*c]
        def spread(a,b,c):
            x,y,z = sorted((a,b,c))
            return (sqrt(z)-sqrt(y))/sqrt(unit)
        def weight(a,b,c,n):
            return n*unit**3/(a*b*c*m**8)
        total = fsum(weight(*row) for row in nonzero)
        band = fsum(weight(a,b,c,n) for a,b,c,n in nonzero
                    if spread(a,b,c)<1/(8*m))
        verify(0<band<total and m*band<.1,"finite weighted tie band")
        print("G14 m=%d total=%.10f band=%.10f m*band=%.10f" %
              (m,total,band,m*band))


if __name__ == "__main__":
    series_check()
    su2_ghost_check()
    transverse_check()
    mixed_check()
    weighted_tie_check()
