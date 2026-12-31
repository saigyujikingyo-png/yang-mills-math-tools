"""Finite checks for Scar.md.  Standard library only.  No external data."""
from collections import Counter
from fractions import Fraction as Q
from math import comb, cosh, exp, gcd, isclose, pi, sqrt
import cmath

checks = Counter()


def check(section, value):
    if not value:
        raise AssertionError((section, checks[section] + 1))
    checks[section] += 1


def chebyshev(x, degree):
    t = [Q(1), x]
    for _ in range(1, degree):
        t.append(2*x*t[-1] - t[-2])
    return t


def weight(n, k):
    r = Q(n - 1, n)
    return (1-r)**3 * k*k * r**(k-1)/(1+r)


def kernel_checks():
    # Exact comparison to the infinite sum by its closed-form geometric tail.
    for n in (2, 3, 5, 9, 17):
        r = Q(n-1, n)
        b = 3*n
        weights = [Q(0)] + [weight(n, k) for k in range(1, b+1)]
        for k in range(1, 12*n+1):
            check("weighted domination", weight(n,k) <= 12*weight(2*n,k))
            check("weighted domination", k*weight(n,k) <= 32*n*weight(2*n,k))
        for z in [Q(t,12) for t in range(-12,13)] + [1+Q(1,n*n), Q(5,4)]:
            t = chebyshev(z, b+1)
            fs = [Q(0)]
            for k in range(1,b+1):
                f = (k+2*sum((k-j)*t[j] for j in range(1,k)))/Q(k*k)
                check("Fejer", f*(1-z)*k*k == 1-t[k])
                check("Fejer", 0 <= f <= 1 if z <= 1 else f >= 1)
                fs.append(f)
            kn = sum(weights[k]*fs[k] for k in range(n, 2*n+1))
            if z < 1:
                den = 1-2*r*z+r*r
                tail = (1-r)**3*r**b/(1+r)/(1-z)*(
                    1/(1-r) - (t[b+1]-r*t[b])/den)
                hn = 1/(1+2*n*(n-1)*(1-z))
                check("Poisson", hn == tail+sum(w*f for w,f in zip(weights,fs)))
                if z >= 0:
                    check("selected kernel", Q(1,200) <= kn*(1+n*n*(1-z)) <= 2)
            else:
                check("selected kernel", kn >= Q(1,200)*(1+n*n*(z-1)))
        # Finite identities used to sum the sign correction in (10)-(11).
        z = Q(1)-Q(1,n*n)
        t = chebyshev(z,b)
        for part in (range(1,b+1), range(n,2*n+1)):
            v = [weights[k]*(1-t[k])/((1-z)*k*k) for k in part]
            a = sum(v)
            d = sum(k*y for k,y in zip(part,v))
            for h in (2,6):
                # Ordered products, grouped by the sum of indices.
                poly = {0:Q(1)}
                for _ in range(h):
                    new = Counter()
                    for degree,val in poly.items():
                        for k,y in zip(part,v):
                            new[degree+k] += val*y
                    poly = new
                check("sign correction", sum(poly.values()) == a**h)
                check("sign correction", sum((j+n)*y for j,y in poly.items())
                      == n*a**h+h*d*a**(h-1))


def damping_and_transfer():
    for m in (32, 63, 96):
        j = m//4
        for z in (Q(0), Q(3,5), Q(31,32), Q(1), Q(33,32)):
            damp = z**m*sum(comb(m+i-1,i)*(1-z)**i for i in range(j+1))
            if z <= 1:
                check("damping", 0 <= damp <= 1)
            if abs(1-z) <= Q(1,32):
                first = z**m*comb(m+j,j+1)*abs(1-z)**(j+1)
                check("damping", abs(1-damp) <= 2*first)
    for a in range(-8, 9):
        for b in range(-4, 9):
            def trace(s):
                return s*(a+s*b)
            if min(trace(Q(1,2)),trace(4)) < 0:
                continue
            check("affine", trace(1) <= trace(2) <= 6*trace(1))
            for y in (4, 17, 103):
                check("solve", (4*trace(y)-trace(2*y)) == 2*y*a)
                check("solve", trace(2*y)-2*trace(y) == 2*y*y*b)
    for h in range(26, 2048):
        check("dyadic", 4*h-10*sqrt(1+h) >= 2*h)


def seam_checks():
    # Both transverse components enter in column coordinates.
    worst = 0.0
    for q in range(2,27):
        for p0 in range(1,q):
            den = gcd(p0,q)
            h, p = q//den, p0//den
            inv = pow(p, -1, h)
            a = (1-inv*p)//h
            check("basis", inv*p+a*h == 1)
            for j in ((1,-2), (-3,5), (0,0)):
                psi = (Q(2,7),Q(-1,5))
                for x,y in zip(psi,j):
                    old = Q(p,h)*(x+y)
                    check("basis", h*old-p*x == p*y)
                    check("basis", inv*old+a*x == (x+inv*p*y)/h)
                k, l1, l2 = 10-p0, 2*p0-7, 1-p0
                mark = k+j[0]*l1+j[1]*l2
                for residue in (mark%q, (mark+1)%q):
                    avg = sum(cmath.exp(2j*pi*t*(mark-residue)/q)
                              for t in range(q))/q
                    err = abs(avg-int(mark%q == residue))
                    worst = max(worst,err)
                    check("Fourier", err < 1.e-12)
    return worst


def energies(p, c):
    x = p*p
    return sqrt((c*x+3-sqrt((c*c-4)*x*x+6*(c-2)*x+1))/2)


def flat_residues():
    # At c=3, E_-(p)-1 = p^4 / [(H_+(p^2)-1)(E_-(p)+1)].
    # Use that factored expression to avoid subtracting two close energies.
    a = (2*pi)**4/2
    for side in (32, 64, 128, 256):
        s = side**2
        cutoff = a/(s*s)
        low = []
        for k in range(-3*side, 3*side+1):
            p = 2*pi*k/s
            x = p*p
            hplus = (3*x+3+sqrt(5*x*x+6*x+1))/2
            if x*x/((hplus-1)*(energies(p,3)+1)) <= cutoff:
                low.append(k)
        check("flat window", low == list(range(-side,side+1)))
        for q in (1,2,5,11):
            counts = Counter(k % q for k in low)
            for r in range(q):
                check("flat residues", abs(q*counts[r]-2*side) <= q)


def profiles():
    # Exact branch and the order of limits.
    for r in range(3,41):
        check("limits", Q(r,r*r) < 1 and Q(r*r,r*r) == 1)
        check("limits", 2+3*exp(-r*r) >= 2)
    # A nonzero minimum reaches the order S^{-2}, with the vacuum shift omitted.
    p0 = sqrt((-3+2*sqrt(6))/6)
    mass = energies(p0,4)
    scaled = []
    for j in (8,16,32,64,128,256,512):
        s = 2*pi*(j+0.5)/p0
        g = min(energies(2*pi*k/s,4) for k in (j,j+1))
        scaled.append(s*s*(g-mass))
        check("nonzero minimum", 0.1 < scaled[-1] < 10)
    check("nonzero minimum", abs(scaled[-1]/scaled[-2]-1) < .01)
    for j in range(3,10):
        p = 2.0**(-j)
        check("flat minimum", .4 < (energies(p,3)-1)/p**4 < .6)
    # A finite quadrature for the two winding terms j=1,2, transverse l=0.
    # It only tests the sign and power cancellation of those terms.
    m = .75
    for s in (20.,40.,80.,160.):
        def prefactor(mass,j):
            h = .005
            scale = sqrt(mass*s*j)
            integral = h*sum(exp(-u*h/scale-mass*s*j*(cosh(u*h/scale)-1))
                             for u in range(-2000,2001))/scale
            return mass*integral/(2*pi*j)
        one = prefactor(m,1)
        two = prefactor(m,2)
        heavy = prefactor(2*m,1)
        # Already scaled by exp(m*s) before forming the square.
        small = (two+heavy)*exp(-m*s)
        d_scaled = ((one+small)**2+(-one+small)**2)/2
        check("joint seams", isclose(d_scaled, one*one+small*small, rel_tol=1.e-13))
        check("joint seams", abs(d_scaled*s/(m/(2*pi))-1) < .06)
        check("joint seams", .1 < sqrt(s)*2*(two+heavy) < 3)
    return scaled


if __name__ == "__main__":
    kernel_checks()
    damping_and_transfer()
    err = seam_checks()
    flat_residues()
    scaled = profiles()
    for name, count in checks.items():
        print(name, count)
    print("total", sum(checks.values()))
    print("max Fourier error", format(err, ".3g"))
    print("scaled nonzero-minimum gaps", *(format(x, ".6f") for x in scaled))
