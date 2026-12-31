"""Independent finite checks for Patch.md and Split.md. Python standard library."""
from collections import Counter
import cmath
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, exp, factorial, gcd, pi, sin, sqrt
from pathlib import Path
import re

checks = Counter()
residuals = {}


def verify(category, condition, witness=None):
    if not condition:
        raise AssertionError((category, witness))
    checks[category] += 1


def approx(category, a, b, tol=3e-11):
    error = abs(a-b)
    residuals[category] = max(residuals.get(category, 0), error)
    verify(category, error < tol * (1+abs(b)), (a, b, error))


def cap():
    for roots in combinations_with_replacement(range(-3, 4), 5):
        ordered = sorted((F(v, 2) for v in roots if abs(v) <= 2),
                         key=lambda v: (abs(v), v))
        for h2 in range(1, 14):
            h = F(h2, 2)
            limit = h2//2
            inside, rest = ordered[:limit], ordered[limit:]
            for radius in (F(1, 20), F(1, 2), F(1)):
                wanted = sum(abs(x) <= radius for x in ordered)
                actual = sum(abs(x) <= radius for x in rest)
                verify("cap-count", actual == max(0, wanted-limit))
                deficit = h-sum(abs(x) <= radius for x in inside)
                squares = sum(x*x for x in inside)
                verify("cap-deficit", 0 <= deficit <= h-len(inside)+squares/radius**2)
    for y in range(8, 97):
        # Even an exponentially negligible extra root can have exponent exactly zero.
        h = 1 << (y*y)
        extra = 1
        verify("no-gap", h+extra-h == 1 and F(extra, 2**y) <= F(1, 2**(y//2)))


def divide_monic(numerator, denominator):
    if denominator[-1] != 1:
        raise ValueError("nonmonic denominator")
    rem = list(numerator)
    quotient = [0]*(1+len(rem)-len(denominator))
    for j in reversed(range(len(quotient))):
        quotient[j] = rem[j+len(denominator)-1]
        for i,c in enumerate(denominator):
            rem[j+i] -= quotient[j]*c
    return quotient, rem


def cold():
    for n in range(13):
        for n0 in range(n+1):
            for h in [F(j,3) for j in range(42)]:
                count = n-n0+max(0,n0-int(h))
                verify("cold-count", count == n-min(n0,int(h)))
                verify("cold-absolute", count <= abs(n-h)+abs(n0-h)+1)
    for y,s,b in product(range(1,17),range(1,17),range(4)):
        if s > y:
            continue
        rank = 2**(b*y*s)
        for j in range(-4,5):
            # mu=j/y. The pressure factor cancels even if the rank is huge.
            mu = F(j,y)
            exponent = s*(mu-b*y)
            if abs(j) <= 1:
                verify("cold-inner", exponent+b*y*s <= 1 and rank*F(2)**(-b*y*s)==1)
            else:
                verify("cold-outer", 1 <= y*y*mu**2 and exponent <= s*mu-b*y*s)


def recut():
    for q in range(2, 80):
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            l = pow(p, -1, q)
            s = (1-l*p)//q
            for c in ((-2, 3), (0, q+7), (q-2, 5*q+1)):
                # Axis coordinates divided by x-t, Y, y, z respectively.
                v = (F(1), F(p,q), F(c[0],q), F(c[1],q))
                e = (F(0), F(1), F(0), F(0))
                space = tuple(q*a-p*b for a,b in zip(v,e))
                time = tuple(l*a+s*b for a,b in zip(v,e))
                verify("recut", q*s+p*l == 1 and space == (q,0,*c) and
                       time == (l,F(1,q),F(l*c[0],q),F(l*c[1],q)))
    # Independent exact Fourier reduction in Z[t]/Phi_q via monic division.
    phi = {1: [-1,1]}
    for q in range(2, 85):
        polynomial = [-1]+[0]*(q-1)+[1]
        for d in range(1,q):
            if q % d == 0:
                polynomial, rem = divide_monic(polynomial, phi[d])
                verify("cyclotomic",not any(rem))
        phi[q] = polynomial
        for k in range(-q, q+1):
            coeff = [0]*q
            for a in range(q):
                coeff[(a*k) % q] += 1
            coeff[0] -= q*(k % q == 0)
            _,rem = divide_monic(coeff,phi[q])
            verify("residue",not any(rem))


def rectangles():
    for a,b,c in product(range(1,9),range(2,10), range(11)):
        if a >= b:
            continue
        r = F(a,b)
        u = F(c,10)/r
        for h in (F(0), F(7,2), F(2**90)):
            v = [r**j*abs(u**j-h) for j in range(5)]
            upper = (1+2*r)*v[3]+(2*r+r*r)*v[2]+r*r*v[1]
            verify("area", v[4] <= upper <= (1+6*r)*max(v[1:4]))
            verify("second-diff", 0 <= u**4-2*u**3+u**2 <= (u**3-2*u**2+u)/r)


def gram():
    for a,b,s,t in product(range(-5,6), range(-5,6), range(1,6), range(1,6)):
        if not a and not b:
            continue
        n = a*a+b*b
        # Unit vector proportional to (a,b) in a diagonal PSD matrix.
        d = F(a*a*s+b*b*t,n)
        variance = F(a*a*s*s+b*b*t*t,n)-d*d
        verify("gram", 0 <= variance <= max(s,t)*d)
        j = F(a*a*s-b*b*t,n)
        jvar = F(a*a*s*s+b*b*t*t,n)-j*j
        if abs(j) <= F(1,2):
            verify("slope", jvar >= F(3,4))
    for a,b,c in product(range(1,8),range(1,8),range(-6,7)):
        # Off-diagonal blocks have zero trace after multiplication by diagonal resolvents.
        if c*c > a*b:
            continue
        s,t = a+2,-b-1
        for z in (F(19),F(-20),F(41,3)):
            det = (z-s)*(z-t)-c*c
            if not det:
                continue
            direct = (2*z-s-t)/det
            block = 1/(z-s)+1/(z-t)
            correction = (2*z-s-t)*c*c/(det*(z-s)*(z-t))
            verify("block", direct-block == correction)
        # The positive pole has a double and a simple contribution.
        residue = -F(t,(s-t)**2)+F(s,(s-t)**2)
        verify("residue2", residue*c*c == F(c*c,s-t))
    # The two roots of -a [[1,1],[1,1]] + iv diag(1,-1) collide at v=a.
    # Pythagorean parameterization samples both sides, including the collision.
    for a in (F(1,16),F(1,128),F(1,2048)):
        for m in range(1,24):
            for n in range(1,m+1):
                c = F(m*m-n*n,m*m+n*n)
                s = F(2*m*n,m*m+n*n)
                for sign in (1,-1):
                    for v,d,xi in ((a*s,a*(1-sign*c),F(0)),(a/s,a,sign*c)):
                        verify("collision-root",
                               (a-d)**2-(v*xi)**2 == a*a-v*v and (a-d)*v*xi == 0)
                        if abs(xi) <= F(1,2):
                            verify("collision-cost",d >= v*v/(2*(2*a+v)))


def genbin(x,k):
    result = F(1)
    for i in range(k):
        result *= (x-i)/(i+1)
    return result


def laurent():
    # [z^-1] exp(z sqrt(1+a^2/z^2) - u z), as a formal series in a^2.
    for n in range(1,24):
        for j in range(2*n):
            k = 2*n-1-j
            computed = (-1)**j*genbin(F(k,2), n)/(factorial(k)*factorial(j))
            closed = F(0) if j % 2 else F((-1)**(j//2)*comb(n-1,j//2),
                                           2**(2*n-1)*factorial(n-1)*factorial(n))
            verify("laurent", computed == closed, (n,j,computed,closed))
        moment = sum(F((-1)**k*comb(n-1,k)*2, 2*k+1) for k in range(n))
        verify("mass", moment/F(2**(2*n-1)*factorial(n-1)*factorial(n)) == F(2,factorial(2*n)))


def contours():
    for a,u in product((.025,.125,.5,.9,1.3),(-.75,-.4,0,.35,.7)):
        closed = exp(-a)*sum(a**(2*n)*(1-u*u)**(n-1)/
                             (2**(2*n-1)*factorial(n-1)*factorial(n)) for n in range(1,28))
        for r in (2.5,3.0,4.5):
            points = [r*cmath.exp(2j*pi*j/256) for j in range(256)]
            answer = sum(z*cmath.exp(-a+z*cmath.sqrt(1+(a/z)**2)-u*z)
                         for z in points)/len(points)
            approx("contour", answer, closed)
    # Invert the displaced Gaussian and triangular factor separately.
    for y,b,t,u in product((2,5,12),(1,3),(.0,.05,.17),(-4.,0.,.25,3.)):
        by = b*y
        step = 16/(512*sqrt(by))
        zs = [-t+1j*(j-256)*step for j in range(512)]
        gauss = sqrt(by/pi)*step*sum(cmath.exp(by*z*z+z*u) for z in zs)
        eta = .3
        h = 2*eta/256
        # Composite Simpson on each smooth half of the even triangular density.
        tri = h/3*sum((1 if j in (0,256) else 2 if j % 2 == 0 else 4)*
                       (1-j/256)/eta*cmath.exp(1j*j*h*u).real for j in range(257))
        sinc = sin(eta*u)/(eta*u) if u else 1
        approx("gaussian", gauss, exp(-u*u/(4*by)))
        approx("sinc", gauss*tri, exp(-u*u/(4*by))*sinc**2, 2e-9)
        approx("sinc4", gauss*tri*tri, exp(-u*u/(4*by))*sinc**4, 4e-9)


def links():
    root = Path(__file__).resolve().parent
    for file, prefix, number in (("Patch.md","P",14),("Split.md","S",14)):
        body = (root/file).read_text()
        labels = re.findall(r"\\tag\{([A-Z]\d+)\}",body)
        verify("labels", labels == [prefix+str(i+1) for i in range(number)], labels)
        for target in re.findall(r"\]\(([^)]+\.md)\)",body):
            verify("links",(root/target).is_file(),target)
        for pair in [(r"\[",r"\]"), (r"\(",r"\)"),(r"\begin{split}",r"\end{split}")]:
            verify("delimiters",body.count(pair[0]) == body.count(pair[1]),pair)


if __name__ == "__main__":
    for test in (cap,cold,recut,rectangles,gram,laurent,contours,links):
        test()
    print("checks", sum(checks.values()), dict(checks))
    print("max floating residuals", residuals)
