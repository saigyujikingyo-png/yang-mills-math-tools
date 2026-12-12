"""Offline verification of (E1) to (E54). Run with python3 -IB check.py."""

from fractions import Fraction as F
from itertools import combinations, product
from math import cos, pi, sqrt
from pathlib import Path
from random import Random
from runpy import run_path

B = run_path(str(Path(__file__).with_name("bounds.py")))
rnd = Random(82)


def need(ok, name):
    if not ok:
        raise ArithmeticError(name)


def exact_constants():
    need(F(9*9*6, 16*16) < F(9, 4), "E2 k=1")
    need(F(9*9*6, 16*16*2) < 1, "E2 k=2")
    need(F(14, 319)-F(101*33, 100*999) > F(1, 100), "E40")
    for j in range(50, 71):
        b = F(j, 100)
        e = 1-2*b*b
        h = b-2*b**3/3
        v = h/(1-e)+(F(1, 3)-h)/(1+e)-F(1, 3)
        need(v == e*b*(3+2*b)/(3*(1-e)*(1+b)), "E4 exact secant")
        need(v >= F(4, 9)*e/(1-e), "E4 margin")
    for alpha, tau in [(F(3, 50), F(1, 100)), (F(1, 10), F(1, 30))]:
        rho = 9*alpha/10
        need(F(27, 20)*alpha > alpha+tau, "E31 margin")
        need(F(2, 3)+tau <= F(7, 10), "E25 open inequality")
        need(F(1, 4)-rho > F(1, 8), "E34 long arcs")
        if alpha == F(3, 50):
            need(2*rho < F(1, 8), "E35 C")
        else:
            need(rho+tau < F(1, 8), "E35 D/E36")
    need(F(27, 20)*F(1, 8) < F(1, 5), "E27 spectral extension")
    # Secant bound (E51)–(E54) on exact convex quadratics.
    for j in range(1, 61):
        q = F(j,60)
        for s in [F(1,10), F(3,5), F(1)]:
            fi = (1-q)**2
            ratio = (s-fi)/q
            need(ratio <= 2*s, "E52 convex envelope")
            new = (q+1)/2
            need((s-(1-new)**2)/new >= ratio-(new-q), "E54 secant shift")
    # D4 triality on the complete signed root table.
    had = ((1,1,1,1), (1,1,-1,-1), (1,-1,1,-1), (1,-1,-1,1))
    roots = {p for p in product([-1,0,1], repeat=4) if sum(x*x for x in p) == 2}
    need({tuple(F(sum(a*b for a,b in zip(row,x)), 2) for row in had)
          for x in roots} == roots, "D4 triality")


def harmonic_test():
    # Exact cosines and sines by rational parametrisation of the circle.
    def cs():
        q = F(rnd.randrange(-100,101), rnd.randrange(1,100))
        return (1-q*q)/(1+q*q), 2*q/(1+q*q)
    count = 0
    for r in range(3, 13):
        for _ in range(30):
            a, b = cs()
            u, v = cs()
            P, Y = a*a-b*b, u*u-v*v
            A, D = 1-P, 1-Y
            cp, cm = 2*(b*u+a*v)**2, 2*(b*u-a*v)**2
            E = D+F(r-2,4)*(cp+cm-2*A+2*D)
            need(E >= D and (r+3)*(E+cm) >= (r-1)*cp, "E20")
            need((r-1)*A+cp+cm+E == r*(A+D)/2+F(r+2,4)*(cp+cm), "E20 potential")
            need(F(r-1,r+3) >= F(r-1,2*r), "E21 case one")
            need(2*(A+D) >= cp and 2*(r-1) >= r+1, "E21 cases two and three")
            count += 1
        for k in [r-1, r+1]:
            for _ in range(8):
                vec = [cs() for _ in range(r)]
                terms = [v[0] for v in vec]
                blocks = [[i,r-1-i] for i in range(r//2)]
                if r%2:
                    blocks.append([r//2])
                full = sum(4*(1-a*b) for a,b in combinations(terms,2))
                if k == r+1:
                    full += 4*sum(1-a*a for a in terms)
                means = [sum(terms[i] for i in ids)/len(ids) for ids in blocks]
                between = 2*sum(len(blocks[i])*len(blocks[j])*(means[i]-means[j])**2
                                for i,j in combinations(range(len(blocks)),2))
                val = 0
                for ids in blocks:
                    a = terms[ids[0]]
                    if len(ids)==1:
                        val += 2*k*(1-a*a)
                        continue
                    b = terms[ids[1]]
                    val += 2*r*(1-a*b)+(2*k-r)*(2-a*a-b*b)
                need(full == val+between, "E14 and E15")
    return count


def sector_test():
    # Exact two-block Schur complement with the two regularising subtractions.
    a,b,c = F(9,10),F(2,25),F(1,5)
    for s in (F(1,2), F(-1,2), F(13,12)):
        N = 1/(s-c)
        R = a+b*b*N
        S = 1/(s-R)
        det = (s-a)*(s-c)-b*b
        lhs = (2*s-a-c)/det-2/s-(a+c)/s**2 - (N-1/s-c/s**2)
        rhs = (R-a+S*R**2)/s**2 + S*b*b*N**2
        need(lhs == rhs, "E30 trace signs")
    def circle_count(n):
        # Non-real resolvents, radius 1/2.
        import cmath
        nodes = [0.5*cmath.exp(2j*pi*j/192) for j in range(192)]
        def atom(s):
            v = 1/(s-float(c))
            w = float(a)+float(b)**2*v
            z = 1/(s-w)
            return s**(n+1)*((w-float(a)+z*w*w)/s**2+z*float(b)**2*v*v)
        return sum(atom(s) for s in nodes)/len(nodes)
    lower = float(a+c-sqrt(float((a-c)**2+4*b*b)))/2
    for n in range(2,9):
        need(abs(circle_count(n)-(lower**n-float(c)**n)) < 1e-13, "E30 integral")


def angular_checks():
    tests = 0
    for box in [(4,4,4), (4,8,8), (16,4,4)]:
        m = 32
        samples = B["phi_table"](box,m)
        def angle(k, side):
            k %= 2*m
            return samples[min(k,2*m-k)][side]
        for i in range(m):
            for j in range(i):
                # Interval proof of E41 on every elementary rectangle of this mesh.
                left = angle(i+j,1)+angle(i+j+2,1)+2*angle(i-j,1)
                right = 2*angle(i+j+1,0)+angle(i-j-1,0)+angle(i-j+1,0)
                need(left < right,"E41 discrete")
                tests += 1
        for p in range(1,m+1):
            for d in range(1,min(p,m-p)+1):
                if (p+d)%2 or p==d:
                    continue
                need(angle(p,0)+angle(d,0)+angle(p-d,0) >
                     2*angle((p+d)//2,1),"E7 strict")
        # Floating samples compare independently computed Laplace eigenvalue sums.
        from math import asinh, sin, fsum
        l,y,z = box
        def exact(k):
            return fsum(2*asinh(sqrt(sin(pi*(i+k/(2*m))/l)**2+
                                       sin(pi*j/y)**2+sin(pi*t/z)**2))
                        for i,j,t in product(range(l),range(y),range(z)))
        base = exact(0)
        for j, pair in enumerate(samples):
            need(pair[0] <= pair[1] and pair[1]-pair[0] < F(1,10**12),
                 "dispersion interval")
            need(abs(exact(j)-base-float(sum(pair)/2)) < 1e-11, "modal cross check")
        # Numerical quadrature only for the E2 sanity check. The proof is analytic.
        phi = [float(sum(v)/2) for v in samples]
        for q in (0.15,0.45,0.75):
            lam = q*phi[-1]
            def r(v):
                return sqrt(2*max(0,v))
            losses = [r(phi[2*j]-lam)-r(phi[2*j]-lam-max(0,lam-2*phi[j]))
                      for j in range(1,m//2+1)]
            need(min(losses) >= -1e-12, "E1 delayed slope")
    return tests


def numerical_certificate():
    for n in range(2,33):
        for _ in range(5):
            row = [None if rnd.randrange(3)==0 else rnd.randrange(80) for _ in range(n)]
            c = rnd.randrange(8)
            direct = [min((x+c*(k-j)**2 for j,x in enumerate(row) if x is not None),
                          default=None) for k in range(n)]
            need(B["hull"](row,c)==direct, "integer distance transform")
    # Compare the entire tensor calculation to a direct all-pairs minimisation.
    m = 8
    for fam,r in [("B",2),("C",3),("C",4)]:
        weights = B["group"](fam,r)[2]
        states = [s for s in product(range(m+1),repeat=len(weights))
                  if all(a>=b for a,b in zip(s,s[1:]))]
        def expand(s):
            return tuple(z for z,k in zip(s,weights) for _ in range(k))
        def wall(s):
            if fam=="B":
                return s[0]==m
            return all(a+b==m for a,b in zip(expand(s),expand(s)[::-1]))
        table = [rnd.randrange(30) for _ in range(m+1)]
        cost = {s:B["root_cost"](fam,expand(s),table) for s in states}
        v = {s:0 for s in states if wall(s)}
        for _ in range(3):
            v = {s:cost[s]+min(value+cost[t]+7*sum(k*(a-b)**2 for k,a,b in
                      zip(weights,s,t)) for t,value in v.items()) for s in states}
        need(min(v.values())==B["lattice_min"](fam,weights,3,m,table,7), "full DP")
    box = (16,4,4)
    for fam,r,N,M in [("B",2,20,64),("C",3,8,32),("C",4,20,64)]:
        interval = B["action"](fam,r,box,3,N,M)
        anchor = B["anchors"](fam,r,box,M)
        need(0 < interval[0] < interval[1] < anchor[0][0], "E49 strict loss")
        print(f"{fam}{r} half-grid N={N} M={M}  I(3) {B['outward'](interval)}")
    for m in (4,16,64,256):
        vals = B["anchors"]("B",2,(m,4,4),2)
        need(vals[3][1]==F(3,2), "E50 upper")
        if m>=16:
            need(vals[3][0] > F(1497,1000), "E50 lower")
        print(f"B2 ({m},4,4) T#/T {B['outward'](vals[3])}")
    interval = B["threshold"]("C",2,(16,4,4),F(1,20))
    need(interval[1]-interval[0]<=F(1,20), "E50 threshold")
    print("C2 (16,4,4) T# time at gamma=1",B["outward"](interval))


if __name__ == "__main__":
    exact_constants()
    sector_test()
    print("exact E20 harmonic checks",harmonic_test())
    print("certified E41 grid rectangles",angular_checks())
    numerical_certificate()
    print("OK")
