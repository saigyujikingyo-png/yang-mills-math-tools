"""Exact finite checks for physical-ward83. No network or local data required."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial


def require(test, name):
    if not test:
        raise ArithmeticError(name)


def cross(i, j):
    return int(i == j)


axes = range(4)
pairs = tuple(combinations(axes, 2))


def ultraviolet():
    for x in [(1, 0, 0, 0), (0, 1, 0, 0), (1, 1, 2, -3), (-3, 4, 7, 2)]:
        radius = sum(t * t for t in x)

        def reflection(i, j):
            return cross(i, j) - Q(2*x[i]*x[j], radius)

        def field(a, b, i, j):
            return (reflection(a, i)*reflection(b, j)
                    - reflection(a, j)*reflection(b, i))

        shear = sum(
            field(1, a, 1, b)*field(2, a, 2, b)
            + field(1, a, 2, b)*field(2, a, 1, b)
            for a, b in product(axes, repeat=2))
        target = 2*(1 - Q(2*(x[1]**2+x[2]**2), radius)
                    + Q(8*x[1]**2*x[2]**2, radius**2))
        require(shear == target, "U1 shear Wick")
        scalar = sum(field(a,b,i,j)**2 for a,b,i,j in product(axes, repeat=4))/8
        require(scalar == 3, "U1 scalar Wick")
        mixed = sum(field(1,a,i,j)*field(2,a,i,j)
                    for a,i,j in product(axes, repeat=3))
        require(mixed == 0, "U1 orthogonal Wick")
    # In the scaled spatial slice, integrate by parts in one then two axes.
    moment1 = Q(1, 2*4)
    moment12 = moment1 / (2*5)
    shear_coefficient = Q(2, 8)*(1-4*moment1+8*moment12)
    sigma = shear_coefficient / factorial(4)
    require(shear_coefficient == Q(3,20), "U3 time coefficient")
    require(sigma == Q(1,160) and sigma / 3 == Q(1,480), "U3 mass coefficient")
    require(Q(1,48)/(sigma/3) == 10, "U3 trace ratio")
    print("U1 U3   shear 3/20, mass 1/480, inverse moment 1/160 (g/pi^2)")


def superpotential():
    # Test every symmetric constant and every independent solenoidal slope.
    rows = tuple((a,b) for a in axes for b in axes if a <= b)
    z = [5, 1, -2, 3]
    count = 0
    for direction in [-1, 0, 1, 2, 3]:
        for i, k in rows:
            if direction == 0 and i == 0:
                continue
            slope = [[[0]*4 for a in axes] for j in axes]
            value = [[0]*4 for a in axes]
            if direction == -1:
                value[i][k] = value[k][i] = 1
            else:
                slope[direction][i][k] = slope[direction][k][i] = 1
                for b in axes:
                    slope[0][0][b] = slope[0][b][0] = -sum(
                        slope[j][j][b] for j in range(1, 4))

            def stress(x,a,b):
                return value[a][b] + sum(x[j]*slope[j][a][b] for j in axes)

            def trace(x):
                return sum(stress(x,a,a) for a in axes)

            def curl(j,b,a):
                return (slope[j][b][a] - slope[b][j][a]
                        - Q(cross(a,b)*sum(slope[j][t][t] for t in axes),3)
                        + Q(cross(a,j)*sum(slope[b][t][t] for t in axes),3))

            def kernel(x,j,a,b):
                return (x[j]*stress(x,a,b)-x[a]*stress(x,j,b)
                        - cross(j,b)*sum(x[l]*stress(x,a,l) for l in axes)
                        + cross(a,b)*sum(x[l]*stress(x,j,l) for l in axes)
                        - Q((cross(a,b)*x[j]-cross(j,b)*x[a])*trace(x),3))

            def derivative(j,a,b):
                plus = z.copy()
                minus = z.copy()
                plus[j] += 1
                minus[j] -= 1
                return (kernel(plus,j,a,b)-kernel(minus,j,a,b))/2

            for a,b in product(axes, repeat=2):
                require(sum(slope[j][j][b] for j in axes) == 0,
                        "S1 conserved inputs")
                require(all(kernel(z,j,a,b) == -kernel(z,a,j,b) for j in axes),
                        "S1 antisymmetry")
                require(sum(derivative(j,a,b) for j in axes)
                        == 2*stress(z,a,b) + sum(z[j]*curl(j,b,a) for j in axes),
                        "S1 all coefficients")
            count += 1
    require(count == 46, "S1 number of independent directions")
    print("S1      all 46 affine divergence-free tensor coefficients")


def polarizations():
    for energy,p,k in [(3,0,0),(5,0,4),(7,2,6),(12,-3,5),(9,4,2)]:
        s = energy**2 - p**2 - k**2
        vec = (energy, p, 0, k)
        metric = (1,-1,-1,-1)

        def transverse(i,j):
            return Q(vec[i]*vec[j],s) - metric[i]*cross(i,j)

        def stress(a,b,c,d):
            return (transverse(a,c)*transverse(b,d)
                    + transverse(a,d)*transverse(b,c)
                    - Q(2,3)*transverse(a,b)*transverse(c,d))

        def curl(i,j,a,k,l,b):
            return (vec[i]*vec[k]*stress(j,a,l,b) - vec[i]*vec[l]*stress(j,a,k,b)
                    - vec[j]*vec[k]*stress(i,a,l,b) + vec[j]*vec[l]*stress(i,a,k,b))

        total = sum(curl(i,j,a,i,j,a) for i,j,a in product(axes,repeat=3))
        y = p**2 + k**2
        require(total == 20*s+40*y+Q(16*y**2,s), "S3 spin sum")
        require(curl(3,0,2,3,0,2) == s+p**2, "D1 parallel")
        require(curl(3,1,2,3,1,2) == k**2+p**2, "D1 perpendicular")
        require(curl(3,0,2,3,1,2) == p*energy, "D1 odd cross term")
    for m in range(7):
        exponent = Q(7,2)+2*m
        require(2*m + Q(1,2)+1-exponent == -2, "D3 inverse moment")
        require(exponent-Q(1,2) == 3+2*m, "D8 threshold")
        require(2*m+Q(3,2)+1-Q(9+4*m,2) == -2, "S4 inverse moment")
    print("S3 D1   spin sum and angular weights, both critical moments")


def cosine():
    for n in range(3, 31):
        q = Q(n*n*(n*n-1),6)
        require(sum(2*(n-j)*j*j for j in range(1,n)) == q, "C8 Fejer")
        for m in range(-12,13):
            x = Q(m,12)
            u = 1-x
            prev, curr = 1,x
            for _ in range(1,n):
                prev,curr = curr,2*x*curr-prev
            difference = 1-n*n*u+q*u*u-curr
            require(difference >= 0, "C8 nonnegative")
            rhs = (1-n*n+Q(3,2)*q + (n*n-2*q)*x + q*(2*x*x-1)/2 - curr)
            require(difference == rhs, "C9 coefficients")
        require(Q(-n*n,2)+Q(n*n,2) == 0, "C8 order 2")
        require(Q(n*n,24)+q/4-Q(n**4,24) == 0, "C8 order 4")
    print("C8 C9   all finite-difference signs on a rational cosine grid")


def shift(x, j):
    return tuple(a+cross(j,i) for i,a in enumerate(x))


def seams():
    # All link angles are integral in units 1/(2*M^2).
    table = {key: val for key,val in zip(pairs,(1,4,-3,2,-2,5))}
    for size in (3,4,5):
        modulus = 2*size**2

        def link(x, k):
            y = tuple(a % size for a in x)
            return sum(2*val*(cross(j,k)*y[i]
                       - cross(i,k)*int(y[i]==size-1)*size*y[j])
                       for (i,j),val in table.items())

        def radial(x,k):
            return sum(val*(cross(k,j)*x[i]-cross(k,i)*x[j])
                       for (i,j),val in table.items())

        for x in product(range(size),repeat=4):
            for (i,j),v in table.items():
                face = link(x,i)+link(shift(x,i),j)-link(shift(x,j),i)-link(x,j)
                require((face-2*v) % modulus == 0, "L6 seam")
        phases = {(-1,)*4: 0}
        for x in product(range(-1,3),repeat=4):
            for j in axes:
                if x[j] == 2:
                    continue
                y = shift(x,j)
                diff = (phases[x]+link(x,j)-radial(x,j)) % modulus
                require(phases.setdefault(y,diff)==diff, "L6 radial gauge")
    print("L6      exact periodic Abelian flux and local radial gauge across seams")


def rank(matrix):
    rows = [[Q(v) for v in row] for row in matrix]
    k = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(k,len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[k],rows[pivot] = rows[pivot],rows[k]
        for i in range(k+1,len(rows)):
            c = rows[i][col]/rows[k][col]
            rows[i] = [x-c*y for x,y in zip(rows[i],rows[k])]
        k += 1
    return k


def dictionary():
    directions = [[cross(a,i) for i in range(6)] for a in range(6)]
    common = directions.copy()
    for i,j in combinations(range(6),2):
        v = [cross(i,k)+cross(j,k) for k in range(6)]
        directions.append(v)
        if set(pairs[i]).intersection(pairs[j]):
            common.append(v)

    def flatten(v):
        return [v[i]*v[j] for i in range(6) for j in range(i,6)]
    require(rank([flatten(v) for v in directions]) == 21, "L6 full basis")
    require(rank([flatten(v) for v in common]) == 18, "L5 Hessian")
    # On [0,1], remove the optimal affine terms from y^2.
    coeff = [Q(1,6), -1, 1]
    def dot(i,j):
        return Q(1,1+i+j)
    require(all(sum(c*dot(i,j) for i,c in enumerate(coeff)) == 0 for j in (0,1)),
            "N4 affine projection")
    require(sum(a*b*dot(i,j) for i,a in enumerate(coeff)
                for j,b in enumerate(coeff)) == Q(1,180), "N4 half ball")
    print("L5 N4   ranks 21, 18 and half-interval quadratic residual 1/180")


def perturbations():
    # Two groups with different directions. Couple their perturbation to all signs.
    sizes = [6,5]
    vectors = [(100+i,i-3) for i in range(sizes[0])]
    vectors += [(i-2,98+i) for i in range(sizes[1])]
    histogram = {}
    for signs in product((0,1),repeat=len(vectors)):
        nonlinear = (-1)**sum(i*e for i,e in enumerate(signs))
        point = tuple(sum(bit*x[j] for bit,x in zip(signs,vectors))
                      + (2*j-1)*nonlinear for j in (0,1))
        cell = tuple(x//12 for x in point)
        histogram[cell] = histogram.get(cell,0)+1
    require(max(histogram.values()) <= comb(6,3)*comb(5,2), "A1 split chains")
    for d in range(1, 9):
        discarded = 2*d+5-2*d-2
        require(discarded == 3, "A3 discarded exponent")
        require(Q(d*(2*d+5),2)+Q(d,2) == d*(d+3), "A3 coin exponent")
    print("A1 A3   two-direction chain with nonlocal correction, exponent audit")


def random_cut():
    columns = [(1,2), (2,-1), (3,1), (-1,1), (-2,3)]
    n = len(columns)
    g = [[sum(a*b for a,b in zip(x,y)) for y in columns] for x in columns]
    trace = sum(g[i][i] for i in range(n))
    signs = list(product((-1,1),repeat=n))
    for e in signs:
        lhs = sum(e[i]*e[j]*g[i][j] for i in range(n) for j in range(n)) - trace
        rhs = sum(4*e[i]*e[j]*g[i][j] for cut in signs
                  for i in range(n) for j in range(n) if cut[i]==1 and cut[j]==-1)
        require(rhs==len(signs)*lhs, "F4 random cut factor")
    require(Q(16,64**2)-Q(1,2*64)==-Q(1,256), "F4 Markov exponent")
    for half in (1, 3, 7):
        n = 4*half+5
        values = [(i+1)**2-3*i for i in range(n)]
        # Exact finite version of the path estimate on a partitioned ring.
        lhs = sum(max(abs(values[(x+j)%n]-values[x])**2
                      for j in range(-half,half+1)) for x in range(n))
        rhs = 2*half**2*sum((values[(x+1)%n]-values[x])**2 for x in range(n))
        require(lhs<=rhs, "F3 path estimate")
    print("F3 F4   discrete paths, cut factor four, tail exponent -1/256")


if __name__ == "__main__":
    ultraviolet()
    superpotential()
    polarizations()
    cosine()
    seams()
    dictionary()
    perturbations()
    random_cut()
    print("physical-ward83 finite checks passed")
