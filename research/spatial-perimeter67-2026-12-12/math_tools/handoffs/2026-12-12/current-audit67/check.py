"""Deterministic checks for the finite-lattice calculations.  Python stdlib only."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import cos, factorial, fsum, log, pi, sin, sqrt

def endpoint_modes():
    # Translation group Z/23; multiplication by cos(x) shifts by +-1.
    # Fourier eigenvalues 4^-|j| yield a positive kernel by the triangle inequality.
    degree, size, p = 10, 23, 2
    modes = range(-(size // 2), size // 2 + 1)

    def shift(j):
        return (j + size // 2) % size - size // 2

    def multiply(v, sign):
        out = [Counter() for _ in range(degree + 1)]
        for n, coeff in enumerate(v):
            tmp = coeff
            for k in range(degree - n + 1):
                factor = F(sign**k, factorial(k))
                nxt = Counter()
                for j, value in tmp.items():
                    out[n+k][j] += value * factor
                    nxt[shift(j+1)] += value / 2
                    nxt[shift(j-1)] += value / 2
                tmp = nxt
        return out

    def series(project):
        v = [Counter({0: F(1)})] + [Counter() for _ in range(degree)]
        for _ in range(3):
            v = multiply(v, -1)
            for coeff in v:
                for j in coeff:
                    coeff[j] /= 4**abs(j)
            v = multiply(v, 1)
            if project:
                for coeff in v:
                    for j in modes:
                        if abs(j) > 2*p:
                            coeff[j] = F(0)
        return [a[0] for a in v]

    full, cut = series(False), series(True)
    assert full[:2*p+1] == cut[:2*p+1]
    assert full[:10] == cut[:10] and full[10] != cut[10]
    print("cyclic projection: fourth moment", full[4]*factorial(4),
          "first disagreement at order 10:", full[10]-cut[10])


def bridge():
    wrong = 0
    for x in [F(1, 2), F(3, 4), F(9, 10)]:
        for b in range(3, 12):
            for w in range(1, b):
                sinh_ratio = (x**(w-b)-x**(b-w))/(x**(-b-w)-x**(b+w))
                norm = 1 - sinh_ratio
                good = (1-x**(2*w))*(1+x**(2*b))/(1-x**(2*(b+w)))
                old = (1-x**(2*w))*(1-x**(2*b))/(1-x**(2*(b+w)))
                assert norm == good and old != good
                wrong += 1
    print("Dirichlet identity:", wrong, "rational checks reject the minus sign")


def tagged_occupancy():
    shape = (5, 4, 3)
    vertices = list(product(*(range(n) for n in shape)))
    def layer(x, s):
        return [z for z in vertices if max(abs(u-v) for u,v in zip(x,z)) <= s]

    def route(x, z):
        cur = list(x)
        for j in range(3):
            d = 1 if z[j] >= cur[j] else -1
            while cur[j] != z[j]:
                v = tuple(cur)
                cur[j] += d
                yield tuple(sorted((v, tuple(cur))))

    worst = F(0)
    for x in [(0, 0, 0), (4, 3, 2), (1, 2, 1)]:
        last = [x]
        for s in (1, 2, 4, 8):
            nxt = layer(x,s)
            occ = Counter()
            for a in last:
                for c in nxt:
                    edges = list(route(a,c))
                    assert len(edges) == len(set(edges))
                    occ.update(edges)
            n = len(last)*len(nxt)
            sq = sum(F(v,n)**2 for v in occ.values())
            worst = max(worst, s*sq)
            assert s*sq <= 64 and max(occ.values())*s*s <= 64*n
            last = nxt
    # A repeated link and its inverse with one common noise would give 1.
    # Independent tag noises, each with real mean 3/5, give 9/25 instead.
    values = [(3, 4), (3, -4)]
    common = sum(F(a*a+b*b, 50) for a,b in values)
    split = sum(F(a*c+b*d, 100) for a,b in values for c,d in values)
    assert common == 1 and split == F(9,25)
    print("tagged paths: max scale times occupancy square", worst, "noise", common, split)


def transpose(a):
    return [list(row) for row in zip(*a)]

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def mm(a,b):
    bt = transpose(b)
    return [[dot(u,v) for v in bt] for u in a]

def minus(a,b):
    return [[x-y for x,y in zip(u,v)] for u,v in zip(a,b)]

def ident(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def determinant_inverse(a):
    n = len(a)
    tmp = [row[:] + eye for row,eye in zip(a,ident(n))]
    det = 1
    for j in range(n):
        k = max(range(j,n), key=lambda i:abs(tmp[i][j]))
        if k != j:
            tmp[k],tmp[j] = tmp[j],tmp[k]
            det = -det
        val = tmp[j][j]
        assert abs(val) > 1e-12
        det *= val
        tmp[j] = [x/val for x in tmp[j]]
        for i in range(n):
            if i != j:
                tmp[i] = [x-tmp[i][j]*v for x,v in zip(tmp[i],tmp[j])]
    return det, [row[n:] for row in tmp]

def scale(t,v):
    return [t*x for x in v]

def normalize(v):
    return scale(dot(v,v)**(-.5),v)

def qmul(x,y):
    a,b,c,d = x
    e,f,g,h = y
    return [a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f]

def qstar(x):
    return [x[0],-x[1],-x[2],-x[3]]

def qexp(x):
    t = sqrt(dot(x,x))
    return [cos(t)] + scale(sin(t)/t if t else 1, x)

def qlog(q):
    from math import atan2
    v = q[1:]
    t = sqrt(dot(v,v))
    return scale(atan2(t,q[0])/t if t else 1, v)

def jacobian(fun, at, step=2e-6):
    def shift(j,t):
        return [v+(t if i==j else 0) for i,v in enumerate(at)]
    return transpose([[ (a-b)/(2*step) for a,b in
                        zip(fun(shift(j,step)),fun(shift(j,-step)))]
                        for j in range(len(at))])

def gauge_jacobian():
    # A four-cycle and diagonal; anchor vertices 0, 2.
    edges = [(0,1),(1,2),(2,3),(0,3),(0,2)]
    anchor = [0,0,2,2]
    free = (1,3)
    paths = [[()],[(1,), (5,-2), (4,-3,-2)],
             [(5,), (1,2), (4,-3)], [(4,), (5,3), (1,2,3)]]
    one = [1.,0.,0.,0.]

    def means(links):
        result = []
        for family in paths:
            vec = [0.]*4
            for walk in family:
                q = one
                for j in walk:
                    h = links[abs(j)-1]
                    q = qmul(q,h if j>0 else qstar(h))
                vec = [v+w/len(family) for v,w in zip(vec,q)]
            result.append(vec)
        return result

    def gauge(links,ks):
        return [qmul(qmul(ks[i],link),qstar(ks[j])) for (i,j),link in zip(edges,links)]

    def vector(links):
        return [v for q in links for v in qlog(q)]

    def constraints(a):
        vals = means([qexp(a[j:j+3]) for j in range(0,len(a),3)])
        return [v for i in free
                for v in qmul(vals[i],qstar(normalize(vals[anchor[i]])))[1:]]

    raw = [qexp([.015*sin(7*i+3*j+.31) for j in range(3)]) for i in range(5)]
    kicks = [one,one,qexp([.013,.005,-.004]),one]
    k = [qmul(kicks[anchor[i]],normalize(t)) for i,t in enumerate(means(raw))]
    links = gauge(raw,k)
    a = vector(links)
    assert max(map(abs,constraints(a))) < 1e-12

    def gauge_direction(phi):
        ks = [one,qexp(scale(-1,phi[:3])),one,qexp(scale(-1,phi[3:]))]
        return vector(gauge(links,ks))
    p = jacobian(gauge_direction,[0.]*6)
    cp = jacobian(constraints,a)
    d = [[((j==v)-(i==v))*(color==h) for v in free for h in range(3)]
         for i,j in edges for color in range(3)]
    normal = []
    for col in transpose(d) + ident(len(d)):
        vec = list(col)
        for u in normal:
            coeff = dot(u,vec)
            vec = [v-coeff*w for v,w in zip(vec,u)]
        if dot(vec,vec)>1e-12:
            normal.append(normalize(vec))
    assert len(normal) == 15
    horizontal = transpose(normal[6:])
    cd_det,cd_inv = determinant_inverse(mm(cp,d))
    tangent = minus(horizontal,mm(d,mm(cd_inv,mm(cp,horizontal))))
    jac = abs(determinant_inverse([x+y for x,y in zip(tangent,p)])[0])
    predicted = sqrt(determinant_inverse(mm(transpose(d),d))[0])
    predicted *= abs(determinant_inverse(mm(cp,p))[0]/cd_det)
    assert abs(jac-predicted) < 1e-9
    assert max(abs(x) for row in mm(cp,tangent) for x in row) < 1e-9
    print("SU(2) section Jacobian",format(jac,".10f"),"direct error",abs(jac-predicted))


def cancellation():
    for n in [F(7),F(31),F(73)]:
        gram = [[F(i==j)-1/n for j in range(int(n-1))] for i in range(int(n-1))]
        det,_ = determinant_inverse(gram)
        assert det == 1/n
    for m in [F(4),F(16),F(64)]:
        for ratio in [F(1),F(2),F(16)]:
            n = ratio*m**4
            # Squared volume, k=1.
            assert n**-1*m**-4*(n/m**2)**4 == ratio**3
    for d,k,z in [(3,1,1),(8,4,1),(8,2,2),(14,4,1)]:
        assert d-k >= 2*z and ((d-k == 2*z) == (d==3))
    print("quotient and low-mode normalization: exact")


def commutator():
    def tr(m):
        return sum(m[i][i] for i in range(len(m)))
    def comm(a,b):
        return minus(mm(a,b),mm(b,a))
    for n in [2,3,4]:
        for t in range(19):
            a,b,c = [[[((i*j+3*(i+j)+1)*(17*t+11*k+7))%23-11 for i in range(n)]
                       for j in range(n)] for k in [1,2,3]]
            lhs = tr(mm(mm(a,a),mm(b,c))) + tr(mm(mm(a,a),mm(c,b)))
            lhs -= 2*tr(mm(mm(a,b),mm(a,c)))
            assert lhs == -tr(mm(comm(a,b),comm(a,c)))
    print("fourth-order commutator: 57 integer trace tests")


def shifted_determinant():
    # Scalar and shifted scalar grids, plus a two-colour noncommuting example.
    diff = []
    for m in (4,6,8,12,16):
        theta = (.73,1.17,-.94,.29)
        b = (.27/m,-.18/m,.11/m,.21/m)
        grid = [[2*pi*j/m for j in range(m)] for _ in range(4)]
        base,shift,noncomm = [],[],[]
        for p in product(*grid):
            lam = 4*sum(sin(t/2)**2 for t in p)
            if lam:
                base.append(log(lam))
                diag = sum(2-2*cos(v)*cos(w) for v,w in zip(p,b))
                x = 2*sum(sin(p[i])*sin(b[i]) for i in (0,2))
                z = 2*sum(sin(p[i])*sin(b[i]) for i in (1,3))
                noncomm.append(log(diag*diag-x*x-z*z)-2*log(lam))
            shift.append(log(4*sum(sin((v+t/m)/2)**2 for v,t in zip(p,theta))))
        residual = fsum(base)-fsum(shift)-2*log(m)
        diff.append(residual)
        print("m =",m,"zero-mode residual %.8f, noncommuting residual %.8f" %
              (residual,fsum(noncomm)))
        assert abs(fsum(noncomm)) < .5
    assert max(diff)-min(diff) < .5
    # Reversing the subtraction creates a growing 4 log m variation.
    assert diff[-1]-diff[0]+4*log(16/4)>5

def mass_variation():
    # Along a constant field, let the high-mode precision be I+tA+t^2 B.
    # Three-point quadrature integrates all fourth moments of two Gaussians.
    law = [(0,F(2,3)), (1,F(1,6)), (-1,F(1,6))]
    for j in range(1,10):
        a,b,c = F(j,7),F(j-4,5),F(1-j,9)
        r,s,u = F(j+1,3),F(j,11),F(5-2*j,7)
        first = second = quartic = F(0)
        for (x,p),(y,q) in product(law,repeat=2):
            # The standard-normal nodes are sqrt(3) times x and y.
            h3 = 3*(a*x*x+2*b*x*y+c*y*y)/2
            h4 = 3*(r*x*x+2*s*x*y+u*y*y)
            first += p*q*h3
            second += p*q*h3*h3
            quartic += p*q*h4
        exact = -(r+u)/2 + (a*a+2*b*b+c*c)/4
        assert exact == (second-first**2-quartic)/2
        assert first != 0  # An uncentered second moment gives the wrong result.
    print("constant covariance variation: nine rational Hessian tests")


def orbit_tube():
    # SU(2) acting by rotations; spatial tuple (a*e1,b*e2,c*e3).
    from math import erf
    cases = [(0,0,0), (1,0,0), (1,1,0), (.3,.4,.5), (1,1e-7,0)]
    worst = 0
    for tau in [1,.1,.001,1e-7]:
        for ratio in [1,3,20]:
            rho = ratio*tau
            for x in cases:
                sig = [sqrt(sum(v*v for i,v in enumerate(x) if i!=j)) for j in range(3)]
                factor = 1.
                for y in sig:
                    integral = sqrt(pi)*tau*erf(y/tau)/y if y else 2
                    factor *= integral*(1+y/rho)
                assert factor <= (2+sqrt(pi))**3+1e-10
                worst = max(worst,factor)
    # The fixed points of a nontrivial rotation lie on one axis.  There can
    # be two residual orbits, even though the connected stabilizer acts trivially.
    a = [F(3),F(2),F(-1)]
    for b in ([2,3,4],[-3,-2,1],[1,0,2]):
        d2 = dot(a,a)+dot(b,b)-2*abs(dot(a,b))
        assert d2 == min(sum((x-sign*y)**2 for x,y in zip(a,b)) for sign in [1,-1])
    print("SU(2) orbit net times temporal Gaussian, max",format(worst,".7f"))


def root_alignment():
    # Use commuting background holonomies.  Conjugate each by small
    # noncommuting root displacements, then use a single joint rotation.
    dirs = [[.3,.4,-.7],[-.3,.2,.6],[.1,-.4,.2]]
    avg = [sum(c)/len(c) for c in zip(*dirs)]
    base = [qexp([0,0,x]) for x in [.5,.1,-.35]]
    def conjugate(g,x):
        return qmul(qmul(g,x),qstar(g))
    def err(t):
        total = raw = 0
        for b in base:
            vals = [conjugate(qexp(scale(t,v)),b) for v in dirs]
            y = [sum(c)/len(c) for c in zip(*vals)]
            ref = conjugate(qexp(scale(t,avg)),b)
            total += sum((a-d)**2 for a,d in zip(y,ref))
            raw += sum((a-d)**2 for a,d in zip(y,b))
        return sqrt(total),sqrt(raw)
    e1,raw1 = err(.001)
    e2,raw2 = err(.0005)
    assert 3.99 < e1/e2 < 4.01 and 1.99 < raw1/raw2 < 2.01
    print("halving displacement: quotient %.6f, raw %.6f" % (e1/e2,raw1/raw2))


def kernel_shells():
    # Nonuniform positive Gram kernel.  All probabilities are rational.
    n = 23
    def dist(i,j):
        return min(abs(i-j),n-abs(i-j))
    b = [[F(1+(i*j+7)%5,(1+dist(i,j))**4) for i in range(n)] for j in range(n)]
    a = mm(b,transpose(b))
    z = sum(dot(row,row) for row in a)
    f = [F((i*i+7*i+3)%13-5,7) for i in range(n)]
    accum = F(0)
    for radius in [1,2,4,8,16]:
        part = [[x if ((dist(i,j)<=1 and radius==1) or
                        (radius>1 and radius//2 < dist(i,j)<=radius)) else F(0)
                 for j,x in enumerate(row)] for i,row in enumerate(a)]
        mass = [dot(row,row) for row in part]
        upper = max(sum(mass[i] for i in range(n) if dist(i,k)<=radius) for k in range(n))
        assert sum(dot(row,f)**2 for row in part) <= upper*dot(f,f)
        accum += sum(mass)
    assert accum == z
    print("joint small-ball shell bound: five exact rational blocks")


def axial_extension():
    for n in [7,37,97]:
        ratios = [1.] + [(.2+.75*((11*i+3)%n)/n) for i in range(1,n)]
        def free(x):
            return -2*x + log(fsum(t**x for t in ratios))
        intercept = free(1)+2
        pair = 2*free(1)-free(2)
        assert pair >= intercept-1e-12
        for x in [2,3,11,100]:
            lower = free(2)+(x-2)*(free(2)-free(1))
            upper = -2*x+intercept
            assert lower-1e-10 <= free(x) <= upper+1e-10
        sq = sum(t*t for t in ratios)
        threshold = sq/(2*sum(ratios))
        kept = [t for t in ratios if t>=threshold]
        assert len(kept) >= sum(t*t for t in kept) >= .5 * sq
    print("leading eigenvalue and affine extrapolation: three finite spectra")

if __name__ == "__main__":
    endpoint_modes()
    bridge()
    tagged_occupancy()
    gauge_jacobian()
    cancellation()
    commutator()
    shifted_determinant()
    mass_variation()
    orbit_tube()
    root_alignment()
    kernel_shells()
    axial_extension()
