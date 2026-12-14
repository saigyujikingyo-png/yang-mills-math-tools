"""第 103 轮的有限校验。仅用标准库，不读取或写入文件。"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import exp, expm1, fsum, log, pi, sqrt, cos


def projection():
    """圆上字符 f_j(x)=exp(ijx)，以概率 Haar 归一。"""
    # 3/4>1/sqrt(2), hence 1+c-4/16>1.
    assert F(3, 4) ** 2 > F(1, 2)
    total = 0
    for size in range(1, 9):
        for marks in combinations(range(1, 9), size):
            pairs = Counter(a + b for a, b in product(marks, repeat=2))
            q = {j: F(k, size) for j, k in pairs.items()}
            assert sum(q.values()) == size and max(q.values()) <= 1
            collision = sum(q.get(m, 0) for m in marks)
            assert 2 * collision**2 <= size**2
            assert sum(j*j*w for j, w in q.items()) <= 4*sum(j*j for j in marks)
            # Finite lattice cyclic subgroup, diagonal temporal random walk.
            p = 37
            assert not ({(i+j) % p for i, j in product(marks, repeat=2)}
                        & ({0} | {(-m) % p for m in marks}))
            cost = lambda j: 0.5 * (1-cos(2*pi*j/p))
            assert fsum(cost(j)*float(w) for j, w in q.items()) <= (
                4*fsum(cost(j) for j in marks) + 1.e-13)
            total += 1
    print("positive-character windows", total)


def pressure():
    assert 2*8*32*16 == 8*1024
    assert 1-F(4,8)**2-F(4,32)**2 == F(47,64)
    assert F(32**4,1024) == 1024
    # R2: 4/r >= 4/3. Loss <= 4*delta*g(2) <= 32*delta*a_prev.
    for j in range(1, 101):
        delta = F(j,100)
        r = 1+2*delta
        assert 4/r >= F(4,3)
        assert 8*(1-1/r + 2*delta) <= 32*delta
    assert F(47,64)*4 == F(47,16)
    print("pressure constants", F(47,64), F(47,16), "time loss", 128)


def axis_ratio(x, y, left):
    v = F(x-left,y-left)
    return max(v, 1/v)


def geometry():
    def box(t, X):
        return tuple(sorted((t, *X)))
    def volume(data):
        value = F(1)
        for a in data:
            value *= a
        return value
    minimum = [100]*6
    for i in range(257):
        t = 24+F(i,32)
        current = box(t, (4,8,32))
        for j, (x, others) in enumerate(((32, (4,8)), (8, (4,64)), (4, (16,64)))):
            v = t/(2**j)
            assert current == box(x, (v,*others))
            new = box(v/2, (2*x,*others))
            assert volume(new) == volume(current)
            # (v/2,x),(0,2x) -> (v,0),(v/2,x), determinant one.
            a, b = (v/2,x), (0,2*x)
            assert (2*a[0]-b[0], 2*a[1]-b[1]) == (v,0)
            current = new
        assert current == box(2*(t/16), (8,16,64))
        ratios = [
            (t/2)/axis_ratio(32,64,16),
            32/axis_ratio(32,t,12),
            (t/4)/(axis_ratio(8,16,1)*axis_ratio(32,64,4)),
            8/(axis_ratio(8,t/2,1)*axis_ratio(32,64,4)),
            t/16, 2/axis_ratio(8,t/4,1),
        ]
        minimum = list(map(min, minimum, ratios))
    assert min(minimum) == F(98,75) > F(5,4)
    assert F(20,16) == F(5,4)
    print("six retained times", *minimum)


def heat():
    # Exact three-point identity at 1, 33/2 and 32: here p=x^2.
    X = [F(1), F(3,4), F(2,3), F(1,3)]
    a,b,c = (sum(x**j for x in X) for j in (2,33,64))
    assert a*c > b*b
    # Identity with the positive scalar y cleared of square roots.
    for y in (F(1), F(7,5), F(11,2)):
        assert sum(x**2*(1-y*x**31)**2 for x in X) == a-2*b*y+c*y*y
    for j in range(1,1001):
        x = F(j,500)
        assert x**2*(1-x*x)**2 <= x**2*(1-x**31)**2
    # Spectral trial bound on the compact heat circle.
    for length in (0.008,0.05,0.2,1,2,5,10):
        w = [length*i*i for i in range(-350,351)]
        def K(t):
            return fsum(exp(-t*z) for z in w)
        a, b, c = K(1), K(16.5), K(32)
        d = log(a)-log(c)
        alpha = d/31
        J = (log(a)+log(c))/2-log(b)
        assert abs(fsum(exp(-z)*expm1((d-31*z)/2)**2 for z in w)
                   + 2*a*expm1(-J)) < 1e-10
        C = 1-1/sqrt(2)
        v = 0.09
        mult = (1+exp(v+(3*alpha+5*v)/C)/C)
        assert a-1 <= 2*a*(-expm1(-J))*mult/expm1(-31*v/2)**2+1e-10
        assert (C-4/16)*(a-1) <= K(1/16)-a+1e-10
    print("centered heat identity and angular bounds", 7)


def signed():
    # The two coefficients kill a linear slope. Add two centered differences.
    c = Counter({24:F(4),32:F(-3)})
    for t, weight in ((26,F(5,7)), (29,F(-2,3))):
        c[t-1] += weight
        c[t] -= 2*weight
        c[t+1] += weight
    assert min(c) >= 24 and max(c) <= 32
    assert sum(c.values()) == 1
    assert sum(t*w for t,w in c.items()) == 0
    X = [F(99,100), F(51,50), F(4,5), F(1,3)]
    for t in c:
        # Positive real root of (x^16) is x in the next-scale time t/16.
        old = sum(x**t for x in X)
        new = sum((x**(t//16))**16 * x**(t%16) for x in X)
        assert new == old
    delta = F(1)
    def chi(x):
        return min(F(1),max(F(0),2+x/delta))
    for j in range(-500,101):
        x = F(j,10)
        assert int(x>=-16*delta) <= chi(x/16)
        assert chi(x) <= int(x>=-2*delta)
    # Contrast: adding one cold atom cannot be hidden from a signed test.
    assert sum(w*1**t for t,w in c.items()) == 1
    print("signed test", len(c), "nodes, total variation", sum(map(abs,c.values())))


def triangle():
    edges = [(1,4),(4,16),(16,1)]
    # Unknown vacuum shifts cancel as formal coefficients.
    b = Counter()
    for t,x in edges:
        b[t] += F(1,t)
        b[x] -= F(1,x)
    assert not any(b.values())
    scale = {1:0,4:1,16:2}
    defect = sum(F(2*(scale[x]-scale[t]),t*x) for t,x in edges)
    norm = sum(F(2,t*x) for t,x in edges)
    assert defect == F(9,32) and F(28,100)/norm > F(42,100)
    # e^(5/2)>10 by the first five Taylor terms. Therefore H(125/2)<2e^-25.
    v = F(5,2)
    assert 1+v+v**2/2+v**3/6+v**4/24 > 10
    assert 2*norm/F(10**25) < F(1,10**24)
    # Original two columns. These floating checks are separate from (27).
    def model(n,t,x):
        a = 1000.0/(256*x)**(1/3)
        return 1+fsum(exp(-4*t/x*4.**j) for j in range(1-n,7)) + (
            fsum(exp(-a*t*sqrt(i)) for i in range(1,120)))
    vals = []
    for n in (100,300,700):
        cyc = n*fsum((log(model(n,t,x))-log(model(n,x,t)))/(t*x) for t,x in edges)
        vals.append(cyc)
    assert abs(vals[-1]-float(defect)) < 1.e-3
    def atom(w):
        return exp(-w) * expm1(-w)**2
    atoms = fsum(atom(4.**j) for j in range(-75,7))
    atoms += fsum(atom(1000/1024**(1/3)*sqrt(i)) for i in range(1,120))
    value = fsum((model(100,1,4),-2*model(100,2,4),model(100,3,4)))
    assert abs(atoms-value)<1e-12
    print("triangle",defect,"coefficient norm", norm, "finite regression", *vals)
    print("positive-atom mass", atoms)
    n = 100
    shifted = 4*(model(n+1,1.5,4)-model(n,24,4))
    shifted -= 3*(model(n+1,2,4)-model(n,32,4))
    assert abs(shifted-3)<1e-11
    print("sparse two-node diagnostic", shifted)


def occupancy():
    # Integral rounding and telescoping in (30), arbitrary inequalities.
    for ranks in product(range(5), repeat=4):
        shells = tuple(min(r,2) for r in ranks)
        jumps = [ranks[i+1]-ranks[i]+shells[i] for i in range(3)]
        assert sum(jumps) == ranks[-1]-ranks[0]+sum(shells[:-1])
        assert sum(jumps) <= sum(max(j,0) for j in jumps)
    assert F(1,4) + F(1,2) < 1
    print("finite rank telescoping", 5**4)


def two_nodes():
    # Verify the scalar inequalities and the integer crossing obstruction.
    v = lambda x: 4*x**3 - 3*x**4
    u = F(1,4)
    assert F(11,12)**16 < u
    chord = (1-F(11,12))/(1-u)
    bound = chord**2*6/(3*u*u+2*u+1)
    assert bound == F(32,729) < F(9,200)
    assert 1-6*(chord*(1-u))**2 == F(23,24) > 18*v(u)
    # The logarithmic derivative of V has numerator -12 after quotient rule.
    assert -12*4+3*12 == -12
    threshold = F(191,200)
    loss = lambda x: 17*max(0,x)+threshold*max(0,-x)
    for i in range(1,321):
        y = F(i,256)
        x = y**16
        assert 1-v(x) == (x-1)**2*(3*x*x+2*x+1)
        assert v(y)-v(x) >= loss(v(x)-int(x>=u))
    crossing = min(F(17,18),threshold*F(17,18))
    assert crossing == F(3247,3600) > F(9,10)
    for i in range(501):
        x = F(i,400)
        assert x+loss(x-F(17,18)) >= crossing
    assert [2*t for t in (F(3,2),24,2,32)] == [3,48,4,64]
    # A positive shape shift too large for a linear approximation.
    old = [F(3,4),F(19,20),F(11,10),F(1)]
    new = [F(7,8),F(8,7),F(1)]
    P = sum(v(x) for x in old)
    P1 = sum(v(y**16) for y in new)
    S = 4*(sum(y**3 for y in new)-sum(x**3 for x in old))
    S -= 3*(sum(y**4 for y in new)-sum(x**4 for x in old))
    D = sum(v(y)-v(y**16) for y in new)
    assert P1-P == S-D
    assert D >= loss(P1-sum(y**16>=u for y in new))
    print("two nodes, exact margin", F(9,200)-bound, "crossing", crossing)


def family():
    # Only a finite shell of (31). This test concerns the H-limit,
    # not uniform control of the infinite product or of lattice shears.
    from math import log1p
    lengths = [4.,8.,32.]
    V = 1024.
    shell = [k for k in product(range(-3,4), repeat=3) if any(k)]
    b = V/(pi*pi)*fsum(
        fsum((r*i)**2 for r,i in zip(lengths,k))**(-2) for k in shell)
    def log_m(t):
        osc = -2*fsum(log1p(-exp(-2*pi*t*sqrt(
            fsum((i/r)**2 for i,r in zip(k,lengths))))) for k in shell)
        flux = 2*log(1+fsum(exp(-pi*t/V*fsum(
            (r*i)**2 for r,i in zip(lengths,k))) for k in shell))
        return t*b+osc+flux
    x,y,z = [log_m(t) for t in (1,16.5,32)]
    s = max(x,y,z)
    x,y,z = exp(x-s),exp(y-s),exp(z-s)
    c = (x+z)/2-y
    assert c > 0
    for H in (100, 10**4, 10**6):
        J = (log1p(x/H)+log1p(z/H))/2-log1p(y/H)
        assert abs(J*H-c) < 2/H
    print("finite shell in the H-family",len(shell),"b_cut",b,"rescaled H*J",J*H)


if __name__ == "__main__":
    projection()
    pressure()
    geometry()
    heat()
    signed()
    triangle()
    occupancy()
    two_nodes()
    family()
