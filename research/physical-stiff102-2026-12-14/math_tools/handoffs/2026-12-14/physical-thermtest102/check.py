"""Offline independent arithmetic for the rectangular Wilson audit."""
from itertools import combinations, product
from fractions import Fraction as F
from runpy import run_path
from math import isqrt, prod, comb
from pathlib import Path


def determinant(matrix):
    """Bareiss elimination on the positive definite Gram matrix."""
    a = [r[:] for r in matrix]
    prev = 1
    for k in range(len(a)-1):
        p = a[k][k]
        assert p > 0
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                x = p*a[i][j] - a[i][k]*a[k][j]
                a[i][j], rem = divmod(x, prev)
                assert not rem
        prev = p
    return a[-1][-1] if a else 1


def tree_check(lengths):
    """No twisting, remove a tree and the four base loops in lattice units."""
    sites = list(product(*(range(d) for d in lengths)))
    n = len(sites)
    def nxt(v, i):
        return tuple((x+(j == i)) % d for j, (x,d) in enumerate(zip(v,lengths)))
    edges = [(v,i) for v in sites for i in range(4)]
    tree = {(v,i) for v,i in edges if not any(v[:i]) and v[i] < lengths[i]-1}
    loops = {(v,i) for v,i in edges if v[i] == lengths[i]-1
             and sum(v) == lengths[i]-1}
    assert len(tree) == n-1 and len(loops) == 4 and tree.isdisjoint(loops)
    ids = {e:k for k,e in enumerate(sorted(set(edges)-tree-loops))}
    assert len(ids) == 3*n-3
    gram = [[0]*len(ids) for _ in ids]
    lap = [[0]*n for _ in range(n)]
    for v,i in edges:
        a,b = sites.index(v),sites.index(nxt(v,i))
        lap[a][a] += 1
        lap[b][b] += 1
        lap[a][b] -= 1
        lap[b][a] -= 1
    for v in sites:
        for i,j in combinations(range(4),2):
            boundary = [((v,i),1), ((nxt(v,i),j),1), ((nxt(v,j),i),-1), ((v,j),-1)]
            for a,b in product(boundary,repeat=2):
                if a[0] in ids and b[0] in ids:
                    gram[ids[a[0]]][ids[b[0]]] += a[1]*b[1]
    pseudo = n * determinant([r[1:] for r in lap[1:]])
    assert n * determinant(gram) == pseudo**2
    return pseudo


def twist_check():
    """Test the one-axis product with a periodic and an antiperiodic seam."""
    count = 0
    for n in range(1,19):
        for mass in (1,2,3,7):
            lo,hi = 2,2+mass
            for _ in range(1,n):
                lo,hi = hi,(2+mass)*hi-lo
            for seam in (-1,1):
                a = [[(2+mass)*int(i==j) for i in range(n)] for j in range(n)]
                for i in range(n):
                    j = (i+1) % n
                    sign = 1 if j else seam
                    a[i][j] -= sign
                    a[j][i] -= sign
                assert determinant(a) == hi-2*seam
                count += 1
    print("one-axis products",count)


def orientation():
    """Reduce exact cyclotomic sums at a prime above 460417, no sampling."""
    p, z, order = 460417, 72340, 4224
    assert all(p % d for d in range(2,isqrt(p)+1))
    assert order == 2**7*3*11 and pow(z,order,p) == 1
    assert all(pow(z,order//d,p) != 1 for d in (2,3,11))
    def frequencies(n):
        assert order % n == 0
        return [((2-pow(z,r*order//n,p)-pow(z,-r*order//n,p)) % p,
                 1 if 2*r in (0,n) else 2) for r in range(n//2+1)]
    def sums(t):
        shape = (16,32,128,t)
        modes = [frequencies(n) for n in shape]
        out = [0]*3
        count = 0
        for (a,i),(b,j),(c,k),(d,h) in product(*modes):
            if a == b == c == d == 0:
                continue
            weight = i*j*k*h
            count += weight
            # An accidental zero denominator would make pow raise.
            w = weight*pow((a+b+c+d)%p,-1,p)
            out[0] += (a+b)*w
            out[1] += (a+c)*w
            out[2] += (b+c)*w
        assert count+1 == prod(shape)
        return [x*pow(prod(shape),-1,p) % p for x in out]
    u,v,w = map(sums,(4,128,66))
    combined = [(x+y-2*r)%p for x,y,r in zip(u,v,w)]
    deviations = [(3*x-sum(combined))%p for x in combined]
    assert combined == [425594,20682,38203]
    assert deviations == [331886,37984,90547]
    print("plaquette orientations (12,13,23) mod",p,combined)
    print("three times each minus the sum",deviations)


def pressure():
    """Certify the midpoint bound on every positive exponential."""
    a = [F(1,45), F(43,35), F(29,15), F(8,3)]
    upper = F(533725011,10**8)
    lower = F(533725010,10**8)
    q = [F(0)]*63
    for j,w in enumerate((1,-2,1)):
        q[31*j] += upper*w/2
    for j,h in enumerate(a):
        for i,w in enumerate((2,-3,1)):
            q[2**(j+1+i)-2] -= w*h
    # Divide by (1-x)^2, checking the remainder twice.
    for _ in range(2):
        for j in range(1,len(q)):
            q[j] += q[j-1]
        assert q.pop() == 0
    assert len(q) == 61
    q = [315*2*10**8*v for v in q]
    assert all(v.denominator == 1 for v in q)
    def positive(p,level=0):
        if min(p) > 0:
            return 1,level
        assert level < 24
        # x=t/(1+t) on the left and x=1+t on the right.
        lo,hi = [0]*61,[0]*61
        for i,c in enumerate(p):
            for k in range(i,61):
                lo[k] += c*comb(60-i,k-i)
            for k in range(i+1):
                hi[k] += c*comb(i,k)
        a,b = positive(lo,level+1)
        c,d = positive(hi,level+1)
        return a+c,max(b,d)
    leaves,depth = positive([int(v) for v in q])
    assert (leaves,depth) == (19,18)
    x = F(1140753,10**6)
    y = [x**(2**(i+1)) for i in range(6)]
    A = sum(v*(2*y[i]-3*y[i+1]+y[i+2]) for i,v in enumerate(a))
    J = (x-x**32)**2/2
    assert lower*J < A < upper*J
    print("pressure leaves, depth, exponential bracket",leaves,depth,
          f"{float(lower):.8f}",f"{float(upper):.8f}")
    alpha,gamma = F(10,9), F(16,45)
    assert alpha*gamma/(alpha+gamma) == F(80,297)
    knots = sorted([1,2,4,8,F(17,2),16,F(33,2),24,32])
    residuals = []
    for knot in knots:
        def hinge(t):
            return max(F(t)-knot, F(0))
        def mid(a,b):
            return (hinge(a)+hinge(b))/2-hinge(F(a+b,2))
        y = [hinge(2**j) for j in range(6)]
        A = sum(v*(2*y[i]-3*y[i+1]+y[i+2]) for i,v in enumerate(a))
        gap = F(256,45)*mid(1,32)-A-alpha*mid(1,16)-gamma*mid(16,32)
        assert gap >= 0
        residuals.append(str(gap))
    print("angle comparison residuals", *residuals)


def prefix():
    """Use the neighboring proof data and recompute all eleven multipliers."""
    src = Path(__file__).resolve().parents[1]/"physical-affine102"/"check.py"
    m = run_path(str(src))
    cols = []
    for code in m["RATES"]:
        v = m["antiderivative"](m["row"]("C"+code))
        col = {("top",k):x for k,x in v.items() if k[-1] == 6}
        col["unit"] = sum(v.values())
        m["plus"](col,v)
        cols.append(col)
    for code in m["PRESSURE"]:
        col = {}
        m["plus"](col,m["row"](code),-1)
        cols.append(col)
    sol = m["solve"](cols,{"unit":F(1),m["ZERO"]:F(1,1000)})
    w = dict(zip(m["PRESSURE"],sol[len(m["RATES"]):]))
    r = [v for k,v in w.items() if k.startswith("R")]
    assert len(r) == 11 and 0 < min(r) <= max(r) < 1
    assert 45*sum(r) < 495
    tau = F(256,45)
    assert (tau/2)*2**17*1000*497 < 2*10**11
    def exp_lower(x,n):
        value = F(1)
        for k in range(n,0,-1):
            value = 1+F(x)*value/k
        return value
    assert 1+2*10**11 < exp_lower(27,45)
    assert 20 < exp_lower(20/tau,6)
    x = F(3,2)
    assert 1-x**2/2+x**4/24-x**6/720 > F(1,20)
    assert F(80,297)*F(19,20)/20 > F(11,1000)
    assert F(40,297)*x**2 > F(27,100)+F(1,1000)
    print("prefix R multipliers, pressure loss bound",len(r),495)


def main():
    boxes = [(1,1,1,1),(1,1,1,5),(1,2,2,3),(2,2,2,2),(2,2,2,3)]
    print("scalar pseudodeterminants",[tree_check(a) for a in boxes])
    twist_check()
    orientation()
    pressure()
    prefix()
    body = Path(__file__).with_name("README.md").read_text(encoding="utf-8")
    for a,b in ((r"\(",r"\)"),(r"\[",r"\]")):
        assert body.count(a) == body.count(b)
    print("display brackets balanced")


if __name__ == "__main__":
    main()
