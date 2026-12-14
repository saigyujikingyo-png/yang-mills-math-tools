#!/usr/bin/env python3
"""第 104 轮。离线验证四个盒形的定向积分界、归一和半缝符号。

只读本文件。常量及一维节点用 Decimal，误差控制见 README §9。
大张量只使用 int64 运算。最后的符号比较用 Fraction。
"""
from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, prod
import numpy as np

getcontext().prec = 60
Z, ONE = D(0), D(1)
PI = D("3.1415926535897932384626433832795028841971693993751")
EULER = D("0.577216")
Q, R, P, H = 2**27, 2**12, 10**8, 10**8
I = np.int64
DEL = ONE / 128
U = ONE / 8
N0 = 3
RATIO = D("1.62")
LOW, HIGH = -32 * R, 21 * R


def pi_gamma():
    def arctan(q):
        return sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(48))
    assert abs(F(PI) - 16*arctan(5) + 4*arctan(239)) < F(1, 10**48)
    s = 10**25
    m = 2**18
    harm = F(sum(s//j for j in range(1, m+1)), s)
    log_two = sum(F(2, (2*i+1)*3**(2*i+1)) for i in range(28))
    assert abs(harm - 18*log_two - F(EULER)) + F(1,m) < F(1,10**5)
    assert abs(log_two-F("0.693147180559945309417232121458176568")) < F(1,10**25)
    assert F("78.956835") < 8*F(PI)**2 < F("78.956836")


def elementary_bounds():
    # The 16 integration panels have length one in log heat time.
    gauss = 2*12000*16*F(2,3)**16/(17*comb(16,8)**2)
    assert gauss < F(1,3_000_000)
    assert DEL**2*U*D(16).exp() > 67
    assert Q**2*241 < 2**63
    assert F((10*3000 + 10*240) + (16*2*17+128*3)*30,Q) + F(1,50000) < F(1,1024)
    assert 12*(2*DEL)**2*(24*(2*DEL)**2).exp() < D("0.004")
    # First two direct-lattice annuli for the half translation.
    w = lambda s: (1+2*s)*(-2*s).exp()/(PI*s)**2
    count = lambda r: (1+2*r/D("0.35"))**4
    dev = 2*count(3)*w(D(8)) + 2*count(4)*w(D(9))*D("1.001")
    last = 2*D("1.001")*(-D("9.86")).exp()
    rec = 2*11*last/D("9.86")
    assert dev+rec < ONE/256
    assert 3**4 * (-D(14)).exp() < D("0.0001")
    lens = [2*PI*D(1024).sqrt().sqrt()/r for r in (4, 8, 16, 2)]
    assert lens[3] > D("17.77") and U*(lens[3]/2)**2 > D("9.86")
    assert prod(1+(PI/U).sqrt()/p for p in lens[:3]) < 11
    # The coarse bounds in the two squared-exponential sums are uniform.
    assert 2*(1+2*D(6)/D("0.17"))**4*w(D("4.99")**2) < D("1e-11")
    assert D(41)**4*(-U*D("18.99")**2).exp() < D("1e-12")
    assert (-D(32)).exp()*H < 1


def gauss_nodes():
    # Check the eight nodes against P_8 and the weights against its derivative.
    data = [
        ("0.1834346424956498049394761", "0.3626837833783619829651504"),
        ("0.5255324099163289858177390", "0.3137066458778872873379622"),
        ("0.7966664774136267395915539", "0.2223810344533744705443560"),
        ("0.9602898564975362316835609", "0.1012285362903762591525314"),
    ]
    p8 = lambda x: (6435*x**8-12012*x**6+6930*x**4-1260*x**2+35)/128
    for xs, ws in data:
        x, w, e = F(xs), F(ws), F(1,10**24)
        dp = (51480*x**7-72072*x**5+27720*x**3-2520*x)/128
        assert p8(x-e)*p8(x+e) < 0
        assert abs(w*(1-x*x)*dp**2-2) < F(1,10**20)
        for sign in (1, -1):
            yield (1+sign*D(xs))/2, D(ws)/2


def exp_grid():
    # Rational enclosures for H exp(k/R), by multiplying a common interval.
    b = 10**40
    x = F(1,R)
    z = term = F(1)
    for j in range(1,17):
        term *= x/j
        z += term
    f = int(z*b)
    g = f+2
    assert 2*b*term*x < 1
    tab = np.zeros((2, HIGH-LOW+1), dtype=I)
    for sign, end in ((1, HIGH), (-1, -LOW)):
        v = w = b
        for k in range(end+1):
            tab[0,sign*k-LOW] = v*H//b
            tab[1,sign*k-LOW] = (w*H+b-1)//b
            if sign == 1:
                v, w = v*f//b, (w*g+b-1)//b
            else:
                v, w = v*b//g, (w*b+f-1)//f
    assert int(tab.max()) < 2*10**17 and (P+1000)**2 < 2**63
    return tab


def cosine(x):
    # |x| <= pi after reduction. Small discarded tails are included in 2/Q.
    x = x % (2*PI)
    if x > PI:
        x -= 2*PI
    s = a = ONE
    for j in range(1, 30):
        a *= -x*x / ((2*j)*(2*j-1))
        s += a
    assert abs(a) < D("1e-46")
    return s


def mesh(end, upper):
    pts = [DEL*i/N0 for i in range(N0+1)]
    while pts[-1] * RATIO < end:
        pts.append(pts[-1]*RATIO)
    pts.append(end)
    x = []
    weights = np.zeros((3,2*(len(pts)-1)+int(upper)), dtype=I)
    for j,(a,b) in enumerate(zip(pts,pts[1:])):
        zone = int(j >= N0)
        # Integrate cubic polynomials in z=x^2 against dx, exactly before rounding.
        A,B = a*a,b*b
        m,n,p = [(b**j-a**j)/(j*(b-a)) for j in (3,5,7)]
        assert b-a > D("0.0001") and n-m*m > D("1e-14")
        if upper:  # two endpoints and one interior node (Gauss-Lobatto)
            y = (p-(A+B)*n+A*B*m)/(n-(A+B)*m+A*B)
            assert min(abs(n-(A+B)*m+A*B),abs((y-A)*(y-B))) > D("1e-14")
            v = (n-(A+B)*m+A*B)/((y-A)*(y-B))
            z = (m-A-v*(y-A))/(B-A)
            wk = [1-v-z,v,z]
            x.extend([a,y.sqrt()])
        else:
            s = (p-m*n)/(n-m*m)
            t = s*m-n
            lo = (s-(s*s-4*t).sqrt())/2
            hi = s-lo
            assert s*s-4*t > D("1e-14") and lo > D("1e-9")
            v = (hi-m)/(hi-lo)
            wk = [v,1-v]
            x.extend([lo.sqrt(),hi.sqrt()])
        assert min(wk)>D("0.01") and max(wk)<ONE
        for i,w in enumerate(wk):
            weights[zone,2*j+i] += int((b-a)/end*P*w)+(2 if upper else -2)
    if upper:
        x.append(end)
    weights[2] = weights[0] + weights[1]
    assert weights.min() >= 0 and weights[2].sum() <= P+1000
    return x, weights


def direct(lengths, nodes):
    dims = [1+int(5/a) for a in lengths]
    assert prod(dims) < 3000
    mat = np.zeros(dims,dtype=I)
    h = Z
    for idx in np.ndindex(*dims):
        r = sum((a*j)**2 for a,j in zip(lengths,idx))
        if r == 0 or r > 25:
            continue
        w = 2**sum(j>0 for j in idx)*(1+2*r)*(-2*r).exp()/(PI*r)**2
        h += r*w/2
        mat[idx] = int(Q*w)
    total = int(mat.sum())
    assert total < 240*Q
    for a,xx,m in zip(lengths,nodes,dims):
        cs = np.array([[int(Q*cosine(j*a*x)) for j in range(m)] for x in xx],dtype=I)
        assert abs(cs).max() <= Q+1
        # Contract the first mode, and put the corresponding position last.
        new = (cs @ mat.reshape(m,-1))//Q
        mat = np.moveaxis(new.reshape((len(xx),)+mat.shape[1:]),0,-1).copy()
    return total-mat, h


def reciprocal(bounds, nodes):
    periods = [2*b for b in bounds]
    k = [1+int(19/b) for b in periods]
    assert prod(2*j+1 for j in k) < 12000
    assert prod(1+D("5.02")/b for b in periods)<30
    h = U
    for idx in product(*(range(j+1) for j in k)):
        r = sum((a*j)**2 for a,j in zip(periods,idx))
        if r == 0:
            continue
        r = (r.sqrt()-2*DEL)**2
        h += 2**sum(j>0 for j in idx)*(2*U+1/r)*(-U*r).exp()
    mat = np.zeros(tuple(map(len,nodes)),dtype=I)
    terms = [[[U*(x+a*j)**2 for j in range(-m,m+1)] for x in [Z]+xx]
             for xx,a,m in zip(nodes,periods,k)]
    for frac,w in gauss_nodes():
        for j in range(16):
            f = (j+frac).exp()
            g = Q
            row = np.array(Q, dtype=I)
            for tt in terms:
                vals = [int(Q*sum(((-f*z).exp() for z in t if f*z < 80), Z)) for t in tt]
                g = g*vals[0]//Q
                row = (row[...,None]*np.array(vals[1:], dtype=I))//Q
            mat += (row-(g-Q))*int(Q*w)//Q
    return mat,h


def integrate(mat, ws, upper):
    # Split into four disjoint rectangles outside [0,1/128]^4.
    result = 0
    for j in range(4):
        arr = mat
        for i in range(3,-1,-1):
            coeff = ws[i][0 if i<j else (1 if i==j else 2)]
            arr = ((arr//P) @ coeff) + (((arr%P) @ coeff + ((P-1) if upper else 0))//P)
        result += int(arr)
    val = F(result,H)
    return val*(F(78956836,10**6) if upper else F(78956835,10**6))


def evaluate(physical, upper, tab):
    ls = [D(s) for s in physical]
    root = prod(ls).sqrt().sqrt()
    lengths = [a/root for a in ls]
    b = [PI/a for a in lengths]
    assert min(lengths) > D("0.17") and min(b) > D("0.55") and max(b)<18
    xx, ws = zip(*(mesh(x,upper) for x in b))
    a,h1 = direct(lengths,xx)
    t,h2 = reciprocal(b,xx)
    assert h1+h2 < 10
    const = int(Q*(EULER-3*D("0.693147180559945309417232121458176568")))
    mat = 2*(const - a + t)
    mat[:2*N0,:2*N0,:2*N0,:2*N0] = -200*Q
    k = (mat + ((Q//512-1) if upper else (-Q//512)))//(Q//R)
    if upper:
        k += 1
    assert k.max() <= HIGH
    table = tab[int(upper)]
    ans = np.where(k<LOW,int(upper),table[np.maximum(k,LOW)-LOW])
    v = integrate(ans,ws,upper)
    print(tuple(physical), 'upper' if upper else 'lower', v, float(v), mat.shape)
    return v


def finite_checks():
    # A reversal of the two bands in a half-shifted cell changes m to -m+k3.
    for k,m in product(range(-9,10),repeat=2):
        v,t = F(1,7),F(3,11)
        old = m+t-(k+v)/2
        new = -m+k+v-t-(k+v)/2
        assert new == -old
    # Exact check of the spherical coefficient after clearing all powers of pi.
    for lam in (F(2),F(3,2)):
        assert 4*8/lam**6 * lam**3/8 == 2**3/(4*lam**3)*2
    # A positive, spatially translation-invariant auxiliary kernel can fail
    # the two-band reversal equality.  The square roots here are integers.
    S = [1,0,3,2]
    W = np.array([[2,1,2,3],[1,2,3,2],[1,1,3,2],[1,1,2,3]],dtype=I)
    def seam(w):
        u = w*w
        assert np.array_equal(u[S][:,S],u)
        prod1 = w*w.T
        prod2 = w*w.T[:,S]
        a = int((prod1*prod1[:,S]).sum())
        b = int((prod2*prod2).sum())
        assert a == int((prod2*prod2.T).sum())
        assert b == int(np.trace((u@u)[:,S]))
        return a,b
    a,b = seam(W)
    assert a < b
    c,d = seam(W+W.T)
    assert c == d
    print("half-shift affinities (nonsymmetric, symmetric)",F(a,b),F(c,d))
    # The identity behind (62) includes all powers and the closing edge.
    for shift in (False, True):
        m = S if shift else list(range(4))
        for j in (1,2,3):
            root = W*W.T
            U = W*W
            result = part = 0
            def arc(z):
                return prod(int(W[p,t]) for p,t in zip(z,z[1:]+(m[z[0]],)))
            for z in product(range(4),repeat=2*j):
                result += arc(z)*arc(z[::-1])
                part += arc(z)**2
            assert part == int(np.trace(np.linalg.matrix_power(U,2*j)[:,m]))
            assert result == int(np.trace(np.linalg.matrix_power(root,2*j)[:,m]))
            assert 0 < result <= part
    # Rational part after integration by parts in the Mellin transform.
    for i in range(1,10):
        x = F(i,10)
        z = (1-x)**2/(2*x*(1+x)**2*(2+x))-1/(4*x)-x/((1+x)**2*(2+x))
        assert z == -1/(4*(2+x))-1/(1+x)**2


def universal_bounds(lower,upper):
    # The common excluded cube contributes log(delta) plus a number in [0,log2].
    cen = (EULER+(11/(6*PI**2)).ln())/4-1
    assert D("-1.30")+D("0.00001") < cen < D("-1.25")-D("0.00001")
    lo = min(lower)
    hi = max(upper)
    assert lo + F(DEL.ln()) - F("0.00401") > F("-1.12")
    assert hi + F((2*DEL).ln()) + F("0.00401") < F("0.71")
    assert 2 < 4*(F("1.25")-F("0.71")) < 4*(F("1.30")+F("1.12")) < 10
    print("universal dim-3 constant C",float(cen),"+/- 0.00001")


def cone_checks():
    # Signed cubical homotopy from identity to a point in three and four
    # dimensions, for both choices of direction along each swept coordinate.
    def step(x, i):
        return x[:i] + (x[i]+1,) + x[i+1:]

    def face(x, i, j):
        return ((x,i,1),(step(x,i),j,1),(step(x,j),i,-1),(x,j,-1))

    def cone_on_edge(x, j, y):
        for i in range(j):
            for a in range(min(x[i],y[i]),max(x[i],y[i])):
                base = y[:i]+(a,)+x[i+1:]
                yield base,i,j,(1 if x[i] > y[i] else -1)

    trials = 0
    for d in (3,4):
        for x in product(range(-1,2),repeat=d):
            for y in ((-2,)*d,(2,)*d,(0,)*d,(2,-2,1,0)[:d]):
                for i in range(d):
                    for j in range(i+1,d):
                        diff = Counter()
                        for u,k,sgn in face(x,i,j):
                            diff[u,k] -= sgn
                            for v,r,l,s in cone_on_edge(u,k,y):
                                for w,h,t in face(v,r,l):
                                    diff[w,h] += sgn*s*t
                        assert not any(diff.values())
                        trials += 1
    print("cubical cone boundary identities",trials)


def charged_partitions():
    # Coefficients in (87), including both signs and the neutral species.
    degree = 10
    A = Counter({(0,0): 1})
    ordinary = Counter({0: 1})
    for j in range(1,degree+1):
        for charge in (0,-1,1):
            tmp = Counter()
            for (n,d),c in A.items():
                for r in range((degree-n)//j+1):
                    tmp[n+j*r,d+r*charge] += (r+1)*c
            A = tmp
        tmp = Counter()
        for n,c in ordinary.items():
            for r in range((degree-n)//j+1):
                tmp[n+j*r] += comb(r+5,5)*c
        ordinary = tmp
    result = []
    harmonic = [sum((F(1,j) for j in range(1,r+1)),F(0))
                for r in range(degree+1)]
    for n in range(1,degree+1):
        assert all(A[n,j] == A[n,-j] for j in range(n+1))
        assert sum(A[n,j] for j in range(-n,n+1)) == ordinary[n]
        b = sum(A[n,j]*harmonic[j] for j in range(1,n+1))
        assert b > 0
        result.append(b)
        # Finite telescope for the integral in section 20.2.
        y = sum(F(1,k+n)-F(1,k) for k in range(1,51))
        assert y == sum(F(1,k) for k in range(51,51+n))-harmonic[n]
    assert result[:2] == [F(2), F(21,2)]
    print("charged coefficients B[1:6]",*[str(b) for b in result[:5]])


def twisted_moments():
    # Non-involutive spatial translation.  Mixed gaps form a palindromic
    # cycle, with the reflection through vertex 0 and the opposite vertex.
    m = 3
    x = [[1,2,3],[3,1,2],[2,3,1]]
    y = [[2,2,1],[1,2,2],[2,1,2]]
    root = lambda w: np.array(w,dtype=I)*np.array(w,dtype=I).T
    for j in (1,2):
        mats = [x]+2*j*[y]+[x]
        N = len(mats)
        def weight(z, shift):
            return prod(w[z[i]][z[i+1] if i+1<N else (z[0]+shift)%m]
                        for i,w in enumerate(mats))
        total = 0
        for z in product(range(m),repeat=N):
            rev = (z[0],)+tuple((z[-i]-1)%m for i in range(1,N))
            total += weight(z,1)*weight(rev,-1)
        B = root(x) @ np.linalg.matrix_power(root(y),2*j) @ root(x)
        assert total == sum(int(B[k,(k+1)%m]) for k in range(m))
    print("mixed moments with order-three shift", "ok")


def even_forest():
    # (72) with f(t)=t^2. Nonzero connected trees are paths only.
    # Summing over path endpoints gives one copy of each Wick cycle.
    P0 = [[F(1,3) if i==j else F((-1)**(i+j),15+i+j)
           for i in range(5)] for j in range(5)]
    def wick(items):
        if not items:
            return F(1)
        return sum(P0[items[0]][items[j]]*wick(items[1:j]+items[j+1:])
                   for j in range(1,len(items)))
    def connected(A):
        k = len(A)
        if k == 1:
            return P0[A[0]][A[0]]
        # Integral of the minimum of k-1 uniforms is 1/k.
        return F(2**(k-1),k)*sum(
            prod(P0[z[i-1]][z[i]] for i in range(k))
            for z in permutations(A))
    def partitions(A):
        if not A:
            return F(1)
        total = F(0)
        for flags in product((0,1),repeat=len(A)-1):
            sub = (A[0],)+tuple(i for i,f in zip(A[1:],flags) if f)
            total += connected(sub)*partitions(tuple(x for x in A if x not in sub))
        return total
    for k in range(1,6):
        A = tuple(range(k))
        assert wick(A+A) == partitions(A)
    print("quadratic insertions in (72), one to five faces", "ok")


def main():
    pi_gamma()
    elementary_bounds()
    finite_checks()
    cone_checks()
    charged_partitions()
    twisted_moments()
    even_forest()
    tab = exp_grid()
    shapes = [(4,8,32,1),(4,8,32,32),(4,8,32,"16.5"),(4,8,16,2)]
    (a0,a),(b0,b),(c,c0),(d,d0) = [
        tuple(evaluate(s,upper,tab) for upper in (False,True)) for s in shapes]
    inner = F(1,125)
    jl,jr = c-(a+b)/2-inner,c0-(a0+b0)/2+inner
    bl,br = (1-F(1,128))*d-a-inner,(1+F(1,127))*d0-a0+inner
    universal_bounds((a0,b0,c,(1-F(1,128))*d),(a,b,c0,(1+F(1,127))*d0))
    print("Delta_J",jl,jr,float(jl),float(jr))
    print("Delta_b",bl,br,float(bl),float(br))
    assert F("0.460") < jl <= jr < F("0.640")
    assert F("0.857") < bl <= br < F("1.105")


if __name__ == "__main__":
    main()
