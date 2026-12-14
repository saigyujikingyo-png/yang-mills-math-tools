"""Finite cross-checks for physical-irfork105. Python 3.10+, NumPy only."""

import itertools
import math
from fractions import Fraction as F

import numpy as np


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def log_bracket(x, count=48):
    # log(x) = 2 atanh((x-1)/(x+1)), exact tail control.
    z = (x - 1) / (x + 1)
    p = 2 * sum(z ** (2 * j + 1) / (2 * j + 1) for j in range(count))
    rem = 2 * abs(z) ** (2 * count + 1) / ((2 * count + 1) * (1 - z * z))
    return p - rem, p + rem


def root_bracket(x, power, prec=60):
    left, right = F(0), F(1)
    for _ in range(prec):
        mid = (left + right) / 2
        if mid**power < x:
            left = mid
        else:
            right = mid
    check(left**power <= x <= right**power, "root bounds")
    return left, right


def constants():
    def arctan_terms(x, n):
        return sum((-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(n))

    def exp_neg_terms(x, n):
        return sum((-x)**j / math.factorial(j) for j in range(n))

    pi_lo = 16 * arctan_terms(F(1, 5), 12) - 4 * arctan_terms(F(1, 239), 13)
    pi_hi = 16 * arctan_terms(F(1, 5), 13) - 4 * arctan_terms(F(1, 239), 12)
    check(3 < pi_lo < pi_hi < F(22, 7), "Machin")
    xlo = exp_neg_terms(7 * pi_hi / 32, 18)
    xhi = exp_neg_terms(7 * pi_lo / 32, 19)
    check(F(1, 2) < xlo <= xhi < F(51, 100), "photon root")
    umin = 4*xlo**2 * (1-xhi)**2 / (1+4*xhi**4)
    # exp(-7 pi) < 2^-20
    jmin = (xlo-F(1, 2**20))**2 / 2
    check(umin > F(18, 100) and jmin > F(12, 100), "photon")
    print(f"FORK (9),(10)   U > {math.floor(10**8*umin)/10**8:.8f}   J > {math.floor(10**8*jmin)/10**8:.8f}"
          "   [bounds checked by fractions]")
    log31 = [5*a+b for a, b in zip(log_bracket(F(2)), log_bracket(F(31, 32)))]
    x0, x1 = (F(8, 7) * a for a in log31)
    r0, r1 = root_bracket(F(1, 31**8), 7)
    _, u1 = root_bracket(F(1, 31**6), 7)
    log1pr_upper = r1 - r1**2/2 + r1**3/3
    k3 = 3*((1+r1)*log1pr_upper/r0*(1+r1*u1) + (1+r1)*u1*x1)/(1-u1)
    check(x0 > F(39245, 10000) and k3 < F(38691, 10000), "seed derivative")
    check(F(7, 8)*(x0 - k3) > F(48, 1000), "seed exponent")
    print(f"SEED (73)       x > {float(x0)-1e-6:.6f}   3k < {float(k3)+1e-6:.6f}"
          "   gap coefficient > .048   [bounds checked by fractions]")
    # Exponents are stored in units of 10^-5.
    n, k, width, radius, mult = 10000, 3, 100, 1500, 12
    p = mult + 3*radius + width
    previous = [p+radius-n, p+2*(k-n), (mult+5*width+3*radius)//2-2*radius]
    check(previous == [-3888, -15382, -494], "WINDOW (29)")
    p = mult + 4*radius
    check([p+radius-n, p+2*(k-n)] == [-2488, -13982], "SHARP (75)")
    check(4 < mult//2 and 20 > mult, "comparison after chessboard roots")
    check(sum(2**i for i in range(1, 5)) + 1 == 31, "CHESS (20)")


def quaternion_tables():
    # An element is 0..3 for 1,i,j,k, plus 4 for its negative.
    def mul(a, b):
        sign = (a ^ b) & 4
        x, y = a % 4, b % 4
        if x and y and (x == y or (x-y) % 3 == 1):
            sign ^= 4
        return sign | (x ^ y)

    q = range(8)
    check(all(mul(mul(x,y),z)==mul(x,mul(y,z))
              for x,y,z in itertools.product(q, repeat=3)), "Q8 group")
    inv = [next(b for b in q if mul(a,b)==0) for a in q]

    def conj(a, b):
        return mul(mul(a,b), inv[a])

    triples = [t for t in itertools.product(q, repeat=3)
               if all(mul(a,b) == mul(b,a) for a,b in itertools.combinations(t, 2))]
    classes = {min(tuple(conj(a, b) for b in t) for a in q) for t in triples}
    images = {tuple(b % 4 for b in t) for t in triples}
    check((len(triples), len(classes), len(images)) == (176,92,22), "COUNT (70)")
    # Equality on a hole and on its complement. The first coordinate represents
    # a finite subgroup of G^0 in (SU(2) x Q8) / <(-1,-1)>.
    def canon(pair):
        x, y = pair
        return (x ^ (y & 4), y & 3)

    def prod(a, b):
        return canon((mul(a[0],b[0]), mul(a[1],b[1])))

    def ci(a):
        return canon((inv[a[0]], inv[a[1]]))

    def quad(edges):
        v = (0, 0)
        for e in edges:
            v = prod(v, e)
        return v

    def trace(v):
        return (1 if v[0]==0 else -1 if v[0]==4 else 0) if v[1]==0 else 0

    rng = np.random.default_rng(105)
    for case in range(500):
        s = [(0,int(x)) for x in rng.integers(0,8,4)]
        R = [prod(ci(s[i]),s[(i+1)%4]) for i in range(4)]
        check(quad(R) == (0,0), "flat charge")
        f = [(int(x),0) for x in rng.integers(0,8,4)]
        U = [prod(r,v) for r,v in zip(R,f)]
        if case & 1:
            U[1] = prod(U[1],(0,2))
        new = [prod(prod(s[i],U[i]),ci(s[(i+1)%4])) for i in range(4)]
        check(trace(quad(new)) == trace(quad(U)), "plaquette weight")
        check((quad(new)[1]==0) == (quad(U)[1]==0), "defect indicator")
        check(all(new[j]==f[j] for j in (0,2,3)), "outside edges")
    print("COUNT (63),(69)  Q8 commuting triples 176   C-orbits 92   "
          "image orbits 22/64   patch trials 500")


def photon_and_twist():
    theta = np.linspace(-1.3, 1.7, 9)
    for r in (-1.21, .4, 2.92):
        z = np.arange(-10, 11)[:, None]
        lhs = np.exp(-np.pi*(theta+z)**2 - 2j*np.pi*r*z).sum(axis=0)
        rhs = np.exp(-np.pi*(z+r)**2 + 2j*np.pi*(z+r)*theta).sum(axis=0)
        check(np.max(abs(lhs-rhs)) < 6e-15, "electric Poisson sign")
    for n in (2, 3, 7, 13):
        # One by one by one by n periodic complex. The exact-edge image
        # is three copies of the integer vectors of sum zero.
        d = np.eye(n) - np.roll(np.eye(n), 1, axis=0)
        image = np.kron(np.eye(3), d[:,:-1])
        covol = np.linalg.det(image.T @ image)**.5
        detp = np.linalg.eigvalsh(d.T @ d)[1:].prod()
        check(abs(covol - detp / np.sqrt(n)) < 1e-10, "image covolume")
    print("LOCAL (12)       electric Poisson phases and integer image covolumes verified")
    ratios = []
    for n in (3, 4, 7, 12, 24, 48):
        j = np.arange(n)*2*np.pi
        def omega_sum(phi):
            a,b,c = [np.sin((j + p)/(2*n))**2 for p in phi]
            return np.sum(2*np.arcsinh(np.sqrt(a[:,None,None]+b[None,:,None]+c)))
        v0 = omega_sum((0.,0.,0.))
        for phi in [(1e-3,0,0),(.22,.37,0),(np.pi,0,0),(np.pi,)*3]:
            ratios.append(n*(omega_sum(phi) - v0)/np.linalg.norm(phi))
    check(min(ratios) > .15 and max(ratios) < 1.001, "twist examples")
    print(f"TWIST (60)       finite samples   min ratio {min(ratios):.8f}"
          f"   max ratio {max(ratios):.8f}")


def magnetic_fourier():
    # Integrate the fourth frequency analytically, discretize the other three.
    n = 256
    s = 4*np.sin(np.pi*np.arange(n)/n)**2
    yz = s[:,None] + s[None,:]
    table = []
    for x in s:
        total = yz + x
        kernel = np.divide(yz,np.sqrt(total*(total+4)),
                           out=np.zeros_like(total),where=total!=0)
        table.append(kernel.mean())
    coeffs = np.fft.ifft(table)
    a = np.array([4,8,16,32])
    values = coeffs.real[a]*a**4
    check(np.max(abs(coeffs.imag)) < 2e-16, "real symmetry")
    check(np.all(values > .09) and abs(values[-1]-1/np.pi**2)<.003,
          "magnetic cross kernel")
    print("SHARP (74)       r^4 C23,23(r e1), r=4,8,16,32   " +
          "  ".join(f"{v:.7f}" for v in values) + f"   target {1/np.pi**2:.7f}")

def transfer():
    # Z2 Wilson with one vertex on each of the three spatial axes.
    states = np.array(list(itertools.product((1,-1), repeat=3)), dtype=float)
    n = len(states)
    neg = (states[:,None,:]!=states[None,:,:]).sum(axis=-1)
    T = .22**neg
    T /= np.linalg.eigvalsh(T)[-1]
    check(np.linalg.eigvalsh(T)[0] > 0, "transfer is PSD")
    L = 16
    powers = [np.linalg.matrix_power(T,t) for t in range(2*L+1)]
    d = L//2
    A = powers[d].trace()
    B = powers[L].trace()
    marker = (3 + states[:,0] + .4*states[:,2])/5
    rng = np.random.default_rng(932)
    feature = rng.normal(size=(4,n,n))
    feature[0] = np.ones((n,n))
    f = np.einsum('iab,icd->abcd', feature,feature)
    def arc(q, kernel, p):
        # End-point x, start-point y, long-arc neighbors b,c. Mirror
        # feature order is (y,b) on the left and (x,c) on the right.
        return np.einsum('x,xy,yb,bc,cx,ybxc->',p,powers[q],T,
                         powers[L-q-2],T,kernel,optimize=True)/B
    star = arc(d, f*f, np.ones(n))
    ratios = []
    for g in (1,2,3,4,6,7):
        lhs = np.dot(marker,np.diag(powers[2*g])) * star / B
        rhs = arc(g,f,marker)**2
        ratios.append(rhs/lhs)
        check(rhs <= lhs and rhs>0, "marked arc test")
    lhs_open = []
    for scalar in (.001,.2,.7):
        u = 1 + scalar*states[:,0]
        u = u/np.linalg.norm(u)
        # Arc length a=1, variables X,X',Y,Y'.
        xx = u[:,None]*T*u[None,:]
        p = np.einsum('ab,bc,cd,da->abcd',T,powers[d-1],T,powers[d-1])/B
        p1 = np.einsum('a,ab,bc,cd,d->abcd',u,T,powers[d-1],T,u)
        p2 = p1.transpose(2,3,0,1)
        product = xx[:,:,None,None]*xx[None,None,:,:]
        check(np.max(abs(B*p*product-p1*p2)) < 1e-16, "affinity identity")
        affinity = np.sqrt(B*p*product).sum()
        check(abs(affinity-np.sqrt(p1*p2).sum()) < 1e-14, "affinity sum")
        check(abs(p1.sum() - u @ powers[d+1] @ u)<1e-14, "open mass")
        # Pushforward to the first spin only at the starting vertex.
        indicator = np.stack([states[:,0]==s for s in (1,-1)]).astype(float)
        po = indicator @ p.sum(axis=(1,3)) @ indicator.T
        mu = indicator @ xx.sum(axis=1)
        check(affinity <= B**.5*(np.sqrt(mu) @ np.sqrt(po) @ np.sqrt(mu))+1e-13,
              "coarse trial bound")
        lhs_open.append(affinity)
        # The CMI telescope for a non-stationary chain.
        z = u @ powers[2*d] @ u
        def mi(i,j):
            alpha = powers[i]@u
            beta = powers[2*d-j]@u
            density = alpha[:,None]*powers[j-i]*beta[None,:]/z
            prod = np.outer(density.sum(axis=1),density.sum(axis=0))
            return (density*np.log(density/prod)).sum()
        b = d//2
        total = sum(mi(j,d+j-1)-mi(j-1,d+j-1) for j in range(1,b+1))
        bound = mi(b,d)-mi(0,d)
        check(-1e-12 < total <= bound+1e-12 and bound <= np.log(A/z**2)+1e-12,
              "non-stationary CMI")
    print(f"SECTOR (35)      max RHS/LHS {max(ratios):.7f}   "
          "OPEN (57) affinities " + "  ".join(f"{x:.7f}" for x in lhs_open))


def rays():
    # Real Gram kernel with three nearly independent positive blocks.
    base = np.array([[1.,.2],[.2,1.]])/1.2
    K = np.kron(np.eye(3),base)+np.full((6,6),.0002)
    K /= np.linalg.eigvalsh(K)[-1]
    values, eig = np.linalg.eigh(K)
    q = 3
    f = eig[:,-q:]
    ell = np.linalg.norm(f,axis=1)
    theta = f/ell[:,None]
    delta = 1-values[-q]
    check(np.min(K@ell-(1-delta)*ell)>-1e-13,"polar comparison")
    vectors = []
    for a in (0,2,4):
        chi = np.maximum(0,1-4*np.linalg.norm(theta-theta[a],axis=1))
        u = ell*chi
        vectors.append(u/np.linalg.norm(u))
    check(np.max(abs(np.array(vectors)@np.array(vectors).T-np.eye(q)))<1e-12,
          "disjoint rays")
    left, right = vectors[0], vectors[-1]
    R = np.eye(6)-K
    Q = (np.eye(6)+K)/2
    xi = np.diag(K)/np.trace(K)
    k = K/np.sqrt(np.outer(xi,xi))
    g = left/np.sqrt(xi)
    entry = (np.eye(6) + k*xi[None,:])/2
    subset = g >= .5
    tau = 1e-5
    trace = np.trace(K@K)
    for j in range(1,5):
        larger = subset | (k@(xi*subset)>=tau)
        flux = np.sum(K[subset,:][:,~larger]**2)/trace
        check(flux<=np.trace(K)*tau/trace+1e-14, "growth flux")
        g = entry@g
        check(np.min(g[larger]) >= .5*(tau/2)**j, "positive propagation")
        v = right @ np.linalg.matrix_power(Q,j) @ left
        bound = j/2 * np.sqrt((left@R@left)*(right@R@right))
        check(0 < v <= bound+1e-12, "positive crossing")
        subset = larger
    print(f"GAP (56), ALL (65)   three disjoint trials   "
          f"max Rayleigh cost {max(u@R@u for u in vectors):.7f}")


def cold():
    rng = np.random.default_rng(107)
    total = 0
    for m in (1,8,22,92):
        for _ in range(30):
            excited = rng.uniform(.01,15,size=200)
            def K(t):
                return m + np.exp(-t*excited).sum()
            def X(t):
                return K(t)**2 / K(2*t)
            U = J = 0.
            for j in range(17):
                t = 2**j
                q = K(1.5*t)**2/(K(t)*K(2*t))
                check(q**2 + 1e-12 >= X(2*t)/X(t), "convex dyadic power")
                U += X(t)*(1-q)
                J += .5*np.log(K(t)*K(32*t))-np.log(K(16.5*t))
            check(U <= X(1)-np.sqrt(m*X(1)) + 1e-11, "U sum")
            check(J <= 2.5*np.log(K(1)/m)+1e-11, "J sum")
            total += 1
    print(f"COLD (79)        {total} finite spectra, m = 1, 8, 22, 92")


def spatial():
    # Every kernel is piecewise linear with breakpoints from the given list.
    half = F(33,2)
    def compare(q, dilation, lower, upper):
        knots = sorted({F(1), F(32), half, q, dilation, q*dilation})
        ratios = []
        for x in knots:
            def plus(s):
                return max(F(0), s-x)
            def entropy(s):
                return (q*plus(s)-plus(q*s))/(q-1)
            j = (plus(1)+plus(32))/2-plus(half)
            delta = entropy(1)-entropy(dilation)
            check(lower*delta <= j <= upper*delta, "spatial knot")
            if delta:
                ratios.append(j/delta)
        check(max(ratios) == upper, "sharp upper constant")
        if lower:
            check(min(ratios)==lower,"sharp lower constant")

    for q in (F(101,100), F(2), F(3), F(7), F(16), half):
        compare(q, F(32), F(0), F(31,66))
    compare(F(2), F(16), F(1,4), F(1,2))
    compare(half, F(2), F(0), F(961,132))
    check(F(45,256)*F(66,31) == F(1485,3968), "spatial budget")
    print("SPATIAL (81),(84),(85)   exact knots   31/66   [1/4,1/2]   961/132")


if __name__ == "__main__":
    constants()
    quaternion_tables()
    photon_and_twist()
    magnetic_fourier()
    transfer()
    rays()
    cold()
    spatial()

