"""Reproduce the finite checks in physical-ghost103. Python 3 + NumPy, no input files."""
from fractions import Fraction as F
from itertools import product
from math import cos, pi, log, sqrt, isqrt
from collections import Counter
import numpy as np


def need(ok, note):
    if not ok:
        raise AssertionError(note)


def exact_inverse_det(a):
    """Gauss-Jordan, rational arithmetic, with simultaneous determinant."""
    n = len(a)
    b = np.hstack((a, np.eye(n, dtype=object))).astype(object)
    b = np.vectorize(F, otypes=[object])(b)
    det = F(1)
    for k in range(n):
        row = next(i for i in range(k, n) if b[i, k])
        if row != k:
            b[[k, row]] = b[[row, k]]
            det = -det
        pivot = b[k, k]
        det *= pivot
        b[k] = b[k] / pivot
        for i in range(n):
            if i != k:
                b[i] = b[i] - b[i, k] * b[k]
    need(np.array_equal(b[:, :n], np.eye(n)), "rational elimination")
    return b[:, n:], det


def rotation(q):
    a, x, y, z = q
    k = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]], dtype=object)
    return np.eye(3, dtype=object) + 2 * (a*k + k@k)


def schur():
    """Small overdetermined d with noncommuting SU(2) transport."""
    quats = [[F(a, 5) for a in v] for v in
             [(3,4,0,0), (3,0,4,0), (3,0,0,4), (5,0,0,0)]]
    rots = list(map(rotation, quats))
    need(all(np.array_equal(t.T @ t, np.eye(3)) for t in rots), "Ad orthogonality")
    need(not np.array_equal(rots[0] @ rots[1], rots[1] @ rots[0]), "noncommuting")
    d = np.full((12,9), F(0), dtype=object)
    for j, (x, y) in enumerate([(0,1),(1,2),(2,0),(0,2)]):
        d[3*j:3*j+3, 3*x:3*x+3] = np.eye(3, dtype=object)
        d[3*j:3*j+3, 3*y:3*y+3] = -rots[j]
    b = np.array([F(i-4, 3+i) for i in range(9)], dtype=object)
    for s in [F(1,100), F(1,3), F(5,4), F(7)]:
        aa = d.T @ d + s*np.eye(9, dtype=object)
        cc = d @ d.T + s*np.eye(12, dtype=object)
        ai, da = exact_inverse_det(aa)
        ci, dc = exact_inverse_det(cc)
        need(dc == s**3 * da > 0, "determinant powers")
        need(np.array_equal(d @ ai, ci @ d), "intertwining")
        need(np.array_equal(np.eye(9,dtype=object)-d.T @ ci @ d, s*ai), "Schur")
        z = ci @ d @ b
        err = b - d.T @ z
        need(err @ err + s*(z @ z) == s*(b @ ai @ b) > 0, "source sign")
        u = s*ai@b
        need(d@u @ (d@u)+s*((u-b)@(u-b)) == s*b@(d.T@d)@ai@b, "x/(x+s)")
    print("exact  four Schur complements, real source sign, determinant exponents")


def rational():
    """Two test functions with known interlacing roots. No input coefficient table."""
    cases = [(F(1), (F(7,4),F(9,4)), (2,8)), (F(0), (F(1,4),F(3,4)), (2,))]
    for c, w, roots in cases:
        poles = [1,5]
        for k in range(1,32):
            x = F(k,3)
            f = c+sum(a/(x+s) for a,s in zip(w,poles))
            need(f == (x+2)*((x+8) if c else 1)/((x+1)*(x+5)), "partial fraction")
        b = [sum(a*(-1)**k/F(6+s)**(k+1) for a,s in zip(w,poles))
             for k in range(13)]
        b[0] += c
        u = [F(0)]
        for k in range(1,13):
            u.append((k*b[k] - sum(b[i]*u[k-i] for i in range(1,k)))/b[0])
            ell = sum(F(1,6+s)**k for s in poles) - sum(F(1,6+t)**k for t in roots)
            need((-1)**k*u[k] == ell and 0 < ell <= F(1,7)**k, "log coefficients")
        print("exact  rational c=%d  ell_4=%s" % (c, u[4]))


def half_shift():
    """Phases are exact turns (not radians) in the embedded U(1)."""
    checks = 0
    for a,b,c in ((4,5,8), (5,4,6), (16,32,128)):
        # Fields are independent of coordinate 2.
        def link(r,z,d):
            if d == 0:
                return F(z,a*c)
            if d == 2 and z == c-1:
                return -F(r,a)
            return F()
        def gauge(r,z):
            return F(-r if z < c//2 else r, 2*a)
        for r,z in product(range(a),range(c)):
            for d in range(3):
                rp,zp = (r+(d == 0))%a, (z+(d == 2))%c
                shift = link(r,(z+c//2)%c,d)
                cy = link(r,z,d)+F(int(d == 0 and r == a-1),2)
                need((shift - gauge(r,z) - cy + gauge(rp,zp))%1 == 0, "translated seam")
                checks += 1
            plaquette = (link(r,z,0)+link((r+1)%a,z,2)
                         -link(r,(z+1)%c,0)-link(r,z,2))
            need((plaquette + F(1,a*c))%1 == 0, "uniform flux")
        need(sum(link(r,0,0) for r in range(a)) == 0, "positive cycle")
        need(sum(link(r,c//2,0) for r in range(a)) == F(1,2), "negative cycle")
    print("exact  (28) checked %d links modulo one, including both corners" % checks)


def flat_second():
    """Independent flat Hessian using rational cosines on even tori."""
    cases = 0
    for c2 in [[2,0,-2,0], [2,1,-1,-2,-1,1]]:
        modes = list(product(c2,repeat=3))
        for s in [F(1,100), F(1,3), F(1), F(2), F(5), F(8), F(60)]:
            g = [1/(6+s-sum(m)) for m in modes]
            a = sum(g)/len(g)
            b = sum(F(k[0],2)*v for k,v in zip(modes,g))/len(g)
            need((6+s)*a-6*b == 1, "free Green")
            val = 8*(b-a*a+b*b)
            need(val >= 32/(6+s)**4, "flat directional lower bound")
            cases += 1
    print("exact  flat SU(2) Hessian lower bound on 4^3 and 6^3, %d shifts" % cases)


def exact_path():
    """Positive finite law, not Wilson, with hidden records."""
    # Integer square roots before normalization.
    p = np.array([[1,2,2], [4,2,1]],dtype=object)
    q = np.array([[3,2,6], [1,4,8]],dtype=object)
    # Sums of squares are 9,21 and 49,81. Compare squared affinities exactly.
    def test(p, q):
        def rows(r):
            return [sum(int(x)**2 for x in row) for row in r]
        a,b = rows(p), rows(q)
        den = sum(a)*sum(b)
        path_ov, accept = 0,0
        for i,j,u,v in product(range(2),range(2),range(3),range(3)):
            c = int(p[i,u]*q[j,v])
            d = int(p[j,u]*q[i,v])
            path_ov += c*d
            accept += min(c*c,d*d)
        # Squared two-record affinity has one square root. Compare after rearranging.
        diff = path_ov - a[0]*b[0]-a[1]*b[1]
        need(diff < 0 or diff*diff < 4*a[0]*a[1]*b[0]*b[1], "strict path loss")
        need(0 < accept < path_ov < den, "acceptance")
        return F(accept,den),F(path_ov,den)
    acc,ov = test(p,q)
    rho = F(2,3)
    k = np.array([[5,1],[1,5]],dtype=object)
    k32 = np.linalg.matrix_power(k,32)
    need(F(k32[0,0]-k32[0,1],k32[0,0]+k32[0,1]) == rho**32 < rho, "center odds")
    print("exact  finite path exchange acceptance=%s affinity=%s, two-state odds" % (acc,ov))


def lattice(n, rots):
    sites = list(product(range(n),repeat=3))
    num = {x:i for i,x in enumerate(sites)}
    h = 6*np.eye(3*len(sites))
    for m,x in enumerate(sites):
        for j in range(3):
            y = list(x)
            y[j] = (x[j]+1)%n
            k = num[tuple(y)]
            h[3*m:3*m+3,3*k:3*k+3] -= rots[j]
            h[3*k:3*k+3,3*m:3*m+3] -= rots[j].T
    return h


def finite():
    """Real SU(2) spatial fields on 5^3, not a production draw."""
    th = .19
    co,si = np.cos(th), np.sin(th)
    rr = [rotation([co,si,0.,0.]).astype(float),
          rotation([co,0.,si,0.]).astype(float), np.eye(3)]
    n = 5
    v = n**3
    h0 = lattice(n, [np.eye(3)]*3)
    h = lattice(n,rr)
    x,y = np.linalg.eigvalsh(h),np.linalg.eigvalsh(h0)
    need(x.min() > 0 and x.max() < 12 and abs(y[0]) < 1e-12, "spectrum")
    A = 16*si**4*(1-si**4)
    need(abs(A - (3-np.trace(rr[0] @ rr[1] @ rr[0].T @ rr[1].T))) < 1e-13,
         "fundamental commutator")
    loop4 = (np.sum((6-y)**4)-np.sum((6-x)**4))/(8*v)
    need(abs(A-loop4)<1e-10, "four-loop multiplicity")
    # Uniform spatial links in the abelian subgroup, flat with nontrivial winding.
    yw = np.linalg.eigvalsh(lattice(n,[rr[0],rr[2],rr[2]]))
    def price(s, z=x):
        return float((np.log(z+s).sum()-np.log(y+s).sum())/2)
    need(price(.02,yw)>0 and price(.02,y)==0, "winding and pure abelian adjoint")
    s = 1.
    terms = np.arange(1,129)
    moments = (((6-y[:,None])/(6+s))**terms - ((6-x[:,None])/(6+s))**terms).sum(axis=0)
    need(moments.min()>-1e-11,"nonnegative total loop terms")
    exact, partial = price(s), float((moments/(2*terms)).sum())
    t = 6/(6+s)
    need(-2e-12 <= exact-partial <= 2*v*t**129/(129*(1-t)), "loop remainder")
    need(exact >= v*A/(6+s)**4, "plaquette price")
    f = lambda z: 1+1.75/(z+1)+2.25/(z+5)
    df = float((np.log(f(y)).sum()-np.log(f(x)).sum())/2)
    need(abs(df - (price(1)-price(2)+price(5)-price(8)))<3e-12, "compressed determinant")
    need(0 < df < price(1), "interlacing bound")
    print("float  5^3 constant noncommuting links  A=%.9f D_1=%.9f D_f=%.9f" %
          (A,exact,df))
    print("float  flat winding D_.02=%.9f, U(1)^3 true adjoint D_.02=0" % price(.02,yw))
    # Absent a Jacobian all three variations need not cancel. Check the second derivative.
    g = np.linalg.inv(h+np.eye(len(h)))
    j = np.zeros_like(h)
    k = np.zeros_like(h)
    p = slice(0,3)
    q = slice(3*n*n,3*n*n+3)
    gen = np.array([[0.,-2.,0.],[2.,0.,0.],[0.,0.,0.]])
    j[p,q], k[p,q] = -gen@rr[0], -gen@gen@rr[0]
    j[q,p], k[q,p] = j[p,q].T, k[p,q].T
    d2 = float(np.trace(g@k-g@j@g@j)/2)
    def perturbed(u):
        a = h.copy()
        ru = np.array([[cos(2*u),-np.sin(2*u),0.],[np.sin(2*u),cos(2*u),0.],[0.,0.,1.]])
        a[p,q] = -ru@rr[0]
        a[q,p] = a[p,q].T
        return np.linalg.slogdet(a+np.eye(len(h)))[1]/2
    step = .002
    d2_numeric = (perturbed(step)+perturbed(-step)-2*perturbed(0))/step**2
    need(abs(d2-d2_numeric)<1e-6, "Hessian sign")
    print("float  single-link log determinant second derivative %.9f" % d2)
    # Noncommuting pair of covariant backgrounds. Compare both densities exactly
    # in Gaussian form before approximating determinants numerically.
    hy = lattice(n,[rr[1],rr[2],rr[0]])
    need(np.linalg.norm(h@hy-hy@h)>1., "pair does not commute")
    E = float(np.sum((hy-h)**2)/2)
    x, vx = np.linalg.eigh(h)
    y, vy = np.linalg.eigh(hy)
    A = (vx*(1/f(x)))@vx.T
    B = (vy*(1/f(y)))@vy.T
    m = ((vy*np.sqrt(f(y)))@vy.T)@(B-A)@((vx*np.sqrt(f(x)))@vx.T)
    ld = lambda a: np.linalg.slogdet(a)[1]
    jcost = 0.5*ld((A+B)/2)-0.25*(ld(A)+ld(B))
    sym = float(np.sum(m*m)/2)
    need(abs(jcost-.25*ld(np.eye(len(h))+m.T@m/4))<1e-10, "pair affinity")
    alpha = (1.75/13**2+2.25/17**2)/f(12.)
    hx = np.linalg.eigvalsh((vx[:3,:]*(1/(x+1)))@vx[:3,:].T)[-1]
    hy0 = np.linalg.eigvalsh((vy[:3,:]*(1/(y+1)))@vy[:3,:].T)[-1]
    lo = E*alpha**2/10
    up = E*(sqrt(hx)+sqrt(hy0))**2/16
    need(0 < lo < jcost < sym/8 < up, "noncommuting Gaussian pair (40)")
    print("float  (40) %.9f < %.9f < %.9f < %.9f" % (lo,jcost,sym/8,up))


def polynomial():
    checks = 0
    for a,s,k in product([0.,.0625,1.5],[.002,1.,10.],[1,5,23,41]):
        x = np.linspace(0.,12.,301)
        y = (12+a-2*x)/(12-a)
        z = (np.sqrt(12+s)-np.sqrt(a+s))/(np.sqrt(12+s)+np.sqrt(a+s))
        t = np.polynomial.chebyshev.chebval(y,[0]*k+[1])
        delta = 2*z**k/(1+z**(2*k))
        err = 2*z**(k+1)/((k+1)*(1-z))
        c = (1-delta*t)/(x+s)
        coeff = [2*log((sqrt(12+s)+sqrt(a+s))/2)] + [-2*z**j/j for j in range(1,k+1)]
        ell = np.polynomial.chebyshev.chebval(y,coeff)-np.log(x+s)
        good = x>=a
        need(np.max(abs(ell[good])) <= err+1e-10, "log error")
        need(np.max(abs(1-(x[good]+s)*c[good])) <= delta+1e-10, "inverse error")
        need(np.all(c>0), "polynomial positivity")
        need(np.all(ell[~good]>=-1e-9), "low logarithm sign")
        low = (x>0) & (~good)
        need(np.all(ell[low] <= err + np.log(a/x[low]) + 1e-9), "low logarithm price")
        if a:
            need(np.all(c[~good] <= min(1/s,2*k*k/(12-a))+1e-9), "low inverse")
        checks += len(x)
    print("float  (30)-(32) positivity and residuals at %d scalar points" % checks)


def seam():
    # Midpoint frequency sums only, not certified integrals.
    n = 96
    u = 2-2*np.cos(2*pi*(np.arange(n)+.5)/n)
    x = u[:,None,None]+u[None,:,None]+u[None,None,:]
    def kl(f):
        z = 1/(x*f)
        return 1.5*float(np.mean(z-1-np.log(z)))
    values = [kl(1/(x+s)) for s in (1., .25, .0625, 0.)]
    need(all(a>b for a,b in zip(values,values[1:])) and abs(values[-1])<1e-15, "seam")
    need(kl(1/np.sqrt(x))>0, "square root mismatch")
    print("float  (36) 96^3 midpoint, s=1,.25,.0625,0  "+" ".join("%.8f"%v for v in values))


def abelian():
    """Rigorous lower sums from nonzero spatial Fourier pairs, equations (38)-(39)."""
    def atan(d, terms):
        return sum(F((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(terms))
    # Machin: 4*atan(1/5)-atan(1/239) = pi/4.
    pl = 16*atan(5,26)-4*atan(239,27)
    ph = 16*atan(5,27)-4*atan(239,26)
    need(3<pl<ph<4 and ph-pl < F(1,10**33), "Machin brackets")
    scale = 10**32
    def up(a,b):
        return (a+b-1)//b
    def qbounds(h):
        m = isqrt(h*scale**2)
        dlow = pl.numerator*m//(32*pl.denominator)
        dhi = up(ph.numerator*(m+1),32*ph.denominator)
        r = 44
        n = 2**r
        # (1-d/n)^n <= exp(-d) <= (1+d/n)^(-n).
        lo = scale-up(dhi,n)
        hi = up(n*scale**2,n*scale+dlow)
        for _ in range(r):
            lo = lo*lo//scale
            hi = up(hi*hi,scale)
        need(0<lo<=hi<scale and hi-lo < scale//10**10, "exponential bracket")
        return lo,hi
    counts = Counter()
    for x,y,z in product(range(17), range(33), range(129)):
        h = 64*x*x + 16*y*y + z*z
        if 0<h<=128**2:
            counts[h] += 2**((x>0)+(y>0)+(z>0))
    a,b = 0,0
    for h,mult in counts.items():
        lo,hi = qbounds(h)
        hi32 = hi
        for _ in range(5):
            hi32 = up(hi32*hi32,scale)
        p, q = lo,hi32
        for r in range(1,81):
            a += mult*(3*max(p-q,0)**2//(scale*r))
            if h%2 and r%2:
                b += mult*(12*p*p//(scale*r))
            p = p*lo//scale
            q = up(q*hi32,scale)
    need(sum(counts.values())==273992 and len(counts)==3794, "mode count")
    need(a*10**8>33981205108*scale and b*10**8>64296137659*scale, "compact control")
    print("exact  U(1)^3 J > %d/10^8, b > %d/10^8 (%d nonzero k)"
          % (a//10**24,b//10**24,sum(counts.values())))


if __name__ == "__main__":
    schur()
    rational()
    half_shift()
    flat_second()
    exact_path()
    abelian()
    finite()
    polynomial()
    seam()
    print("OK  no external coefficient table or production sample used")

