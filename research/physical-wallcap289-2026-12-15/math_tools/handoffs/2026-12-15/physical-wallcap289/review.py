"""Independent finite algebra checks for Review.md. No sampling of a Wilson law."""
from math import asin, atan2, exp, floor, hypot, log, pi, sin, sqrt
import numpy as np

seed = 289311
rng = np.random.default_rng(seed)


def dyadic(x):
    return 2.0 ** np.floor(np.log2(x))


def budget():
    samples = 0
    for exponent in (32, 56, 96, 160, 256):
        L = 2.0 ** exponent
        for rho in (1.0, L ** -0.25, L ** -0.75):
            beta = rho * L
            ell = 1.0 + log(beta)
            R = dyadic(sqrt(beta / ell))
            for H in (1, 2, 8, 32, 128):
                for count in (1, 6, 30, 200, 1000):
                    mass = rng.exponential(size=count)
                    mass /= mass.sum()
                    n = np.maximum(1.0, np.floor((mass * H**2 * L * ell / rho) ** 0.25))
                    E = rng.exponential(size=count)
                    E /= E.sum() * H**2 * ell
                    m = n**2 * E * rng.random(count)**3
                    S = rng.random(count)
                    S *= min(1.0, H / S.sum())
                    D = dyadic(np.minimum.reduce([np.full(count, R), np.sqrt(L) / n,
                                                  n * sqrt(rho / (H * ell))]))
                    assert (n**2 * D**2).max() <= L * 1.00001
                    assert (n**2 * D**2).sum() <= H * L * 1.00001
                    a = rho * m / D**2
                    f = rho * n**4 / L
                    assert np.max(a / ((H*ell + f)*E)) < 32
                    assert np.sqrt(a*S).sum() < 12 and a.sum() < 40
                    kappa = n * np.sqrt(rho*m/L)
                    K = kappa.sum()
                    assert K <= 1.00001
                    v = np.minimum(1.0, H*kappa/K)
                    d = dyadic(np.minimum.reduce([np.full(count, R), np.sqrt(L*v) / n,
                                                  n / sqrt(H)]))
                    assert (n**2 * d**2).sum() <= H * L * 1.00001
                    actual = rho*m/d**2
                    bound = H*ell*E + kappa**2 + (K/H)*kappa
                    assert np.max(actual/bound) < 32
                    assert np.sqrt(actual*S).sum() < 16 and actual.sum() < 70
                    samples += count
    print("budget components", samples)
    for exponent in (64, 128, 256, 512):
        L = 2.0 ** exponent
        ell = 1.0 + log(L)
        n = L**0.125
        count = floor(L*ell/n**4)
        ratio = count*n**4/L
        assert ratio > 0.99*ell
        print("L=2^%d old aggregate / L = %.5g" % (exponent,ratio))


def kl():
    tests = 0
    for T in (4, 8, 16, 32, 128, 320, 600):
        r = exp(-T)
        for x in np.linspace(0.0, 1.12, 1001):
            q = exp(-x*T)
            divergence = q*log(q/r)
            if q < 1:
                divergence += (1-q)*(np.log1p(-q)-np.log1p(-r))
            assert q <= max(exp(-T/2),4*divergence/T)*(1+1.e-12)
            tests += 1
    print("binary KL pairs", tests)


eye = np.eye(3)


def cross(w):
    x,y,z = w
    return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])


def adjoint(w):
    # SU(2) tangent w acts by twice the ordinary cross product.
    x = 2*cross(w)
    t = 2*np.linalg.norm(w)
    a, b = (sin(t)/t, 2*(sin(t/2)/t)**2) if t else (1.,0.5)
    return eye + a*x + b*(x@x)


def dexp(w):
    x = -2*cross(w)
    t = 2*np.linalg.norm(w)
    a,b = (2*(sin(t/2)/t)**2, (t-sin(t))/t**3) if t > 1.e-4 else (0.5-t*t/24,1/6)
    return eye + a*x + b*(x@x)


def eta(j,t,k,D):
    r = max(1,hypot(j,t-0.5))
    e = min(1,max(0,3-6*r/D))
    return e*(atan2(t-0.5+(k==1),j+(k==0))-atan2(t-0.5,j))/pi


def make_paths(D):
    keys = [(j,t,k) for j in range(D//2+1) for t in range(-D//2,D//2+2)
            for k in (0,1) if (j or k==0) and eta(j,t,k,D)]
    fields = {}
    paths = {}
    bases = {}
    for j,t,k in keys:
        r = max(1,hypot(j,t-0.5))
        s = int(dyadic(r))
        nodes = []
        for q,weight in ((s,2-r/s),(2*s,r/s-1)):
            if not weight:
                continue
            for a in range(q,2*q):
                if a not in fields:
                    y = rng.normal(size=3)
                    fields[a] = y/np.linalg.norm(y)
                for b in range(4*q,5*q):
                    assert b > j
                    steps = [(0,(u,-a,0),1) for u in range(b)]
                    steps += [(0,(b,u,1),1) for u in range(-a,t)]
                    steps += [(0,(b,u-1,1),-1) for u in range(-a,t,-1)]
                    steps += [(1,(u-1,t,0),-1) for u in range(b,j,-1)]
                    for _,key,_ in steps:
                        if key not in bases:
                            bases[key] = adjoint(rng.normal(size=3))
                    nodes.append((fields[a],weight/q**2,steps))
        paths[(j,t,k)] = nodes
    for key in keys:
        bases.setdefault(key, eye)
    return keys,paths,bases


def speed(D,keys,paths,bases,gamma,psi,deriv=True):
    n = len(keys)
    index = {key:idx for idx,key in enumerate(keys)}
    val = np.zeros((n,3))
    jac = np.zeros((2,3*n,3*n))
    for i,key in enumerate(keys):
        block = slice(3*i,3*i+3)
        for start,weight,steps in paths[key]:
            v = gamma*start
            partial = []
            for stage,edge,orientation in steps:
                R = bases[edge]
                after = R.T@v if orientation>0 else R@v
                if deriv:
                    grad = 2*R.T@cross(v) if orientation>0 else -2*cross(after)
                    partial.append((stage,index.get(edge),grad,R.T if orientation>0 else R))
                v = after
            val[i] += weight*v
            if deriv:
                suffix = eye
                for stage,col,grad,rot in reversed(partial):
                    if col is not None:
                        jac[stage,block,3*col:3*col+3] += weight*(suffix@grad)
                    suffix = suffix @ rot
        x = val[i].copy()
        t = np.linalg.norm(x)
        B = eye
        if psi and t:
            scale = asin(t)/t
            B = scale*eye + (1/sqrt(1-t*t)-scale)*np.outer(x,x)/(t*t)
            val[i] *= scale
        coeff = eta(*key,D)
        val[i] *= coeff
        jac[:,block,:] = coeff*(B@jac[:,block,:])
    return val,jac


def jacobians():
    maxfd,maxtrace,maxseries,maxratio = 0.,0.,0.,0.
    trials = 0
    for D in (4,8):
        keys,paths,bases = make_paths(D)
        for psi in (False,True):
            for gamma in (0.01,0.04,0.10):
                V,parts = speed(D,keys,paths,bases,gamma,psi)
                J = parts.sum(axis=0)
                tr = np.array([np.trace(J[3*i:3*i+3,3*i:3*i+3]) for i in range(len(keys))])
                maxtrace = max(maxtrace,abs(tr).max())
                assert abs(tr).max() < 1.e-12
                h = rng.normal(size=V.shape)
                diff = []
                step = 1.e-6
                for sign in (1,-1):
                    perturbed = dict(bases)
                    for key,y in zip(keys,h):
                        perturbed[key] = adjoint(sign*step*y)@bases[key]
                    diff.append(speed(D,keys,paths,perturbed,gamma,psi,False)[0])
                err = abs((diff[0]-diff[1])/(2*step) - (J@h.ravel()).reshape(V.shape)).max()
                maxfd = max(maxfd,err)
                assert err < 1.e-8
                for i,(j,t,k) in enumerate(keys):
                    for l,(j2,t2,k2) in enumerate(keys):
                        if np.linalg.norm(parts[1,3*i:3*i+3,3*l:3*l+3])>1.e-14:
                            assert j2 >= j and t2 == t and k2 == 0
                for z in (1.,-1.,0.5,-0.5):
                    P = np.vstack([dexp(z*v)@J[3*i:3*i+3] for i,v in enumerate(V)])
                    Z = z*P
                    sign,logdet = np.linalg.slogdet(np.eye(len(P))+Z)
                    assert sign == 1
                    power = np.eye(len(P))
                    series = 0.
                    for m in range(1,17):
                        power = power@Z
                        series += (-1)**(m+1)*np.trace(power)/m
                    maxseries = max(maxseries,abs(logdet-series))
                    assert abs(logdet-series) < 1.e-10
                    ratio = abs(logdet)/(gamma**2*z**2*(1+log(D)))
                    maxratio = max(maxratio,ratio)
                    trials += 1
    print("Jacobians",trials,"max self trace %.3g, derivative error %.3g, log series %.3g, normalized cost %.3g"
          % (maxtrace,maxfd,maxseries,maxratio))
    assert maxratio > 1.e-8


def scaled_forms():
    # Common scalar rescaling of the covariant massive normal equation.
    side = 5
    n = side**2
    edges = [(i, i+1) for i in range(n) if i % side < side-1]
    edges += [(i, i+side) for i in range(n-side)]
    maximum = 0.
    cases = 0
    for trial in range(8):
        B = np.zeros((3*len(edges),3*n))
        for j,(a,b) in enumerate(edges):
            B[3*j:3*j+3,3*a:3*a+3] = eye
            B[3*j:3*j+3,3*b:3*b+3] = -adjoint(rng.normal(size=3))
        T = B.T@B
        A = rng.normal(size=3*n)
        for radius in (1,3,8,32,128):
            M = T + np.eye(3*n)/radius**2
            x0 = np.linalg.solve(M,A/radius**2)
            base = np.linalg.norm(B@x0)**2 + np.linalg.norm(x0-A)**2/radius**2
            for weight in 10.**np.arange(-12,19,3):
                x = np.linalg.solve(weight*M,weight*A/radius**2)
                energy = weight*(np.linalg.norm(B@x)**2 + np.linalg.norm(x-A)**2/radius**2)
                euler = weight*np.dot(A,A-x)/radius**2
                maximum = max(maximum,abs(energy/(weight*base)-1),
                              abs(euler/energy-1),np.linalg.norm(x-x0)/np.linalg.norm(x0))
                cases += 1
    assert maximum < 1.e-11
    print("scaled forms",cases,"max relative discrepancy %.3g" % maximum)


def local_price():
    count = 0
    largest = 0.
    for exponent in (24, 48, 72, 128, 240):
        L = 2.**exponent
        for rho in (0.25,1.,4.,L**-0.65):
            beta = rho*L
            ell = 1 + log(beta)
            R = dyadic(sqrt(beta/ell))
            for H in (1.,2.,8.,128.,1024.):
                n = np.floor(2.**rng.uniform(0,exponent/2,1500))
                x = rho*n**2
                h = np.log1p(x/H)
                assert np.max(ell*x/(beta*H*h)) < 1.5
                active = x > np.maximum(H,H**2*h)
                assert np.all(x[~active] <= 2*H**2*h[~active])
                if np.any(active):
                    n,x,h = n[active],x[active],h[active]
                    N = np.ceil(np.sqrt(1+x/H))
                    # For N > 2**53 the double precision ceil can lose one ulp.
                    assert np.all(x/N**2 <= H*(1+8*np.finfo(float).eps))
                    assert np.all((1+np.log(N))/h < 4)
                    D = dyadic(np.minimum.reduce([np.full_like(n,R),np.sqrt(L)/n,
                                                  n/sqrt(H), n*np.sqrt(rho/(H*h))]))
                    assert np.all(n**2*D**2 <= np.minimum(L,rho*n**4/(H*h))*1.00001)
                    ratios = x/D**2/(H*h+rho*n**4/L)
                    largest = max(largest,np.max(ratios))
                    count += len(n)
    print("active local price components",count,"max ratio %.3g" % largest)
    assert largest < 32


if __name__ == "__main__":
    print("seed",seed)
    budget()
    kl()
    jacobians()
    scaled_forms()
    local_price()

