"""Recompute seed10-proof.md. Python standard library only."""
from collections import Counter
from itertools import combinations, product
from math import ceil, comb, cos, cosh, exp, expm1, fsum, log, pi, sin, sqrt, tanh


def close(a, b, tol=3e-10):
    assert abs(a-b) <= tol*(1+abs(a)+abs(b)), (a,b)


def logistic(s):
    z = exp(-abs(s))
    return (z if s >= 0 else 1)/(1+z)


def z(t):
    term = total = 1.
    for j in range(1, 1024):
        term *= t*t/(4*j*(j+1))
        total += term
        if term < 1e-17*total:
            return total
    raise ArithmeticError(t)


def ball(beta, L):
    c = exp(6*beta)/z(6*beta)
    lo, hi = 0., pi
    for _ in range(70):
        r = (lo+hi)/2
        if c*(r-sin(r)*cos(r)) < pi:
            lo = r
        else:
            hi = r
    r = hi
    cap = .75+c*(pi-r)*sin(r)**2/(2*pi)
    n = 4*L**3+2
    B = 2*pi*beta*n
    D = max(1, ceil(B/3))
    cost = 2*expm1(B/(2*D))*D*D
    print(f"L={L} beta={beta:.6f} c={c:.8f} cap-radius={r:.8f} "
          f"old={c/24:.8f} new={min(cap/8,c/24):.8f}  "
          f"worst B={B:.4f} D={D} work upper={ceil(cost)}")


def simpson(f, a, b, n):
    assert n%2 == 0
    h = (b-a)/n
    return h/3*(f(a)+f(b)+fsum((2 if j%2 == 0 else 4)*f(a+j*h) for j in range(1,n)))


def force_test():
    # Vary one boundary link along a unit great circle. Four shared spatial
    # staples and a separate positive mixture of the single electric staple.
    beta = 2.299188
    magnetic = (0.3, 2.7, -1.1, .04)
    arms = (((.3, -2.2), (.7, .1)), ((.2, .9), (.15, -.2), (.65, 2.6)))
    def half(t, j):
        w = [weight*exp(beta*cos(t-u)) for weight,u in arms[j]]
        mag = beta/2*sum(cos(t-u) for u in magnetic)
        electric = beta*sum(v*sin(u-t) for v,(_,u) in zip(w,arms[j]))/sum(w)
        return mag+log(sum(w)), electric
    a,b = -.8,1.7
    S = (half(b,0)[0]-half(b,1)[0])-(half(a,0)[0]-half(a,1)[0])
    W = simpson(lambda t: half(t,0)[1]-half(t,1)[1], a,b,2048)
    close(S,W)
    assert abs(W) <= 2*beta*(b-a)
    print("half-magnetic cancellation", f"S={S:.10f}", f"error={abs(S-W):.2g}")


def walk():
    for B in (.001,.5,1.,2.,3.,5.,30.,100.,500.):
        D = max(1, ceil(B/3))
        for f in (-1.,-.8,-.03,0.,.03,.8,1.):
            S = B*f
            p, q = exp(-(B+S)/(2*D)), exp(-(B-S)/(2*D))
            close(p/(p+q), logistic(S/D))
            if 0 < abs(S) < 300:
                close(1/(1+(q/p)**D),logistic(S))
            steps = D*D if S == 0 else D*tanh(S/2)/tanh(S/(2*D))
            assert steps <= D*D*(1+1e-10)
            lam = B/D
            def spent(fail):
                return -expm1(-lam*fail)/fail if fail else lam
            coins = (spent((1+f)/2)+spent((1-f)/2))/(p+q)
            assert coins <= 2*expm1(B/(2*D))*(1+1e-13)
    print("walk and early-stop tests", 9*7)


def wilson_2d(neutral):
    # Spatial circle of four links, lengths 4 and 8. Characters below n are
    # exactly orthonormal for the discrete second-kind Chebyshev quadrature.
    n, beta = 16, 6.
    ratio = 0.
    ratios = {}
    for j in range(100,0,-1):
        ratio = 1/(2*(j+1)/beta+ratio)
        ratios[j] = ratio
    xi = [1.]
    for j in range(1,n):
        xi.append(xi[-1]*ratios[j])
    theta = [(j+1)*pi/(n+1) for j in range(n)]
    w = [2*sin(t)**2/(n+1) for t in theta]
    char = [[sin((j+1)*t)/sin(t) for j in range(n)] for t in theta]
    labels = list(range(0,n,2 if neutral else 1))
    def Z(L):
        return sum(xi[j]**(4*L) for j in labels)
    def K(l,i,j):
        return fsum(xi[h]**(4*l)*char[i][h]*char[j][h] for h in labels)
    data = []
    for i,j in product(range(n),repeat=2):
        f, g = K(2,i,j), K(4,i,j)
        assert f > 0 and g > 0
        data.append((w[i]*w[j]*f*f/Z(4), w[i]*w[j]*g*g/Z(8), log(f/g)))
    A2 = Z(6)**2/(Z(4)*Z(8))
    close(fsum(x[0] for x in data),1.)
    close(fsum(x[1] for x in data),1.)
    vote, symmetric, product_vote = 0.,0.,0.
    k = 4
    for (pa,_,x),(_,qb,y) in product(data,repeat=2):
        S = x-y
        v = logistic(S)
        vote += pa*qb*2*v
        symmetric += pa*qb/cosh(S)
        for h in range(k+1):
            n0 = k+2
            U = 2*h*(n0-h)/(h*(h-1)+(n0-h)*(n0-h-1))
            product_vote += pa*qb*comb(k,h)*v**h*(1-v)**(k-h)*U
    close(A2,vote)
    close(A2,symmetric)
    close(A2,product_vote)
    print(f"2D neutral={neutral}  A^2={A2:.12f}  max-error="
          f"{max(abs(A2-i) for i in (vote,symmetric,product_vote)):.3g}")


def support(L):
    sites = list(product(range(L), repeat=3))
    links = []
    for x in sites:
        for i in range(3):
            y = list(x)
            y[i] = (y[i]+1)%L
            links.append((x,tuple(y)))
    a, b = (0,0,0), (1,0,0)
    interior = {a}
    for x,y in links:
        if x == a or y == a:
            interior.update((x,y))
    incident = [e for e in links if set(e)&interior and e != (a,b)]
    assert len(interior) == 7 and len(incident) == 35
    counts = []
    for n in range(4):
        count = 0
        for rest in combinations(incident,n):
            deg = Counter(v for e in ((a,b),)+rest for v in e)
            count += int(not any(deg[v] == 1 for v in interior))
        counts.append(count)
    assert counts[:3] == [0,0,0] and counts[3] > 0
    print(f"L={L} local gauge support sizes 1..4: {counts}")


def heat():
    # Densities 1+c x_0 evolve exactly by multiplying c by exp(-3s).
    n = 72
    nodes = [(cos(j*pi/(n+1)), 2*sin(j*pi/(n+1))**2/(n+1)) for j in range(1,n+1)]
    for theta in (-.5, .75):
        def read(t):
            c,d = .62*exp(-3*t), -.43*exp(-3*t)
            mass, force = 0.,0.
            for u,w in nodes:
                p,q = 1+c*u,1+d*u
                val = w*p*(p/q)**theta
                mass += val
                force += val*(1-u*u)*(c/p-d/q)**2
            return mass,force
        change = read(6)[0]-read(0)[0]
        rhs = -theta*(1+theta)*simpson(lambda t: read(t)[1],0.,6.,8192)
        close(change,rhs)
        print(f"heat theta={theta:.2f} derivative-integral error={abs(change-rhs):.3g}")


def sharpness(B):
    # A one-edge mixture obstruction, not two complete Wilson cylinders.
    zhalf, zfull = z(B/2), z(B)
    def integrate(f):
        def g(a):
            x = cos(a)
            p = exp(B*x/2)/zhalf
            r = exp(B*x/2)*zhalf/zfull
            return 2/pi*sin(a)**2*f(a,p,r)
        return simpson(g,0.,pi,4096)
    A = integrate(lambda a,p,r:p*sqrt((1+r)/2))
    W = integrate(lambda a,p,r:(B/2*sin(a)*r/(1+r))**2)
    assert 0 < A < 1 and W > 0
    print(f"B={B:3}  -log A={-log(A):.7f}  sqrt(B) W={sqrt(B)*W:.6f} "
          f"loss/(sqrt(B) W)={-log(A)/(sqrt(B)*W):.6f}")


if __name__ == "__main__":
    force_test()
    walk()
    for neutral in (False,True):
        wilson_2d(neutral)
    for x,L in ((2.299188,12),(2.510363,24)):
        ball(x,L)
    for L in (4,5,6):
        support(L)
    heat()
    for B in (10,40,160,640):
        sharpness(B)
