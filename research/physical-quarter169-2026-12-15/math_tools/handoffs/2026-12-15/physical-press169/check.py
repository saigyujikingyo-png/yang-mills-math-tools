"""Offline algebra and finite controls for EX45--118. No Wilson data are fitted."""
from fractions import Fraction as Fr
from itertools import product
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np


def close(a, b, eps=2.e-11):
    assert np.allclose(a, b, atol=eps, rtol=eps), float(np.max(np.abs(a-b)))


def mul(a, b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def inv(q):
    return q*np.array([1., -1., -1., -1.])


def unit(rng):
    q = rng.normal(size=4)
    return q/np.linalg.norm(q)


def word(x, y, z):
    return mul(mul(x, y), z)


def check_arcs():
    # EX47--48. Enumerate circular inner arcs, extend at either or both ends.
    rng = np.random.default_rng(16901)
    count = mismatch = 0
    for start in range(4):
        for width in (1, 2, 3):
            for left, right in product(range(4), repeat=2):
                if left + width + right >= 4:
                    continue
                q = [unit(rng) for _ in range(4)]

                def arc(i, n):
                    t = np.array([1.,0.,0.,0.])
                    for j in range(i, i+n):
                        t = mul(t, q[j % 4])
                    return t

                x = arc(start, width)
                y = inv(arc(start+width, 4-width))
                l = arc(start-left, left)
                r = arc(start+width, right)
                xp = arc(start-left, width+left+right)
                yp = inv(arc(start+width+right, 4-width-left-right))
                close(xp, word(l, x, r))
                close(yp, word(l, y, r))
                close(np.linalg.norm(x-y)**2/2, 1-arc(0, 4)[0])
                theta = rng.uniform(.07, .93)
                beta = 1.7
                s = math.sqrt(theta*(1-theta)/beta)
                noise = rng.normal(size=4)
                z = (1-theta)*x + theta*y + s*noise
                zp = (1-theta)*xp + theta*yp + s*word(l, noise, r)
                close(zp, word(l, z, r))
                close(np.linalg.norm(z-x)**2/theta + np.linalg.norm(z-y)**2/(1-theta),
                      np.linalg.norm(x-y)**2 + np.linalg.norm(noise)**2/beta)
                mismatch += int(np.linalg.norm(zp-word(r, z, l)) > .01)
                count += 1
    assert mismatch >= 20
    print(f"EX47-48   {count} nested SU(2) arcs, {mismatch} reversed transports rejected")


def check_heat():
    # Full Gaussian bridge in one real coordinate.  Compute H from u_a/u and
    # its gradient independently of the theta derivative. The endpoints are
    # also evaluated from the original discrete conditional distribution.
    x = np.array([-1.2, -.23, .35, 1.4])
    y = np.array([-1.1, .14, .83])
    p = np.array([.2, .13, .4, .27])
    q = np.array([.4, .15, .45])
    a = np.array([.1, .94, .32, .67])
    beta = 1.27
    kernel = np.exp(-beta*(x[:, None]-y)**2/2)*math.sqrt(beta/(2*math.pi))
    joint = p[:,None]*kernel*q
    norm = joint.sum()
    nodes, weights = np.polynomial.legendre.leggauss(480)
    z, measure = 6.5*nodes, 6.5*weights/norm

    def H(t):
        return t*t/2 + t**3/3

    def heat(t):
        dx = z[:,None]-x
        fx = np.exp(-beta*dx**2/(2*t))*math.sqrt(beta/(2*math.pi*t))*p
        fy = np.exp(-beta*(z[:,None]-y)**2/(2*(1-t)))*math.sqrt(beta/(2*math.pi*(1-t)))*q
        u, v = fx.sum(axis=1), fy.sum(axis=1)
        h = (fx@a)/u
        dh = (beta/t)*((fx@(x*a))/u-h*(fx@x)/u)
        rho = u*v*measure
        close(rho.sum(), 1.)
        return rho@H(h), rho@((1+2*h)*dh**2)/beta

    t0, t1 = .08, .93
    nodes, weights = np.polynomial.legendre.leggauss(120)
    cost = ((t1-t0)/2)*sum(w*heat((t1+t0+(t1-t0)*n)/2)[1]
                           for w, n in zip(weights, nodes))
    variation = 2*(heat(t0)[0]-heat(t1)[0])
    close(variation, cost)
    h0 = joint.sum(axis=1)@H(a)/norm
    h1 = joint.sum(axis=0)@H((a@joint)/joint.sum(axis=0))/norm
    assert 0 < cost < 2*(h0-h1)
    print(f"EX50      convex heat flux residual {abs(cost-variation):.3g}")


def check_geometry():
    def crossing(heights):
        assert max(heights)-min(heights) <= 1
        flags = [h == max(heights) for h in heights]
        changes = sum(a != b for a, b in zip(flags, flags[1:]+flags[:1]))
        assert changes in (0, 2)

    count = 0
    for h in product(range(2), repeat=4):
        crossing([-max(h[k], h[(k+1)%4]) for k in range(4)])
        count += 1
    for a, b, reverse in product(range(2), repeat=3):
        m = max(a, b)
        ub = [0, 1] if reverse == 0 else [1, 0]
        heights = [ub[0]-m, -b, ub[1]-m, -a]
        crossing(heights)
        assert (heights[1] == heights[3]) == (a == b)
        count += 1

    # Local monotone increments integrated on a discrete s-grid.  Summing the
    # shifts telescopes exactly, with no assumption on independence of blocks.
    partial = []
    for grid in (3, 5, 9, 15):
        a = np.arange(grid)
        y = np.stack(np.meshgrid(a, a, a, indexing="ij"), axis=-1)
        step = np.array([[1,0,1], [0,2,0], [1,1,0], [0,1,1]])
        threshold = grid*np.array([3, 5, 7, 9])
        score = np.array([1, 2, 3, 5])

        def level(s, z):
            return ((s+z@step.T >= threshold).astype(int)@score)**2

        direct = chain = upper = 0
        for s in range(12*grid):
            term = level(s, y+1)-level(s, y)
            assert term.min() >= 0
            direct += int(term.sum())
            upper += int((level(s+2, y)-level(s, y)).sum())
            z = y.copy()
            for j in range(3):
                lo, hi = z.copy(), z.copy()
                lo[...,j], hi[...,j] = 0, grid
                chain += int((level(s, hi)-level(s, lo)).sum())//grid
                z[...,j] += 1
        assert direct == chain == upper == 2*int(score.sum())**2*grid**3
        partial.append(direct//grid**3)

    # EX61. Check the two opposite temporal velocities by finite differences.
    rng = np.random.default_rng(16961)
    worst = 0.
    for j in range(42):
        T, B, S = (unit(rng) for _ in range(3))
        a, b = np.r_[0.,rng.normal(size=3)], np.r_[0.,rng.normal(size=3)]
        C = word(inv(T), B, S)

        def varying(q, v, h):
            n = np.linalg.norm(v)
            return mul(np.r_[math.cos(n*h), math.sin(n*h)*v[1:]/n], q)

        def curve(h):
            return word(inv(varying(T,a,h)), B, varying(S,b,h))

        h = 2.e-6
        numerical = (curve(h)-curve(-h))/(2*h)
        exact = word(inv(T),mul(B,b)-mul(a,B),S)
        err = np.linalg.norm(numerical-exact)
        worst = max(worst, err)
        assert err < 4.e-9
        close(np.linalg.norm(exact), np.linalg.norm(a-word(B,b,inv(B))))
        # On a reversed time edge, t = -Ad_T(raw). Transport reduces
        # to the exterior long arc (one plaquette from the exterior edge).
        ar, br = -word(inv(T),a,T), -word(inv(S),b,S)
        close(np.linalg.norm(exact), np.linalg.norm(ar-word(C,br,inv(C))))
    for base in (9, 20):
        for a, b in product(range(3), repeat=2):
            if abs(a-b)>1:
                continue
            t, k0, k1 = base, 4, 24
            for theta in (Fr(1,7), Fr(5,13)):
                paid = Fr(0)
                for k in range(k0,k1+1):
                    if t == k+max(a,b):
                        paid += 1-theta
                    if t == k+max(a,b)+1:
                        paid += theta
                assert paid == 1
    print(f"EX52-61   {count} corner patterns, grid shifts {partial}, temporal error {worst:.3g}")


def check_posteriors():
    # A positive inhomogeneous Markov chain. D(t) is integrated exactly on
    # all cells of its piecewise-linear support; probabilities use Fractions.
    rng = np.random.default_rng(16951)
    checks = 0
    for n in (3, 4, 5):
        F = rng.integers(1,12,(n,n))
        G = rng.integers(1,9,(n,n))
        for _ in range(4):
            A = rng.integers(1,20,(n,n))
            joint = A[:,:,None]*F[None,:,:]*G.sum(axis=1)[None,None,:]
            Z = int(joint.sum())
            m = joint.sum(axis=0)
            for j in range(n):
                a = [Fr(int(joint[j,i,:].sum()),int(m[i,:].sum())) for i in range(n)]
                b = [Fr(int(joint[j,:,k].sum()),int(m[:,k].sum())) for k in range(n)]
                for k in range(n):
                    assert sum(int(m[i,k])*a[i] for i in range(n)) == int(m[:,k].sum())*b[k]
                mismatch = sum(Fr(int(m[i,k]),Z)*(a[i]-b[k])**2
                               for i,k in product(range(n),repeat=2))

                def density(t):
                    return 2*sum(Fr(int(m[i,k]),Z)*(max(a[i]-t,0)-max(b[k]-t,0))
                                 for i,k in product(range(n),repeat=2))

                t = sorted(set(a+b+[Fr(0),Fr(1)]))
                val = list(map(density,t))
                assert min(val) >= 0
                integral = sum((v+w)*(s-r)/2 for r,s,v,w in zip(t,t[1:],val,val[1:]))
                assert integral == mismatch
                checks += 1
    print(f"EX48-51   {checks} exact posterior martingale and hinge integrals")


def check_cutoff():
    # EX56: checking a genuine conditional decomposition including atypical events.
    rng = np.random.default_rng(16956)
    for _ in range(150):
        mu = rng.uniform(.1, 1., (5,4,17))
        mu /= mu.sum()
        f = rng.normal(size=mu.shape)
        rare = np.zeros_like(mu)
        rare[:,:,0] = 1.
        small = (mu*f).sum(axis=2,keepdims=True)/mu.sum(axis=2,keepdims=True)
        large = (mu*f).sum(axis=(1,2),keepdims=True)/mu.sum(axis=(1,2),keepdims=True)
        eps = np.max((mu*rare).sum(axis=2)/mu.sum(axis=2))
        left = (mu*rare*(f-large)**2).sum()
        right = 2*(mu*(f-small)**2).sum()+2*eps*(mu*(f-large)**2).sum()
        assert left <= right
        cut = rng.uniform(size=13)
        one = sum(cut[i]*np.prod(np.delete(1-cut,i)**2) for i in range(len(cut)))
        assert one <= 1
    # q^2 / beta, not q^4 / sqrt(beta), after paying the grid density.
    for h in range(4,81):
        beta = 2**(12*h)
        q, R = 2**(3*h), 2**(8*h)
        assert q**6 // q**4 == q*q and q*q * 2**(6*h) == beta and R**2 >= beta
    print("EX56-58   150 conditional splits, 77 exact scale comparisons")


def check_pressure():
    rng = np.random.default_rng(16964)
    # Conditional orthogonality and completing the square in EX64/71.
    for _ in range(220):
        n, p = 55, 7
        groups = rng.integers(0,p,size=n)
        V = rng.normal(size=(n,5))
        mu = rng.uniform(.03,1.,size=n)
        mu /= mu.sum()
        target = rng.uniform(size=p) < .6
        H = rng.normal(size=(p,5))*target[:,None]
        P = np.zeros_like(V)
        for j in range(p):
            mask = groups == j
            if np.any(mask) and target[j]:
                P[mask] = (mu[mask]@V[mask])/mu[mask].sum()
        H = H[groups]

        def inner(x,y):
            return mu@(x*y).sum(axis=1)

        close(inner(V,H),inner(P,H))
        close(inner(V,V)-inner(V-P,V-P),inner(P,P))
        c = rng.uniform(.01,.3)
        assert 2*c*inner(V,H)-c*c*inner(H,H) <= inner(P,P)+1.e-14
        # EX67 signed budget: the spatial energy is paid only once.
        m, s, t = rng.uniform(size=3)
        g = rng.uniform()*s
        w = rng.uniform()*g
        overlap = rng.uniform()*2*w
        remainder = 2*w-overlap
        assert 1.25*(m-t)-g/4 <= 1.25*(m-t)-(overlap+remainder)/8+1.e-14

    # EX68: use an arbitrary contraction A^*QYQA, including discarded mass.
    for n in (2,4,16):
        for _ in range(60):
            rows = 3*n
            A = np.linalg.qr(rng.normal(size=(rows,n)))[0]
            x = np.exp(rng.uniform(-3.,2.,size=rows))
            accepted = rng.uniform(size=rows)<.7
            y = -np.expm1(-x)*accepted
            p = rng.uniform(size=n)
            p /= p.sum()
            B = A.T@(A*y[:,None])
            U = (y/np.sqrt(x))[:,None]*A
            mean = float(p@np.diag(B))
            total = float(p@np.diag(U.T@U))
            kappa = -mean**2/math.log1p(-mean) if mean else 0.
            assert total <= kappa+5.e-15
            # Cauchy over the same original weights, no product of separate bounds.
            D = rng.uniform(.2,1.,size=n)
            Q = (7/192)*np.diag(B)**2/D
            assert (p@Q)*(p@D) >= (7/192)*mean**2-1.e-14
    assert Fr(7,192)/Fr(5,4)==Fr(7,240)
    print("EX64-72   220 projection reserves, 180 mixed spectra including lost mass")


def check_plateaus():
    rng = np.random.default_rng(16977)
    # Disjoint plateaus: the supports, not the mean, kill the cross terms.
    n,m = 67,9
    g = np.zeros((n,m))
    g[np.arange(n),rng.integers(m,size=n)] = rng.uniform(size=n)
    a = rng.normal(size=m)
    f = g@a
    assert np.all((f[:,None]-f)**2 <=
                  2*np.sum(((g[:,None,:]-g)*a)**2,axis=2)+1.e-14)
    bad = np.ones((2,m))
    bad[1]=0.
    assert (bad[0].sum()-bad[1].sum())**2>2*np.sum((bad[0]-bad[1])**2)

    # EX76 from the two-coordinate chain rule, also for paths along sides.
    from numpy.polynomial.legendre import leggauss
    t, w = leggauss(80)
    t, w = (1+t)/2, w/2
    for i,j in product(range(1,7),repeat=2):
        s, p = t**i, 1-(1-t)**j
        s1, p1 = i*t**(i-1), j*(1-t)**(j-1)
        h1 = 3*s*s*p+2*s*p*p+1
        h2 = s**3+2*s*s*p+4*p**3
        close(w@(s1*h1+p1*h2),4.)
    # Removing the projection onto g can destroy the mixed term.
    g_noise = np.array([-1.,1.])
    assert (g_noise*g_noise).mean() != g_noise.mean()**2

    def budget(annuli):
        weights = [1/c for c in annuli]
        den = sum(weights)
        theta = [x/den for x in weights]
        assert sum(theta)==1
        cost = sum(t*t*c for t,c in zip(theta,annuli))
        assert cost*den==1
        return den

    # The same marginals can have zero or positive point capacity.
    for h in (2,4,8,16,32,64):
        r = [Fr(1,2**j) for j in range(2,2+h)]
        bounded_density = [Fr(3,4) for _ in r]  # annular area divided by r^2, up to pi/4
        diagonal = [Fr(1,2)/a for a in r]       # length divided by r^2
        assert budget(bounded_density)==Fr(4*h,3)
        assert budget(diagonal)<1
    print("EX73-80   36 joint fluxes, exact annular weights through 64 levels")


def check_shorts():
    # EX82--84. Matrix powers with rational entries retain true closed-path weights.
    # For resets, take exp(kappa*r/2)=1+r/2, with r=1/m.
    cases = 0
    for N, m in product((16,64,256,1024), (4,8,16,32,64)):
        r = Fr(1,m)
        step = 1+r/2
        a,b = step**4-1,step**(2*m-4)-1
        trace = N+step**(2*m)-1
        unequal = (1-Fr(1,N))*a*b/trace
        multi = (step**4-1-4*(step-1))/(N+a)
        assert N*unequal <= 7*r and N*multi <= 3*r**2
        # Direct product on the two eigenvalues of a two-state transfer.
        x = r/(2*math.isqrt(N))
        def diag(k):
            return ((1+x)**k+(1-x)**k)/2
        def off(k):
            return ((1+x)**k-(1-x)**k)/2
        assert diag(4)*diag(2*m-4)+off(4)*off(2*m-4)==diag(2*m)
        assert N*off(4)*off(2*m-4)/diag(2*m)<=4*r
        assert N*(1-1/diag(4))<=2*r**2
        # A discrete non-equivalence control: dense and fully erased observations.
        for t in (Fr(0), Fr(1,2*N*N), Fr(1,N), Fr(2,3), 1-Fr(1,2*N), Fr(1)):
            high = 1-Fr(1,N)
            low = Fr(1,N*(N-1))
            erased = 2*((1-t)-max(1-N*t,0))
            diffuse = 2*N*((1-t)-max(high-t,0)-(N-1)*max(low-t,0))
            assert erased >= 0 and diffuse >= 0
            if t >= Fr(1,2):
                assert erased==2*(1-t)
                assert diffuse==2*N*min(1-t,1-high)
            if t==Fr(2,3):
                assert diffuse==2 and erased==Fr(2,3)
            cases += 1
    # EX83 inversion and EX81 reciprocals in both orders of regularisation.
    for p,c in product((.05,.3,.8,.95),(.0,.03,.13,.77)):
        L = -math.log1p(-p)
        d = c/(2*math.expm1(8*c/L)) if c else L/16
        inv = math.log1p(c/(2*d))/(4*c) if c else 1/(8*d)
        close(inv,2/L)
    for eps in (1.e-1,1.e-3,1.e-6):
        erase = math.log1p(1/eps)/2
        large = 2**40
        diffuse = (.5-1/large)/(2+eps)+math.log1p(2/eps)/(2*large)
        assert erase>1 and abs(diffuse-.5/(2+eps))<1.e-10
    print(f"EX81-85   {cases} exact hinge values, 40 closed loops, reciprocal order checks")


def check_abstract():
    rng = np.random.default_rng(16986)
    # EX86 brute force, including two independent observations in the same law.
    for N in (3,5,8,16,24):
        L = 8
        alpha = 1/N
        channel = (1-alpha)*np.eye(N)+alpha/N
        joint = channel[:,:,None]*channel[:,None,:]/N
        close(joint.sum(),1.)
        A = math.sqrt(N)*np.eye(N)
        F = channel@A
        conditioned = channel.T@F
        loss = np.sum(joint.sum(axis=2)[:,:,None]*(F[:,None,:]-conditioned)**2)
        close(loss, N*(1-1/N)*(1-alpha)**2*(1-(1-alpha)**2))
        close(np.sum(joint.sum(axis=2)[:,:,None]*(F[:,None,:]-A)**2),
              N*(1-1/N)*(1-(1-alpha)**2))
        z = rng.normal(size=N)
        z -= z.mean()
        center = (A@z)[None,:,None]
        phase = (F@z)[:,None,None]
        propagated = np.exp(-1.)*phase + np.exp(-N*L**2)*(center-phase)
        close(np.sum(joint*center*propagated), math.exp(-1.)*(1-alpha)**2*(z@z))
    loss = lambda n:n*(1-1/n)**3*(-math.expm1(2*math.log1p(-1/n)))
    assert 1.999 < loss(10**6)<2
    print("EX86      five hidden-label laws, limiting X-weighted loss 2")


def check_controls():
    # A single positive magnetic oscillator already gives a strict heat defect.
    f = lambda t:1/(-math.expm1(-2*math.pi*t))
    assert f(2)/math.sqrt(f(1)*f(3))<1
    assert Fr(2**6,3**3)==Fr(64,27)
    for ratio in (1,4,16,1000):
        Y = 4
        x = ratio*Y
        lattice = 2*Y*10**5*math.asinh(math.sin(math.pi/(x*10**5)))
        close(lattice,2*math.pi/ratio,eps=1.e-10)
    energies = np.array([0.,.43,1.23])
    K = lambda t:np.exp(-t*energies).sum()
    assert K(1)*K(3)>K(2)**2
    for n in (5,10,20,30):
        assert 8/(2**n)<1
        assert 4*math.sin(math.pi*math.exp(-n))**2<1/n
    uv = np.array([1.,5.])
    def rate(t):
        p = np.array([1.,3.])*np.exp(-2*t*uv)
        return (p@uv)/p.sum()
    assert rate(0)>rate(.05)>rate(.6)>1
    print("Controls  magnetic defect, Maxwell orders, thermal trace, fixed short edge and UV pair")


def check_tilted_heat():
    # EX89/102 with an observable in the exterior measure. The prior of the
    # source has no tilt. Do not replace the quotient by a second posterior.
    nodes, weights = np.polynomial.legendre.leggauss(680)
    tt, wt = np.polynomial.legendre.leggauss(80)
    x, y = np.array([-1.,.3,1.]), np.array([-.9,-.1,.8,1.])
    a, prior = np.array([.2,.9,.17]), np.array([.4,.25,.35])
    q = np.array([.19,.15,.39,.27])
    beta = 1.6
    J = np.exp(-beta*(x[:,None]-y)**2/2)*math.sqrt(beta/(2*math.pi))
    raw = J*prior[:,None]*q
    Z = raw.sum()
    z = 6*nodes
    worst = 0
    for fac in ([1,0,0,0],[0,1,0,1],[0,.04,.35,.75],[.6,.7,.2,.09]):
        obs = q*np.array(fac)
        joint = raw*fac
        mass = joint.sum()/Z

        def eval_heat(theta):
            u = (np.exp(-beta*(z[:,None]-x)**2/(2*theta))
                 *math.sqrt(beta/(2*math.pi*theta))*prior)
            v = (np.exp(-beta*(z[:,None]-y)**2/(2*(1-theta)))
                 *math.sqrt(beta/(2*math.pi*(1-theta)))*obs)
            mu = 6*weights*u.sum(axis=1)*v.sum(axis=1)/Z
            h = (u@a)/u.sum(axis=1)
            grad = (beta/theta)*(u@(x*a)-h*(u@x))/u.sum(axis=1)
            close(mu.sum(),mass)
            return mu@(h**3/6), mu@(h*grad**2)/beta

        t0,t1 = .1,.87
        cost = ((t1-t0)/2)*sum(w*eval_heat((t0+t1+n*(t1-t0))/2)[1]
                                   for n,w in zip(tt,wt))
        residual = abs(2*(eval_heat(t0)[0]-eval_heat(t1)[0])-cost)
        worst = max(worst,residual)
        assert residual < 2.e-11
        outer = (a@raw)/raw.sum(axis=0)
        assert 0 < cost <= (joint.sum(axis=1)@(a**3)-joint.sum(axis=0)@(outer**3))/(3*Z)
        # Piecewise-linear hinge inequalities at every vertex.
        for t in sorted(set([0.,1.,*a,*outer])):
            hinge = (joint.sum(axis=1)@np.maximum(a-t,0)
                     -joint.sum(axis=0)@np.maximum(outer-t,0))
            assert -1.e-14 <= hinge <= (1-t)*(joint.sum(axis=1)@a)+1.e-14
            assert hinge <= t*(joint.sum(axis=1)@(1-a))+1.e-14
    print(f"EX89/102  four weighted heat bridges, largest residual {worst:.3g}")


def check_true_traces():
    # Non-product physical circle. A segment has three steps; condition the
    # actual two interior coordinates on its two outer endpoints. Compare the
    # matrix calculation to all 2^12 or 2^16 paths with no use of independence.
    rng = np.random.default_rng(169106)
    worst, wrong, cases = 0., 0, 0
    for count in (3,4):
        length = 4*count
        paths = (np.arange(2**length)[:,None] >> np.arange(length)) & 1
        for _ in range(3):
            A = rng.uniform(.05,.7,(2,2))
            W = np.eye(2)+A@A.T
            W /= np.linalg.eigvalsh(W)[-1]
            trace = np.trace(np.linalg.matrix_power(W,length))
            weights = W[paths,np.roll(paths,-1,axis=1)].prod(axis=1)/trace
            close(weights.sum(),1.)
            U = np.linalg.matrix_power(W,3)
            V = np.linalg.matrix_power(W,length-3)
            # A deterministic two-interior-slice label.
            for mode in (0,1):
                label = (lambda i,k: max(i,k)) if mode else (lambda i,k: i ^ k)
                masks = np.zeros((2,2,2))
                for a,b,c,d in product(range(2),repeat=4):
                    masks[label(b,c),a,d] += W[a,b]*W[b,c]*W[c,d]
                close(masks.sum(axis=0),U)
                posterior = masks/U[None,:,:]
                epsilon = .03
                G = np.clip(np.log(np.maximum(1-posterior,epsilon)/epsilon)/
                            math.log(.5/epsilon),0,1)
                K = masks*G**2
                event = (K*V[None,:,:]).sum(axis=(1,2))/trace
                assert np.sum(K*K) <= 2*trace*event.sum()+np.sum((U-V)**2)+1.e-12
                assert event.sum() <= (masks*(1-posterior)*V[None,:,:]).sum()/trace/epsilon
                for j in range(2):
                    obs = np.ones(len(paths))
                    for h in range(count):
                        left,one,two,right = paths[:,4*h:4*h+4].T
                        match = np.maximum(one,two) if mode else one ^ two
                        obs *= (match==j)*G[j,left,right]**2
                    exact = weights@obs
                    inserted = np.trace(np.linalg.matrix_power(K[j]@W,count))/trace
                    worst = max(worst,abs(exact-inserted))
                    close(exact,inserted)
                    assert inserted <= np.linalg.norm(K[j])**count/trace + 1.e-14
                    wrong += int(abs(exact-event[j]**count)>1.e-9)
                    if count==4:
                        # External product of three weights when the fourth
                        # segment is left completely open.
                        ext = np.ones(len(paths))
                        for h in range(1,4):
                            left,one,two,right = paths[:,4*h:4*h+4].T
                            match = np.maximum(one,two) if mode else one ^ two
                            ext *= (match==j)*G[j,left,right]**2
                        direct = weights@ext
                        via = np.trace(np.linalg.matrix_power(K[j]@W,3)
                                       @np.linalg.matrix_power(W,4))/trace
                        close(direct,via)
                        assert via <= np.linalg.norm(K[j])**3/trace + 1.e-14
                    cases += 1
    assert wrong>=16
    print(f"EX104-106/112  {cases} cyclic products, all 4096/65536 paths, "
          f"residual {worst:.3g}, {wrong} product-law controls rejected")


def check_spectral():
    # EX107 without torus averaging. Exact finite IMS identity with arbitrary
    # off-diagonal blocks and a nonconstant test vector.
    rng = np.random.default_rng(169107)
    for n in (5,12,21):
        for _ in range(30):
            H = rng.normal(size=(n,n))
            H = H.T@H
            v = rng.normal(size=n)
            t = rng.uniform(size=n)*math.pi/2
            u,w = np.sin(t),np.cos(t)
            left = (u*v)@H@(u*v)+(w*v)@H@(w*v)
            diff = (u[:,None]-u)**2+(w[:,None]-w)**2
            close(left,v@H@v-.5*np.sum(H*diff*v[:,None]*v[None,:]))
    for y in np.geomspace(1.e-6,1.e6,43):
        for X in (2,11,120):
            for R in (2,5,13,128,4096):
                cap = X/R
                mark = min(y,cap)
                assert y*(mark/y)**2 <= mark*(1+1.e-13)
                assert mark**2 <= cap*mark*(1+1.e-13)
                assert -math.expm1(-y/cap) <= mark/cap+1.e-14
    for j in range(1,401):
        R = float(2**j)
        eps = .5*R**(-1/8)
        tau = R**(-1/2)
        close(1/(R*eps*tau)*R**(3/8),2.)
        close(tau**.25/math.sqrt(eps)*R**(1/16),math.sqrt(2.))
        eps4, tau4 = .5*R**(-1/10), R**(-3/5)
        close(math.sqrt(tau4)/eps4**2*R**(1/10),4.)
        close(1/(eps4*tau4)/R**.7,2.)
        close(math.log(.5/eps4), math.log(R)/10)
    for L in range(192,4097,8):
        centers = (0,round(L/3),round(2*L/3),L)
        n = (28*L)//192 + 1 - math.ceil(26*L/192)
        assert n > 0
        assert all(b-a>2*((28*L)//192+1) for a,b in zip(centers,centers[1:]))
        assert L//4>2*((12*L)//128+1)
        assert L//16 < math.ceil(10*L/128)
    print("EX96-109/113  90 IMS identities, 645 clipped roots, 400 scales, 489 box geometries")


def check_new_table():
    # EX115: a false positive costs the prediction risk even when the
    # Lipschitz constant for the opposite endpoint grows.
    for i in range(501):
        p = Fr(i,500)
        if p >= Fr(1,2):
            assert 1-p <= 2*p*(1-p)
        gs = [p,1-p,p*p,(1-p)**2]
        miss = 1-math.prod(gs)
        assert miss**2 <= 4*sum((1-g)**2 for g in gs)
        assert math.prod(gs)**2 <= math.prod(gs[1:])**2
    rng = np.random.default_rng(169116)
    checks = 0
    for n in (1,3,30,300,1000):
        for i in range(40):
            target = np.zeros(n)
            if i % 2:
                target[int(rng.integers(0,n))] = 1
            v = rng.normal(size=n)
            v /= np.linalg.norm(v)
            F = target + .01*v
            den = .125 + F@F
            s = F**2/den
            assert np.sum(s) <= 1+1.e-15 and np.sum(s>=.6) <= 1
            assert np.array_equal((s>.8).astype(float), target)
            assert not np.any((s>=.6)&(s<=.8))
            delta = rng.normal(size=n)
            delta /= np.linalg.norm(delta)
            diff = 2*F*delta/den-2*s*(F@delta)/den
            assert np.linalg.norm(diff) < 6
            h = 1.e-18
            def normalized(x):
                return x*x/(.125+x@x)
            close(diff,normalized(F+1j*h*delta).imag/h,1.e-12)
            checks += 1
    print(f"EX115-116 501 false-positive controls and {checks} normalized plateaus")
    # EX117--118. For disjoint columns the error Gram is controlled by
    # twice its diagonal; the direct overlap bound is sharp on a swap.
    for n in (3,11,18,37):
        A = np.eye(n)
        H = A.copy()
        H[[0,1]] = H[[1,0]]
        G = (H-A).T@(H-A)
        close(np.linalg.eigvalsh(G)[-1],2*np.diag(G).max())
        for _ in range(10):
            origin = rng.integers(0,n,size=2*n)
            new = rng.integers(0,n,size=2*n)
            H0 = np.eye(n)[new]*rng.uniform(size=(2*n,1))
            A0 = np.eye(n)[origin]
            G = (H0-A0).T@(H0-A0)
            assert np.linalg.eigvalsh(2*np.diag(np.diag(G))-G)[0]>=-1.e-12
            close(H0.T@H0,np.diag((H0*H0).sum(axis=0)))
    print("EX117-118 40 coordinate Grams, four sharp transpositions")


def lean():
    here = Path(__file__).resolve().parent
    base = here.parents[3]/"VerifiedCore"
    version = (base/"lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((base/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("The optional Lean check requires the read-only Mathlib cache.")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str,libs)))
    result = subprocess.run(["elan","run",version,"lean","-j2","-DwarningAsError=true",
                             str(here/"Audit.lean")], env=env, check=True,
                            text=True, stdout=subprocess.PIPE)
    assert "sorryAx" not in result.stdout
    assert result.stdout.count("depends on axioms:") == 17
    print(result.stdout, end="")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O because assertions are part of verification.")
    if sys.argv[1:] not in ([],["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    check_arcs()
    check_heat()
    check_geometry()
    check_posteriors()
    check_cutoff()
    check_pressure()
    check_plateaus()
    check_shorts()
    check_abstract()
    check_controls()
    check_tilted_heat()
    check_true_traces()
    check_spectral()
    check_new_table()
    if "--lean" in sys.argv:
        lean()

