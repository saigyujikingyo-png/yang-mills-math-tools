"""Deterministic finite identities for Current 174. No production data, no writes."""
import argparse
from fractions import Fraction as Fr
from math import asinh, comb, exp, pi, sin, tanh
import os
from pathlib import Path
import re
import runpy
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(20261217174)
ERRORS = {}


def near(name, x, y, tol=2e-10):
    x, y = np.asarray(x), np.asarray(y)
    err = float(np.max(abs(x-y))/max(1., np.max(abs(y))))
    if not err <= tol:
        raise AssertionError((name, err, x.shape, y.shape))
    ERRORS[name] = max(err, ERRORS.get(name, 0.))


def inventory():
    tags = []
    for path in HERE.glob("*.md"):
        content = path.read_text()
        tags.extend(int(i) for i in re.findall(r"\\tag\{JC([0-9]+)\}", content))
        for ref in re.findall(r"\]\(([^)# ]+)(?:#[^)]*)?\)", content):
            if "://" not in ref:
                assert (path.parent/ref).is_file(), (path.name, ref)
    assert sorted(tags) == list(range(1, 131)), sorted(tags)
    print("JC1–130  unique labels and local references")


def lean():
    root = HERE.parents[3]/"VerifiedCore"
    libs = sorted((root/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("read-only Mathlib cache not found")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    source = HERE/"Audit.lean"
    assert not re.search(r"\b(sorry|axiom|admit)\b", source.read_text())
    subprocess.run(["elan", "run", "leanprover/lean4:v4.32.0", "lean", "-j2",
                    "-DwarningAsError=true", str(source)], cwd=HERE, env=env, check=True)
    print("Lean 4.32.0", source.read_text().count("theorem "), "finite statements")


def coeffs(a):
    return np.array([Fr(x) for x in a], dtype=object)


def filters():
    # Exact moments of lambda = sum of four independent 2-2 cos(theta) variables.
    limit = 4*16
    h = [comb(2*i, i) for i in range(limit+1)]
    moments = h
    for _ in range(3):
        moments = [sum(comb(i, k)*moments[k]*h[i-k] for k in range(i+1))
                   for i in range(limit+1)]
    assert moments[:4] == [1, 8, 72, 704]
    mean = lambda p, shift=0: sum(x*moments[i+shift] for i, x in enumerate(p))
    for alpha, target in [(32, (576, 324)), (18, (1024, 1024)),
                          (16, (1152, 1296)), (9, (2048, 4096))]:
        q = coeffs([0, Fr(2, alpha)])
        v = np.convolve(q, q)
        assert (1152*mean(q), 1152*mean(v)) == target
        assert 2*target[0] >= target[1]
    values = []
    for n in (2, 3, 4, 8, 16):
        # Square of the normalized Fejer multiplier, formed by Chebyshev recursion.
        terms = [coeffs([1]), coeffs([1, -Fr(1, 8)])]
        for j in range(2, n):
            next_term = 2*np.convolve(terms[1], terms[-1])
            next_term[:-2] -= terms[-2]
            terms.append(next_term)
        p = coeffs([n]+[0]*(n-1))
        for j in range(1, n):
            p[:j+1] += 2*(n-j)*terms[j]
        p = np.convolve(p, p)/n**4
        square = np.convolve(p, p)
        d0 = 2304*mean(square, 1)
        c0 = 1152*(1-mean(p))
        v0 = 1152*(1-2*mean(p)+mean(square))
        assert p[0] == 1 and (0 < v0 < c0 < 1152)
        assert Fr(0) < d0*n**6 < 10**6
        values.append("%.7g" % float(d0*n**6))
    print("JC13,27,28  exact moments 0..64, n^6 d(n) =", ", ".join(values))


def phase():
    # Two-dimensional torus, a nonseparable score. Check the unintegrated
    # identity in components and an integrated stress identity separately.
    n = 55
    t = 2*pi*np.arange(n)/n
    x, y = np.meshgrid(t, t, indexing="ij")
    Y = .8*np.sin(x)+.3*np.cos(y)+.45*np.sin(x+y)
    g = .6*np.cos(x-2*y)-np.sin(2*x+y)
    Q = np.sin(x-3*y)+.4*np.cos(x+y)
    freqs = np.fft.fftfreq(n, 1/n)
    def d(a, i):
        k = [1]*a.ndim
        k[-2+i] = n
        return np.fft.ifft(1j*freqs.reshape(k)*np.fft.fft(a, axis=-2+i), axis=-2+i).real
    grad = lambda a: np.stack([d(a, i) for i in (0, 1)])
    dot = lambda a, b: np.sum(a*b, axis=0)
    f, w, u = map(grad, (Y, g, Q))
    delta = lambda a: dot(f, a)-sum(d(a[i], i) for i in (0, 1))
    M = grad(f)
    H1 = lambda a: np.stack([delta(grad(a[i]))+dot(M[i], a) for i in (0, 1)])
    near("JC30 exact H1", H1(u), grad(delta(u)))
    flux = np.stack([w[i]*dot(M[i], u)-u[i]*dot(M[i], w) for i in (0, 1)])
    local = np.stack([delta(w[i]*grad(u[i])-u[i]*grad(w[i])) for i in (0, 1)])
    near("JC30 local Green", w*H1(u), u*H1(w)+flux+local)
    near("JC30 antisymmetry", flux.sum(axis=0), 0.)
    assert np.max(abs(flux)) > .2
    bracket = np.stack([dot(u, grad(w[i]))-dot(w, grad(u[i])) for i in (0, 1)])
    near("JC32 divergence bracket", dot(w, grad(delta(u))),
         dot(u, grad(delta(w)))-delta(bracket))
    test = 1+.3*np.sin(x-y)
    weight = np.exp(-Y)
    avg = lambda a: np.sum(weight*a)/np.sum(weight)
    stress = dot(u, grad(test))*dot(w, w)-2*dot(u, w)*dot(w, grad(test))
    stress += 2*test*(dot(u, w)*delta(w)-
                      sum(w[i]*dot(w, grad(u[i])) for i in (0, 1)))
    near("JC34 stress", avg(delta(u)*test*dot(w, w)), avg(stress))
    print("JC30–34  55² Fourier torus, nonseparable force, antisymmetric spatial flux")


def deriv(fun, x, v, h=1e-4):
    return (fun(x-2*h*v)-8*fun(x-h*v)+8*fun(x+h*v)-fun(x+2*h*v))/(12*h)


def moves():
    # Positive and negative orientations of the variable-time compression.
    n = 12
    lam = 8+np.tile(np.array([-8**.5, 8**.5]), n//2)
    y = lambda x: .5*(x@(lam*x))
    mass = .975
    signs = set()
    for a in (9., 16., 18., 32.):
        rate = lam/a
        z = lambda x: x@(lam*rate*x)-rate.sum()
        c = lambda x: x@(lam*rate*x)
        v = lambda x: 2*x@(lam*rate*rate*x)
        def move(x):
            time = mass*z(x)/c(x)
            target = y(x)-mass*z(x)
            for _ in range(8):
                out = np.exp(-rate*time)*x
                time += (y(out)-target)/c(out)
            return np.exp(-rate*time)*x, time
        for shift in (-.002, .001, .002):
            x = (1+shift+rng.normal(size=n)*.0002)/np.sqrt(lam)
            dest, time = move(x)
            near("JC39 exact action", y(dest), y(x)-mass*z(x))
            DF = np.stack([deriv(lambda a: move(a)[0], x, e) for e in np.eye(n)], axis=1)
            det = np.linalg.det(DF)
            charge = (c(x)-mass*v(x))/c(dest)
            signs.add(int(np.sign(charge)))
            near("JC41 rank one", det, charge*np.exp(-rate.sum()*time), 4e-9)
            log_fixed = -rate.sum()*time+y(x)-y(dest)
            assert log_fixed > 1e-5*z(x)**2
            direction = rng.normal(size=n)
            ds = (mass*2*(lam*rate*x)@direction+
                  ((lam*dest)*np.exp(-rate*time)-lam*x)@direction)/c(dest)
            near("JC42 time derivative", ds, deriv(lambda a: move(a)[1], x, direction), 4e-9)
            near("JC42 chain rule", DF@direction,
                 np.exp(-rate*time)*direction-rate*dest*ds, 4e-9)
            assert abs(det-np.exp(-rate.sum()*time)) > .3
    assert signs == {-1, 1}
    # The direct unbuffered a=18 case has zero determinant at the nominal point.
    a = 18.
    rate = lam/a
    x = 1/np.sqrt(lam)
    near("JC41 degenerate unbuffered", c(x)-v(x), 0.)
    print("JC36–44  12 nonlinear conditional shifts, both orientations, singular omitted margin")


def nodes(n):
    t, w = np.polynomial.legendre.leggauss(n)
    return (1+t)/2, w/2


def lift():
    # Verify the entire time integration with two reserve coordinates,
    # a nonconstant cutoff, Ornstein-Uhlenbeck heat and the post-heat total shift.
    t, wt = nodes(50)
    h, wh = np.polynomial.hermite.hermgauss(42)
    s = .19
    speed, M = .62, 5.
    y = lambda x: x*x/2
    beta = .31
    phi = t*(1-t)*np.cos(2*pi*t)
    dphi = (1-2*t)*np.cos(2*pi*t)-2*pi*t*(1-t)*np.sin(2*pi*t)
    for start in (.25, .7, 1.5):
        x = start+speed*t
        Fx = np.sqrt((1-beta)*x*x+beta)
        DF = (1-beta)*x/Fx
        jac = np.exp(y(start)-y(x))
        q = speed*x
        cut = .7+.12*np.sin(x)
        dcut = .12*speed*np.cos(x)
        r = .23*np.sin(3*t)
        dr = .69*np.cos(3*t)
        theta = 1-.31*r*r
        dtheta = -.62*r*dr
        law = wt*jac
        source = cut*((phi*q-dphi)*theta-phi*dtheta)-dcut*phi*theta
        X = np.exp(-s)*Fx[:, None]+np.sqrt(2*(1-np.exp(-2*s)))*h
        # Uniform reserve correction is -(Y(X)-1)/2 on each of two axes.
        Z1 = .55-r[:, None]-(y(X)-1)/2
        Z2 = -.3+r[:, None]-(y(X)-1)/2
        arg = .91*X+.83*Z1-.17*Z2
        cost = np.cos(arg)
        first = np.exp(-s)*DF[:, None]*speed*.91
        reserve = -(1.*dr)[:, None]
        final_shift = -.66*X*speed*np.exp(-s)*DF[:, None]/2
        avg = lambda a: a@(wh/pi**.5)
        val = avg(np.sin(arg))
        left = law@(cut*theta*phi*avg((first+reserve+final_shift)*cost))
        right = law@(source*val)
        near("JC54–56 heat and chain", left, right)
        assert abs(law@(cut*theta*phi*avg(final_shift*cost))) > 1e-4
        assert abs(law@(dcut*phi*theta*val)) > 1e-5
        assert abs(law@(cut*phi*dtheta*val)) > 1e-6
        check = np.log(DF)+y(x)-y(Fx)
        near("JC54 pushforward", np.exp(-y(x)), DF*np.exp(-y(Fx)-check))

    for n in (5, 9, 16):
        S = rng.normal(size=(n, n))
        L = np.eye(n)-np.roll(np.eye(n), 1, axis=1)
        K = L@np.linalg.pinv(L.T@L)
        V = np.eye(n*n)+.04*rng.normal(size=(n*n, n*n))
        P = lambda a: a@S.T
        P1 = lambda a: (V@a.ravel()).reshape(n, n)
        f, w, ef, target, J = rng.normal(size=(5, n, n))
        for e in range(n):
            mark = rng.normal(size=n)
            zeta = target-L.T@J
            d = P((zeta-zeta.mean(axis=0))*mark)
            left = K[e]@(f*P1((w+ef)*mark)-d)
            right = K[e]@(f*P1(w*mark)-P(f*w*mark))
            right += K[e]@(f*P1(ef*mark)+P((f*w-target)*mark)+P((L.T@J)*mark))
            near("JC60 distinct heat and row marks", left, right)
        assert np.max(np.sum(abs(K), axis=0)) < n
    print("JC54–63  3 complete line integrals, post-heat charge, 30 row-dependent marks")

def grid():
    # Construct primal-dual pairs saturating both parts of the mixed norm.
    count = 0
    n = 24
    L = np.eye(n)-np.roll(np.eye(n), 1, axis=1)
    axis = np.arange(n)*2*pi/n
    modes = np.stack([np.ones(n), np.sin(axis), np.cos(axis), np.sin(2*axis), np.cos(2*axis)])
    for N in (3, 7, 14, 28):
        for _ in range(10):
            d = rng.uniform(.01, 3., N)**2
            d /= d.sum()
            m = float(4*N*N)
            b = rng.normal(size=(N, 5))@modes
            jump = np.vstack([-b[0], -np.diff(b, axis=0), b[-1]])
            grad = b@L.T
            grad_norm = np.sqrt(np.sum(d[:, None]*grad**2))
            storage = jump/np.linalg.norm(jump, axis=1)[:, None]
            J = grad/grad_norm
            data = np.diff(storage, axis=0)/m**.5+d[:, None]*(J@L)
            norm = np.sum(np.linalg.norm(jump, axis=1))/m**.5+grad_norm
            near("JC76 sharp dual", np.sum(b*data), norm)
            near("JC76 flow norm", np.sum(d[:, None]*J**2), 1.)
            mu = np.linalg.norm(jump, axis=1)/(m**.5*norm)
            v = grad_norm/norm
            near("JC76 mass allocation", mu.sum()+v, 1.)
            # Independent value of the inverse tridiagonal certificate.
            D0 = np.diff(np.eye(N+1), axis=0)
            C = (D0/mu)@D0.T/m
            e = 4*np.sin(np.pi*np.arange(n)/n)**2
            hats = np.fft.fft(data, axis=1, norm="ortho")
            cert = sum(np.vdot(z, np.linalg.solve(C+np.diag(d*value/v), z)).real
                       for z, value in zip(hats.T, e))
            near("JC76 inverse", cert, 1.)
            a = rng.normal(size=N+1)
            b0 = a-(a.max()+a.min())/2
            near("JC67 zero mode", max(abs(b0)), np.ptp(a)/2)
            pulse = np.zeros_like(a)
            pulse[np.argmax(a)], pulse[np.argmin(a)] = 1., -1.
            dual = -np.cumsum(pulse[:-1])
            near("JC67 endpoint jumps", abs(dual@np.diff(a))/2, np.ptp(a)/2)
            corners = rng.normal(size=(N, n))
            charge = (corners@L)/m**.5
            err = abs(np.sum(b*charge))
            assert err <= norm*np.sqrt(np.sum(corners**2/d[:, None]/m))
            count += N
    # Equal-time alternative after JC78. Include unit-mass narrow pulses.
    for m, eps in ((123, .25), (1000, .4), (4225, .05), (701, .8)):
        N = int(np.ceil(m*eps*eps))
        for a in (np.ones((N, 40)), np.eye(N, 40), rng.normal(size=(N, 40))):
            a = a/np.sqrt(np.mean(a*a))
            lengths = np.mean(abs(a), axis=1)/N
            assert m*N*np.sum(lengths**4) <= 1/eps**2+1e-12
            primitive = np.cumsum(a, axis=1)/(N*a.shape[1])
            linear = primitive[:, -1:]*np.arange(1, 41)[None, :]/40
            assert np.max(abs(primitive-linear))*np.sqrt(m) <= 2/eps+1e-12
    print("JC65–78 ", count, "variable steps, 40 primal-dual pairs, 12 equal-time comparisons")


def gaussian():
    # Independent checks on a finite OU family, no stochastic path sampling.
    t, w = nodes(64)
    lam = np.array([.125, .5, 1., 2., 4.])
    sigma = lambda u: .5*np.sum(1-np.exp(-4*u*lam))
    d = lambda u: np.exp(-4*np.outer(u, lam))@lam
    for s in (.15, .7, 1.5):
        near("JC81 conditional variance", 2*s*w@d(s*t), sigma(s))
        near("JC91 difference variance", 2*s*w@d(s*t/2), np.sum(1-np.exp(-2*s*lam)))
        # N independent unit Gaussians. Condition one stationary OU step on the start.
        # The resulting centered, normalized quadratic action has a known exact CF.
        for n in (24, 256, 4096):
            a = np.exp(-s*lam)
            z = 1-a*a
            for freq in (.45, .87):
                u = 1j*freq/np.sqrt(n)
                logchar = n*np.sum(-.5*np.log(1-u*z)+.5*u*a*a/(1-u*z)-.5*u)
                target = -.5*freq**2*sigma(s)
                assert abs(logchar-target) < 2./n**.5
        # Exact sign of the heat interpolation at a fixed initial vector.
        x = np.array([-.3, .9, .77, -.16, .45])
        for tt in (.2*s, .6*s):
            def integrand(r):
                return np.sum(.5*np.exp(-2*(s-r)*lam)*(x*x-1))
            value = deriv(integrand, tt, 1.)
            near("JC84 backward drift", value, np.sum(lam*np.exp(-2*(s-tt)*lam)*(x*x-1)),
                 2e-9)
    # Gaussian integration by parts underlying JC94, with non-orthogonal residual.
    h, wh = np.polynomial.hermite.hermgauss(50)
    z, aux = np.meshgrid(2**.5*h, 2**.5*h, indexing="ij")
    mass = np.outer(wh, wh)/pi
    avg = lambda v: np.sum(mass*v)
    y = .75*z+.1*z*z
    c = .75+.2*z
    a = .75
    R = y-a*z
    W = 1+.15*np.sin(z)
    DW = .15*np.cos(z)
    for t0 in (.12, .31, .57, .74):
        arg = lambda r: R+a*(r*z+np.sqrt(1-r*r)*aux)
        X = arg(t0)
        left = deriv(lambda s: avg(W*np.cos(arg(s))), t0, 1.)
        right = -a*avg(W*(c-a)*np.cos(X)+DW*np.sin(X))
        near("JC94 weighted Stein", left, right)
    print("JC81–94  3 OU times, 18 conditional characteristic functions, 4 weighted Gaussian tests")


def controls():
    for size in (1, 3):
        for cosine in (0., .3, -.7, 1.):
            A = np.eye(size+1)[:, 1:]
            B = A.copy()
            B[0, 0], B[1, 0] = np.sqrt(1-cosine**2), cosine
            near("SU(2) corner singular values", np.linalg.svd(A.T@B, compute_uv=False),
                 np.r_[np.ones(size-1), abs(cosine)])
    v1, v3 = [1/tanh(j*pi/32) for j in (1, 3)]
    affinity = 4*v1*v3/(v1+v3)**2
    assert .759 < affinity < .760 and .437 < affinity**3 < .439
    energy = lambda n: 2*asinh(sin(pi/n))
    assert abs(2**18*energy(2**18)-2*pi) < 1e-8
    assert 1024*energy(2**24) < .001
    for ratio in (1, 2, 4, 8, 16):
        n = 2**18
        assert abs(ratio*n*energy(n)-ratio*2*pi) < 1e-7
    assert 2-40*Fr(1, 20) == 0
    trace = lambda t: 1+3*exp(-t/2)
    assert trace(1)*trace(3) > trace(2)**2
    assert Fr(1, 2**24) < Fr(1, 1000000)
    x = np.arange(128)
    for k in (2*pi/128, pi/2):
        pair = np.sqrt(2/128)*np.stack((np.cos(k*x), np.sin(k*x)))
        near("UV pair orthonormal", pair@pair.T, np.eye(2))
        near("UV same diagonal", np.sum(pair**2, axis=0), 2/128)
    near("UV auxiliary root", 8*sin(pi/4)**2, 4)
    assert 8*sin(pi/128)**2 < .005
    print("controls  U(1), one and three Maxwell colors, adjoint zero, thermal ratio and UV pair")


def early():
    # Spatial and auxiliary spectral cutoffs commute in separate coordinates.
    n, d = 32, 11
    omega = 4*np.sin(pi*np.arange(n)/n)**2
    weight = np.divide(1., omega, where=omega > 0, out=np.zeros(n))
    rates = np.r_[0., np.geomspace(.0004, 4., d-1)]
    b = rng.normal(size=(d, n))
    b /= np.linalg.norm(b)
    energy = np.sum(b*b*weight*rates[:, None])
    for u, m in ((49, 49), (64, 128), (128, 4096), (2048, 2**18)):
        a = Fr(u, m)
        assert Fr(u)/a == m
        retained = (omega[None, :] <= float(a)) & (rates[:, None] <= float(a))
        removed = np.sum(np.where(retained, 0., b*b*weight))
        assert float(a)*removed <= np.sum(b*b)+energy+1e-12
    # Scalar pulse normalized log costs. The width is exp(-n^2), C3 = 8.
    for n in range(2, 41):
        widths = -float(n*n)
        centers = np.linspace(-n, 2*n, 301)
        cost = np.logaddexp(widths+8*(n-centers)**2,
                            np.log1p(-2*np.exp(widths))+8*centers**2)
        assert np.min(cost) >= n*n-1e-10
    print("JC97–104  4 paired clocks with joint spectral cutoffs, 39 pulse comparisons")


def sharp():
    # On a reversible scalar OU process, both parameters depend on the initial
    # state. A nonconstant B gives separate c, v and future-field terms.
    points, weights = np.polynomial.hermite.hermgauss(100)
    x = 2**.5*points
    avg = lambda f: (weights/pi**.5)@f
    B = 1+.13*x
    z = x*B-.13
    v = B*(1+.26*x)
    y = .63*x+.17*x*x
    c = B*(.63+.34*x)
    a = avg(c)/avg(v)
    star = avg(v)
    r = y-a*z
    w = a*z
    near("JC109 integration by parts", avg(z*z), star)
    for t in (.1, .8, 2.5):
        h = exp(-t)
        for u in (.14, .64, .89):
            g, k, b = .82, -.59, .76
            def scalar(s):
                mag = exp(-.5*(g*g*(1-h*h)+b*b*a*a*star*(1-s*s)))
                return mag*np.cos(g*h*x+k*r+b*s*w)
            vals = scalar(u)
            left = deriv(lambda s: avg(scalar(s)), u, 1.)
            future = -a*g*h*b*avg(B*vals)
            dv = -a*a*u*b*b*avg((v-star)*vals)
            dr = -a*k*b*avg((c-a*v)*vals)
            assert min(abs(future), abs(dv), abs(dr)) > 1e-5
            near("JC111 conditional two-slot Stein", left, future+dv+dr, 4e-10)

    # Discrete four-torus quadrature and exact Bernstein cutoff.
    base = 2-2*np.cos(2*pi*np.arange(12)/12)
    spectrum = 2*sum(np.ix_(base, base, base, base)).ravel()
    assert np.min(spectrum) == 0 and np.max(spectrum) == 32
    for j in range(10):
        near("JC107 moment weighting", 4.5*np.mean(spectrum**(j+1)),
             9*np.mean((spectrum/2)*spectrum**j))
    q = spectrum/32
    reports = []
    for d in (7.125, 15.25, 23.75):
        goal = (spectrum >= d).astype(float)
        errs = []
        for n in (2, 8, 32, 128):
            p = sum(float(comb(n, j))*q**j*(1-q)**(n-j)
                    for j in range(n+1) if j < n*d/32)
            assert p[0] == 1 and p.min() >= -1e-13 and p.max() <= 1+1e-13
            c0 = 4.5*np.mean(1-p)
            v0 = 4.5*np.mean((1-p)**2)
            a = c0/v0
            high = a*(1-p)
            near("JC114 projected variance", 4.5*np.mean(high**2), a*a*v0)
            errs.append(np.mean((high-goal)**2))
        assert errs[-1] < .035 and errs[-1] < errs[0]/3
        reports.append("%.3g→%.3g" % (errs[0], errs[-1]))
    print("JC105–116  9 conditional Stein tests, 12^4 Bernstein errors", ", ".join(reports))


def bands():
    # Check the two-slot integration by parts on a non-orthogonal nonlinear
    # change of variables. The parameter derivatives and future gradient differ.
    points, weights = np.polynomial.hermite.hermgauss(92)
    x, y = np.meshgrid(2**.5*points, 2**.5*points, indexing="ij")
    mass = np.outer(weights, weights)/pi
    avg = lambda f: np.sum(mass*f)
    a, b = .23, -.38
    c = a*np.cos(y)
    det = 1-b*c
    X = np.stack([x+a*np.sin(y), y+b*x])
    one = np.ones_like(x)
    DY = np.stack([one, c, b*one, one], axis=-1).reshape(x.shape+(2, 2))
    C = DY@DY.swapaxes(-2, -1)
    fields = np.linalg.solve(C, DY)
    near("JC123 local Gram inverse", fields@DY.swapaxes(-2, -1), np.eye(2))
    h, g = np.array([.57, -.66]), np.array([.78, .35])
    for j in (0, 1):
        B1, B2 = fields[..., j, 0], fields[..., j, 1]
        delta = x*B1+y*B2+a*b*np.sin(y)*B2/det
        near("JC123 centered divergence", avg(delta), 0.)
        for t in (.25, .62, 1.75):
            q = exp(-t)
            arg = .45+h[0]*X[0]+h[1]*X[1]+q*(g[0]*x+g[1]*y)
            prefactor = exp(-.5*(1-q*q)*(g@g))
            left = -prefactor*h[j]*avg(np.sin(arg))
            future = q*prefactor*avg((B1*g[0]+B2*g[1])*np.sin(arg))
            assert abs(future) > 1e-3
            near("JC125 full nonlinear dual", left,
                 prefactor*avg(delta*np.cos(arg))+future)
    # Band decomposition of the 4D free multiplier. The origin has no mass in
    # the gradient measure, even though the first band includes it.
    base = 2-2*np.cos(2*pi*np.arange(12)/12)
    lam = sum(np.ix_(base, base, base, base)).ravel()
    bands = np.digitize(2*lam, [3.7, 13.3, 24.4])[:, None] == np.arange(4)[None, :]
    mean = lambda x: (x[:, None]*bands).mean(axis=0)
    d0 = 9*mean(lam)
    assert d0.min() > 0
    near("JC119 total derivative", d0.sum(), 72)
    near("JC122 squared generator", 18*np.mean(lam**2), 1296)
    for s in (.03, .23, 1.7):
        norm = 4.5*mean(1-np.exp(-4*s*lam))
        near("JC117 sum of variances", norm.sum(), 4.5*np.mean(1-np.exp(-4*s*lam)))
        assert norm.min() > 0
        loss = 4.5*mean(np.exp(-4*s*lam))
        assert np.max(loss[1:]-4.5*bands.mean(axis=0)[1:]*exp(-2*s*3.7)) < 1e-13
    print("JC117–130  6 nonlinear conditional integrations, 4 bands at 3 heat times")


def run():
    inventory()
    filters()
    phase()
    moves()
    lift()
    grid()
    gaussian()
    runpy.run_path(str(HERE/"wilson.py"))["check"](near)
    early()
    sharp()
    bands()
    controls()
    print("largest scaled residual %.4g (%s)" %
          (max(ERRORS.values()), max(ERRORS, key=ERRORS.get)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("run without -O")
    run()
    if args.lean:
        lean()
