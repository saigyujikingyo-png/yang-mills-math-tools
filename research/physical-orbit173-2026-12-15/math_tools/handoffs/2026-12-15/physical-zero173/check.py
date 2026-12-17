"""Finite checks for Zero 173. No writes, remote data or simulation chains."""
import argparse
from fractions import Fraction
from math import asinh, exp, pi, sin, tanh
import os
from pathlib import Path
import re
import runpy
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261217173)
ERRORS = {}


def near(name, x, y, tol=2e-10):
    x = np.asarray(x)
    y = np.asarray(y)
    err = float(np.max(abs(x-y)) / max(1., np.max(abs(y))))
    if not err <= tol:
        raise AssertionError((name, err, x.shape, y.shape))
    ERRORS[name] = max(err, ERRORS.get(name, 0.))


def inventory():
    tags = []
    for path in HERE.glob("*.md"):
        content = path.read_text()
        tags.extend(int(i) for i in re.findall(r"\\tag\{ZR([0-9]+)\}", content))
        for ref in re.findall(r"\]\(([^)# ]+)(?:#[^)]*)?\)", content):
            if "://" not in ref:
                assert (path.parent / ref).is_file(), (path.name, ref)
    assert sorted(tags) == list(range(1, 97)), sorted(tags)
    print("ZR1–96  unique labels and local references")


def lean():
    root = HERE.parents[3] / "VerifiedCore"
    libs = sorted((root/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("read-only Mathlib cache not found")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    source = HERE / "Audit.lean"
    assert not re.search(r"\b(sorry|axiom|admit)\b", source.read_text())
    subprocess.run(["elan", "run", "leanprover/lean4:v4.32.0", "lean", "-j2",
                    "-DwarningAsError=true", str(source)], cwd=HERE, env=env, check=True)
    print("Lean 4.32.0", source.read_text().count("theorem "), "finite statements")


def integral_nodes(n=40):
    t, w = np.polynomial.legendre.leggauss(n)
    return (t+1)/2, w/2


def flow():
    # g=-cos x, Y=cos x / 5 on the unit circle.  dX/dt=sin X.
    x = ((np.arange(769)+.27)*2*pi/769-pi)[:, None]
    t, w = integral_nodes()
    z = 2*np.arctan(np.exp(t)*np.tan(x/2))
    jac = np.exp((np.cos(x)-np.cos(z))/5) / (np.cosh(t)-np.cos(x)*np.sinh(t))
    rho = np.exp(-np.cos(x[:, 0])/5)
    rho /= rho.sum()
    near("ZR5 stationary transform", rho @ jac, np.ones_like(t))
    q = -np.cos(z)-.2*np.sin(z)**2
    terminal = 2*np.arctan(np.exp(1)*np.tan(x[:, 0]/2))
    near("ZR5 energy", np.sin(z)**2 @ w, np.cos(x[:, 0])-np.cos(terminal))
    a = np.sin(z)**2
    near("ZR13 primitive", -.2*(a@w), .2*(np.cos(terminal)-np.cos(x[:, 0])))
    xi = 30*t*t*(1-t)**2
    dxi = 60*t*(1-t)*(1-2*t)
    readout = np.cos(z)+.3*np.sin(2*z)
    d_readout = (-np.sin(z)+.6*np.cos(2*z))*np.sin(z)
    for num in (0, 1, 4):
        sign = np.cos(pi*num*t+.25)
        phi = xi*sign
        dphi = dxi*sign-pi*num*xi*np.sin(pi*num*t+.25)
        # No smoothness at all in the initial-state selection.
        mask = (np.sin(37*x) > .2)*(1+np.cos(5*x))
        left = (mask*phi*jac*d_readout) @ w
        right = (mask*jac*(phi*q-dphi)*readout) @ w
        near("ZR6 signed lines", left, right)
    qx = -np.cos(x[:, 0])-.2*np.sin(x[:, 0])**2
    initial = np.cos(x[:, 0])+.3*np.sin(2*x[:, 0])
    near("ZR74 signal", rho @ ((jac*(xi*q-dxi)*readout)@w), rho @ (qx*initial))
    assert np.max(abs((jac*xi*q*readout)@w - (jac*(xi*q-dxi)*readout)@w)) > .1
    print("ZR4–7,13,70,74  769 weighted circle lines, signed amplitudes and boundary term")


def grad_y(z):
    return z+.05*z**3


def Y(z):
    return np.sum(.5*z**2+.0125*z**4)


def move(z, p):
    # A local product model with L_i = d/dz_i and a non-linear action.
    v = z+p
    target = Y(z)+p.sum()
    for _ in range(9):
        v = v-(Y(v)-target)/grad_y(v).sum()
    return v


def vel(z, b):
    d = grad_y(z)
    return b+((1-d)@b)/d.sum()


def density(z, p):
    return np.exp(-p.sum())*grad_y(z).sum()/grad_y(move(z, p)).sum()


def deriv(fun, x, v, h=1e-4):
    return (fun(x-2*h*v)-8*fun(x-h*v)+8*fun(x+h*v)-fun(x+2*h*v))/(12*h)


def reserve():
    for n in (3, 7, 16, 32):
        for _ in range(5):
            z = RNG.uniform(.5, 1.6, n)
            p, q = RNG.normal(size=(2, n))*.04
            b = RNG.normal(size=n)/n**.5
            y = move(z, p)
            near("ZR18 energy", Y(y)-Y(z), p.sum())
            near("ZR19 composition", move(y, q), move(z, p+q))
            near("ZR19 inverse", move(y, -p), z)
            near("ZR19 velocity", deriv(lambda v: move(z, v), np.zeros(n), b), vel(z, b))
            near("ZR19 push", deriv(lambda v: move(v, p), z, vel(z, b)), vel(y, b))
            jac = np.array([deriv(lambda v: move(v, p), z, e) for e in np.eye(n)]).T
            det = np.linalg.det(jac)
            near("ZR20 Jacobian", det, grad_y(z).sum()/grad_y(y).sum(), 3e-9)
            lhs = deriv(lambda v: density(z, v), p, b)
            rhs = sum(deriv(lambda v: density(v, p)*vel(v, b)[i], z, e)
                      for i, e in enumerate(np.eye(n)))
            rhs -= density(z, p)*(grad_y(z)@vel(z, b))
            near("ZR20 divergence", lhs, rhs, 4e-9)
            local = np.diag(1/grad_y(z))
            free = np.eye(n)
            R = np.ones(n)/grad_y(z).sum()
            d = (grad_y(z)-1)*b
            expr = b@(free-grad_y(z)[:, None]*local) + d@(local-local.mean(0))
            expr -= d.sum()*(R-local.mean(0))
            near("ZR26 reserve", expr, vel(z, b)-b@local)
            a = RNG.normal(size=n)
            d = b-b.mean()
            right = -a@local+(a-d-a.mean())@local+a.sum()*(local.mean(0)-R)
            right -= vel(z, d)-d@local
            near("ZR66 signs", right, -vel(z, d)-a.sum()*R)
            assert np.linalg.norm(right+vel(z, d)+a.sum()*R) < 1e-11
    print("ZR18–20,26,66  20 non-linear reserve maps, determinants and differentiated densities")


def heat():
    # Different potentials for scalars and one-forms, exact low Fourier products.
    n, cells = 33, 4
    u = np.arange(n)*2*pi/n
    k = np.fft.fftfreq(n, 1/n)
    unit = np.eye(n)
    D = np.fft.ifft(1j*k[:, None]*np.fft.fft(unit, axis=0), axis=0).real
    H = -D@D
    W = np.array([.2*np.cos(u)+np.sin((i+1)*u) for i in range(cells)])
    f = np.array([np.cos(2*u+i)+.4*np.sin(u) for i in range(cells)])
    matrix = RNG.normal(size=(cells, cells))
    matrix = .25*(matrix+matrix.T)
    H1 = np.kron(np.eye(cells), H)+np.kron(matrix, np.eye(n))
    H1 += np.diag(f.ravel())
    lambdas, basis = np.linalg.eigh(H1)
    def P(s, a):
        return np.fft.ifft(np.exp(-s*k**2)*np.fft.fft(a, axis=-1), axis=-1).real
    def P1(s, a):
        return (basis@(np.exp(-s*lambdas)*(basis.T@a.ravel()))).reshape(cells, n)
    a = f*W
    B = (H1@W.ravel()).reshape(cells, n)
    Ha = a@H.T
    grad_a, grad_w = a@D.T, W@D.T
    t, w = integral_nodes(32)
    s = .08
    K = np.eye(cells)-np.roll(np.eye(cells), 1, axis=0)
    K = K@np.linalg.pinv(K.T@K)
    for i in range(cells):
        eta = np.cos((i+1)*u)+.7*np.sin(2*u+i)
        scalar = np.zeros_like(a)
        vector = np.zeros_like(W)
        for r, weight in zip(s*t, s*w):
            v = P(r, eta)
            dv = D@v
            scalar += weight*P(s-r, Ha*v-2*grad_a*dv)
            vector += weight*P1(s-r, B*v-2*grad_w*dv)
        near("ZR43 scalar Duhamel", scalar, a*P(s, eta)-P(s, a*eta))
        near("ZR45 vector Duhamel", vector, W*P(s, eta)-P1(s, W*eta))
        combined = K[i]@(scalar-f*vector)
        direct = K[i]@(f*P1(s, W*eta)-P(s, eta*a))
        near("ZR52 row estimate identity", combined, direct)
        assert np.linalg.norm(direct) > .01
    print("ZR43,45,52  low Fourier products, noncommuting heat matrix and distinct row marks")


def paired_lift():
    # Terminal U dependence must hit the scalar shift after smoothing.
    n = 5
    w = RNG.normal(size=n)/n**.5
    t = .6
    for _ in range(12):
        z = RNG.uniform(.9, 1.4, n)
        r = RNG.normal(size=n)*.03
        r -= r.mean()
        b = RNG.normal(size=n)*.12
        b -= b.mean()
        A = RNG.normal(size=n)
        y = RNG.normal(size=n)*.04
        fy = np.sin(y)+.2
        action = lambda v: np.sum(1-np.cos(v)+.2*v)
        test = lambda v, z0: np.cos(w@v+t*np.sin(w@z0))
        s = action(y)
        out = move(z, -s*np.ones(n)/n)
        near("ZR60 total derivative",
             fy@A+grad_y(out)@(-vel(out, b)-fy@A*vel(out, np.ones(n)/n)), 0.)
        scalar = deriv(lambda v: test(v, move(z, -action(v)*np.ones(n)/n)), y, A)
        reserve_term = deriv(lambda v: test(y, move(v, -s*np.ones(n)/n)), z, vel(z, b))
        full = deriv(lambda v: test(v, out), y, A)
        full -= deriv(lambda v: test(y, v), out, vel(out, b)+fy@A*vel(out, np.ones(n)/n))
        near("ZR59 chain rule", scalar-reserve_term, full, 5e-10)
        target = move(z, s*np.ones(n)/n)
        near("ZR61 shifted density", density(z, r+s*np.ones(n)/n),
             density(z, s*np.ones(n)/n)*density(target, r))
    print("ZR59–61  12 joint lifts with nonconstant scalar shift")


def spatial():
    # Finite temporal sine expansion on a four-dimensional torus.
    n, modes = 4, 12
    axes = (1, 2, 3, 4)
    a = RNG.normal(size=(modes, n, n, n, n))
    ah = np.fft.fftn(a, axes=axes, norm="ortho")
    angles = np.array(np.meshgrid(*(4*[2*pi*np.arange(n)/n]), indexing="ij"))
    column = 1-np.exp(1j*angles)
    omega = np.sum(abs(column)**2, axis=0)
    for m in (1, 29, 2**18):
        d = np.arange(1, modes+1).reshape(-1, 1, 1, 1, 1)*pi/m**.5
        r = ah/(omega+d*d)
        ph = -d*r
        jh = column[:, None]*r
        near("ZR77 projection", np.sum(column[:, None].conj()*jh, axis=0)-d*ph, ah)
        p = np.fft.ifftn(ph, axes=axes, norm="ortho")
        j = np.fft.ifftn(jh, axes=(2, 3, 4, 5), norm="ortho")
        near("ZR77 real", np.max(abs(j.imag))+np.max(abs(p.imag)), 0.)
        div = sum(j[i]-np.roll(j[i], 1, axis=1+i) for i in range(4))
        near("ZR53 time derivative", div-d*p, a)
        val = np.sum(abs(ph)**2)+np.sum(abs(jh)**2)
        near("ZR77 energy", val, np.sum(abs(ah)**2/(omega+d*d)))
        perturb = RNG.normal(size=jh.shape)+1j*RNG.normal(size=jh.shape)
        dp = np.sum(column[:, None].conj()*perturb, axis=0)/d
        near("ZR77 normal equation", np.vdot(dp, ph)+np.vdot(perturb, jh), 0., 1e-8)
        zero = ah[:, 0, 0, 0, 0].real
        t, w = integral_nodes(90)
        psi = np.outer(pi*np.arange(1, modes+1), t)
        raw = 2**.5*np.sum((zero/d.ravel())[:, None]*(1-np.cos(psi)), axis=0)
        near("ZR14 free center", (raw-raw@w)**2 @ w, np.sum(abs(ph[:, 0, 0, 0, 0])**2))
    print("ZR14,53,77  9,216 real temporal and four-dimensional spatial mode constraints")


def scalar_gate():
    # Independent Ritz checks and exact discrete dual scaling.
    points, w = integral_nodes(96)
    for n in (3, 9, 17):
        phase = np.outer(pi*np.arange(1, n+1), points)
        phi = np.sin(phase)
        grad = pi*np.arange(1, n+1)[:, None]*np.cos(phase)
        density = np.exp(.9*np.sin(2*pi*points)**2)
        potential = 1.2+.3*np.sin(3*points)
        mat = (grad*(w*density))@grad.T + (phi*(w*density*potential))@phi.T
        src = phi @ (w*np.cos(8*points))
        solution = np.linalg.solve(mat, src)
        near("ZR71 variational", solution@mat@solution, src@solution)
        for _ in range(10):
            candidate = RNG.normal(size=n)
            assert (candidate@src)**2 < (candidate@mat@candidate)*(src@solution)
    a = [Fraction(3, 7), Fraction(-2, 13), Fraction(5, 9)]
    q = [Fraction(1), Fraction(8), Fraction(21)]
    scale = [v/p for v, p in zip(a, q)]
    assert sum(v*t for v, t in zip(a, scale)) == sum(p*t*t for p, t in zip(q, scale))
    for L in (2**8, 2**12, 2**16, 2**20):
        m, k = L**3, int(np.ceil(L**.75))
        d = k*pi/m**.5
        for omega in (0, 4*sin(4*pi/L)**2):
            p, j = -d*d/(omega+d*d), omega**.5*d/(omega+d*d)
            assert p*p+j*j <= 1.+1e-14 and abs(p) <= 1 and 0 <= j <= .5
            old = d*d/(omega+1/m)
            assert old > (9*L**1.5 if not omega else .015*L**.5)
    for n in range(2, 22):
        wide = 1/(n*n)
        thin = exp(-2*n*n) if n < 18 else 0.
        if thin:
            assert thin*exp(n*n) < .1
        centers = np.linspace(-n, 2*n, 101)
        # Lower bound in logarithms to avoid overflows.
        log_cost = np.logaddexp(np.log(wide)+(n-centers)**2,
                                 np.log(1-2*wide)+centers**2)
        assert log_cost.min() >= np.log(wide)+n*n/4-1e-12
    print("ZR70–83  weighted Dirichlet quotients, marked-line scaling, 8 mode and 20 peak tests")


def controls():
    for dim in (1, 3):
        # Tangent planes at unit quaternions or at unit complex numbers.
        sphere = dim+1
        for cosine in (0., .3, -.7, 1.):
            A = np.eye(sphere)[:, 1:]
            B = A.copy()
            B[0, 0], B[1, 0] = (1-cosine**2)**.5, cosine
            sv = np.linalg.svd(A.T@B, compute_uv=False)
            near("unit singular values", sv, np.r_[np.ones(dim-1), abs(cosine)])
    v1, v3 = [1/tanh(j*pi/32) for j in (1, 3)]
    affinity = 4*v1*v3/(v1+v3)**2
    assert .759 < affinity < .760 and .437 < affinity**3 < .439
    dispersion = lambda n: 2*asinh(sin(pi/n))
    assert abs(2**18*dispersion(2**18)-2*pi) < 1e-8
    assert 1024*dispersion(2**24) < .001
    assert 2-40*Fraction(1, 20) == 0
    trace = lambda t: 1+3*exp(-t/2)
    assert trace(1)*trace(3) > trace(2)**2
    assert Fraction(1, 2**24) < Fraction(1, 1000000)
    # Equal diagonal traces, different two-mode auxiliary eigenvalues.
    x = np.arange(128)
    for k in (2*pi/128, pi/2):
        basis = np.sqrt(2/128)*np.stack((np.cos(k*x), np.sin(k*x)))
        near("dual mode Gram", basis@basis.T, np.eye(2))
        near("constant trace", np.sum(basis*basis, axis=0), 2/128)
    assert abs(8*sin(pi/4)**2-4) < 1e-12
    assert 8*sin(pi/128)**2 < .005
    print("controls  U(1), SU(2), one and three Maxwell colors, formal matter zero, critical ratio and UV pair")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("run without -O")
    inventory()
    flow()
    reserve()
    heat()
    paired_lift()
    spatial()
    scalar_gate()
    runpy.run_path(str(HERE / "band.py"))["check_low"](near)
    controls()
    print("largest scaled numerical residual %.3g (%s)" %
          (max(ERRORS.values()), max(ERRORS, key=ERRORS.get)))
    if args.lean:
        lean()
