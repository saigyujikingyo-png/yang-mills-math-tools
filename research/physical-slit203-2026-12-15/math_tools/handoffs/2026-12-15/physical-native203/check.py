"""NG203. Deterministic finite comparisons, no production ensembles."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent


def close(a, b, tol=3e-10):
    if not np.allclose(a, b, atol=tol, rtol=tol):
        raise AssertionError((a, b))


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs, "Mathlib cache required"
    source = HERE / "Audit.lean"
    proc = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(source)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(proc.stdout, end="")
    proc.check_returncode()
    names = re.findall(r"^theorem (\w+)", source.read_text(), re.MULTILINE)
    deps = re.findall(r"'Native203\.(\w+)' depends on axioms: \[([^\]]+)\]",
                      proc.stdout)
    deps += [(name, "") for name in re.findall(
        r"'Native203\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert len(names) == len(set(names)) == len(deps) == 67
    assert sorted(names) == sorted(name for name, _ in deps)
    assert all(not ax or set(ax.split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"} for _, ax in deps)
    assert not re.search(r"\b(sorry|admit|axiom|unsafe)\b", source.read_text())
    return len(names)


def metadata():
    report = (HERE / "README.md").read_text()
    assert re.findall(r"\\tag\{NG(\d+)\}", report) == [str(i) for i in range(1, 72)]
    for ref in re.findall(r"\]\(([^)]+)\)", report):
        if "://" not in ref:
            assert (HERE / ref.split("#")[0]).is_file(), ref


def exact_ring():
    """NG1,3–5. Two directed neighbours on a true finite ring."""
    count = 0
    for size, n in product([2, 3], [4, 5, 6, 7]):
        b = [[1 + (2*i + j + i*j) % 3 + 2*(i == j) for j in range(size)]
             for i in range(size)]
        s = [[sum(u*v for u, v in zip(row, col)) for col in b] for row in b]
        exact = np.linalg.matrix_power(np.array(s, dtype=object), n)
        mid = np.linalg.matrix_power(np.array(s, dtype=object), n-2)
        for x in range(size):
            table = [[0]*size for _ in range(size)]
            for rest in product(range(size), repeat=n-1):
                path = (x, *rest, x)
                weight = math.prod(s[a][d] for a, d in zip(path, path[1:]))
                table[rest[0]][rest[-1]] += weight
                count += 1
            assert sum(map(sum, table)) == exact[x, x]
            states = list(product(range(size), repeat=2))
            for y, z in states:
                assert table[y][z] == s[x][y] * mid[y, z] * s[z][x]
            p = [Q(table[y][z], exact[x, x]) for y, z in states]
            f = [Q(1+y, 2+y) for y, z in states]
            score = [Q(y*y - z + x, 2) for y, z in states]
            mean = sum(p[i]*f[i] for i in range(len(p)))
            cov = sum(p[i]*(f[i]-mean)*score[i] for i in range(len(p)))
            numerator = sum(table[y][z]*f[i]*score[i]
                            for i, (y, z) in enumerate(states))
            denominator = sum(table[y][z]*score[i]
                              for i, (y, z) in enumerate(states))
            assert (numerator-mean*denominator)/int(exact[x, x]) == cov
    return count


def quaternion_points():
    """The 24 unit quaternions, in a fixed order."""
    eye = np.eye(4)
    pts = np.vstack([eye, -eye, np.array(list(product([-0.5, 0.5], repeat=4)))])
    close(np.linalg.norm(pts, axis=1), 1.)
    for x in pts:
        w = pts[:, 0]*x[0] - pts[:, 1:]@x[1:]
        y = np.column_stack([w, pts[:, 0, None]*x[1:] + x[0]*pts[:, 1:]
                             + np.cross(x[1:], pts[:, 1:])])
        close(np.max(y@pts.T, axis=1), 1.)
    return pts


def ring_columns():
    """Quaternion cubature. Perturb the central row and its returning bond."""
    pts = quaternion_points()
    nobs = nbad = 0
    for beta in (.4, 1.5, 3., 4.5):
        field = np.array([.18, .07, .08, -.15])
        site = np.exp(beta*(pts @ field + .04*pts[:, 1]**2))
        s = np.exp(beta*pts@pts.T)*np.sqrt(np.outer(site, site))
        s /= np.linalg.eigvalsh(s)[-1]
        for n in (6, 12, 28):
            sn = np.linalg.matrix_power(s, n)
            sn2 = np.linalg.matrix_power(s, n//2)
            middle = np.linalg.matrix_power(s, n-2)
            d = np.sqrt(np.diag(sn))
            f = sn2/d[:, None]
            k = np.trace(sn)
            eig, vectors = np.linalg.eigh(s)
            pi = np.diag(sn)/k
            close(f@f.T, sn/np.outer(d, d))
            close(vectors.T@f.T@(pi[:, None]*f)@vectors, np.diag(eig**n/k))
            step = lost = energy = bound = 0.
            for i, x in enumerate(pts):
                yz = s[i, :, None]*middle*s[None, :, i]/sn[i, i]
                py = yz.sum(axis=1)
                close(yz.sum(), 1.)
                close(py, s[i]*np.linalg.matrix_power(s, n-1)[:, i]/sn[i, i])
                z = py@f
                h = 1-z@z
                close(h, py@np.sum((f-z)**2, axis=1))
                close(h, 1-py@(sn/np.outer(d, d))@py)
                step += pi[i]*(py@np.sum((f-f[i])**2, axis=1))
                lost += pi[i]*(np.sum((f[i]-z)**2)+h)

                # Tangential basis found independently of the row motion.
                tangent = np.linalg.svd(x[None, :])[2][1:].T
                b1 = pts@tangent
                b = b1[:, None, :] + b1[None, :, :]
                mean_b = np.einsum("ij,ijd->d", yz, b)
                ctr = b-mean_b
                c = beta*np.einsum("ij,ija,ijb->ab", yz, ctr, ctr)
                jac = beta*np.einsum("ij,ia,ijd->ad", yz, f-z, ctr)
                alone = beta*(f-z).T@(py[:, None]*b1)
                nbad += int(np.linalg.norm(jac-alone) > 1e-5)

                def central(t):
                    hit = (np.cos(t)*x[None, :]+np.sin(t)*tangent.T)@pts.T
                    row = np.exp(beta*hit)*np.sqrt(site[None, :])
                    mass = row*(row@middle)
                    return (mass@f)/mass.sum(axis=1)[:, None]

                eps = 2e-5
                raw = (central(eps)-central(-eps))/(2*eps)
                close(raw.T, jac, 4e-9)
                if (beta, n, i) == (4.5, 6, 0):
                    assert np.linalg.norm(raw.T-alone) > .06
                assert np.sum(jac**2)/beta <= h*np.linalg.eigvalsh(c)[-1]+1e-11
                energy += pi[i]*np.sum(jac**2)/beta
                bound += pi[i]*h*np.linalg.eigvalsh(c)[-1]
                nobs += 1
            close(step, lost)
            assert step <= 12*(np.trace(np.linalg.matrix_power(s, n-1))/k-1)+1e-10
            assert energy <= bound+1e-10
    return nobs, nbad


def resolvents(rng):
    """NG7–10,15–19. Independent matrix solve, spectral heat and full lifting."""
    cases = diagonal_fails = 0
    for m, q, tau, eps in product((5, 9, 15), (2, 5, 9),
                                   (.02, .6, 4.), (.02, .05)):
        f = rng.normal(size=(m, 4))
        f /= np.linalg.norm(f)
        # The full Hilbert space has an additional orthogonal summand.
        # D_i = [A_i,-A_i/eps] annihilates the single common next observation.
        lifted = np.vstack([f, eps*f])
        original = np.vstack([f, np.zeros_like(f)])
        currents = []
        etas = []
        for _ in range(q):
            a = rng.normal(size=(m+2, m))/math.sqrt(m)
            a[:m] += np.eye(m)
            h = a.T@a
            u = np.linalg.solve(np.eye(m)+tau*h, f)
            j = math.sqrt(tau)*a@u
            lifted_d = np.column_stack([a, -a/eps])
            close(lifted_d@lifted, 0.)
            delta = lifted_d.T@j
            eta = np.sum(f*(f-u))
            close(math.sqrt(tau)*delta[:m], f-u)
            close(eta, np.sum((f-u)**2)+np.sum(j**2))
            close(np.sum(delta*(original-lifted)), eta/math.sqrt(tau))
            eig, vec = np.linalg.eigh(h)
            weights = np.sum((vec.T@f)**2, axis=1)
            close(eta, weights@(tau*eig/(1+tau*eig)))
            dist = 2*weights@(-np.expm1(-tau*eig))
            assert 2*eta-1e-11 <= dist <= 4*eta+1e-11
            # Trial energy and a low-window capture without joint diagonalisation.
            t = np.median(eig)
            rank = int(np.sum(eig <= t))
            sn = np.linalg.eigvalsh(f.T@f)[-rank:].sum()
            assert weights[eig <= t].sum() <= sn+1e-11
            assert 1 <= sn+np.sum((a@f)**2)/t + 1e-11
            assert dist >= 2*(1-math.exp(-tau*t))*(1-sn)-1e-11

            currents.append(delta)
            etas.append(eta)
        mean_eta = np.mean(etas)
        currents = np.array(currents)
        table = np.einsum("iaj,kaj->ik", currents[:, m:], currents[:, m:])
        close(np.linalg.norm(np.sum(currents, axis=0))**2,
              np.linalg.norm(currents[:, :m].sum(axis=0))**2+table.sum())
        rhs = eps**2*(mean_eta+tau*table.sum()/q**2)
        assert mean_eta**2 <= rhs+2e-11
        diagonal_fails += int(mean_eta**2 > eps**2*(
            mean_eta+tau*table.trace()/q**2)+2e-11)
        cases += 1
    assert diagonal_fails > cases//2
    return cases, diagonal_fails


def two_slits():
    """Two angles and a common hidden spin. Raw mixed Hessian vanishes."""
    count = 0
    pos = neg = 0
    m = 72
    x, y = np.meshgrid(2*np.pi*np.arange(m)/m, 2*np.pi*np.arange(m)/m)
    spin = np.array([-1., 1.])[:, None, None]
    for beta, a, b, eps in product((.5, 1., 2.5), (.4, .9), (.2, 1.1), (-.3, .2)):
        p = np.exp(beta*spin*(a*np.cos(x)+b*np.cos(y)))
        p /= p.sum()
        pi = p.sum(axis=0)
        raw = [-spin*a*np.sin(x), -spin*b*np.sin(y)]
        score = [(p*t).sum(axis=0)/pi for t in raw]
        hess = [-spin*a*np.cos(x), -spin*b*np.cos(y)]
        f = np.cos(x)*np.cos(y)+eps*np.cos(2*x-y)
        fx = -np.sin(x)*np.cos(y)-2*eps*np.sin(2*x-y)
        fy = -np.cos(x)*np.sin(y)+eps*np.sin(2*x-y)
        fxx = -np.cos(x)*np.cos(y)-4*eps*np.cos(2*x-y)
        fyy = -np.cos(x)*np.cos(y)-eps*np.cos(2*x-y)
        fxy = np.sin(x)*np.sin(y)+2*eps*np.cos(2*x-y)
        # Exact analytic common score. Change one current sign to test signed sums.
        for sign in (1., -1.):
            j = [fx, sign*fy]
            dj = [fxx, sign*fyy]
            delta = [-dj[i]-beta*score[i]*j[i] for i in range(2)]
            full = [-dj[i]-beta*raw[i]*j[i] for i in range(2)]
            noise = [(raw[i]-score[i])*j[i] for i in range(2)]
            for i in range(2):
                close(full[i], delta[i]-beta*noise[i])
                close((p*full[i]*(f-spin)).sum(), (pi*j[i]*[fx, fy][i]).sum())
                close((p*full[i]**2).sum(),
                      (p*(dj[i]**2-beta*hess[i]*j[i]**2)).sum())
                v = (p*(raw[i]-score[i])**2).sum(axis=0)*beta/pi
                # The held slit complement indexes every conditional average.
                axis = 1-i
                close(((pi*v).sum(axis=axis)/pi.sum(axis=axis) <= 24).astype(float), 1.)
                assert np.max((pi*np.exp(v/192)).sum(axis=axis)/pi.sum(axis=axis)) <= 5/3
            mixed = beta*np.sum(p*noise[0]*noise[1])
            pos += (mixed > 1e-6)
            neg += (mixed < -1e-6)
            close((p*full[0]*full[1]).sum(), (pi*sign*fxy**2).sum())
            close(beta*mixed, np.sum(pi*(sign*fxy**2-delta[0]*delta[1])))
            close(np.sum(p*(full[0]+full[1])**2),
                  np.sum(p*(fxx**2+fyy**2+2*sign*fxy**2
                            -beta*(hess[0]*fx**2+hess[1]*fy**2))))
            count += 2*m*m
    assert pos > 0 and neg > 0
    return count, int(pos), int(neg)


def quartic_exact():
    """Exact rational coefficients. Keep 1 and r separate instead of rounding r."""
    b, k = Q(1, 10), Q(1, 20)
    assert Q(1) < 1/(1-b*b) < Q(503, 500)**2
    count = 0
    for i, j in product(range(33), repeat=2):
        u, v = Q(i, 32), Q(j, 32)
        w, p = u*v, u+v
        h = p-b
        assert ((1+w-b*p)**2/(1-b*b) - (1-u*u)*(1-v*v)
                == (h-b*w)**2/(1-b*b))
        for r in (Q(0), Q(1)):
            alpha = r-1+k*b*b

            def f(z):
                return b*z + alpha*z*z/2 - k*z**4/4
            # At b replace c(b) by r*(1-b²). These are identical for real r.
            tangent = f(u)+f(v)-w + r*(1+w-b*p)-f(b)-r*(1-b*b)
            reduced = ((r-1)*h*h/2 - k*(p*p-b*b)**2/4
                       + k*(p*p-b*b)*w-k*w*w/2)
            assert tangent == reduced
        coarse = (-Q(247, 1000)*h*h - Q(275, 10000)*w*w
                  + Q(155, 1000)*abs(h)*w)
        assert coarse <= -(h*h+w*w)/500
        count += 1
    return count


B, KAPPA = .1, .05
R = 1/math.sqrt(1-B*B)
ALPHA = R-1+KAPPA*B*B


def f0(z):
    return B*z + .5*ALPHA*z*z-.25*KAPPA*z**4


def slope(z):
    return B+ALPHA*z-KAPPA*z**3


def envelope(z):
    """Unpatched C² reference. The switch in NG33 has no effect on the maxima."""
    c = np.sqrt(1-z*z)
    lo, hi = np.zeros_like(z), np.ones_like(z)
    for _ in range(59):
        t = .5*(lo+hi)
        sign = (slope(t)+z)*np.sqrt(1-t*t)-c*t
        lo, hi = np.where(sign>0, t, lo), np.where(sign>0, hi, t)
    v = .5*(lo+hi)
    return v, f0(v)+z*v+c*np.sqrt(1-v*v)


def sphere_radial(beta, m):
    """Probability Haar quadrature in the zonal subspace, even and odd."""
    th = np.pi*np.arange(1, m+1)/(m+1)
    nodes, radial = np.cos(th), np.sin(th)
    weights = 2*radial**2/(m+1)
    close(weights.sum(), 1.)
    close(weights@(nodes**2), .25)
    z = np.abs(nodes)
    t, g = envelope(z)
    assert np.min(t-z) > 0
    v = f0(z)-g
    assert np.max(v) < -1
    h = beta*np.outer(radial, radial)
    k = np.exp(beta*(.5*np.add.outer(v, v)
                     +np.outer(nodes, nodes))+h)*(-np.expm1(-2*h))/(2*h)
    # Compare angular integration independently with a Gauss rule.
    roots, weights2 = np.polynomial.legendre.leggauss(96)
    ii = np.array([1, m//4, m//2, m-1])
    jj = np.array([1, m//4, m//2+2, m-3])
    avg = np.exp(beta*(v[ii]+v[jj])[:, None]/2
                 +beta*(nodes[ii]*nodes[jj])[:, None]
                 +h[ii, jj, None]*roots[None, :])@weights2/2
    close(k[ii, jj], avg)
    a = k*np.sqrt(np.outer(weights, weights))
    eig, vectors = np.linalg.eigh(a)
    assert eig[0] >= -1e-10
    lam = eig[-1]
    eig /= lam
    a /= lam
    mu = np.abs(vectors[:, -1])
    close(a@mu, mu, 1e-8)
    assert eig[-2] > eig[-3] > 0
    close(vectors[::-1, -2], -vectors[:, -2], 1.e-6)
    q = np.sum(a*np.outer(mu, mu)*(np.outer(nodes, nodes)<0))
    assert (1-eig[-2]) <= 2*q+1.e-11
    n = max(8, 8*int(1/(8*q)))
    large = np.maximum(eig, 0.)**n
    pi = (vectors**2)@large/large.sum()
    pointwise = 1.+large[-2]*(vectors[:, -2]/mu)**2
    if large[-3] < 1e-13:
        close(pi*large.sum(), pointwise*mu**2, 2e-10)
    # Native energy of a smooth sign test in the true radial cycle.
    test = np.tanh(beta*B*nodes)
    energy = pi@((beta*B*(1-test*test))**2 * (1-nodes*nodes))/beta
    rayleigh = energy/(pi@(test*test) - (pi@test)**2)
    return np.array([lam, q, (1-eig[-2])/(2*q), large.sum(), n*rayleigh])


def radial_checks():
    z = np.linspace(0., 1.-1.e-4, 1025)
    y, g = envelope(z)
    close(y[0], B)
    close(g[0], f0(B)+1/R)
    assert y.min() >= B-1e-12
    assert np.max((1-y)/(1-z)) < .95
    close((slope(y)+z)*np.sqrt(1-y*y), y*np.sqrt(1-z*z), 1e-9)
    assert np.max((f0(z)-g+1)/(1-z)) < -.001

    rows = []
    for beta in (12., 30., 55., 80., 100.):
        coarse = sphere_radial(beta, 144)
        fine = sphere_radial(beta, 288)
        # The sign cut has a quadrature step. Only the continuous
        # first eigenvalue is checked with high precision across refinements.
        close(coarse[0], fine[0], 4e-8)
        assert abs(coarse[1]/fine[1]-1) < .06
        assert abs(coarse[2]-fine[2]) < .06
        rows.append([beta, *fine])
    assert rows[-1][2] < rows[0][2]/1000
    return np.asarray(rows)


def saddles():
    """NG35,42,49. Scaled neighbourhoods and limiting half-plane integral."""
    a = 1/R - ALPHA
    c = R**3 - ALPHA + 3*KAPPA*B**2
    det = a*c-1
    assert det > 0
    nodes, weights = np.polynomial.legendre.leggauss(180)
    x, y = 5*(nodes+1), 10*nodes
    qx, qy = 5*weights, 10*weights
    u0 = x[:, None]*math.sqrt(c/det)
    v0 = -u0/c+y[None, :]/math.sqrt(c)
    close(a*u0**2+2*u0*v0+c*v0**2, x[:, None]**2+y[None, :]**2,
          2.e-8)

    def scaled(u, v, beta):
        p = u+v
        w = u*v
        h = p-B
        d = np.sqrt((1-u*u)*(1-v*v))
        # Rationalised expression avoids beta times a cancellation error.
        diff = (.5*(R-1)*h*h-KAPPA*(h*(p+B))**2/4
                + KAPPA*h*(p+B)*w-.5*KAPPA*w*w
                -R**2*(h-B*w)**2/(R*(1+w-B*p)+d))
        close(diff, f0(u)+f0(v)-w+d-(f0(B)+1/R), 1e-13)
        assert np.max(diff+(h*h+w*w)/500) < 1e-13
        return (np.exp(beta*diff)*(1+np.exp(-2*beta*B*u))
                *(1+np.exp(-2*beta*B*v))*(-np.expm1(-2*beta*d)))

    rows = []
    for beta in [1e9, 1e11, 1e13]:
        u = u0/math.sqrt(beta)
        v = B+v0/math.sqrt(beta)
        assert np.min(v-u)>0
        # One order of the signs, both saddles. The two halves cancel 1/2.
        cross = (qx @ scaled(u, v, beta) @ qy)/math.sqrt(det)
        # At height zero the two possible neighbour signs have equal mass.
        zero = qy@scaled(0., B+y/math.sqrt(beta*c), beta)/math.sqrt(c)
        r1 = cross*math.sqrt(det)/np.pi
        r2 = zero/(2*math.sqrt(2*np.pi/c))
        ratio = zero/(2*cross)
        rows.append([beta, r1, r2, ratio])
    close(rows[-1][1:3], [1., 1.], .005)
    close(rows[-1][3], math.sqrt(2*det/(math.pi*c)), .0002)
    assert abs(rows[-1][1]-1)<abs(rows[0][1]-1)
    return np.asarray(rows)


def critical_profile():
    """NG53–57. Two branch integrals, scaled resistance and thermal time."""
    m = math.exp(-2.)
    d22 = R**3-ALPHA+3*KAPPA*B**2
    det = (1/R-ALPHA)*d22-1
    assert det > 1/2500
    x = np.linspace(-34., 34., 137)
    nodes, weights = np.polynomial.legendre.leggauss(160)
    rows = []
    for beta in (1.e5, 1.e7, 1.e9):
        z = x[:, None]/beta
        u = 12*nodes/math.sqrt(beta)
        v = B+u
        assert np.min(v) > 0
        c, d = np.sqrt(1-z*z), np.sqrt(1-v*v)
        # Subtract the tangent exactly. Both signs of the neighbour are kept.
        diff = u*u*(ALPHA/2-KAPPA*(6*B*B+4*B*u+u*u)/4
                    -R**2/(R*(1-B*v)+d))
        close(diff, f0(v)+d-f0(B)-1/R, 1e-13)
        base = np.exp(beta*(diff-d*z*z/(1+c)))*(1+np.exp(-2*beta*B*v))
        base *= -np.expm1(-2*beta*c*d)
        pos = (base*np.exp(beta*z*v))@weights
        neg = (base*np.exp(-beta*z*v))@weights
        odd = (pos-neg)/(pos+neg)
        local = np.exp(beta*(ALPHA*z[:, 0]**2/2-KAPPA*z[:, 0]**4/4))
        stationary = local*np.cosh(B*x)*(pos+neg)/(pos+neg)[len(x)//2]
        ring = stationary*(1+m*odd**2)
        target = np.cosh(B*x)**2+m*np.sinh(B*x)**2
        rows.append([beta, np.max(np.abs(odd-np.tanh(B*x))),
                     np.max(np.abs(ring/target-1))])
        assert np.max(np.abs(stationary/target-1)) > .08
    rows = np.asarray(rows)
    assert np.all(rows[-1, 1:] < 1.e-6)
    assert np.all(rows[-1, 1:] < rows[0, 1:]/1000)

    integral = math.atan(math.sqrt(m))/(B*math.sqrt(m))
    t = 130*(1+nodes)
    direct = (130*weights)@(1/(np.cosh(B*t)**2+m*np.sinh(B*t)**2))
    close(integral, direct, 1e-11)
    # Independent variational check. A discrete unit potential drop has
    # constant current for the resistance minimiser and higher energy for a
    # different smooth trial. Work with increments to avoid loss in the tail.
    h = .01
    t = np.arange(h/2, 250., h)
    conductivity = np.cosh(B*t)**2+m*np.sinh(B*t)**2
    resistance = h/conductivity
    optimum = resistance/resistance.sum()
    alternative = np.exp(-2*B*t)
    alternative /= alternative.sum()
    close(np.sum(optimum**2/resistance), 1/integral, 1e-10)
    assert np.sum(alternative**2/resistance) > 1.05/integral
    coefficient = 2*math.sqrt(2*det/(np.pi*d22))/(integral*(1+m))
    assert .00320 < coefficient < .00322
    # The limiting two-state heat at critical time, using a matrix exponential.
    generator = coefficient*np.array([[.5, -.5], [-.5, .5]])
    values, vectors = np.linalg.eigh(generator)
    sign = np.array([-1., 1.])
    for time in (0., 2., 50., 1000.):
        kernel = (vectors*np.exp(-time*values))@vectors.T
        measured = .5*np.sum(kernel*np.subtract.outer(sign, sign)**2)*m/(1+m)
        close(measured, 2*m/(1+m)*(-math.expm1(-time*coefficient)))
    return rows, integral, coefficient


def oscillators():
    count = 0
    for n, w in product((6, 8, 13, 26, 54, 91),
                         (.01, .07, .5, 1., math.sqrt(2), 2.8)):
        shift = np.roll(np.eye(n), 1, axis=1)
        j = (2+w*w)*np.eye(n)-shift-shift.T
        v = np.linalg.inv(j)
        e = shift[0]+shift[:, 0]
        force = e[1:]@np.linalg.solve(j[1:, 1:], e[1:])
        nu = 2*math.asinh(w/2)
        root = 2*math.sinh(nu)*math.tanh(n*nu/2)
        close(v[0, 0], 1/root)
        close(force, 2+w*w-root)
        close(force, e@v@e-(v[0]@e)**2/v[0, 0])
        assert -.000001 <= force <= 2.000001
        count += 1
    return count


def clock_powers(rng):
    """NG59–71. Signed spectral clipping and actual shared exponential winners."""
    cases = removed = signed = 0
    for size in (12, 17, 22):
        for _ in range(4):
            pi = np.full(size, .80/(size-1))
            pi[0] = .20
            f = np.eye(size)+rng.uniform(.001, .025, (size, size))
            f /= np.linalg.norm(f, axis=1)[:, None]
            c = f.T@(pi[:, None]*f)
            p, basis = np.linalg.eigh(c)
            close(p.sum(), 1.)
            theta, w, d = .5, .065, .15
            entropy = -np.log(np.sum(p**(1+theta)))/theta
            k = entropy-2*w/theta
            mask = p <= np.exp(-k)
            assert 0 < mask.sum() < size
            assert p[~mask].sum() <= np.exp(-2*w)
            for n in (1, size//2, size):
                assert p[-n:].sum() <= (n*np.exp(-entropy))**(theta/(1+theta))+1e-12
            clipped = f@basis[:, mask]
            good = np.sum((f@basis[:, ~mask])**2, axis=1) <= np.exp(-w)
            assert 0 < good.sum() < size
            removed += int((~good).sum())
            gram = f@f.T
            proj = clipped@clipped.T
            signed += int(np.sum(proj < -1e-8))
            joint = rng.uniform(.01, 1., (4, size))
            joint *= (pi/joint.sum(axis=0))[None, :]
            a = joint.sum(axis=1)
            given = joint/a[:, None]
            mass = np.minimum(given, np.exp(w)*pi[None, :])*good[None, :]
            # A signed projection is never used as a rate.
            rates = f**2*rng.uniform(.15, 2., (size, size))
            rates /= rates.sum(axis=1)[:, None]
            kept = rates <= np.exp(d)*f**2
            hit = np.zeros((size, size))
            for i in range(size):
                ratios = rates/rates[:, i, None]
                both = 1/np.sum(np.maximum(ratios[:, None, :], ratios[None, :, :]), axis=2)
                hit += both*np.outer(kept[:, i], kept[:, i])
            assert np.max(hit-np.exp(d)*gram) <= 1e-12
            for weights in mass:
                cut = clipped.T@(weights[:, None]*clipped)
                assert np.linalg.eigvalsh(cut)[-1] <= np.exp(w-k)+1e-12
                close(np.trace(cut@cut), weights@(proj**2)@weights)
                for power in (2, 3, 5, 8):
                    bound = 2**(power-1)*(proj**2+np.exp(-power*w))
                    assert np.max((gram**power-bound)[np.ix_(good, good)]) <= 1e-12
                    x = weights@(hit**power)@weights
                    actual = weights@(gram**power)@weights
                    assert x <= np.exp(power*d)*actual+1e-12
                    assert actual <= 2**(power-1)*(np.exp(w-k)+np.exp(-power*w))+1e-12
                    cases += 1

    assert signed > 0
    # All maps from 2^3 ordered tuples to two labels, with a lost mass.
    probs = [Q(i+1, 50) for i in range(8)]
    total = sum(probs)
    variance = Q(0)
    for code in product(range(2), repeat=8):
        s = sum(v*i for v, i in zip(probs, code))
        variance += 2*(s-total/2)**2
    assert variance/256 == sum(x*x for x in probs)/2

    # One shared rate and one private rate for each of a million symbols.
    # For distinct inputs the shared clock must beat both private clocks.
    n = 10**6
    rho = Q(1, 100)
    same = rho/(2-rho)
    pair2 = Q(1, n) + Q(n-1, n)*same**2
    pair4 = Q(1, n) + Q(n-1, n)*same**4
    assert pair2*n > 26 and 1 < pair4*n < Q(1001, 1000)
    top, low = rho+(1-rho)/n, (1-rho)/n
    assert top + (n-1)*low == 1
    assert top**2+(n-1)*low**2 == Q(1, n)+Q(n-1, n)*rho**2

    energy = .4
    shape = lambda s: math.log1p(math.exp(-energy*s))
    h2 = 2*shape(4)-shape(8)
    h15 = 3*shape(4)-2*shape(6)
    shannon = shape(4)+4*energy/(math.exp(4*energy)+1)
    assert shannon > h15 > h2 > 0.
    for t in (4, 8, 16, 40):
        weights = np.exp(-4*energy*np.arange(t+1)-t*shape(4))
        counts = np.array([math.comb(t, j) for j in range(t+1)])
        close(counts@weights, 1.)
        close(-np.log(counts@(weights**2)), h2*t)
        close(-2*np.log(counts@(weights**1.5)), h15*t)
        close(-counts@(weights*np.log(weights)), shannon*t)
    # Two branches equal at four. Right slope and mean slope differ.
    slopes = np.array([.01, -.01])
    branches = lambda s: shape(s)+(s-4)*slopes
    right = (branches(4+1e-6).max()-branches(4).max())/1e-6
    close(shape(4)-4*right, shannon-4*slopes.max(), 1e-7)
    return cases, removed, signed, h2, h15, shannon


def main():
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    metadata()
    print("Rational ring paths:", exact_ring())
    print("Two-arm columns, omitted-arm errors above 1e-5:", ring_columns())
    print("Resolvent lifts, diagonal-only failures:",
          resolvents(np.random.default_rng(20312021)))
    print("Torus quadrature entries, positive/negative off-diagonals:", two_slits())
    print("Rational quartic tests:", quartic_exact())
    print("S3 radial beta, lambda, q, gap/(2q), K_N, N*trial Rayleigh:")
    print(radial_checks())
    print("Reference saddles beta, cross/limit, height/limit, scaled ratio:")
    print(saddles())
    profile, resistance, coefficient = critical_profile()
    print("Two branch profile beta, absolute odd error, relative ring error:")
    print(profile)
    print("Limiting resistance and scaled gap:", resistance, coefficient)
    print("Oscillator matrices:", oscillators())
    print("Clock powers, removed rows, signed entries, H2, H1.5, H1:",
          clock_powers(np.random.default_rng(2037119)))
    if "--lean" in sys.argv:
        print("Audited Lean statements:", lean())
    print("NG203 verified finite checks.")


if __name__ == "__main__":
    main()

