"""FI129. Single-thread algebra and quadrature checks, no project imports."""
import os
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[_name] = "1"

from math import exp, log, pi
import numpy as np
from scipy.special import (ive, roots_chebyu, roots_legendre, roots_hermitenorm,
                           roots_genlaguerre, eval_chebyu)
from scipy.linalg import expm

np.seterr(invalid="raise", divide="raise", over="raise")
checks = 0


def require(pred, name):
    global checks
    checks += 1
    if not pred:
        raise AssertionError(name)


def close(actual, expected, tol, name):
    error = float(np.max(np.abs(np.asarray(actual) - np.asarray(expected))))
    scale = max(1., float(np.max(np.abs(expected))))
    require(error <= tol * scale, (name, error, scale, tol))
    return error


def legendre(n, a=0., b=1.):
    z, w = roots_legendre(n)
    return (a + b + (b-a)*z)/2, (b-a)*w/2


def haar(n):
    x, w = roots_chebyu(n)
    return x, 2*w/pi


def character_degree(n, x):
    return eval_chebyu(np.arange(n)[None, :], x[:, None])


def langevin(t):
    safe = np.maximum(t, 1.e-3)
    return np.where(t < 1.e-3, t*(1/3-t*t/45+2*t**4/945),
                    1/np.tanh(safe)-1/safe)


def transfer(beta, nx=64):
    """One SU(2) radial electric link, conjugation projection, V(x)=1-Re x.
    This tests the operator identities, not the four-dimensional heat table.
    """
    x, weights = haar(nx)
    a = np.sqrt(1-x*x)
    u = np.outer(a, a)
    v = 1-x
    t = beta*u
    matrix = ((beta/(2*pi))**2 * np.exp(beta*(np.outer(x, x)-1)) *
              (np.sinh(t)/t) * np.outer(np.sqrt(weights)*np.exp(-beta*v/2),
                                         np.sqrt(weights)*np.exp(-beta*v/2)))
    derivative = matrix*(2/beta + np.outer(x, x)-1 + u*langevin(t)
                         - (v[:, None]+v[None, :])/2)
    roots, vec = np.linalg.eigh(matrix)
    roots, vec = roots[::-1], vec[:, ::-1]
    vec *= np.sign(vec[-1])
    roots = np.maximum(roots, 0.)
    norm = roots[0]
    roots = roots/norm
    d = vec.T @ derivative @ vec/norm
    d -= np.diag(roots*d[0, 0])
    return x, weights, roots, vec, d, matrix/norm, norm


class SU2:
    def __init__(self, beta=2.75, nx=64, nc=24):
        self.beta = beta
        self.nc = nc
        x, weights, roots, vec, d, T, norm = transfer(beta, nx)
        self.x, self.weights, self.T, self.norm = x, weights, T, norm
        self.d, self.roots, self.vec = d, roots, vec
        M = np.exp(-beta*(1-x)/2)
        self.expand = character_degree(nc, x).T * (np.sqrt(weights)*M)[None, :]
        close(character_degree(nc, x).T @ (weights[:, None]*character_degree(nc, x)),
              np.eye(nc), 1.e-13, "Haar radial characters")
        close(np.sum(roots), np.trace(T), 1.e-12, "Gauss trace")
        close(vec @ np.diag(roots) @ vec.T, T, 1.e-12, "positive spectrum")
        require(np.min(vec[:, 0]) > 0, "strictly positive root")

    def thermal(self, k):
        w = self.roots**k
        return np.sqrt((self.vec**2) @ (w/w.sum()))

    def heat(self, s, radius, c, coeff):
        """Ambient heat-convolved class functions. Orthogonal (r,theta) frame.
        Returns functions, gradients and Laplacians at a tensor product grid.
        """
        b = self.beta/s
        n = self.nc
        j = np.arange(n)[None, :]
        radius = radius[:, None]
        z = radius*b
        a = 2*ive(np.arange(1, n+2)[None, :], z)/z
        h = a[:, :n]
        h1 = a[:, 1:] + j*h/z
        factor = (b/(2*pi))**2 * np.exp(-b*(radius-1)**2/2)
        G = factor*h
        Gr = factor*b*(h1-radius*h)
        Lap = factor*(b*b*((1+radius**2)*h-2*radius*h1)-4*b*h)
        cos = c[:, None]
        sin = np.sqrt(1-cos*cos)
        C = character_degree(n, c)
        Ct = ((j+1)*np.cos((j+1)*np.arccos(cos))-cos*C)/sin
        def expand(radial, angular):
            return ((radial[:, None, :]*angular[None, :, :]).reshape(-1, n)
                    @ coeff)
        return (expand(G, C), np.stack((expand(Gr, C), expand(G/radius, Ct)), axis=2),
                expand(Lap, C))

    def grid(self, s, nr=52, nt=36):
        sd = np.sqrt(s*(1-s)/self.beta)
        t, wr = legendre(nr, max(-10., -1/sd), 10.)
        r = 1+sd*t
        c, wc = haar(nt)
        self.r, self.c = r, c
        self.weight = np.outer(2*pi**2*r**3*sd*wr, wc).ravel()/self.norm
        return r, c, self.weight

    @staticmethod
    def ratio(data, ref):
        value, der, lap = data
        H = value[:, ref]
        score = der[:, ref]/H[:, None]
        dlog = lap[:, ref]/H-np.sum(score**2, axis=1)
        ratio = value/H[:, None]
        dr = der/H[:, None, None]-ratio[:, :, None]*score[:, None, :]
        return H, score, dlog, ratio, dr

    def local(self, s, coeff, ref, nlow, thermals=()):
        beta = self.beta
        r, c, weight = self.grid(s)
        X = self.heat(s, r, c, coeff)
        Y = self.heat(1-s, r, c, coeff)
        H, a, dh, u, du = self.ratio(X, ref)
        W, b, dw, l, dl = self.ratio(Y, ref)
        p = weight*H*W
        require(np.min(H) > 0 and np.min(W) > 0, "positive reference")
        score = a+b
        v = s*(1-s)/beta
        J = -0.5*(dh+dw)-0.25*np.sum(score**2, axis=1)
        def gram(left, right, q):
            return left[:, :nlow].T @ (q[:, None]*right[:, :nlow])
        def grad(left, right, q):
            return sum(gram(left[:, :, k], right[:, :, k], q) for k in range(2))
        angular = grad(du, dl, p)
        dform = grad(du, du, p)
        G = gram(u, l, p)
        close(G, np.diag(self.roots[:nlow]), 2.e-10, "FI3 heat composition")
        A = gram(u, l, p*(J-1/(4*v)))/beta**2
        d = gram(u, l, p*0.5*np.log(W/H))
        kinetic = grad(X[1], Y[1], weight)
        out = dict(angular=angular, dform=dform, A=A, kinetic=kinetic, d=d,
                   J=gram(u, l, p*J), C=gram(u, u, p))
        if not thermals:
            return out
        # Ordinary bridge densities and relative scores via the other arc.
        ratio = {}
        for n in thermals:
            rv = self.roots[:u.shape[1]]**(n-1)/np.sum(self.roots**n)
            q = (u*l) @ rv
            dq = np.stack([(du[:, :, k]*l+u*dl[:, :, k]) @ rv
                           for k in range(2)], axis=1)
            close(np.sum(p*q), 1., 2.e-10, "ordinary bridge normalization")
            require(q.min() > 0, "positive ordinary bridge")
            ratio[n] = q, dq
        qbar = sum(a[0] for a in ratio.values())/len(thermals)
        dqbar = sum(a[1] for a in ratio.values())/len(thermals)
        to_mix = []
        to_vac = []
        for n in thermals:
            q, dq = ratio[n]
            relative = dq/q[:, None]
            rel = np.sum((p*q)[:, None]*relative**2)
            delta_I = np.sum((p*(q-1))[:, None]*score**2 +
                             2*p[:, None]*score*dq)+rel
            close(4*np.sum((q-1)*p*J), delta_I-rel, 2.e-8, "FI23 Fisher tangent")
            to_mix.append(np.sum((p*q)[:, None]*(relative-dqbar/qbar[:, None])**2))
            to_vac.append(rel)
            out[n] = np.array([delta_I, rel, to_mix[-1]])
        mix = np.sum((p/qbar)[:, None]*dqbar**2)
        close(np.mean(to_mix), np.mean(to_vac)-mix, 5.e-11, "FI25 variance")
        return out

    def stein(self, s):
        """Direct Gaussian noise on a fixed pair X=Y=(1,0,0,0).
        Hermite (parallel) and Gamma(3/2) (three transverse coordinates).
        """
        beta = self.beta
        v = s*(1-s)/beta
        z, wz = roots_hermitenorm(38)
        u, wu = roots_genlaguerre(34, .5)
        weight = np.outer(wz, wu)
        weight = (weight/weight.sum()).ravel()
        # Coordinates of the noisy point, parallel and perpendicular to X.
        a = (1+np.sqrt(v)*np.repeat(z, len(u)))[:, None]
        b = np.tile(np.sqrt(2*v*u), len(z))[:, None]
        rho = np.sqrt(a*a+b*b)
        c = a/rho
        h = b/rho
        # M psi is a polynomial expansion on the radial axis.
        coeff = self.expand @ self.vec[:, 0]
        def derivatives(t):
            t = t/beta
            # For S^3 Haar the extra polar coordinate of S^2 is uniform.
            if t >= 0.025:
                x = self.x[None, :]
                y = np.sqrt(1-x*x)
                j = b*y/t
                ks = (np.exp((a*x+b*y-rho)/t)*(-np.expm1(-2*j))/(2*j))
                h0 = np.sqrt(self.weights)*np.exp(-beta*(1-self.x)/2)*self.vec[:,0]
                prob = ks*h0[None, :]
                prob /= prob.sum(axis=1, keepdims=True)
                parallel = (prob*x).sum(axis=1, keepdims=True)
                transverse = (prob*y*langevin(j)).sum(axis=1, keepdims=True)
            else:
                # At the tiny end, evaluate the same analytic heat formula
                # using scaled Bessel functions, retaining the angular drift.
                x = rho/t
                n = self.nc
                j = np.arange(n)[None, :]
                r = 2*ive(np.arange(1,n+2)[None,:], x)/x
                r0 = r[:,:n]
                r1 = r[:,1:]+j*r0/x
                chi = character_degree(n, c.ravel())
                dchi = ((j+1)*np.cos((j+1)*np.arccos(c))-c*chi)/h
                norm = ((chi*r0) @ coeff)[:,None]
                radial = ((chi*r1) @ coeff)[:,None]/norm
                tangent = t*((dchi*r0) @ coeff)[:,None]/(rho*norm)
                parallel = c*radial-h*tangent
                transverse = h*radial+c*tangent
            q = ((parallel-a)/t, (transverse-b)/t)
            lap = ((1+rho**2-2*(a*parallel+b*transverse))/t**2 - 4/t
                   - q[0]**2 - q[1]**2)
            return q, lap
        (p0, p1), dp = derivatives(s)
        (q0, q1), dq = derivatives(1-s)
        score0, score1 = p0+q0, p1+q1
        loss = ((a+v*score0-1)**2 + (b+v*score1)**2).ravel()
        fisher = (-2*(dp+dq)-score0**2-score1**2).ravel()
        risk = np.dot(weight, loss)
        close(v*v*np.dot(weight, fisher), 4*v-risk, 4.e-9, "FI13 fixed-pair Stein")
        return risk, v


def test_operator():
    model = SU2()
    b = model.beta
    nlow = 5
    vlow = model.vec[:, :nlow]
    R = np.diag(model.roots[:nlow])
    d = model.d[:nlow,:nlow]
    thermal_orders = [4, 8, 12]
    coeff = model.expand @ model.vec[:, :10]
    snodes, sweights = legendre(42)
    data = [model.local(s, coeff, 0, nlow, thermal_orders) for s in snodes]
    def integrate(tables, key):
        return sum(w*t[key] for t, w in zip(tables, sweights))

    # Local signs and derivative order by a centered finite difference.
    s0, step = .36, .0003
    samples = [model.local(s0+j*step, coeff, 0, nlow)
               for j in (-2,-1,0,1,2)]
    def diff(key):
        return sum(c*t[key] for t,c in zip(samples, (1,-8,0,8,-1)))/(12*step)
    mid = samples[2]
    close(-b*diff("C"), mid["dform"], 1.e-8, "FI5 local derivative")
    close(mid["kinetic"], mid["angular"]+2*mid["J"]-2*b*diff("d"),
          1.e-8, "FI10 product and boundary")
    V = vlow.T @ ((1-model.x[:,None])*vlow)
    raw = mid["kinetic"]/(2*b*b)-(R@V+V@R)/2
    close(raw-raw[0,0]*R, d, 3.e-9, "FI9 electric sign and magnetic weight")
    # Endpoint resolution, including the off-diagonal matrix elements.
    for eps in (1.e-3, 1.e-5):
        end = model.local(eps, coeff, 0, nlow)["d"]
        target = b*((V@R+R@V)/2-V[0,0]*R)
        close(end+end.T-2*end[0,0]*R, target, 8*eps, "FI11 matrix endpoint")
    residues = []
    for s in (.5, .18, .047, .003, .0003, .00003):
        risk, noise = model.stein(s)
        require(risk >= 0, "conditional variance")
        residues.append(abs(risk-3*noise)/(s*np.sqrt(noise)+s*s))
    require(max(residues)<5, ("FI14 endpoint",residues))
    G = integrate(data, "dform")
    F = integrate(data, "angular")/(2*b*b)
    A = integrate(data,"A")
    close(G, b*(np.eye(nlow)-R@R), 3.e-8, "FI5 integrated")
    close(F, F.T, 2.e-10, "FI12 reflection")
    close(A, A.T, 2.e-10, "FI7 reflection")
    close(F[0], 0, 2.e-10, "FI12 Perron")
    err = close(A-A[0,0]*R+F, d, 3.e-8, "FI8 ground matrix")
    for sign in (-1,1):
        require(np.linalg.eigvalsh(G/(2*b*b)+sign*F)[0] >= -1.e-11,
                "FI8 two-sided order")
    # A different reference obtained from a single ordinary time slice.
    k = 4
    g = model.thermal(k)
    r = (model.T@g)/g
    require(np.min(r)>0, "ordinary reference ratio")
    coeff2 = model.expand @ np.column_stack((vlow,g))
    second = [model.local(s, coeff2, -1, nlow) for s in snodes]
    A2 = integrate(second,"A")
    F2 = integrate(second,"angular")/(2*b*b)
    Log = vlow.T @ (np.log(r[:,None])*vlow)
    L2 = (R@Log+Log@R)/(2*b)
    Dg = np.diag(r)-model.T@np.diag(1/r)@model.T
    close(integrate(second,"dform"), b*(vlow.T@Dg@vlow), 3.e-8, "FI5 thermal")
    Q = A2+L2+F2
    err2 = close(Q-Q[0,0]*R, d, 3.e-8, "FI8 ordinary reference")
    # The exact endpoint terms are included before testing the trace norm.
    p = model.roots**k
    positive = model.roots>0
    Ek = np.sum(-p[positive]*np.log(model.roots[positive]))
    close(g@g, 1., 1.e-13, "single-slice norm")
    require(np.trace(np.linalg.matrix_power(model.T,k)@Dg)<=2*Ek+1.e-12,
            "FI17 thermal angular trace")
    require(p.sum()*np.dot(g*g,np.abs(np.log(r)))<=2*Ek+1.e-12,
            "FI17 log correction")
    half = np.linalg.matrix_power(R,k//2)
    compressed = half @ (d-A2+Q[0,0]*R) @ half
    require(np.linalg.norm(compressed, ord="nuc") <=3*Ek/b+1.e-11,
            "FI16 nuclear norm")
    ell = 32
    coeffs = [-.5, 1.5, 1.25,-1.25]
    weights = [0., .4, 1.4, .25, 1.]
    def filtered(Z):
        r = np.diag(R)
        K = np.sum(r**ell)
        Z = Z-R*(np.sum(r**(ell-1)*np.diag(Z))/K)
        B = sum(c*r[:,None]**(ell/4-.5+j)*Z*r[None,:]**(ell/4-.5-j)
                for j,c in zip((-4,-2,3,4),coeffs))
        return (np.sqrt(weights)[:,None]*B)/np.sqrt(K)
    require(np.linalg.norm(filtered(d)-filtered(A2)) <=
            10*sum(abs(c) for c in coeffs)*Ek/b, "FI19 filter")
    print("SU(2) radial FI8 max errors",f"{err:.2e}",f"{err2:.2e}",
          "endpoint ratio",f"{max(residues):.4g}")

    # KL increment from two open endpoints of the projected chain.
    P = model.T*model.vec[:,0][None,:]/model.vec[:,0][:,None]
    stat = model.vec[:,0]**2
    close(stat@P,stat,1.e-13,"Doob")
    for n in thermal_orders:
        K = np.sum(model.roots**n)
        def KL(j):
            ratio = np.linalg.matrix_power(P,n-j).T/stat[:,None]/K
            path = stat[:,None]*np.linalg.matrix_power(P,j)
            close(np.sum(path*ratio),1.,2.e-13,"normalized arc")
            return np.sum(path*ratio*np.log(ratio))
        delta = KL(1)-KL(0)
        for j in range(1,n):
            require(KL(j)-KL(0) >= j*delta-1.e-11, "FI20 superadditivity")
            require(KL(j)-KL(0) <= log(np.sum(model.roots**(n-j))/K)+1.e-11,
                    "FI20 arc upper")
        diffI, rel, cost = integrate(data,n)
        require(0 <= rel <= 8*b*delta+1.e-10, "FI21")
        require(0 <= cost <= sum(integrate(data,i)[1] for i in thermal_orders),
                "FI26")
        exact = np.sum(model.roots**(n-1)*np.diag(model.d))
        kinetic = np.sum(np.diag(R)**(n-1)*np.diag(F))
        close(exact, K*(diffI-rel)/(4*b*b)+kinetic, 1.5e-8, "FI24 with residue")
        require(abs(exact-K*diffI/(4*b*b)) <= 2*K*delta/b+
                (np.sum(model.roots**(n-1))-np.sum(model.roots**(n+1)))/(2*b),
                "FI24 bound")
        print(f"r={n:2d}   Fisher shift {diffI:+.7g}   relative {rel:.7g}   "
              f"8 beta d {8*b*delta:.7g}")


def test_signs_and_volume():
    # X and J increments, with the exact finite-step sign of decreasing beta.
    ell = 2
    powers = np.array([1,2,3,7])
    def thermal(beta):
        _,_,z,_,d,_,_ = transfer(beta, 36)
        n = ell*powers
        K = np.sum(z[None,:]**n[:,None],axis=1)
        slope = (z[None,:]**(n[:,None]-1)) @ np.diag(d) / K
        a = np.log(K)
        return np.array([2*a[0]-a[1],a[0]+a[2]-2*a[1],a[0]-a[3]/7]), slope
    low, high = 1.3, 4.5
    b,w = legendre(28, low, high)
    derivative = sum(weight*thermal(t)[1] for t,weight in zip(b,w))
    I = ell*(derivative[0]-derivative)
    close(thermal(low)[0]-thermal(high)[0],[-2*I[1], 3*I[2]-4*I[1], -I[3]],
          2.e-12, "FI28 sign and volume")
    # Joint spectral ordering from a noncommuting positive propagation.
    A = np.array([[2.,.73,-.34],[.73,1.5,.2],[-.34,.2,1.]])
    B = np.array([[1.,-.48,.12],[-.48,.8,.08],[.12,.08,3.]])
    require(np.linalg.norm(A@B-B@A)>.2, "noncommuting generators")
    K = expm(-A/4)@expm(-B/2)@expm(-A/4)
    true = -np.log(np.linalg.eigvalsh(K)[::-1])
    lower = (np.linalg.eigvalsh(A)+np.linalg.eigvalsh(B))/2
    require(np.min(np.cumsum(true-lower))>=-1.e-12, "FI32 prefix sums")
    close(sum(true),sum(lower),1.e-13,"FI32 determinant")
    for t in (.125,1.,18.):
        require(sum(np.exp(-t*true)) <= sum(np.exp(-t*lower))+1.e-13,
                "FI33 heat comparison")


def test_group_bridge():
    # A compact radial S^3 heat convolution with a strictly positive residual.
    # This checks the group-cut algebra. The small constant thinning models
    # the error term, not the exact discarded-time law of the Wilson kernel.
    from scipy.linalg import eigh
    x, w = haar(74)
    nc = len(x)
    j = np.arange(nc)
    mu = j*(j+2)
    U = character_degree(nc, x)
    cos = x[:,None]
    dU = ((j+1)*np.cos((j+1)*np.arccos(cos))-cos*U)/np.sqrt(1-cos**2)
    tau, h0 = .029, .014
    epsilon = 1.e-8
    M = np.exp(-.011*(1-x))
    right = U.T*(M*np.sqrt(w))[None,:]
    base = right.T @ (np.exp(-tau*mu)[:,None]*right)
    rho,F = np.linalg.eigh(base)
    rho = np.maximum(rho[::-1],0.)
    F = F[:,::-1]
    lam = rho[0]
    rho /= lam
    T = base/lam
    k = 25
    r = k+1
    Kk = (rho**k).sum()
    Kr = (rho**r).sum()
    hsum = (rho**(2*k)).sum()
    Ek = -np.sum((rho**k)*np.log(np.maximum(1.e-300,rho)))
    Tk = (F*rho**k)@F.T
    g = np.sqrt(np.diag(Tk)/Kk)
    ratio = T@g/g
    D = np.diag(ratio)-T@np.diag(1/ratio)@T
    ak = Kk/Kr
    delta = np.trace(Tk@D)/(2*Kr)
    alpha = ak*(g@T@g)-1
    require(-1.e-12<=delta<=alpha+1.e-12 and alpha<=ak-1+1.e-12, "FI48")
    require(ak-1<=Ek/Kr+1.e-12 and Kk**2/hsum>=Kk, "FI47 ratios")
    b = -k*log(rho[1])+1.e-4
    require(-k*log(rho[2])>b, "window multiplicity")
    gamma = exp(-2*b/k)-2*ak*exp(b)*Ek-4*epsilon*ak*exp(b)*Kk
    require(gamma>.15,("positive Gram target", gamma, b, Ek))
    nlow = 2
    V = F[:,:nlow]
    gsharp = g+1.e-12*(T@g)/(g@T@g)
    def slices(s):
        gh = np.exp(-s*h0*mu)
        gw = (1-epsilon)*np.exp(-(tau-s*h0)*mu)
        left, dleft, right_end = U@(gh[:,None]*right), dU@(gh[:,None]*right), U@(gw[:,None]*right)
        H, W, dH = left@g, right_end@g, dleft@g
        nu = w*H*W/lam
        u = (left@V)/H[:,None]
        du = (dleft@V-u*dH[:,None])/H[:,None]
        p = w*np.sum((left@Tk)*right_end,axis=1)/((1-epsilon)*lam*Kr)
        require(np.min(p)>0 and np.min(nu)>0, "positive group slice")
        close(np.sum(p),1.,1.e-12,"FI59")
        require(np.max(p-ak*nu/(1-epsilon))<=2.e-13, "group domination")
        def gram(u,q):
            return u.T@(q[:,None]*u)
        C = gram(u,nu)
        D = gram(du,nu)
        gmin = np.linalg.eigvalsh(gram(u,p))[0]
        require(gmin >= gamma, "FI60 ordinary Gram lower")
        # Finite trial pencil in the actual ordinary cut density.
        n = 13
        Hs = left@gsharp
        dHs = dleft@gsharp
        poly = U[:,:n]/Hs[:,None]
        dpoly = (dU[:,:n]-poly*dHs[:,None])/Hs[:,None]
        eig = eigh(gram(dpoly,p),gram(poly,p),eigvals_only=True)[:nlow]
        coeff = gh[:,None]*(right@V)
        close(poly@coeff[:n],u,1.e-9,"FI80 truncated numerator")
        close(dpoly@coeff[:n],du,2.e-8,"FI80 derivative")
        return C,D,eig,gram(du,p)
    s,weights = legendre(20)
    data = [slices(t) for t in s]
    Dint = sum(a[1]*q for a,q in zip(data,weights))
    eig = sum(a[2]*q for a,q in zip(data,weights))
    ordinary = sum(a[3]*q for a,q in zip(data,weights))
    C0,C1 = slices(0.)[0],slices(1.)[0]
    close(C0-C1,2*h0*Dint,1.e-11,"FI61 integrated group derivative")
    close(C0,(1-epsilon)*V.T@(ratio[:,None]*V),1.e-12,"FI61 start")
    bound = (1-epsilon)*V.T@T@np.diag(1/ratio)@T@V
    require(np.linalg.eigvalsh(C1-bound)[0] >= -1.e-12, "FI61 endpoint residual")
    LHS = gamma*h0*np.dot(rho[:nlow]**k,eig)
    trial = h0*np.dot(rho[:nlow]**k,np.diag(ordinary))
    RHS = Kk*(delta+epsilon*ak)/(1-epsilon)
    require(0<LHS<=trial+1.e-12 and trial<=RHS+1.e-12, "FI60, FI78 weighted Ritz")
    print(f"group-cut FI60  gamma={gamma:.5f}   trial {LHS:.7g} <= {trial:.7g} <= {RHS:.7g}")

    # Direct Poisson tail and derivative of the polynomial in FI77.
    from scipy.special import gammainc
    for beta in (1.,2.75,7.,14.,42.):
        N = int(np.ceil(4*np.e*beta))
        require(0<=gammainc(N,2*beta)<=2.**(-N), "FI77 differentiated Poisson tail")
        R0 = 12.
        eps = 8*3*exp(3*beta)*exp(-beta*(R0-1)**2/2)
        require(eps<=exp(-5*beta), "FI57 example with q=3 exp(3 beta)")


def quaternion(a,b):
    v = a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])
    return np.concatenate(([a[0]*b[0]-np.dot(a[1:],b[1:])],v))


def star(q):
    return q*np.array([1.,-1.,-1.,-1.])


def test_stabilizer():
    from scipy.linalg import eigh
    rng = np.random.default_rng(129)
    z = rng.normal(size=(4,4))
    z /= np.linalg.norm(z,axis=1)[:,None]
    basis = np.eye(4)[1:]
    def gradient(z):
        loop = quaternion(quaternion(z[0],z[1]),quaternion(star(z[2]),star(z[3])))
        return np.concatenate(([0.], -loop[1:]))
    def variation(z,a,t):
        u = np.cos(t)*np.eye(4)[0]+np.sin(t)*a
        v = quaternion(star(z[0]),quaternion(u,z[0]))
        w = z.copy()
        w[1]=quaternion(v,z[1])
        w[3]=quaternion(u,z[3])
        return w
    b = gradient(z)
    energy = 0.
    dt = 1.e-5
    for a in basis:
        comm = quaternion(a,b)-quaternion(b,a)
        d = (gradient(variation(z,a,dt))-gradient(variation(z,a,-dt)))/(2*dt)
        close(comm,d,3.e-10,"FI39 joint stabilizer derivative")
        energy += d@d
    close(energy,8*(b@b),3.e-10,"FI39 adjoint Casimir")
    close(energy/10,.8*(b@b),3.e-10,"FI63 ten neighbors")
    # Conditional scores of a two-component latent product law on two circles.
    a = np.arange(96)*2*pi/96
    u,v = a[:,None], a[None,:]
    t = .82
    x,y = np.cos(u),np.cos(v)
    p = 1+t*t*x*y
    du,dv = -t*t*np.sin(u)*y/p,-t*t*x*np.sin(v)/p
    mixed = np.zeros_like(p)
    for sign in (-1,1):
        pu,pv = 1+sign*t*x,1+sign*t*y
        su,sv = -sign*t*np.sin(u)/pu,-sign*t*np.sin(v)/pv
        mixed += pu*pv/(2*p)*(su-du)*(sv-dv)
    close(mixed,t*t*np.sin(u)*np.sin(v)/p**2,1.e-13,"FI63 cross-score covariance")
    c,z0 = .26*np.cos(u+v),.26*np.sin(u+v)
    fu,fv = -np.sin(u)+c,-.47*np.sin(v)+c
    Au,Av = x+z0-du*fu,.47*y+z0-dv*fv
    H = np.mean(p*(Au**2+Av**2+2*z0**2))
    C = np.mean(p*2*fu*fv*mixed)
    close(np.mean(p*(Au+Av)**2),H-C,1.e-12,"FI37 off-diagonal signs")
    # An actual SU(2) four-link cycle. For the class function x=Re(loop),
    # each mixed frame derivative has norm^2=2+x^2 and contraction
    # with the two x gradients equal to -x(1-x^2).
    x,w = haar(180)
    c = 1-x*x
    degree = 60
    coeff = np.eye(degree+1)[:,1:]
    U = np.polynomial.chebyshev.chebvander(x,degree)[:,1:]
    first = np.polynomial.chebyshev.chebder(coeff)
    second = np.polynomial.chebyshev.chebder(first)
    U1 = np.polynomial.chebyshev.chebvander(x,degree-1)@first
    U2 = np.polynomial.chebyshev.chebvander(x,degree-2)@second
    for coupling in (0.,3.,7.,11.):
        p = w*np.cosh(coupling*x)
        p /= p.sum()
        score = coupling*np.tanh(coupling*x)
        hessian = (coupling/np.cosh(coupling*x))**2
        def product(a,b,weight=1.):
            return a.T@((p*weight)[:,None]*b)
        A = (-c[:,None]*U2+(3*x-c*score)[:,None]*U1)
        B = 4*product(U1,U1,c)
        H = (4*product(A,A)+12*(product(U2,U2,c*c)
             -product(U2,U1,x*c)-product(U1,U2,x*c)+product(U1,U1,2+x*x)))
        C = 12*product(U1,U1,c*c*hessian-x*c*score)
        L2 = 16*product(A,A)
        close(4*product(U,A),B,1.e-11,"SU(2) cycle integration by parts")
        close(H-C,L2,1.e-11,"FI63 SU(2) cycle")
        require(eigh(H,B,eigvals_only=True)[0]>=4-1.e-8,
                "FI63 cycle gives 8/2 (degree two)")
        xi = np.maximum(0,eigh(C,H,eigvals_only=True)[::-1])
        lower = 4*(1-xi)
        lambdas = eigh(L2,B,eigvals_only=True)
        require(np.min(lambdas-lower)>=-1.e-8 and xi[0]<1, "FI64 min-max")
        if coupling == 11.:
            xi20 = eigh(C[:20,:20],H[:20,:20],eigvals_only=True)[-1]
            require(0.<xi20<.85 and .99<xi[0]<1, "possible near cancellation")
            print(f"SU(2) cycle FI63  xi_1 degree 20,60={xi20:.6f},{xi[0]:.8f}   "
                  f"4*(1-xi_1)={lower[0]:.6g} <= {lambdas[0]:.6g}")


def test_local_quantum():
    # A finite periodic curl projector on the four-torus.
    # Three fundamental cycles sharing tree edges, with no color multiplicity.
    from itertools import combinations
    pairs = list(combinations(range(4),2))
    for n in (4,5,8):
        spatial = (n,)*4
        momentum = np.indices(spatial).reshape(4,-1).T
        d = np.exp(2j*pi*momentum/n)-1
        sig = np.sum(np.abs(d)**2,axis=1)
        C0 = np.zeros((len(d),6,4),dtype=complex)
        for i,(a,b) in enumerate(pairs):
            C0[:,i,a],C0[:,i,b] = -d[:,b],d[:,a]
        def fourier(tensor):
            return np.fft.fftn(tensor,axes=(0,1,2,3)).reshape(len(d),-1,3)
        def invert(tensor):
            back = np.fft.ifftn(tensor.reshape(spatial+(-1,3)),axes=(0,1,2,3))
            close(back.imag,0.,1.e-13,"real Fourier inversion")
            return back.real
        def project(tensor):
            ff = fourier(tensor)
            z = np.swapaxes(C0.conjugate(),1,2)@ff
            z /= np.where(sig>0,sig,1.)[:,None,None]
            return invert(C0@z)
        def cov(A,B):
            return A.reshape(-1,3).T@B.reshape(-1,3)
        source = np.zeros(spatial+(4,3))
        source[0,1,0,0,2,0]=1
        source[0,1,1,0,2,1]=1
        source[0,1,0,0,3,2]=1
        D = invert(C0@fourier(source))
        L = np.zeros_like(D)
        L[0,0,0,0,pairs.index((1,2)),0]=1
        L[0,0,1,0,pairs.index((1,2)),1]=1
        L[0,0,0,0,pairs.index((1,3)),2]=1
        WD=np.zeros_like(D)
        for j,(a,b) in enumerate(pairs):
            WD[0,...,j,:] = D[0,...,j,:]*(1 if a==0 else .5)
        PL, PW = project(L),project(WD)
        close(cov(L,D),np.eye(3),1.e-13,"LD=I")
        close(project(D),D,1.e-13,"PD=D")
        close(project(PL),PL,1.e-13,"P^2=P")
        close(cov(L,PW),np.eye(3)/2,1.e-13,"FI69 reflection")
        C = cov(L,PL)
        Q = cov(D,WD)
        V = cov(WD,PW)
        Xi = Q-V
        Cinv = np.linalg.inv(C)
        close(Xi,cov(WD,WD-PW)+Q-cov(WD,WD),1.e-12,"FI69 positive parts")
        close(Xi,cov(D-WD,PW),1.e-12,"FI69 opposite halves")
        require(np.min(np.linalg.eigvalsh(Xi-.25*Cinv))>-1.e-11,"quantum uncertainty")
        spatial_p = np.abs(d[:,1:])**2
        sigma = spatial_p.sum(axis=1)
        safe = np.where(sig>0,sig,1.)
        for j,component in enumerate((1,1,2)):
            independent = np.mean((sigma-spatial_p[:,component])*(1+sigma/4)/safe)+1/n**4
            close(Xi[j,j],independent,2.e-12,"finite Fourier FI69 vs B27 incl. zero mode")
        for a0,a1 in (([0.,.5,-.7],[.2,-.31,.1]),([.7,-.1,.8],[.9,.1,.5])):
            a,b = np.asarray(a0),np.asarray(a1)
            u = b-a
            conditional = -.5*a@Cinv@a-.5*u@Cinv@a-.5*u@(Q-V+.25*Cinv)@u
            sym = -.125*(a+b)@Cinv@(a+b)-.5*u@Xi@u
            close(conditional,sym,1.e-12,"FI69 shifted half-kernel")
        if n==8:
            print(f"periodic 8^4 FI69   C11={C[0,0]:.8f}   "
                  f"Xi11={Xi[0,0]:.8f}   min uncertainty="
                  f"{np.min(np.linalg.eigvalsh(Xi-.25*Cinv)):.7g}")


def test_tail_and_controls():
    # A local unbounded weight and a finite-temperature sandwich, FI74-76.
    model = SU2()
    U = character_degree(64,model.x)*np.sqrt(model.weights)[:,None]
    mu = np.arange(64)*np.arange(2,66)
    Z = (np.eye(64)+(U*mu)@U.T/model.beta+
         np.diag(model.beta*(1-model.x)))
    j = 8
    for power in (1,2,3):
        L = np.linalg.matrix_power(Z,power)
        squared = np.sum((L@model.vec)**2,axis=0)
        full = np.dot(squared,model.roots**j)
        # Two real steps receive all the differentiations.
        legs = L@model.T
        raw = np.trace(legs@np.linalg.matrix_power(model.T,j-2)@legs.T)
        close(full,raw,5.e-10,"FI75 differentiated endpoints")
        for b in (1.,7.,17.,40.):
            tail = model.roots**j < exp(-b)
            require(np.dot(squared[tail],model.roots[tail]**j) <=
                    exp(-b/2)*np.dot(squared,model.roots**(j//2))+1.e-13,
                    "FI76 exponential tail")
    # Harmonic bridge: equal-time vacuum and ordinary thermal precision.
    s,w = legendre(56)
    for beta in (1.4,9.):
        for omega in (.001,.069,.53,1.9):
            a = np.expm1(omega)
            prec = beta*a*(1/(1+s*a)+1/(1+(1-s)*a))
            close(np.dot(w,prec),2*beta*omega,2.e-13,"FI32 oscillator equality")
            for n in (4,9,23):
                t = np.tanh(n*omega/2)
                variance = 1/(2*beta*np.sinh(omega)*t)
                corr = np.cosh((n/2-1)*omega)/np.cosh(n*omega/2)
                v = (1-2*s*(1-s)*(1-corr))*variance+s*(1-s)/beta
                close(1/v,t*prec,2.e-11,"FI24 oscillator precision")
                close(np.dot(w,1/v-prec),2*beta*omega*(t-1),2.e-11,
                      "FI24 optimizer retains a finite-time residue")
    N = 2**18
    for ratio in (1,2,8,128,2048):
        ye = 2*N*np.arcsinh(np.sin(pi/(ratio*N)))
        close(ye,2*pi/ratio,2.e-10,"Maxwell Y E")
        require(0<ye<32,"Maxwell must not pass 32")
    # Three colors have copies of this oscillator, not a new frequency.
    logK = -6*np.log1p(-np.exp(-2*pi*np.array([1.,2.,32.,16.5])))
    d = logK[0]-logK[1]
    Y = 2*logK[0]-logK[1]
    J = (logK[0]+logK[2])/2-logK[3]
    require(0<d<Y and exp(Y)*J>0,"scale invariant thermal table")
    print(f"Maxwell square   YE={2*pi:.8g}   fixed Y, x=2048Y   YE={ye:.8g}")


def test_clipped_resonance():
    # Re-evaluate the matrix risk with an ordinary circle and a thermal g.
    # The unclipped case has an independent Laplacian check via Stein.
    model = SU2()
    k,theta = 2,.5
    b = model.beta
    r = k+1
    basis = 16
    low = 4
    rho = model.roots
    Kk,Kr = sum(rho**k),sum(rho**r)
    Ek = -np.sum(rho**k*np.log(np.maximum(1.e-300,rho)))
    w = rho[:basis]**k/Kk
    g = model.thermal(k)
    alpha = Kk*(g@model.T@g)/Kr-1
    coeff = model.expand @ np.column_stack((model.vec[:,:basis],g))
    def one(s):
        radius,cos,q = model.grid(s)
        def side(s):
            data = model.heat(s,radius,cos,coeff)
            H, score, dlog, u, du = model.ratio(data,-1)
            v = data[2]/H[:,None]
            lu = v-u*v[:,[-1]]-2*np.sum(du*score[:,None,:],axis=2)
            return H,score,u[:,:basis],du[:,:basis,:],lu[:,:basis]
        H,a,u,du,lu = side(s)
        W,c,v,dv,lv = side(1-s)
        nu = q*H*W
        phi = (u*v)@w
        dp = np.stack([(du[:,:,j]*v+u*dv[:,:,j])@w for j in (0,1)],axis=1)
        lap_phi = (lu*v+u*lv+2*np.sum(du*dv,axis=2))@w
        require(np.min(phi)>0 and np.max(phi)<=1+1.e-10, "FI85 domination")
        joint = ((u*u+v*v)@w)/2
        require(np.max(phi-joint)<1.e-11 and np.max(joint)<1+1.e-10,"FI85 overlap")
        p = nu*phi*(Kk/Kr)
        close(sum(p),1.,1.e-11,"FI85 mass")
        rare = p[phi<theta*joint].sum()
        require(rare <= theta*alpha/(1-theta)+1.e-12, "FI86 clipped mass")
        ordinary = dp/phi[:,None]
        clip = dp/np.maximum(phi[:,None],theta*joint[:,None])
        v0 = np.sum(p[:,None]*ordinary**2)
        w0 = np.sum((nu*joint)[:,None]*clip**2)
        def bilinear(left, right, weight):
            return left[:,:low].T @ ((weight*nu)[:,None]*right[:,:low])
        def grad_matrix(B):
            a = sum(bilinear(du[:,:,j],v,B[:,j])+bilinear(u,dv[:,:,j],B[:,j])
                    for j in (0,1))
            return (2*a-bilinear(u,v,np.sum(B**2,axis=1)))/(4*b*b)
        div = lap_phi/phi-np.sum(ordinary**2,axis=1)
        J = -div/2-.5*np.sum((a+c)*ordinary,axis=1)-np.sum(ordinary**2,axis=1)/4
        independent = bilinear(u,v,J)/(b*b)
        close(grad_matrix(ordinary),independent,3.e-8,"FI88 direct Laplacian")
        return v0,w0,grad_matrix(clip),rare,np.min(phi/joint)
    s,weights = legendre(28)
    close(one(.5)[4],1.,1.e-12,"FI85 exact midpoint")
    data = list(map(one,s))
    v,w0,D = [sum(t[i]*a for t,a in zip(data,weights)) for i in range(3)]
    require(v<=8*b*np.log1p(alpha)+1.e-12, "FI86 Fisher upper")
    require(w0<=8*b*Ek/(theta*Kk)+1.e-12, "FI87 clipped score")
    thermal = np.diag(rho[:low]**(k/2))
    norm = np.linalg.norm(thermal@D@thermal,ord="nuc")
    bound = Ek*(4/np.sqrt(theta)+2/theta)/b
    require(norm<=bound+1.e-12,"FI88 nuclear norm")
    print(f"ordinary clipping FI86   min Phi/J {min(t[4] for t in data):.6g}   "
          f"max rare {max(t[3] for t in data):.6g}   thermal norm {norm:.6g}")


def test_mehler():
    z,w = roots_hermitenorm(44)
    w /= np.sqrt(2*pi)
    for nu in (.5,.53,.79,1.5,4.1):
        ratio = (nu-.5)/(nu+.5)
        for x in (-.6,0.,.95):
            for t in (-.4,.0,.23):
                y = z/(nu+.5)
                exponent = (-.125*(x+y)**2-.5*nu**2*(x-y)**2
                            -.5*nu*y*y+2*t*np.sqrt(nu)*y-t*t+z*z/2)
                actual = np.dot(w,np.exp(exponent))/(nu+.5)
                expected = (1-ratio)*exp(-nu*x*x/2+2*t*ratio*np.sqrt(nu)*x-(t*ratio)**2)
                close(actual,expected,1.e-11,"FI84 Gaussian eigenvalue series")


def test_many_faces():
    beta = 3.37
    x,w,rho,F,_,T,norm = transfer(beta,36)
    M = np.exp(-beta*(1-x)/2)*np.sqrt(w)
    sine = np.sqrt(1-x*x)
    def electric(a):
        z = a*np.outer(sine,sine)
        return ((beta/(2*pi))**2*np.outer(M,M)*np.exp(a*(np.outer(x,x)-1))
                *np.sinh(z)/z/norm)
    close(electric(beta),T,1.e-13,"original electric normalization")
    product = np.eye(len(T))
    total = 1.
    weights = [.11,.4,.034,.12,.22,.46,.025,.077]
    for u in weights:
        a = beta*(1-u)
        ratio = ive(1,a)/a/(ive(1,beta)/beta)
        Tu = electric(a)
        require(np.linalg.eigvalsh(Tu)[0]>=-1.e-14, "positive electric tilt")
        require(np.linalg.eigvalsh(ratio*T-Tu)[0]>=-1.e-13, "FI93 electric order")
        total *= ratio
        product = product@Tu
    require(np.trace(product)<=total*sum(rho**len(weights)), "FI93 noncommuting powers")
    require(np.linalg.norm(electric(.6*beta)@T-T@electric(.6*beta))>.001,
            "genuinely noncommuting test")
    gap = x[:,None]-x[None,:]
    selected = np.abs(gap)>.87
    event = selected*gap**2
    for length in (4,8,12):
        p = np.linalg.matrix_power(T,length//2)
        q = np.linalg.matrix_power(T,length//2-1)
        marked = p@(T*event)@q
        exact = np.trace(np.linalg.matrix_power(T,2*length-1)@(T*event**2))
        upper = 16*np.trace(np.linalg.matrix_power(T,2*length-1)@(T*selected))
        require(0 <= np.linalg.norm(marked)**2 <= exact+1.e-15 and exact<=upper,
                "FI95 half-arm Cauchy")
    # A finite positive transfer at fixed beta: diffuse insertions tend
    # to its own Perron expectation. No substitution of 3/4 in this model.
    f = beta*(1-x)
    mean = F[:,0]**2@f
    errors = []
    for k in (32,64,128,256):
        perturbed = np.linalg.matrix_power(T*np.exp(.45*f/k)[None,:],k)
        scalar = exp(.45*mean)*np.linalg.matrix_power(T,k)
        errors.append(np.linalg.norm(perturbed-scalar,ord="nuc"))
    require(np.max(np.array(errors[1:])/np.array(errors[:-1]))<.6,
            "FI92 diffuse analytic check")
    print(f"finite tilted transfer FI92   trace norm errors {errors[0]:.5g} -> {errors[-1]:.5g}")


if __name__ == '__main__':
    test_operator()
    test_signs_and_volume()
    test_group_bridge()
    test_stabilizer()
    test_local_quantum()
    test_mehler()
    test_clipped_resonance()
    test_many_faces()
    test_tail_and_controls()
    print("FI129 checks passed", checks)

