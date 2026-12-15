"""Deterministic checks for WD130. Run with python3 -I -B check.py."""
import os

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from itertools import combinations
import math
import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.special import iv, gammainc

checks = 0


def test(ok, msg):
    global checks
    checks += 1
    if not ok:
        raise AssertionError(msg)


def close(x, y, msg, tol=3e-10):
    scale = max(1.0, float(np.max(np.abs(x))), float(np.max(np.abs(y))))
    err = float(np.max(np.abs(np.asarray(x)-np.asarray(y))))
    test(err <= tol * scale, (msg, err, scale))


def positive(a, name, tol=5e-10):
    b = eigvalsh((a + a.T.conj()) / 2.)
    test(b[0] >= -tol * max(1., abs(b[-1])), (name, b[0], b[-1]))


def entropy_checks(w, z, theta):
    """WD40, WD43 using the full finite sum and exact Gibbs inequality."""
    w = w[w > 0]
    total = w.sum()
    p = w / total
    X = 1 / (p @ p)
    dev = X * p - 1
    d = dev.max()
    variance = X * p @ (dev ** 2)
    entropy = -p @ np.log(p)
    gap = X * (entropy - math.log(X))
    # Use log(X*p) directly when the tail of dev rounds to -1.
    close(gap, X * p @ (dev - np.log(X*p)), "entropy gap")
    test(gap >= .5 * d*d - 2e-9, "WD43, first copy")
    test(variance <= 2*(1+d)*gap + 2e-8, "WD43, variance")
    test(math.log(z) + theta >= entropy - 1e-9, "Gibbs upper bound")
    test(total <= X + 1e-9, "heat rank")


def angular_checks():
    for b in (.72, .8, .9, .99):
        overlap = 2*b*b-1
        normalized = .5*2*(1-b)
        raw = normalized + .5*overlap*(1-b)**2
        close(normalized, 1-b, "WD6 equality")
        test(raw > 1-b, "renormalizing the predictor matters")
    t = np.linspace(0, math.pi / 2, 71)
    p, q = np.meshgrid(t, t)
    x, y = np.cos(p), np.cos(q)
    for u in np.linspace(0, 1, 19):
        z = u*np.cos(p+q) + (1-u)*np.cos(p-q)
        keep = z > -1 + 1e-12
        lhs = 2*z[keep]*(1 - (x+y)[keep]/np.sqrt(2 + 2*z[keep]))
        rhs = (1-(x+y)/2 + .5*(z-x*y)*(1/(1+x)+1/(1+y)))[keep]
        test(np.min(rhs-lhs) >= -1e-12, "WD7 over full chord")


def pair_projection(T, exterior, g):
    n = T.shape[0]
    # Basis coordinates are sqrt(weight) times function values.
    amp = (T[:, :, None] * T[:, None, :]).reshape(n, n*n)
    amp *= np.sqrt(exterior / (T@T)).reshape(1, n*n)
    amp /= g[:, None]
    return amp @ amp.T


def circle(T, k, check_modes=False):
    """Positive transfer in a quadrature basis, endpoints and true thermal label."""
    n = len(T)
    eye = np.eye(n)
    w, f = eigh(T)
    test(w[0] >= -1e-12 and np.min(T) > 0, "positive transfer")
    close(w[-1], 1., "first root")
    w = w[::-1].clip(0)
    f = f[:, ::-1]
    psi = np.abs(f[:, 0])
    Ts = [eye]
    for _ in range(k):
        Ts.append(Ts[-1] @ T)
    K = np.array([np.trace(u) for u in Ts])
    W = Ts[k]
    G = np.sqrt(np.diag(W))
    G1 = np.sqrt(np.diag(Ts[k-1]))
    G2 = np.sqrt(np.diag(Ts[k-2]))
    outer = np.outer(G, G)
    P = [Ts[j] * Ts[k-j] / outer for j in range(k)]
    D = eye-P[1]
    # Here R is R_o. The single-link bridge.py also retains the time links.
    R = eye-pair_projection(T, Ts[k-2], G)
    A = K[k-2]-K[k-1]
    B = max(0., K[k-2]-2*K[k-1]+K[k])
    delta = A+math.sqrt(max(0., A*B))
    sigma = W / K[k]
    for M in (R, D):
        positive(M, "WD4 lower")
        positive(eye-M, "WD4 upper")
        close(M@G, np.zeros(n), "constant")
        tr = np.trace(W @ M)
        test(tr <= delta + 1e-9, ("WD11", tr, delta))
        val = eigvalsh(M)
        # Complete finite sum keeps large roots for this check.
        entropy_checks(w**k, np.sum(np.exp(-k*val)), k*tr/K[k])
        test((w**k)@val <= tr+1e-10, "WD40 rearrangement")
        for b in (.25, 2., 7.):
            sub = f[:, w**k >= math.exp(-b)]
            test(eigvalsh(sub.T@M@sub)[-1] <= math.exp(b)*delta + 2e-10,
                 "WD13 full window")
    close(1 - np.trace(sigma @ D),
          np.sum(T*Ts[k-1]*(W/outer))/K[k], "adjacent cosine")
    h = (G1/G)**2
    excess = np.sqrt(np.outer(h, h))-1
    test(np.sum(T*Ts[k-1]*excess**2) <= B+2e-10, "WD11 factor")
    c1 = Ts[k-1]/np.outer(G1, G1)
    test(np.max((1-W/outer)-(1+excess)*(1-c1)) <= 3e-10, "radial contraction")

    # True endpoints x_-,x_+, conditioned on center x. The pair weight
    # includes the cosine of the endpoint feature vectors.
    angular = Ts[k-1] / np.outer(G, G2)
    pair = Ts[k-2] / np.outer(G2, G2)
    loss = 2 - 2*(angular[:, :, None]+angular[:, None, :])/np.sqrt(2+2*pair)
    joint = T[:, :, None]*T[:, None, :]*Ts[k-2][None, :, :]
    close(joint.sum(axis=(1,2)), G**2, "true center marginal")
    close(joint.sum(), K[k], "ordinary circle")
    pred = (loss * joint).sum(axis=(1, 2))
    TG = T @ G2
    test(np.max(pred-TG*(TG-G)) <= 2e-10, "WD8 and WD9, each x")
    test(np.trace(W@R) <= pred.sum()+1e-10, "conditional least squares")
    test(TG @ (TG-G) <= TG @ (G2-G)+1e-10, "WD9 positive contraction")
    test(TG @ (G2-G) <= delta + 1e-10, "WD10")
    Rh = eye - pair_projection(T, np.outer(psi, psi), psi)
    positive((eye-T@T)@np.linalg.inv(eye+T@T)-Rh, "WD24")
    close(Rh@psi, np.zeros(n), "vacuum root")
    test(np.all(eigvalsh(Rh) <= (1-w*w)/(1+w*w)+1e-9), "WD24 roots")

    avg = sum(P)/k
    for sub in (eigh(D)[1], eigh(avg)[1], f):
        d = np.diag(sub.T@D@sub).clip(0)
        g = np.diag(sub.T@avg@sub)
        test(np.min(g-1/(1+k*d)) > -3e-10 and np.min(g-1/k) > -3e-10,
             "WD27")
    if check_modes:
        for j in range(1, n):
            v = np.exp(2j*np.pi*j*np.arange(n)/n)/np.sqrt(n)
            for M in (R, D):
                gap = np.vdot(v, M@v).real
                mark = np.vdot(v, W@v).real
                charge = np.vdot(v, sigma@M@v).real
                rank = 1/np.trace(sigma@sigma)
                test(mark*gap <= rank*charge + 2e-10, "WD46, Fourier copy")
                close(M@v, v*gap, "translation")
    return dict(R=R, D=D, Ts=Ts, G=G, prob=np.diag(sigma),
                Z=K[k], cost=np.trace(W@R), delta=delta, vacuum=Rh)


def positive_models():
    angular_checks()
    for n in (7, 13):
        idx = np.arange(n)
        T0 = np.exp(4.2*(np.cos(2*np.pi*(idx[:, None]-idx)/n)-1))
        for modulate in (False, True):
            m = np.exp(.26*np.cos(4*np.pi*idx/n)) if modulate else np.ones(n)
            T = T0*np.outer(m, m)
            T /= eigvalsh(T)[-1]
            for k in (5, 8, 17, 31):
                circle(T, k, check_modes=not modulate)
    for n in (2, 5, 21, 100, 1000):
        for w in (np.ones(n), np.r_[np.ones(n), .5],
                  np.r_[1., np.full(n, .82), np.full(n, .4)]):
            entropy_checks(w, w.sum(), -np.dot(w, np.log(w))/w.sum())


def characters(x, size):
    u = np.zeros((len(x), size))
    d = np.zeros_like(u)
    e = np.zeros_like(u)
    u[:, 0] = 1
    u[:, 1] = 2*x
    d[:, 1] = 2
    for j in range(2, size):
        u[:, j] = 2*x*u[:, j-1]-u[:, j-2]
        d[:, j] = 2*u[:, j-1]+2*x*d[:, j-1]-d[:, j-2]
        e[:, j] = 4*d[:, j-1]+2*x*e[:, j-1]-e[:, j-2]
    return u, d, e


def weighted(A, weight, B=None):
    if B is None:
        B = A
    return A.T @ (weight[:, None]*B)


def su2_plaquette(beta, k, n):
    """A spatial Wilson plaquette, four links and time. No 4D limit here."""
    angle = np.pi*np.arange(1, n+1)/(n+1)
    x = np.cos(angle)
    s = 1-x*x
    measure = 2*np.sin(angle)**2/(n+1)
    size = min(38, n)
    U, dU, ddU = characters(x, size)
    close(weighted(U, measure), np.eye(size), "SU2 Haar")
    j = np.arange(1, size+1)
    # Four independent electric convolutions around the closed spatial loop.
    # Normalize only after computing the numerator of the electric insertion.
    bessel = iv(j, beta)
    char_weight = (bessel / iv(1, beta))**4
    electric = 4*char_weight*((iv(j-1, beta)+iv(j+1, beta))/(2*bessel)-1/beta)
    radial = np.exp(beta*(x-1)/2) * np.sqrt(measure)
    basis = radial[:, None]*U
    T = (basis*char_weight)@basis.T
    lam = eigvalsh(T)[-1]
    T /= lam
    T_el = (basis*electric)@basis.T/lam
    result = circle(T, k)
    Ts, prob, R = result["Ts"], result["prob"], result["R"]

    # Score and its Hessian for the original closed-circle slice.
    right = basis*char_weight
    middle = right.T@Ts[k-2]@right/lam**2
    val = (U@middle*U).sum(axis=1)
    dval = 2*(dU@middle*U).sum(axis=1)
    ddval = 2*((ddU@middle*U).sum(axis=1)+(dU@middle*dU).sum(axis=1))
    close(radial**2*val, np.diag(Ts[k]), "thermal diagonal")
    dl = beta + dval/val
    ddl = ddval/val-(dval/val)**2
    zsum = 2*np.diag(T_el@Ts[k-1])/np.diag(Ts[k])
    test(np.max(abs(zsum)) <= 8+1e-10, "two electric faces per edge")
    # Independent angular Haar quadrature for the normalized electric trace.
    kb = measure*np.exp(beta*x)
    a = (kb@U[:, :8])/(kb.sum()*j[:8])
    c = (kb*x@U[:, :8])/(kb.sum()*j[:8])
    close(a**4, char_weight[:8], "four links")
    close(4*a**3*c, electric[:8], "electric insertion")

    d, dd = dU[:, 1:7], ddU[:, 1:7]
    L = -4*(s[:, None]*dd+(s*dl-3*x)[:, None]*d)
    B = 4*weighted(d, prob*s)
    close(weighted(U[:, 1:7], prob, L), B, "L on loop")
    close(prob@L, np.zeros(6), "zero-mean Poisson sources")
    M = weighted(L, prob)
    mixed = (weighted(dd, prob*s**2)-weighted(dd, prob*x*s, d)
             -weighted(d, prob*x*s, dd)+weighted(d, prob*(2+x*x)))
    # Mixed distinct-link blocks, and the diagonal Lie-frame norm, coincide.
    N = 12*mixed
    Hx = M/4+N
    Cx = 12*weighted(d, prob*(s*s*ddl-x*s*dl))
    HessV = beta*weighted(d, prob*s*(16*x+zsum))
    H = 16*mixed+HessV
    C = 16*weighted(d, prob*(s*s*ddl-x*s*dl))+HessV
    close(H-C, M, "WD15 and WD19")
    close(Hx-Cx, M, "WD17")
    positive(C, "score covariance")
    positive(N-.8*B, "WD18")
    Cbeta = (7+45*beta)/2
    positive(Cbeta*Hx-H, "WD20")
    L0 = np.sqrt(prob)[:, None]*L
    # WD62-63 on the true weighted loop marginal.
    for column in (0, 2, 4):
        u = U[:, column+1]
        g2 = 4*s*d[:, column]**2
        HessNorm = np.sqrt(16*mixed[column, column]-2*B[column, column])
        for ell in (1.5, 2.):
            moment = ((g2**ell)@prob)**(1/ell)
            # sup |U_n| = n+1 for these unnormalized SU(2) characters.
            norm = (u**6@prob)**(1/6) if ell < 2 else column+2
            bound = norm*(np.sqrt(M[column,column])+(2*ell-2)*HessNorm)
            test(moment <= bound+1e-10, "WD62 gradient integration")
    dual = L0.T@R@L0
    positive(dual - M @ np.linalg.solve(H, M), "WD15 Schur complement")
    # WD56 with direct trial polynomials and no unknown Poisson solution.
    columns = U[:, 1:7]-prob@U[:, 1:7]
    columns *= np.sqrt(prob)[:, None]
    positive(columns.T@R@columns-B@np.linalg.solve(H, B), "WD56 trial basis")
    Ncut = math.ceil(4*math.e*beta+math.log2(8*k**6))
    test(gammainc(Ncut+1, 2*beta) <= 2.**(-Ncut), "WD48 Poisson tail")
    ro = eigvalsh(dual, M)
    root = eigvalsh(M, H)
    cross = eigvalsh(M, Hx)
    test(np.min(ro-root) >= -1e-9, "WD21 conditional roots")
    test(np.min(root-cross/Cbeta) >= -1e-9, "WD21 cross roots")
    return np.array([result["Z"], result["cost"], result["delta"],
                     root[0], ro[0], eigvalsh(R)[1]])


def qmul(x, y):
    real = x[..., 0]*y[..., 0] - np.sum(x[..., 1:]*y[..., 1:], axis=-1)
    imag = (x[..., :1]*y[..., 1:] + y[..., :1]*x[..., 1:]
            + np.cross(x[..., 1:], y[..., 1:]))
    return np.concatenate([real[..., None], imag], axis=-1)


def imaginary(a):
    return np.concatenate([np.zeros_like(a[..., :1]), a], axis=-1)


def conj(x):
    return x * np.array([1., -1., -1., -1.])


def adjoint(u, v):
    return qmul(qmul(u, imaginary(v)), conj(u))[..., 1:]


def lift(v):
    t = np.linalg.norm(v, axis=-1)
    return np.concatenate([np.cos(t)[..., None],
                           np.sinc(t[..., None]/np.pi)*v], axis=-1)


def dot(x, y):
    return np.sum(x*y, axis=-1)


def shape_data(shape, phase):
    x = np.arange(np.prod(shape)).reshape(shape)
    return (.62*np.sin(.43845*x+phase) + .36*np.cos(2.2484*x+phase)
            + .16*np.sin(.00027*x*x+phase))


def su2_lattice_checks():
    """Full periodic 4D orientation and Gaussian score on deterministic links."""
    sites = np.arange(4**4).reshape((4,)*4)
    plus = [np.roll(sites, -1, axis=i).ravel() for i in range(4)]
    n = sites.size
    b = shape_data((n, 4, 3), .683)
    u = lift(.54*shape_data((n, 4, 3), .321))
    generators = np.eye(3)
    brack = 2*np.cross(generators[:, None, :], generators[None, :, :])
    skew = np.einsum("abc,vic->viab", brack, b)/2
    close(np.sum(skew**2, axis=(-1,-2)), 2*dot(b,b), "WD18 half-bracket")
    du = qmul(imaginary(b), u)
    max_error = 0.
    jac = 0.
    alpha = 13**.25
    beta = 2.2
    rare = np.zeros((n,4), dtype=bool)
    part_curl, plus_term, minus_term, signed, total = [0.] * 5
    for m, l in combinations(range(4), 2):
        def edges(a):
            return (a[:, m], a[plus[m], l], conj(a[plus[l], m]), conj(a[:, l]))

        def action(h):
            w0, w1, w2, w3 = edges(qmul(lift(h*b), u))
            return 1-qmul(qmul(w0, w1), qmul(w2, w3))[:, 0]

        def central(h):
            return (action(h)+action(-h)-2*action(0.))/(h*h)

        ws = edges(u)
        bs = (b[:, m], b[plus[m], l],
              -adjoint(ws[2], b[plus[l], m]), -adjoint(ws[3], b[:, l]))
        prefix = np.zeros((n, 4))
        prefix[:, 0] = 1.
        terms = []
        for w, step in zip(ws, bs):
            terms.append(adjoint(prefix, step))
            prefix = qmul(prefix, w)
        curl = sum(terms)
        bracket = sum(2*np.cross(terms[i], terms[j]) for i,j in combinations(range(4),2))
        curvature = dot(prefix[:, 1:], bracket)
        test(np.max(np.abs(curvature)) > .1, "genuine noncommuting flux")
        exact = prefix[:, 0]*dot(curl, curl)+curvature
        total += exact.sum()
        minus_term += np.maximum(-prefix[:,0], 0.)@dot(curl,curl)
        plus_term += np.maximum(prefix[:,0], 0.)@dot(curl,curl)
        signed -= curvature.sum()
        event = prefix[:,0] <= 0
        part_curl += dot(curl, curl)[event].sum()
        rare[:, m] |= event
        rare[plus[m], l] |= event
        rare[plus[l], m] |= event
        rare[:, l] |= event
        numeric = (4*central(.002)-central(.004))/3
        max_error = max(max_error, float(np.max(abs(numeric-exact))))
        close(numeric, exact, "WD32 plaquette second derivative", 2e-8)
        close(dot(curl, curl)-((1-prefix[:,0])*dot(curl,curl)-curvature),
              exact, "WD33 sign")
        if m:
            continue
        x = u[:, l]
        y = qmul(qmul(ws[0], ws[1]), ws[2])
        close(dot(x,y), prefix[:,0], "oriented electric face")
        dws = edges(du)
        dy = (qmul(qmul(dws[0], ws[1]), ws[2])
              + qmul(qmul(ws[0], dws[1]), ws[2])
              + qmul(qmul(ws[0], ws[1]), dws[2]))
        dm = alpha*du[:, l]+dy/alpha
        jac += np.sum(dm**2)
        mean = alpha*x+y/alpha
        observed = mean+shape_data(x.shape, .24*l)/math.sqrt(beta)
        lhs = beta*dot(x,y) - beta/2 * dot(observed-mean, observed-mean)
        rhs = beta*(dot(observed, mean)-.5*dot(observed, observed)
                    -.5*(alpha**2 + alpha**-2))
        close(lhs, rhs, "WD28 Gaussian decoupling")
    test(jac <= (2+2*math.sqrt(13))*np.sum(b**2), "WD30 score norm")
    close(plus_term-minus_term-signed, total, "WD52 signed split")
    test(0 < rare.mean() < 1, "nonempty proper negative-face set")
    for ell in (1.1, 1.5, 2., 4.):
        weights = dot(b,b)
        M = np.mean((weights/weights.mean())**ell)
        test(part_curl <= 24*weights.sum()*rare.mean()**(1-1/ell)*M**(1/ell),
             "WD53 deterministic Holder with actual edge fraction")
    return max_error, jac / np.sum(b**2)


def oscillator(k, omega):
    beta = 2.75
    freq2 = 4*np.sinh(omega/2)**2
    shift = np.roll(np.eye(k), 1, axis=1)
    precision = beta*((2+freq2)*np.eye(k)-shift-shift.T)
    cov = np.linalg.inv(precision)
    V = cov[0,0]
    given = 1/precision[0,0]
    r = given/V
    close(V, 1/(2*beta*np.sinh(omega)*np.tanh(k*omega/2)), "WD50")
    close(r, np.tanh(omega)*np.tanh(k*omega/2), "WD50 ratio")
    u = [1,k-1]
    pair = cov[np.ix_(u, u)]
    regression = np.linalg.solve(pair, cov[u,0])
    close(regression, np.full(2, 1/(2*np.cosh(omega))), "two endpoints")
    close(V-regression@cov[u,0], given, "raw conditional variance")
    for m in range(1, 12):
        dual = m*r/(1+(m-1)*r)
        gap = 1-(1-r)**m
        test(dual <= gap+1e-10, "Hermite WD21")
        if m == 1:
            close(dual, gap, "linear equality")
    d = 1-cov[0,1]/V
    g = cov.sum()/(k*k*V)
    test(g>=1/(1+k*d)-1e-10, "WD27 oscillator")
    # H_t=X_t+X_{t+1}+noise, using the linear electric factor in R.
    obs = np.eye(k)+shift
    post = np.linalg.inv(precision+beta*obs.T@obs)
    close(post, np.eye(k)/(beta*(4+freq2)), "conditional independence")
    a = np.ones(k)/(k*np.sqrt(V))
    cost = a@post@a
    q_map = beta*post@obs.T@obs
    smoothed = q_map.T@a
    close(a@cov@smoothed, g-cost, "WD29 scalar")
    test(cost <= d/k+1e-10, "WD29 variance")
    test(smoothed@smoothed <= 4*beta*d/k+1e-10, "WD30 scalar")
    poiss = np.linalg.solve(precision, a)
    u0 = g/(poiss@poiss)
    close(u0, beta*freq2, "Poisson source")
    for a0 in (.0, .33, .75, 1.):
        # Use the exact positive lower Poincare bound of this oscillator.
        epsilon = .25
        B = (1+epsilon)*a0*a0*(poiss@poiss) + (1+1/epsilon)*(1-a0)**2*g/u0
        test(poiss@poiss <= B*(1+1e-10), "WD58 residual upper")
    # Independent Schur elimination for the endpoint overlap.
    diag = 2*math.cosh(omega)
    chain = np.diag(np.full(k+1, diag))
    chain[0,0] = chain[-1,-1] = diag/2
    chain -= np.diag(np.ones(k), 1)+np.diag(np.ones(k), -1)
    schur = chain[0,1:-1] @ np.linalg.solve(chain[1:-1,1:-1], chain[1:-1,k])
    exact_coupling = np.sinh(omega)/np.sinh(k*omega)
    close(schur/exact_coupling, 1., "WD59 Schur coupling")
    nodes, masses = np.polynomial.hermite.hermgauss(40)
    actual = masses @ np.exp(-2*beta*schur*given*nodes**2) / np.sqrt(np.pi)
    close(actual, (1+np.tanh(omega)/np.sinh(k*omega))**-.5, "WD59 integral")
    q = k*d*(1+k*d)
    if 2*q<k*k:
        test(u0 <= 4*beta*q/(k*k-2*q)+1e-9, "WD31 scalar")
    ell = (np.sqrt(1+4*k*k*u0/(4*beta+2*u0))-1)/2
    test(ell <= k*d+1e-9, "WD35 inversion")


def projection_checks():
    for k in (53, 111, 387, 1041, 6521):
        beta = .4*np.log(k)
        scale = beta/k**2
        cutoff = scale/np.log(k)
        t = np.log(4)/cutoff
        spectrum = np.r_[.09*cutoff, 1.2*cutoff, 1.1*scale, 1.2*scale, beta]
        signal = np.r_[.4, .2, .8, .3, .05/k]
        signal /= np.linalg.norm(signal)
        multiplier = np.exp(-t*spectrum)
        test(np.sum(signal[spectrum<cutoff]**2) < .25, "slow projection small")
        test(np.linalg.norm(signal*multiplier) < .75, "WD65 projection")
        field = -np.expm1(-t*spectrum)*signal/spectrum
        smooth = np.exp(-spectrum/beta)*signal
        d_budget = 4./k
        test(smooth@signal >= 1-d_budget/k, "WD29 overlap")
        test(np.sum(smooth**2*spectrum) <= 10*beta*d_budget/k, "gradient premise")
        test((field*spectrum)@smooth >= 1/8, "WD65 forcing")
        test(np.sum(field**2*spectrum) >= k*k/(2560*beta), "WD66 lower")
    for cutoff_power in (2.1, 3., 8.):
        for target in (0, 2):
            h = 2*cutoff_power + 2 + 2*target + .1
            ell = 2 - .01/(cutoff_power + target)
            growth = 4*(1-1/ell) + cutoff_power-1 - h*(1-1/ell)
            test(growth < -target, "WD64 exponent")
    for power in (6.1, 10.1):
        test(3.-power/2 < (0 if power < 10 else -2), "WD66 exponents")


def controls():
    projection_checks()
    for k in (6, 17, 40, 96):
        for w in (.04, .17, .5, 1.15):
            oscillator(k, w)
    for s in (.4, 2., 5., 10., 25.):
        k = 10**7
        omega = s/k
        variance = -np.expm1(-.5*np.log1p(np.tanh(omega)/np.sinh(s)))
        ratio = variance*np.expm1(s)/omega
        close(ratio, 1/(1+np.exp(-s)), "WD60 energy coefficient", 2e-7)
        r = np.tanh(omega)*np.tanh(s/2)
        trace = -1/np.expm1(k*np.log1p(-r))
        close(trace, -1/np.expm1(-s*np.tanh(s/2)), "WD60 heat trace", 2e-7)
    test(ratio > .99999999, "coefficient approaches one")
    for length in (1., 4., 40., 400.):
        n = int(65536*length)
        omega = 2*math.asinh(math.sin(math.pi/n))
        scaled = 65536*omega
        close(scaled, 2*math.pi/length, "Maxwell Y E", 2e-9)
        test(scaled < 32, "32 must fail")
        close(math.atanh(math.tanh(omega)), omega, "WD24 exact first mode")


def run():
    positive_models()
    for beta, k in ((1.7, 6), (4., 4), (4.7, 8), (7.5, 7)):
        a = su2_plaquette(beta, k, 46)
        b = su2_plaquette(beta, k, 64)
        close(a, b, "two independent quadrature orders", 1e-8)
        print(f"SU2 plaquette beta={beta} k={k}, "
              f"K={b[0]:.10g}, K Tr(sigma R_o)={b[1]:.9g} <= {b[2]:.9g}, "
              f"dual/conditional on six columns = {b[3]:.8g} / {b[4]:.8g}, "
              f"full R_o first={b[5]:.8g}")
    err, jac = su2_lattice_checks()
    print(f"4^4 Wilson max absolute Hessian error {err:.3g}, "
          f"Jacobian squared ratio {jac:.7g}")
    controls()
    print(f"passed {checks} deterministic assertions", flush=True)


if __name__ == "__main__":
    import subprocess
    import sys
    from pathlib import Path

    run()
    subprocess.run([sys.executable, "-I", "-B", str(Path(__file__).with_name("bridge.py"))],
                   check=True)
