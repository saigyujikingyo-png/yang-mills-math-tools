"""Gauge143 finite audits. Run with python3 -I -B check.py. No files written."""
import os
for n in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[n] = "1"
from itertools import product
import math
import numpy as np

rng = np.random.default_rng(143393)
count = 0


def verify(ok, label):
    global count
    count += 1
    if not ok:
        raise ArithmeticError(label)


def close(a, b, name, tol=2e-9):
    err = np.max(np.abs(np.asarray(a) - b))
    verify(err <= tol, (name, err))
    return err


def cross(w):
    i, j, k = w
    return np.array([[0., -k, j], [k, 0., -i], [-j, i, 0.]])


def mul(a, b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def inv(a):
    return a * [1, -1, -1, -1]


def ex(a):
    t = np.linalg.norm(a)
    return np.r_[np.cos(t), np.sinc(t/np.pi)*a]


def logq(q):
    t = np.linalg.norm(q[1:])
    return np.arctan2(t, q[0])*q[1:] / t if t else np.zeros(3)


def ad(q):
    return (2*q[0]**2-1)*np.eye(3)+2*np.outer(q[1:], q[1:])+2*q[0]*cross(q[1:])


def dexp(a):
    t = np.linalg.norm(a)
    if t < 2.e-7:
        return np.eye(3)+cross(a)+(2./3)*cross(a)@cross(a)
    w = cross(a/t)
    return np.eye(3)+math.sin(t)**2/t*w+(1-math.sin(2*t)/(2*t))*w@w


def blockdiag(mats):
    z = np.zeros((3*len(mats), 3*len(mats)))
    for j, a in enumerate(mats):
        z[sl(j), sl(j)] = a
    return z


def sl(i):
    return slice(3*i, 3*i+3)


def logvol(a):
    return np.log(np.linalg.svd(a, compute_uv=False)).sum()


class Cell:
    """One oriented edge per positive step, including both steps when length is 2."""
    def __init__(self, dims, periodic):
        self.dims, self.periodic = dims, periodic
        self.xs = list(product(*map(range, dims)))
        self.pt = {x: n for n, x in enumerate(self.xs)}
        self.edges = [(x, i) for x in self.xs for i in range(4)
                      if self.step(x, i) is not None]
        self.ei = {e: n for n, e in enumerate(self.edges)}
        self.faces = []
        for x, i in self.edges:
            for j in range(i+1, 4):
                if (x, j) in self.ei:
                    self.faces.append(tuple(self.ei[k] for k in
                        [(x, i), (self.step(x, i), j), (x, j), (self.step(x, j), i)]))
        self.n, self.m = 3*len(self.edges), 3*len(self.xs)
        self.dirs = np.repeat([i for x, i in self.edges], 3)

    def step(self, x, i):
        y = list(x)
        y[i] += 1
        if y[i] == self.dims[i]:
            if i and not self.periodic:
                return None
            y[i] = 0
        return tuple(y)

    def flat(self, phi):
        return np.array([ex(np.array([0., 0., phi])) if i == 0 and x[0] == self.dims[0]-1
                         else np.array([1., 0., 0., 0.]) for x, i in self.edges])

    def shift(self, U, a):
        return np.array([mul(ex(v), q) for q, v in zip(U, a.reshape(-1, 3))])

    def gauge(self, U, h):
        g = [ex(v) for v in h.reshape(-1, 3)]
        return np.array([mul(mul(g[self.pt[x]], q), inv(g[self.pt[self.step(x, i)]]))
                         for q, (x, i) in zip(U, self.edges)])

    def F(self, U):
        return np.array([mul(U[a], U[b])-mul(U[c], U[d])
                         for a, b, c, d in self.faces]).ravel()

    def build(self, U):
        D = np.zeros((self.n, self.m))
        B = np.zeros((4*len(self.faces), self.n))
        start = np.zeros((self.n, self.n))
        end = np.zeros_like(start)
        X = [ad(u) for u in U]
        for n, (x, i) in enumerate(self.edges):
            y = self.step(x, i)
            D[sl(n), sl(self.pt[x])] = np.eye(3)
            D[sl(n), sl(self.pt[y])] = -X[n]
            if i and not self.periodic:
                missing = int(x[i] == 0)+int(y[i] == self.dims[i]-1)
                for A in (start, end):
                    A[sl(n), sl(n)] += missing*np.eye(3)
            for j in range(4):
                t = self.step(x, j)
                if t is None or (t, i) not in self.ei:
                    continue
                d = self.ei[t, i]
                r0 = X[self.ei[x, j]]
                r1 = X[n]@X[self.ei[y, j]]@X[d].T
                for A, r in ((start, r0), (end, r1)):
                    A[sl(n), sl(n)] += np.eye(3)
                    A[sl(d), sl(d)] += np.eye(3)
                    A[sl(n), sl(d)] -= r
                    A[sl(d), sl(n)] -= r.T
        for q, (a, b, c, d) in enumerate(self.faces):
            ix = slice(4*q, 4*q+4)
            for p, r, sign in ((a, b, 1.), (c, d, -1.)):
                path = mul(U[p], U[r])
                frame = np.stack([mul(np.r_[0., z], path) for z in np.eye(3)], axis=1)
                B[ix, sl(p)] += sign*frame
                B[ix, sl(r)] += sign*frame@X[p]
        return D, B, start, end


def matrix_checks():
    peak = 0.
    for dims, periodic in [((2, 2, 2, 2), False), ((2, 2, 2, 2), True),
                           ((3, 2, 2, 2), False), ((3, 2, 2, 2), True)]:
        c = Cell(dims, periodic)
        base = c.flat(.77)
        D0, B0, U0, U1 = c.build(base)
        close(B0@D0, 0., "flat gauge")
        close(B0.T@B0+D0@D0.T, U0, "flat Hodge")
        close(U0, U1, "flat end")
        if periodic:
            lam = np.linalg.eigvalsh(D0.T@D0)
            expected = sorted(4*np.sin((2*np.pi*x[0]+t)/(2*dims[0]))**2 +
                              sum(4*np.sin(np.pi*x[i]/dims[i])**2 for i in range(1, 4))
                              for x in c.xs for t in (0., 1.54, -1.54))
            close(lam, expected, "adjoint time shift")
            close(np.linalg.eigvalsh(U0), np.repeat(lam, 4), "four directions")
        z = rng.normal(size=c.n)
        v = rng.normal(size=c.n)
        different = c.dirs[:, None] != c.dirs[None, :]
        errors = []
        for size in (.002, .001, .0005):
            a = size*z
            U = c.shift(base, a)
            D, B, A0, A1 = c.build(U)
            G = B.T@B+D@D.T
            diff = G-(A0+A1)/2
            errors.append((np.linalg.norm(diff[different]),
                           np.linalg.norm(diff[~different]),
                           np.linalg.norm((G-A0)[~different]),
                           np.linalg.norm(B@D)))
            step = 1.e-6
            y = (c.F(c.shift(base, a+step*v))-c.F(c.shift(base, a-step*v)))/(2*step)
            W = blockdiag([dexp(b) for b in a.reshape(-1, 3)])
            peak = max(peak, close(y, B@W@v, "true four-component derivative", 3.e-8))
            h = rng.normal(size=c.m)
            y = (c.F(c.gauge(U, step*h))-c.F(c.gauge(U, -step*h)))/(2*step)
            peak = max(peak, close(y, B@D@h, "gauge tangent", 3.e-8))
        factors = np.array(errors[0])/errors[-1]
        verify(np.all(abs(factors / [4, 16, 4, 4] - 1) < .025), ("G11", factors))
        print("G11", dims[0], "periodic" if periodic else "open",
              "off, diagonal, start-only, BD ratios", np.round(factors, 4))
    print("G10–12 derivative max", peak)


def slice_checks():
    c = Cell((2, 2, 2, 2), False)
    base = c.shift(c.flat(.81), .003*rng.normal(size=c.n))
    D0, B0, _, _ = c.build(base)
    lam, V = np.linalg.eigh(D0.T@D0)
    cutoff = .35
    P, Plo = V[:, lam >= cutoff], V[:, lam < cutoff]
    H = D0@P / np.sqrt(lam[lam >= cutoff])
    _, _, Qt = np.linalg.svd(H.T, full_matrices=True)
    S = Qt.T[:, H.shape[1]:]
    U, s, Vt = np.linalg.svd(B0@S, full_matrices=False)
    T, Tlo = S@Vt.T[:, s > .5], S@Vt.T[:, s <= .5]
    a = S@(.003*rng.normal(size=S.shape[1]))
    u = c.shift(base, a)
    D, B, _, _ = c.build(u)
    W = blockdiag([dexp(q) for q in a.reshape(-1, 3)])
    n0 = H.T@np.linalg.solve(W, D)
    N = n0@P
    joint = np.column_stack([W@T, D@P, W@Tlo])
    close(logvol(joint), logvol(W)+logvol(N), "G17 full volume")
    h = .001*rng.normal(size=c.m)
    Wpt = blockdiag([dexp(q) for q in h.reshape(-1, 3)])
    high = np.linalg.solve(N, n0@Wpt@P)
    low = np.linalg.solve(N, n0@Wpt@Plo)
    schur = Plo.T@Wpt@Plo-Plo.T@Wpt@P@np.linalg.solve(high, low)
    close(logvol(Wpt)-logvol(high), logvol(schur), "G18 gauge Schur")
    lam, basis = np.linalg.eigh(D.T@D)
    PP = basis[:, lam >= cutoff]
    L = np.linalg.pinv(D@PP)
    L = PP@L
    projector = np.eye(c.n)-D@L
    tangent = B@projector@W@T
    verify(np.linalg.svd(tangent, compute_uv=False)[-1] > .3, "G25 nondegeneracy")
    v = rng.normal(size=T.shape[1])
    step = 1.e-6
    def field(t):
        b = a+t*T@v
        return c.F(c.gauge(c.shift(base, b), -t*L@W@T@v))
    close(tangent@v, (field(step)-field(-step))/(2*step), "G25", 1.e-7)
    DP = D@P
    Dp_inv = np.linalg.pinv(DP)
    R = (np.eye(c.n)-DP@Dp_inv)@W@T
    J = np.column_stack([W@T, DP])
    Jp = np.column_stack([R, DP])
    close(logvol(J), logvol(Jp), "G29 shear")
    C = DP.T@DP
    K = np.vstack([B, DP.T])
    err = .5*np.linalg.norm(B@DP@np.linalg.inv(C))**2
    verify(logvol(K@Jp) <= logvol(B@R)+logvol(C)+err+1.e-9, "G29 Hadamard")
    verify(logvol(K@Jp) >= logvol(J)+np.log(np.linalg.svd(K, compute_uv=False)[-J.shape[1]:]).sum()-1.e-9,
           "G29 minmax")
    print("G17–29", c.n, "edges*3", P.shape[1], "gauge", T.shape[1],
          "slice", Tlo.shape[1], "low", "Hadamard allowance", round(err, 8))


def angle_checks():
    pi = np.pi
    grid = np.linspace(0., pi, 1001)
    W = 4*grid**2*(pi-grid)**2/(3*pi**2)
    trig = np.sin(grid)**2
    verify(np.min(W-(pi**2/12)*trig) > -1.e-12, "G35 lower envelope")
    ms = np.arange(1, 2501)
    for phi in grid[::25]:
        exact = 4*phi**2*(pi-phi)**2/(3*pi**2)
        approx = 4/pi**2*np.sum((1.-np.cos(2*ms*phi))/ms.astype(float)**4)
        close(exact, approx, "G34 Fourier", 2.e-11)
    for u in (-1., 0., .4, .82, pi**2/12, 1., 1.33, 4.):
        close(np.max(u*trig-W), max(0., u-pi**2/12), "G35 tilted angle")
    for R in (2, 3, 4, 15, 62):
        for angle in (0., .87, pi/2, pi):
            for energy in (.17, .86, 1.31):
                freq = (2*pi*np.arange(R)+2*angle)/R
                spec = 2*(np.cosh(energy)-np.cos(freq))
                lhs = np.log(spec).sum()
                rhs = R*energy + 2*np.log(abs(1.-np.exp(-R*energy+2j*angle)))
                close(lhs, rhs, "G30 temporal product")
    print("G34–35", "middle", W[500], "endpoints", W[0], W[-1])


def thermal_checks():
    maximum = 0.
    for n in (2, 3, 6):
        A = rng.uniform(.1, 1., (n, n+1))
        S = A@A.T+.75*np.eye(n)
        S /= np.linalg.eigvalsh(S)[-1]
        power = lambda t: np.linalg.matrix_power(S, t)
        for l, s, m in product((0, 1, 4), (1, 2, 3), (1, 2, 5)):
            N = l+m+2*s
            zN = np.trace(power(N))
            q = power(l)
            p = np.einsum("ab,ax,by,xy->abxy", q, power(s), power(s), power(m))/zN
            close(p.sum(), 1., "G36 normalization")
            marg = p.sum(axis=(2, 3))[:, :, None, None]*p.sum(axis=(0, 1))[None, None, :, :]
            valid = p > 0
            I = (p[valid]*np.log(p[valid]/marg[valid])).sum()
            w = np.sqrt(power(2*s).diagonal())
            zA = w@q@w
            zm = np.trace(power(m))
            px = np.diag(power(m))/zm
            qtest = np.einsum("ab,a,b,x,y->abxy", q, w, w, px, px)/zA
            r2 = np.sum(p[valid]**2/qtest[valid])
            verify(-1.e-12 < I <= np.log(r2)+1.e-10, "G36 Jensen")
            verify(r2 <= (zA*zm/zN)**2+1.e-9, "G36 external Cauchy")
            verify(zA <= np.trace(power(2*s))+1.e-9, "G36 trial mass")
            maximum = max(maximum, I)
    print("G36 max information", maximum)


def reverse_checks():
    # Rare thermal sectors can be invisible on a much longer cylinder.
    n = 80
    T = np.diag([1.]+[.93]*(n-1))+1.e-6*np.ones((n, n))
    T /= np.linalg.eigvalsh(T)[-1]
    def information(N):
        p = T*np.linalg.matrix_power(T, N-1)/np.trace(np.linalg.matrix_power(T, N))
        r = p.sum(axis=1)
        return (p*np.log(p/np.outer(r, r))).sum()
    short, long = information(2), information(1600)
    verify(short > 4 and long < 1.e-6, "short and long")
    print("reverse two-slice MI", short, long)
    gamma = .249
    eta = (.25-gamma)/100
    r, e, d = gamma+eta, -.5+eta, -.5+gamma+7*eta
    powers = (3*eta+r+d, 2*d-e, e+2*r, gamma+d, 4*gamma+2*e+eta, 4*gamma-2,
              4*gamma+2*r-3, e+2*gamma)
    verify(max(powers) < 0, "G7 strict margins")
    verify(np.isclose(2*math.pi*16/16, 2*math.pi), "fixed shape")
    verify(2*math.pi*16/1.e8 < .00001, "fixed spectator")
    # Sine-square is not suppressed by a common freely rotating flat U(1) angle.
    u = np.arange(257)*2*np.pi/257
    close(np.mean(np.sin(u+.56)**2), .5, "U1 free angle")


def contour_checks():
    """Exact binary cochain verification including wrapping walls."""
    dims = (4, 4, 8)
    all_x = list(product(*map(range, dims)))
    all_e = [(x, i) for x in all_x for i in range(3)]

    def step(x, i, a=1):
        w = list(x)
        w[i] = (w[i]+a) % dims[i]
        return tuple(w)

    squares = []
    for x, i in all_e:
        for j in range(i+1, 3):
            squares.append([(x, i), (x, j), (step(x, i), j), (step(x, j), i)])
    neigh = {e: set() for e in all_e}
    for sq in squares:
        for e in sq:
            neigh[e].update(sq)
    samples = [{x for x in all_x if x[2] < 3}, {(0, 0, 0)}, {(0, 0, 0), (2, 2, 4)},
               {x for x in all_x if x[:2] == (1, 2)}]
    for fraction in (.02, .05, .13, .44):
        for _ in range(6):
            samples.append({x for x in all_x if rng.random() < fraction})
    small = wrapping = 0
    for plus in samples:
        active = {(x, i) for x, i in all_e if (x in plus) != (step(x, i) in plus)}
        while active:
            edge = active.pop()
            todo = [edge]
            component = {edge}
            while todo:
                cur = todo.pop()
                add = active & neigh[cur]
                component.update(add)
                todo.extend(add)
                active -= add
            for sq in squares:
                verify(sum(e in component for e in sq) % 2 == 0, "G41 square parity")
            wind = []
            for i in range(3):
                parities = {sum((step(x, i, j), i) in component for j in range(dims[i])) % 2
                            for x in all_x if x[i] == 0}
                verify(len(parities) == 1, "G41 line parity")
                wind.append(parities.pop())
            if any(wind):
                wrapping += 1
                verify(len(component) >= 16, "G41 wrapping area")
            if len(component) >= 16:
                continue
            small += 1
            val = {(0, 0, 0): 0}
            stack = list(val)
            while stack:
                x = stack.pop()
                for i in range(3):
                    y = step(x, i)
                    z = val[x] ^ int((x, i) in component)
                    if y in val:
                        verify(val[y] == z, "G41 exact cochain")
                    else:
                        val[y] = z
                        stack.append(y)
            vertices = set(x for x, i in component) | set(step(x, i) for x, i in component)
            for i in range(3):
                avoid = [x for x in all_x if x[i] not in {y[i] for y in vertices}]
                verify(len({val[x] for x in avoid}) <= 1, "G41 projection test")
    verify(wrapping >= 2 and small >= 3, "G41 negative controls")
    print("G41 contour samples, small, wrapping", len(samples), small, wrapping)


def reflection_checks():
    # A row with a reflection invariant indicator and an ordinary positive kernel.
    A = rng.uniform(.1, 1., (3, 3))
    free = A@A.T
    mark = np.array([[1., 0., .8], [0., .2, 0.], [.8, 0., 0.]])
    inserted = free*mark
    verify(np.linalg.eigvalsh(inserted)[0] < 0., "indefinite insertion")
    n = 8
    den = np.trace(np.linalg.matrix_power(free, n))
    full = np.trace(np.linalg.matrix_power(inserted, n))/den
    for bits in product((0, 1), repeat=n):
        M = np.eye(3)
        for b in bits:
            M = M@(inserted if b else free)
        prob = np.trace(M)/den
        verify(prob <= full**(sum(bits)/n)+1.e-13, "G43 row")
    # Time ring multiplication interchanges centre sectors.
    for _ in range(16):
        z = rng.uniform(.01, .06, (4, 4))
        D = (z+z.T)/2+np.diag(rng.uniform(.8, 1., 4))
        M = np.ones((4, 4))*.01
        S = np.block([[D, M], [M, D]])
        root = np.linalg.eigvalsh(S)[-1]
        S /= root
        odd = np.linalg.eigvalsh(D-M)[-1]/root
        v = rng.uniform(.1, .99, 4)
        O = np.diag(np.r_[v, -v])
        for d in (2, 8, 19):
            P = np.linalg.matrix_power(S, d)
            corr = np.trace(O@P@O@P)/np.trace(P@P)
            verify(0 <= corr <= 2*odd**d*np.trace(P)+1.e-12, "G42 centre odd")
    print("G42 odd spectral bound and G43 reflection words passed")


if __name__ == "__main__":
    matrix_checks()
    slice_checks()
    angle_checks()
    thermal_checks()
    reverse_checks()
    contour_checks()
    reflection_checks()
    print("total", count)

