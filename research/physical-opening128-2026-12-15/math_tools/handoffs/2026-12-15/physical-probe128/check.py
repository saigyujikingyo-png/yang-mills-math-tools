"""Independent finite checks for physical-probe128.  Python standard library."""
from fractions import Fraction as Fr
from math import acos, acosh, cos, cosh, exp, fsum, log, pi, sin, sinh, sqrt
from random import Random

rng = Random(8128128)
checks = 0


def require(ok, detail=None):
    global checks
    checks += 1
    if not ok:
        raise AssertionError(detail)


def close(a, b, tol=1e-10):
    require(abs(a-b) <= tol * (1+max(abs(a), abs(b))), (a, b, tol))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def norm(a):
    return sqrt(dot(a, a))


def add(a, b, c=1):
    return [x+c*y for x, y in zip(a, b)]


def scale(a, c):
    return [x*c for x in a]


def transpose(a):
    return list(zip(*a))


def mul(a, b):
    cols = transpose(b)
    return [[dot(row, col) for col in cols] for row in a]


def prod(a, *args):
    for b in args:
        a = mul(a, b)
    return a


def apply(a, v):
    return [dot(row, v) for row in a]


def plus(a, b, c=1):
    return [add(x, y, c) for x, y in zip(a, b)]


def times(a, c):
    return [scale(row, c) for row in a]


def diag(v):
    return [[x if i == j else 0 for j in range(len(v))]
            for i, x in enumerate(v)]


def eye(n):
    return diag([1]*n)


def powers(a, n):
    out = [eye(len(a))]
    for _ in range(n):
        out.append(mul(a, out[-1]))
    return out


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def pair(a, b):
    return sum(dot(r, c) for r, c in zip(a, transpose(b)))


def leading(a):
    f = [1.0] + [0.0]*(len(a)-1)
    for _ in range(200):
        h = apply(a, f)
        f = scale(h, 1/norm(h))
    lam = dot(f, apply(a, f))
    require(norm(add(apply(a, f), f, -lam)) < lam*1e-10)
    return lam, f


def quat():
    a = [rng.gauss(0, 1) for _ in range(4)]
    return scale(a, 1/norm(a))


def conj(q):
    return [q[0], -q[1], -q[2], -q[3]]


def qm(q, *args):
    for b in args:
        x, y, z, w = q
        a, d, e, f = b
        q = [x*a-y*d-z*e-w*f, x*d+y*a+z*f-w*e,
             x*e-y*f+z*a+w*d, x*f+y*e-z*d+w*a]
    return q


def ad(q, v):
    return qm(q, [0]+list(v), conj(q))[1:]


def rotation(t, v):
    return [cos(t)] + scale(v, sin(t))


def strips():
    # Original four staples and a freely moving noncommuting temporal connection.
    for m in (1, 2, 4, 7):
        tmin, tmax = -m+1, m
        active = range(tmin, tmax+1)
        for _ in range(6):
            field = {t: quat() for t in range(tmin-1, tmax+2)}
            staples = {t: [quat() for _ in range(4)] for t in active}
            gx = {t: quat() for t in range(tmin-1, tmax+1)}
            gy = {t: quat() for t in gx}
            # U[t] transports a colour at t to the frame at zero.
            U = {0: [1, 0, 0, 0]}
            for t in range(1, tmax+1):
                U[t] = qm(U[t-1], gx[t-1])
            for t in range(-1, tmin-1, -1):
                U[t] = qm(U[t+1], conj(gx[t]))

            def face(t, X):
                return qm(gx[t], X[t+1], conj(gy[t]), conj(X[t]))

            force = {t: [sum(qm(field[t], conj(h))[i] for h in staples[t])
                         for i in (1, 2, 3)] for t in active}
            electric = {t: face(t, field) for t in gx}
            for xi in eye(3):
                def move(left, right):
                    X = field.copy()
                    for t in active:
                        dt = left if t <= 0 else right
                        X[t] = qm(rotation(dt, ad(conj(U[t]), xi)), field[t])
                    return X

                def action(X):
                    magnetic = sum(1-dot(X[t], h) for t in active for h in staples[t])
                    return magnetic + sum(1-face(t, X)[0] for t in gx if t != 0)

                X = move(0.272, -0.718)
                for t in range(tmin, tmax):
                    if t:
                        close(face(t, X)[0], electric[t][0])
                fm = sum(dot(xi, ad(U[t], force[t])) for t in active if t <= 0)
                fp = sum(dot(xi, ad(U[t], force[t])) for t in active if t >= 1)
                fm += dot(xi, ad(qm(U[tmin], conj(gx[tmin-1])),
                                 electric[tmin-1][1:]))
                fp -= dot(xi, ad(U[tmax], electric[tmax][1:]))
                h = 3e-5
                for l, r, pred, sign in [(h, 0, fm, 1), (0, h, fp, -1)]:
                    X, Y = move(l, r), move(-l, -r)
                    close((action(X)-action(Y))/(2*h), pred, 2e-8)
                    close((face(0, X)[0]-face(0, Y)[0])/(2*h),
                          sign*dot(xi, electric[0][1:]), 2e-9)

    # Each of the twelve different plaquettes at a vertex contributes
    # a two-vertex Laplacian.  Test all 36 entries including opposite arms.
    for _ in range(4):
        arms = [quat() for _ in range(6)]
        paths = {(i, j): quat() for i in range(6) for j in range(i+1, 6)
                 if i//2 != j//2}
        expected = [[0.]*6 for _ in arms]
        for (i, j), p in paths.items():
            z = 3*qm(arms[i], p, conj(arms[j]))[0]
            expected[i][i] += z
            expected[j][j] += z
            expected[i][j] = expected[j][i] = -z

        def value(i, j, v, l, r):
            a = list(arms)
            a[i] = qm(rotation(l, v), a[i])
            a[j] = qm(rotation(r, v), a[j])
            return -sum(qm(a[s], H, conj(a[t]))[0] for (s, t), H in paths.items())

        h = 0.00015
        for i in range(6):
            close(sum(expected[i]), 0)
            for j in range(6):
                mixed = fsum(u*w*value(i, j, v, h*u, h*w) for v in eye(3)
                             for u in (-1, 1) for w in (-1, 1))/(4*h*h)
                close(mixed, expected[i][j], 1e-6)
    print("transported strip derivatives and six-arm Hessian passed")


def bessel(j, b):
    # Absolutely convergent power series, I_j(b).
    t = 1.0
    for k in range(1, j+1):
        t *= b/(2*k)
    total = t
    for k in range(1, 300):
        t *= (b*b/4)/(k*(k+j))
        total += t
        if abs(t) < 1e-19*total:
            return total
    raise ArithmeticError("Bessel tail")


def multipliers(b, J):
    I = [bessel(j, b) for j in range(J+3)]
    ratio = [I[j+1]/I[j] for j in range(J+2)]
    k = [2*exp(-b)*I[j+1]/b for j in range(J+1)]
    a = ratio[1]
    w = [0.0]+[(j/b+ratio[j+1]-a)/(j*(j+2)) for j in range(1, J+1)]
    return a, k, w


def characters(z, J):
    u, d = [1.0, 2*z], [0.0, 2.0]
    for _ in range(2, J+1):
        d.append(2*u[-1]+2*z*d[-1]-d[-2])
        u.append(2*z*u[-1]-u[-2])
    return u, d


def simpson(f, a, b, n=512):
    h = (b-a)/n
    return h*(f(a)+f(b)+fsum((4 if i%2 else 2)*f(a+i*h)
                             for i in range(1, n)))/3


def radial_checks():
    J = 58
    for b in (0.025, 0.3, 1., 2., 4., 8., 13.):
        a, k, w = multipliers(b, J)
        require(0 < a < 1)
        l = [x*y for x, y in zip(k, w)]
        l[0] = -fsum((-1)**j*(j+1)**2*l[j] for j in range(1, J+1))
        require(l[0] > 0)
        require(all(0 < v <= 1/((j+2)*b)+1e-13 for j, v in enumerate(w) if j))
        for z in (-1., -.81, -.35, .13, .61, .91, 1.):
            u, d = characters(z, J)
            kval = exp(b*(z-1))
            eval_k = fsum((j+1)*u[j]*k[j] for j in range(J+1))
            eval_l = fsum((j+1)*u[j]*l[j] for j in range(J+1))
            eval_lp = fsum((j+1)*d[j]*l[j] for j in range(J+1))
            minus_delta_l = fsum(j*(j+2)*(j+1)*u[j]*l[j] for j in range(J+1))
            close(eval_k, kval)
            close(minus_delta_l, (z-a)*kval)
            require(eval_l >= -1e-14 and eval_lp >= -1e-14)
            if abs(z) != 1:
                theta = acos(z)

                def integrand(t):
                    return (cos(t)-a)*exp(b*(cos(t)-1))*sin(t)**2

                integral = (simpson(integrand, 0, theta) if z >= a
                            else -simpson(integrand, theta, pi))
                close(eval_lp, integral/(1-z*z)**1.5, 3e-9)
        # Adjoint contraction from a single conditional time link.
        adj = bessel(3, b)/bessel(1, b)
        close(adj, 1-4*a/b)
        require(0 <= adj <= b/(4+b))
    print("radial SU(2) Green kernel, Casimirs and adjoint contraction passed")


def square_transfer(b, J=14):
    # One spatial square.  After tree gauge the Gauss basis is U_j(z).
    # The charge basis is Im(W) U'_j(z)/sqrt(j(j+2)), j>=1.
    # Four different edges contribute four copies of the same multiplier.
    a, k, w = multipliers(b, J)
    scalar = [[0.]*(J+1) for _ in range(J+1)]
    vector = [[0.]*J for _ in range(J)]
    force = [[0.]*(J+1) for _ in range(J)]
    zmat = [[0.]*(J+1) for _ in range(J+1)]
    C = [j*(j+2) for j in range(J+1)]
    D = [[-sqrt(C[j]) if j == i else 0. for j in range(J+1)]
         for i in range(1, J+1)]
    for h in range(1, 81):
        theta = h*pi/81
        z = cos(theta)
        m = exp(b*(z-1)/2)
        weight = 2*sin(theta)**2/81
        u, d = characters(z, J)
        v = [d[j]/sqrt(C[j]) for j in range(1, J+1)]
        for i in range(J+1):
            for j in range(J+1):
                fac = weight*u[i]*u[j]
                scalar[i][j] += fac*m
                zmat[i][j] += fac*z
        for i in range(J):
            for j in range(J):
                vector[i][j] += weight*(1-z*z)*v[i]*v[j]*m
            for j in range(J+1):
                force[i][j] += weight*(1-z*z)*v[i]*u[j]
    # Divide every transfer and differentiated kernel by the very same k0^4.
    k4 = [(x/k[0])**4 for x in k]
    L = diag([w[j]*k4[j] for j in range(1, J+1)])
    T = prod(scalar, diag(k4), scalar)
    B = prod(vector, diag(k4[1:]), vector)
    A = prod(vector, L, vector)
    X = prod(scalar, transpose(D), L, vector)
    # Direct derivative of one of the four electric factors, centred by a.
    delta = prod(scalar, diag([x*y*z for x, y, z in zip(k4, C, w)]), scalar)
    kinetic = prod(scalar, diag([x*y for x, y in zip(k4, C)]), scalar)
    return T, B, A, X, delta, kinetic, D, force, zmat, a


def check_square():
    for b in (.45, 1.4, 2.7, 4.2):
        T, B, A, X, delta, kinetic, D, F, zmat, a = square_transfer(b)
        lam, f = leading(T)
        mu, _ = leading(B)
        q = 6*b/(4+6*b)
        require(0 < mu/lam < q)
        R = times(B, 1/lam)
        U = plus(D, F, -b/2)
        Ff = apply(F, f)
        Uf = apply(U, f)
        err = add(add(Uf, apply(R, Uf), -1), Ff, b)
        require(norm(err) < 5e-9, (b, norm(err)))
        v = list(Ff)
        forces = []
        for _ in range(2000):
            forces.append(b*dot(v, Ff))
            v = apply(R, v)
            if norm(v) < 1e-20:
                break
        require(all(x >= -1e-14 for x in forces))
        close(2*sum(forces)-forces[0], 3*dot(f, apply(zmat, f)), 1e-9)
        close(sum(s*x for s, x in enumerate(forces)),
              dot(f, apply(kinetic, f))/(b*lam), 1e-9)
        close(dot(Uf, apply(A, Uf)), dot(f, apply(delta, f)), 1e-9)

        # Direct differentiated transfer, single and double insertions, and
        # a distinct two-terminal trace for the squared residual.
        n, max_m = 18, 5
        Tp = powers(times(T, 1/lam), n)
        Bp = powers(R, max_m)
        Z = trace(Tp[n])
        true_delta = pair(Tp[n-1], delta)/(Z*lam)
        require(0 < true_delta <= 1-a)
        lag = [mul(Bp[s], F) for s in range(max_m)]
        linear = [-b*pair(Tp[n-1-s], mul(X, lag[s]))/(Z*lam)
                  for s in range(max_m)]
        gram = [[b*b*pair(Tp[n-1-s-t], prod(transpose(lag[s]), A, lag[t]))/(Z*lam)
                 for t in range(max_m)] for s in range(max_m)]
        last = 0
        for m in range(1, max_m+1):
            approx = 2*sum(linear[:m])-sum(sum(row[:m]) for row in gram[:m])
            E = mul(Bp[m], U)
            residual = pair(Tp[n-1-2*m], prod(transpose(E), A, E))/(Z*lam)
            close(true_delta-approx, residual, 1e-9)
            require(-1e-11 < residual < true_delta)
            for _ in range(12):
                p = [rng.uniform(-2, 2) for _ in range(m)]
                h = dot(p, apply([row[:m] for row in gram[:m]], p))
                require(h >= -1e-12)
                require(dot(p, linear[:m])**2 <= h*true_delta+1e-12)
            last = residual
        print(f"one SU(2) square b={b:4.2f}  charge={mu/lam:.7f}  "
              f"delta={true_delta:.8f}  m={max_m} residual={last:.3g}")


def flux_checks():
    # Exact signed derivatives at spectra with arbitrary multiplicities.
    for _ in range(70):
        v = [Fr(1)]+[Fr(rng.randrange(1, 40), 40) for _ in range(10)]
        Q = [Fr(rng.randrange(10, 42), 10) for _ in v]
        dv = [-x*(y-Q[0]) for x, y in zip(v, Q)]
        A = sum(v)
        p = [x/A for x in v]
        dp = [(a-x*sum(dv))/A for x, a in zip(p, dv)]
        X = 1/dot(p, p)
        dX = -2*X*X*dot(p, dp)
        z = [X*x-1 for x in p]
        dz = [dX*x+X*y for x, y in zip(p, dp)]
        eps = sum(x*y*y for x, y in zip(p, z))
        deps = sum(dx*y*y+2*x*y*dy for x, dx, y, dy in zip(p, dp, z, dz))
        phi = [(-2+6*eps)*x-3*(x*x-eps) for x in z]
        require(dot(p, z) == 0 and dot(p, phi) == 0)
        moment = sum(x*y*a for x, y, a in zip(p, phi, Q))
        require(dX*eps+X*deps == X*moment)
        require(dX/X-sum(dv)/A == sum(x*(1+2*y)*a
                                      for x, y, a in zip(p, z, Q))-Q[0])
        pairs = sum(x*y*(w-u)*(2-6*eps+3*(w+u))*(a-b)
                    for x, w, a in zip(p, z, Q) for y, u, b in zip(p, z, Q))
        require(2*moment == -pairs)
    print("signed heat-rank and vacuum-normalized fluxes passed (rational)")


def projection_checks():
    # Strictly positive, noncommuting two-band transfer, translation S^2=I.
    # In the odd subspace use a symmetric time polynomial which annihilates
    # all off-diagonal mass at the two different ratios of its eigenvalues.
    I = eye(4)
    J = [[1]*4 for _ in range(4)]
    S = [I[i ^ 1] for i in range(4)]
    D = times(plus(I, S, -1), Fr(1, 2))
    C = diag([2, 2, 3, 3])
    L = plus(I, [I[i ^ 2] for i in range(4)])
    for b in (Fr(1, 3), Fr(3, 2), Fr(9)):
        T = plus(plus(J, C, b), L, b*b)
        B = plus(C, L, 2*b)
        require(mul(T, S) == mul(S, T) and mul(T, B) != mul(B, T))
        n = 12
        P = powers(T, n)
        Z = trace(P[n])
        m = pair(P[n-1], B)/Z
        A = plus(B, T, -m)
        p = pair(D, P[n])/Z
        dp = n*pair(D, mul(P[n-1], A))/Z
        vi, vd = {}, {}
        for t in range(1, n):
            W = prod(P[t-1], A, P[n-t-1], A)
            vi[t] = trace(W)/Z
            vd[t] = pair(D, W)/Z
            require(vd[t] == (vi[t]-pair(S, W)/Z)/2)
            require(vi[t] >= vd[t] >= 0)
        require(all(vd[k] == vd[n-k] and vi[k] == vi[n-k] for k in vd))
        require(dp**2 <= n*n*p*(1-p)*vi[n//2])
        twist_ratio = pair(S, P[n])/Z
        twist_mean = pair(S, mul(P[n-1], B))/(Z*twist_ratio)
        twist_A = plus(B, T, -twist_mean)
        difference = m-twist_mean
        require(twist_ratio == 1-2*p and 0 < twist_ratio < 1)
        require(2*dp == n*twist_ratio*difference)
        for j in (n//2-2, n//2, n//2+2):
            W = prod(P[j-1], twist_A, P[n-j-1], twist_A)
            cov = pair(S, W)/(Z*twist_ratio)
            require(2*vd[j] == vi[j]-twist_ratio*(cov+difference**2))
            require(twist_ratio*difference**2 <= 2*p*(vi[j]-twist_ratio*cov))
        ratio_sum = (5*b+2*b*b)**2/((2*b+b*b)*(3*b+b*b)-b**4)-2
        filt = {-1: 1/(2-ratio_sum), 0: -ratio_sum/(2-ratio_sum),
                1: 1/(2-ratio_sum)}
        require(sum(filt.values()) == 1)
        val = sum(x*y*vd[n//2+j+k] for j, x in filt.items() for k, y in filt.items())
        require(dp**2 <= n*n*p*val)
        require(val < vd[n//2])
        # The odd trace has two roots. Obtain the diagonal part without
        # eigenvectors by solving the 2 by 2 Hilbert-Schmidt normal equations.
        r = pair(D, T)
        t = pair(D, P[2])
        u = pair(D, A)
        v = pair(D, mul(T, A))
        c0, c1 = (u*t-v*r)/(2*t-r*r), (2*v-r*u)/(2*t-r*r)
        Adiag = plus(times(I, c0), T, c1)
        require(val == pair(D, prod(P[n-2], Adiag, Adiag))/Z)
    print("projected antipodes and exact removal of off-diagonal mass passed (rational)")


def cheb_checks():
    for b in (1, 10, 100, 1000):
        r = sqrt(6*b/(4+6*b))
        gamma = acosh(2/r-1)
        for m in (1, 2, 9, 30, 100, 400):
            den = cosh(m*gamma)
            for j in range(51):
                u = j*r/50
                x = min(1, max(-1, 2*u/r-1))
                y = cos(m*acos(x))/den
                require(abs(y) <= 2*exp(-m*gamma)*(1+2e-15), (b, m, y))
            # Constant at u=1 and coefficient recurrence for small degrees.
            if m <= 30:
                a, c = [1.], [-1., 2/r]
                for _ in range(2, m+1):
                    tmp = add(scale(c, -2)+[0.], [0.]+scale(c, 4/r))
                    a, c = c, add(tmp, a+[0., 0.], -1)
                require(sum(abs(v) for v in c)/den <= 10**m)
                if m <= 9:
                    close(sum(c)/den, 1., 1e-8)
    print("Chebyshev residual and coefficient bounds passed")


def fourier_checks():
    # Midpoint cube with the temporal Fourier variable integrated analytically.
    n = 48
    p = [4*sin(pi*(j+.5)/(2*n))**2 for j in range(n)]
    total, first, c0, c1 = 0., 0., 0., 0.
    for x in p:
        for y in p:
            for z in p:
                sigma = x+y+z
                w = acosh(1+sigma/2)
                r = exp(-w)
                c = 3*sigma*(y+z)/(2*sinh(w)*n**3)
                c0 += c
                c1 += r*c
                total += c*(1+r)/(1-r)
                first += c*r/(1-r)**2
    close(total, 12)
    close(first, 1.5, 3e-7)
    # Independent finite four-dimensional sum; its value is exact by symmetry.
    u = p[::5]
    direct = 3*fsum((y+z)/(x+y+z+t) for x in u for y in u for z in u
                    for t in u)/len(u)**4
    close(direct, 1.5)
    # The cubic change of variables k_j -> 2 sin(k_j/2) makes the
    # sigma shell round.  The Jacobian tends to one uniformly at the origin.
    for h in (.1, .01, .001):
        radius = h/sqrt(1-h)
        radial = simpson(lambda x: x**5/sqrt(1+x*x/4), 0, radius)/(2*pi*pi)
        target = h**6/(12*pi*pi)
        require(1 < radial/target <= (1-h)**(-3)+1e-10)
    print(f"Fourier c0={c0:.9f} c1={c1:.9f} mass={total:.9f} "
          f"first={first:.9f}")



def square_sign_certificate():
    """Rigorous trace enclosures.  No rounded floating input in the bounds."""
    from math import factorial
    S, J, R = 10**78, 36, 85
    # Tail of sum_{k>R} (b/2)^(2k+i)/(k!(k+i)!), simultaneously in i.
    require(2*S*3**(2*R+2) < factorial(R+1)**2 and 9*2 < (R+2)**2)

    def lower_bessel(i, b):
        den = 2**(2*R+i)*factorial(R)*factorial(R+i)
        # Use the same denominator in all summands.
        term = den*b**i//(2**i*factorial(i))
        count = term
        for r in range(1, R+1):
            term = term*b*b//(4*r*(r+i))
            count += term
        return (S*count)//den

    def trace_bounds(b):
        I = [lower_bessel(i, b) for i in range(2*J+2)]
        # d >= I_0 >= I_j.  W bounds the row sum of each full factor.
        d = (I[0]+2+S-1)//S
        W = 5*3**b*d**4
        tail = 5*3**b*Fr(4*3**J, factorial(J))**4

        def finite(side):
            # side=0 is a lower bound. side=1 is an upper bound.
            def round_div(n, m):
                return (n+(m-1)*side)//m

            v = [x+2*side for x in I]
            V = [[max(0, I[abs(i-j)]-I[i+j]+4*side-2)
                  for j in range(1, J+1)] for i in range(1, J+2)]
            K = [x**4 for x in v]
            A = [[round_div(K[i]*x, S**4) for x in V[i-1]]
                 for i in range(1, J+1)]
            B = []
            for i in range(1, J+1):
                data = [(i, 8*v[i]**3*(v[i-1]+v[i+1])),
                        (i+1, K[i]+K[i+1])]
                if i > 1:
                    data.append((i-1, K[i]+K[i-1]))
                B.append([round_div(sum(c*V[k-1][j] for k, c in data), 4*S**4)
                          for j in range(J)])

            def mm(A, B):
                C = transpose(B)
                return [[round_div(sum(x*y for x, y in zip(row, col)), S)
                         for col in C] for row in A]

            P = [diag([S]*J), A]
            L = [None, B]
            for k in range(2, 9):
                P.append(mm(P[-1], A))
            for k in range(2, 15):
                if k <= 8:
                    L.append(mm(B, P[k-1]))
                else:
                    L.append(mm(L[k-8], P[8]))

            def result(n, x, y):
                return Fr(pair(x, y), S*S) + side*n*W**(n-1)*tail

            data = {(n, 0): result(n, P[n//2], P[n//2])
                    for n in [4, 8, 12, 16]}
            for n in [8, 16]:
                data[n, 1] = result(n, L[n//2], P[n//2])
                for s in [2, 4, 6]:
                    data[n, s] = result(n, L[s], L[n-s])
            return data

        lo, hi = finite(0), finite(1)
        for key in lo:
            require(0 < lo[key] <= hi[key])
            require(hi[key]-lo[key] < lo[key]*Fr(1, 10**35), (b, key))
        return lo, hi

    def certificate(b):
        lo, hi = trace_bounds(b)
        p4lo = lo[4, 0]**2/hi[8, 0]
        p4hi = hi[4, 0]**2/lo[8, 0]
        slo = p4lo*(lo[4, 0]*lo[12, 0]/hi[8, 0]**2-1)
        shi = p4hi*(hi[4, 0]*hi[12, 0]/lo[8, 0]**2-1)
        require(1 < p4lo <= p4hi and 0 < slo <= shi)
        if b in (3, 4):
            # Delta(s) = Cov_8(s) - Cov_16(s) - Cov_16(8-s).
            def cv(n, s, i):
                low, high = (lo, hi) if i == 0 else (hi, lo)
                return low[n, s]/high[n, 0]-(high[n, 1]/low[n, 0])**2

            def gap(s, i):
                return cv(8, s, i)-cv(16, s, 1-i)-cv(16, 8-s, 1-i)

            intervals = [(72*gap(2, i)-71*gap(4, 1-i)) for i in range(2)]
            target = (-102, -100) if b == 3 else (684, 686)
            require(target[0] < 10**15*intervals[0] <= 10**15*intervals[1]
                    < target[1], (b, [float(x) for x in intervals]))
            require(gap(4, 0) > 0)
            print("certified filtered covariance difference / 2, b =", b,
                  "in", target, "times 10^-15")
        # Return X_4 - 1 and S_4.
        return p4lo-1, p4hi-1, slo, shi

    for b, target in [(2, (45, 47, 22, 24)), (3, (400, 402, 200, 202)),
                      (4, (468, 469, 234, 235)), (6, (309, 310, 154, 155))]:
        xl, xh, sl, sh = certificate(b)
        require(target[0] < 10**8*xl <= 10**8*xh < target[1])
        require(target[2] < 10**8*sl <= 10**8*sh < target[3])
    print("certified one-square X4 and S4 rise then fall (integer enclosures)")



def weak_square_check():
    """Floating, independent trend check only.  The sign proof is analytic."""
    s = (3-2*sqrt(2))**2

    def avg(y):
        return (Fr(5, 8)*y*(1+y)/(1-y)**2+
                (15/16-1/sqrt(2))*y/(1-y))

    close(s+1/s, 34)
    coeff = 4*(avg(s*s)-avg(s**4))
    expected = (1-s)**2*s**3*(3+s**8)/(4*(1-s**8)**2)
    previous = None
    for b in (16, 32, 64, 128):
        J = int(5*sqrt(b))+3
        ind = range(1, J+1)
        g = bessel(1, b)
        I = [bessel(i, b)/g for i in range(2*J+2)]
        V = [[I[abs(i-j)]-I[i+j] for j in ind] for i in range(1, J+2)]
        k = [x**4 for x in I]
        A = [scale(V[i-1], k[i]) for i in ind]
        B = []
        for i in ind:
            row = scale(V[i-1], 2*I[i]**3*(I[i+1]+I[i-1]))
            row = add(row, V[i], (k[i]+k[i+1])/4)
            if i > 1:
                row = add(row, V[i-2], (k[i]+k[i-1])/4)
            B.append(row)
        lam, _ = leading(A)
        A, B = times(A, 1/lam), times(B, 1/lam)
        P = powers(A, 4)
        Z8 = pair(P[4], P[4])
        m = pair(mul(B, P[3]), P[4])/Z8
        C = times(plus(B, A, -m), b)
        D = prod(A, C, A)
        Dsharp = times(plus(plus(times(D, 34), mul(P[2], C), -1),
                            mul(C, P[2]), -1), 1/32)

        def cov(E):
            U = mul(A, E)
            return pair(U, U)/Z8

        X2 = trace(P[2])**2/trace(P[4])
        ratio = b*log(X2*(1-s*s)/(1+s*s))/coeff
        plain, filtered = cov(D)/expected, cov(Dsharp)*b*b/expected
        require(plain > 1 and ratio > 1 and filtered > 0)
        if previous is not None:
            require(plain < previous[0] and ratio < previous[1])
            require(.4 < filtered/previous[2] < 1.8)
        previous = plain, ratio, filtered
        print(f"weak square b={b:3}: b^2 V/L={plain:.6f} "
              f"b^4 Vsharp/L={filtered:.6f} log-X slope ratio={ratio:.6f}")
    require(abs(plain-1) < .05 and abs(ratio-1) < .05)


def shear_checks():
    # An exact pigeonhole test of the largest uniform one-shift weight.
    for q in range(2, 64):
        for _ in range(12):
            a = Fr(rng.randrange(1, 32000), 32000)
            minimum = min(abs(m*a-round(m*a)) for m in range(1, q))
            require(q*minimum <= 1)
        require(min(min(m, q-m) for m in range(1, q)) == 1)
    t = 2**.25
    for _ in range(100):
        m = [rng.randrange(-40, 41) for _ in range(3)]
        H = max(abs(x) for x in m)
        if H == 0:
            continue
        a = dot(m, [t, t*t, t**3])
        p = round(a)
        # Norm of (-p + u*t + v*t^2 + w*t^3) lies in Z and is nonzero.
        u, v, w = m
        x, y = p*p+2*v*v-4*u*w, -2*p*v-u*u-2*w*w
        require(x*x-2*y*y != 0)
        require(abs(a-p) >= (10*H)**(-3))
    require(Fr(3994089, 125000)+Fr(363, 250*31) < 32)
    print("single-shift coverage, algebraic norm and scale-32 constants passed")



def exact_filter():
    # A Laurent polynomial modulo s^2-34*s+1.  P*(s^i)=0 for i=1,2,3,
    # and the first derivative also vanishes at the nearest frequency.
    def power(n):
        a, b = 1, 0
        for _ in range(abs(n)):
            a, b = (-b, a+34*b) if n > 0 else (34*a+b, -a)
        return a, b

    def coeffs(values):
        c = {0: Fr(1)}
        for v in values:
            new = {}
            for j, x in c.items():
                for h, y in [(-1, -1), (0, v), (1, -1)]:
                    new[j+h] = new.get(j+h, Fr(0))+x*y/(v-2)
            c = new
        return c

    c = coeffs([34, 34, 1154, 39202])
    require(len(c) == 9 and sum(c.values()) == 1)
    for j in [-3, -2, -1, 1, 2, 3]:
        for h in range(2):
            require(sum(y*power(k*j)[h] for k, y in c.items()) == 0)
            if abs(j) == 1:
                require(sum(k*y*power(k*j)[h] for k, y in c.items()) == 0)
    # Independent exact first-order check on a rational geometric spectrum.
    # Multiplication here is in dual numbers modulo epsilon^2.
    n = 6
    r = Fr(1, 2)
    lam = [r**j for j in range(n)]
    G = diag(lam)
    D = [[j-i if abs(j-i) == 1 else 0 for j in range(n)] for i in range(n)]
    G1 = [[Fr(1+i+j, 5) if abs(i-j) <= 2 else Fr(0)
           for j in range(n)] for i in range(n)]

    def half_commutator(a):
        return times(plus(mul(D, a), mul(a, D), -1), Fr(1, 2))

    def dual(a, b):
        return mul(a[0], b[0]), plus(mul(a[0], b[1]), mul(a[1], b[0]))

    H, H1 = half_commutator(G), plus(half_commutator(G1), G1, -1)
    zero = times(G, 0)
    P = [(eye(n), zero)]
    for _ in range(8):
        P.append(dual(P[-1], (G, G1)))
    c = coeffs([r**j+r**(-j) for j in (1, 1, 2, 3)])
    W0 = W1 = zero
    for j, x in c.items():
        T0, T1 = dual(dual(P[4+j], (H, H1)), P[4-j])
        W0, W1 = plus(W0, T0, x), plus(W1, T1, x)
    require(W0 == zero)
    require(W1 == diag([-G1[j][j]*lam[j]**8 for j in range(n)]))
    print("nine coefficients and first-order suppression passed (rational)")


if __name__ == "__main__":
    strips()
    radial_checks()
    check_square()
    flux_checks()
    projection_checks()
    cheb_checks()
    fourier_checks()
    square_sign_certificate()
    shear_checks()
    weak_square_check()
    exact_filter()
    print(f"{checks} assertions passed")

