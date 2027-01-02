"""WH · independent deterministic checks. No Wilson simulation or rigorous quadrature."""
from itertools import product
from math import exp, fsum, log, pi, sqrt


def normalize(items):
    total = fsum(items.values())
    return {k: v / total for k, v in items.items()}


def info(p, left, right):
    a, b, joint = {}, {}, {}
    for k, w in p.items():
        x, y = left(k), right(k)
        a[x] = a.get(x, 0.) + w
        b[y] = b.get(y, 0.) + w
        joint[x, y] = joint.get((x, y), 0.) + w
    return fsum(w * log(w / (a[x]*b[y])) for (x, y), w in joint.items())


def gaussian_check():
    # A has variable norm. Conditional on A, X and Y are independent.
    signs = (-1, 1)
    beta = .7
    p = normalize({(x, a, y): exp(.24*x + 1.6*x*a - .15*y + 2*beta*a*y)
                   for x, a, y in product(signs, (-1, 0, 1), signs)})
    px = {x: fsum(v for (i, _, _), v in p.items() if i == x) for x in signs}
    ix = lambda k: k[0]
    iy = info(p, ix, lambda k: k[2])
    ia = info(p, ix, lambda k: k[1])
    r, s = 2., 16*beta**2/2.
    mark = lambda a, y: sqrt(r/2)*y + sqrt(s/2)*a
    for z in (-4., .53, 3.):
        q = normalize({(x, a, y): w*exp(-.5*(z-mark(a, y))**2)
                       for (x, a, y), w in p.items()})
        assert abs(info(q, lambda k: k[:2], lambda k: k[2])) < 1e-13

    def scan(r, s, step, bridge=False, reveal=False):
        # Integrate against a standard normal, tilting the signal terms.
        n = round(12/step)
        mesh = [(i*step, step*exp(-.5*(i*step)**2)/sqrt(2*pi))
                for i in range(-n, n+1)]
        mesh1 = mesh if r and not reveal else [(0., 1.)]
        mesh2 = mesh if s and not bridge else [(0., 1.)]
        total = mi = advantage = 0.
        for label in signs if reveal else (None,):
            atoms = []
            for (x, a, y), w in p.items():
                if label and y != label:
                    continue
                u = mark(a, y) if bridge else sqrt(r)*y
                v = 0. if bridge else sqrt(s)*a
                atoms.append(((x+1)//2, a, w*exp(-.5*(u*u+v*v)), u, v))
            for (z, dz), (t, dt) in product(mesh1, mesh2):
                m, f = [0., 0.], [0., 0.]
                for i, a, w, u, v in atoms:
                    weight = w*exp(z*u+t*v)
                    m[i] += weight
                    f[i] += weight*a
                mass = sum(m)
                total += dz*dt*mass
                mi += dz*dt*sum(m[i]*log(m[i]/(mass*px[x])) for i,x in enumerate(signs))
                advantage += dz*dt*m[0]*m[1]/mass*(f[0]/m[0]-f[1]/m[1])**2
        assert abs(total-1) < 2e-12
        return mi, advantage

    ib = scan(r, s, .2, bridge=True)[0]
    ir = scan(r, 0., .2)[0]
    irs, adv = scan(r, s, .2)
    check = scan(r, s, .25)[0]
    assert abs(check-irs) < 1e-8
    iys = scan(0., s, .2, reveal=True)[0]
    assert ir < iy < ib < irs < iys < ia
    assert 0 < 2*(irs-ir) - 2*(iy-ir) < 2*(iys-iy)
    delta = .0005
    deriv = (scan(r, s+delta, .2)[0]-scan(r, s-delta, .2)[0]) / (2*delta)
    assert abs(2*deriv-adv) < 1e-8
    print('Gaussian check, I(X; OY), I(X; Y), I(X; L), I(X; pair), I(X; Y, OA), I(X; A)')
    print(' '.join(f'{v:.9f}' for v in (ir, iy, ib, irs, iys, ia)))
    print(f'tail={2*(iy-ir):.9f} replacement={2*(irs-ir):.9f} derivative error={abs(2*deriv-adv):.3g}')


def projection_check():
    # Two sign links, gauge flips both. Counting measure, one physical bit.
    states = list(product((-1, 1), repeat=2))
    ids = range(len(states))
    mm = lambda a,b: [[sum(a[i][k]*b[k][j] for k in ids) for j in ids] for i in ids]
    trace = lambda a: sum(a[i][i] for i in ids)
    ident = [[int(i == j) for i in ids] for j in ids]
    def power(a, k):
        result = ident
        for _ in range(k):
            result = mm(result, a)
        return result
    p = [[.5 if x[0]*x[1]==y[0]*y[1] else 0. for y in states] for x in states]
    for beta in (.5, 1., 2.):
        m = [[exp(beta*(a*c+b*d+.3*(a*b+c*d))) for c,d in states] for a,b in states]
        # Perron vector is gauge-invariant. Compute leading root on the two orbits.
        a,b = (m[0][0]+m[0][3], m[0][1]+m[0][2])
        d = m[1][1]+m[1][2]
        root = .5*(a+d+sqrt((a-d)**2+4*b*b))
        B = [[v/root for v in row] for row in m]
        T, B2 = mm(B, p), mm(B, B)
        for half in (2, 3, 5):
            Tk = power(T, half-1)
            zn = trace(power(T, 2*half))
            zk = trace(Tk)
            q = {(x,u,v): Tk[x][u]*B2[u][v]*Tk[v][x]/zn for x,u,v in product(ids, repeat=3)}
            assert abs(fsum(q.values())-1) < 1e-12
            envelope = 0.
            for (x,u,v), w in q.items():
                e = Tk[x][x]*sqrt(Tk[u][u]*Tk[v][v])*B2[u][v]/zn
                assert w <= e + 1e-13
                envelope += e
            assert envelope <= zk*zk/zn + 1e-12
            mutual = info(q, lambda k:k[0], lambda k:k[1:])
            assert mutual <= log(envelope)+1e-12
    print('projection and product envelopes: 9 cases passed')


if __name__ == '__main__':
    gaussian_check()
    projection_check()
