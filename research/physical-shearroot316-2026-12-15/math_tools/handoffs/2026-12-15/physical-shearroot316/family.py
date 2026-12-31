"""Branch416 的有限离线检验。只用标准库，无文件写入。"""
from cmath import exp as cexp, log as clog, sqrt as csqrt
from fractions import Fraction as Q
from itertools import product
from math import acos, ceil, cos, exp, floor, fsum, log, log1p, pi, sqrt


def close(a, b, tol=1e-10):
    assert abs(a - b) <= tol * (1 + abs(b)), (a, b)


def geometry():
    areas = seams = 0
    for den in range(2, 17):
        for s, b in product([Q(j, den) for j in range(1, den)],
                            [Q(k, den) for k in range(den)]):
            v = s * (1-b)
            a, c, d, beta = 1-v/2, v/2, v/2, b+v/2
            assert min(a, c, d, beta) > 0
            assert (a+c, beta-d) == (1, b)
            assert (a-c, beta+d) == (1-v, b+v)
            assert (2*a*2*d + 2*c*2*beta)/2 == s*(1-b*b)
            assert s.denominator*(1-v) == s.numerator*b + s.denominator - s.numerator
            areas += 1
    for q in range(1, 17):
        for j, ell, b in product(range(q), range(1, 2*q+1), [Q(-1, 7), Q(0), Q(1, 6)]):
            u, t = Q(j, q), Q(ell, q)
            p, d = u.numerator, u.denominator
            v = pow(p, -1, d) if d != 1 else 0
            a = (1-v*p)//d
            assert a*d+p*v == 1
            x, y = 1+b, 1-b
            A, B = (x, -y), (u*x, (2*t-u)*y)
            new_a = tuple(a*i+v*k for i, k in zip(A, B))
            new_b = tuple(-p*i+d*k for i, k in zip(A, B))
            phi = Q(v, d) - 1/(2*t*d*d)
            assert new_a == (x/d, phi*2*t*d*y)
            assert new_b == (0, 2*t*d*y)
            assert B[::-1] == ((2*t-u)*y, (2*t-(2*t-u))*x)
            assert q % (2*t-u).denominator == 0
            seams += 1
    return areas, seams


def real_lattice():
    # A=(6,3), C=(3,6), D=(C-A)/3. Coordinates (i,j)=(y mod 3, 2y-x).
    # A/3 shifts i by one, D advances j by three and shifts i by one.
    def shift(x, n):
        n %= 3
        return ((x << n) | (x >> (3-n))) & 7

    def edge(x, y):
        return 1 << (3 - (x ^ y).bit_count())

    rows = list(range(8))
    weights = [[edge(a, b) for b in rows] for a in rows]
    plus = [shift(a, 1) for a in rows]
    states = list(product(rows, repeat=2))
    transfer = [[weights[b][d]*weights[plus[a]][d] if b == c else 0
                 for c, d in states] for a, b in states]
    perm = [[8*shift(a, j)+shift(b, j) for a, b in states] for j in range(3)]
    for p in perm:
        assert all(transfer[p[u]][p[v]] == transfer[u][v]
                   for u, v in product(range(64), repeat=2))

    def multiply(A, B):
        cols = list(zip(*B))
        return [[sum(x*y for x, y in zip(r, c)) for c in cols] for r in A]

    def direct(ell, j):
        # Enumerate every spin history on the quotient without a time cut.
        off = (ell+j) % 3
        rot = perm[off]
        count = 0
        for row in product(rows, repeat=3*ell):
            ext = rot[8*row[0]+row[1]]
            w = row + (ext//8, ext%8)
            z = 1
            for i in range(3*ell):
                z *= weights[w[i]][w[i+1]] * weights[plus[w[i]]][w[i+2]]
            count += z
        return count

    cube = multiply(transfer, multiply(transfer, transfer))
    W = [[r[perm[1][i]] for i in range(64)] for r in cube]
    P = W
    n = 0
    for ell in (1, 2):
        for j in range(3):
            assert sum(P[i][perm[j][i]] for i in range(64)) == direct(ell, j)
            n += 1
        P = multiply(P, W)
    assert P == multiply(cube, multiply(cube, cube))
    return n


def joint_labels():
    fourier = reflection = 0
    lifts = [(-.3+.7j, 2), (-.3+.7j+2j*pi, -3), (-.3+.7j-6j*pi, 6),
             (-.72-.6j, -1), (-.72-.6j+4j*pi, 3)]
    for q in range(2, 26):
        for L in (1, 7, 5*q-1, 6*q+3):
            def val(j):
                return sum(cexp((L*s+2j*pi*m*j)/q) for s, m in lifts)

            traces = [val(j) for j in range(q)]
            for k in range(q):
                a = sum(v*cexp(-2j*pi*k*j/q) for j, v in enumerate(traces))/q
                b = sum(cexp(L*s/q) for s, m in lifts if m % q == k)
                close(a, b)
                fourier += 1
            close(traces[(2*L) % q], sum(cexp(L*(s+4j*pi*m)/q) for s, m in lifts))
            reflection += 1
        for group in (lifts[:3], lifts[3:]):
            r = cexp(group[0][0])
            direct = sum(cexp(-s/q)-cexp(-(s+4j*pi*m)/q) for s, m in group)
            s0 = clog(r)
            aux = sum(cexp(-2j*pi*round((s-s0).imag/(2*pi))/q)
                      * (1-cexp(-4j*pi*m/q)) for s, m in group)
            close(direct, cexp(-s0/q)*aux)
            reflection += 1
    return fourier, reflection


def cutoff_and_jensen():
    # C^2 cutoff 1-10u^3+15u^4-6u^5, u=2X/D-1 on the transition interval.
    lap = jensen = 0
    for xstar, ratio, i, y in product([1., 2., 5.], [9., 12., 40.],
                                     range(1, 100), [-90., -1., 0., 2., 10.]):
        D = xstar*ratio
        x, u = D*(1+i/100)/2, i/100
        g = -.5*log1p(4*x*xstar/((x-xstar)**2+y*y))
        gx = (x-xstar)/((x-xstar)**2+y*y) - (x+xstar)/((x+xstar)**2+y*y)
        chi1 = -60*u**2*(1-u)**2
        chi2 = -240*u*(1-u)*(1-2*u)
        assert abs(chi1) <= 4 and abs(chi2) <= 60
        assert g <= 0 and -g <= 16*xstar/D and abs(gx) <= 11*xstar/D**2
        assert chi2*g/D**2 + 2*chi1*gx/D + 2*550*xstar/D**3 >= 0
        lap += 1
    # z_j(b)=E-a b^(1/n) exp(2 pi i j/n). On a circle all n sheets combine
    # into a single angle integral. Midpoint quadrature stays away from the pole.
    for n, E, level, ratio in product([3, 11, 35, 80], [7., 16., 50.],
                                      [.55, .79], [1.05, 1.18, 2.]):
        a = E-1
        zstar = E-a*level
        target = -n*log(level)
        assert .5*n*log1p(4*E*zstar/(E-zstar)**2) >= target
        D = max(9*zstar, E*ratio)
        def psi(z):
            x = z.real
            u = max(0., min(1., 2*x/D-1))
            chi = 1-10*u**3+15*u**4-6*u**5
            g = -.5*log1p(4*x*zstar/abs(z-zstar)**2)
            return chi*g + 550*zstar/D**3 * max(D-x, 0)**2
        steps = 1024
        circle = fsum(psi(E-a*cexp(2j*pi*(j+.5)/steps)) for j in range(steps))/steps
        assert n*(circle-psi(E)) >= target-1e-8
        jensen += 1
    return lap, jensen


def packet():
    samples = 0
    for n, gamma, angle in product([200, 400, 800, 1600], [.5, 1., 3.], [.1, 2., 4.]):
        m, D = n*n, log(n)**(4/3)
        radius = exp((log(.1)-.5*log(n)-gamma*n/2)/m)
        half_arc = acos((n+1-D)/(n*radius))
        phase = (pi/2+angle)/(2*pi)
        upper = m*half_arc/(2*pi)
        count = floor(upper-phase)-ceil(-upper-phase)+1
        assert .2 < count/(n**1.5*sqrt(D)) < .8
        if n == 200:
            direct = sum(1+n*(1-radius*cos(2*pi*(k+phase)/m)) < D for k in range(m))
            assert count == direct
        samples += 1
    return samples


def infinite_sheets():
    total = 0
    for b, t in product([.13, -.27, .27+.18j, -.33+.09j], [.7, 1., 2., 4.]):
        start = -clog(b)
        lhs = sum(cexp(-t*csqrt(start+2j*pi*k)) for k in range(-2400, 2401))
        rhs = sum(t/(2*sqrt(pi)*j**1.5)*exp(-t*t/(4*j))*b**j for j in range(1, 80))
        close(lhs, rhs, 1e-11)
        total += 1
    return total


if __name__ == "__main__":
    print("exact rational areas and bases", geometry())
    print("exact spin lattice shifts", real_lattice())
    print("Fourier sectors and reflected lifts", joint_labels())
    print("cutoff Laplacian and Jensen tests", cutoff_and_jensen())
    print("Packet window counts", packet())
    print("infinite-sheet sums", infinite_sheets())
