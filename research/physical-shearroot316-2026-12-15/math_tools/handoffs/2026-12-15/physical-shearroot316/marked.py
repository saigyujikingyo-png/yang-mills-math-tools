"""Independent finite checks for Marked.md. Run with python3 -IB."""
from cmath import exp as cexp, sinh as csinh, cosh as ccosh
from fractions import Fraction as Q
from math import (asin, cos, exp, fsum, log, log1p, pi, sin, sinh, sqrt,
                  tau, remainder)


def close(a, b, eps=1e-10):
    assert abs(a-b) <= eps*(1 + abs(a) + abs(b)), (a, b)


def period_changes():
    tested = 0
    for b in (Q(0), Q(1, 7), -Q(1, 5), Q(4, 31)):
        x, y = 1+b, 1-b
        for t in (Q(1, 2), Q(23, 119), Q(5, 21), Q(4), Q(7, 3)):
            for modulus in range(1, 20):
                for j in range(modulus):
                    u = Q(j, modulus)
                    p, d = u.numerator, u.denominator
                    v = pow(p, -1, d) if d != 1 else 0
                    a = (1-v*p)//d
                    assert a*d + p*v == 1
                    # Convert the actual two vectors to diagonal coordinates.
                    A = (1, b)
                    B = (t*(b-1)+u, t*(1-b)+u*b)
                    def diag(i, k):
                        r, s = (i*A[h]+k*B[h] for h in range(2))
                        return r+s, s-r
                    U, V = x/d, 2*t*d*y
                    assert diag(a, v) == (U, V*(Q(v, d)-1/(2*t*d*d)))
                    assert diag(-p, d) == (0, V)
                    assert U*V/2 == A[0]*B[1]-A[1]*B[0] == t*(1-b*b)
                    tested += 1
    return tested


def fourier_rows():
    # Tuples are (X,Y,m). Multiple Y can have the same integer exponential.
    records = [(1., 0., 0)]*40
    for m in (1, 3, 11):
        for j, y in enumerate((.29, .29+tau, 4.7, -1.8, 17.4)):
            x = (9+j%3)/7
            records.extend([(x, y, m), (x, -y, -m)])
    K = 1.4
    tested, alias, phase = 0, 0, 0
    for t in (.037, sqrt(2)/9, 1/7, .5, 1., 3/2):
        def trace(u):
            return sum(cexp(t*(K-x-1j*(y+tau*m))+1j*tau*m*u)
                       for x, y, m in records)
        for d in range(1, 27):
            raw = [trace(j/d) for j in range(d)]
            assert all(abs(w.imag) < 1.e-12 and w.real > 0 for w in raw)
            for m in (-11, -3, 1, 3, 11):
                B = cexp(-t*K+1j*tau*m*t)*sum(
                    w*cexp(-1j*tau*m*j/d) for j, w in enumerate(raw))/d
                wanted = sum(cexp(-t*(x+1j*y)+1j*tau*(m-n)*t)
                             for x, y, n in records if (n-m) % d == 0)
                close(B, wanted)
                direct = [(x, y) for x, y, n in records if n == m]
                B0 = sum(cexp(-t*(x+1j*y)) for x, y in direct)
                if d > 22:
                    close(B, B0)
                elif abs(B-B0) > 1.e-6:
                    alias += 1
                tested += 1
        for m in (1, 3, 11):
            A, B = 0., 0j
            for x, y, n in records:
                if n != m:
                    continue
                old = A - abs(B)
                A += exp(-t*x)
                B += cexp(-t*(x+1j*y))
                assert A - abs(B) >= old - 1.e-12
            for j in range(17):
                u = j/17
                phi = tau*m*(u-t)
                loss = fsum(exp(-t*x)*(1-cos(t*y-phi))
                            for x, y, n in records if n == m)
                close(loss, A-(cexp(1j*phi)*B).real)
                assert loss+1.e-11 >= A-abs(B)
                phase += 1
    return tested, alias, phase


def simpson(fun, a, b, n):
    assert not n % 2
    h = (b-a)/n
    return (fun(a)+fun(b)+fsum(
        (4 if j % 2 else 2)*fun(a+h*j) for j in range(1, n)))*h/3


def real_measure():
    tested = 0
    for rho in (.125, 1., 3.7):
        for k in (-8., -2., -1.1, -.8, -.3, 0., .15, .9, 1.25, 7.4):
            b = rho*k
            density = (log(abs((b+rho)/(b-rho)))/(pi*pi*b)
                       if b else 2/(pi*pi*rho))
            def integrand(v):
                return rho*sin(v)/(pi*pi*(b*b+rho*rho-2*b*rho*cos(v)))
            close(density, simpson(integrand, 0, pi, 4096), 2.e-10)
            tested += 1
    # Four equal pieces by b -> -b and b/rho -> rho/b.
    # In one piece b/rho=tanh u turns the logarithm into 2u.
    piece = simpson(lambda u: 4*u/sinh(2*u) if u else 2., 0, 25, 4096)
    close(4*piece/(pi*pi), 1.)
    return tested


def cutoff(s, low, high):
    # C^2 monotone cutoff, with first and second derivatives.
    w = high-low
    if s <= low:
        return 1., 0., 0.
    if s >= high:
        return 0., 0., 0.
    u = (s-low)/w
    return ((1-u)**3*(1+3*u+6*u*u),
            -30*u*u*(1-u)**2/w,
            -60*u*(1-u)*(1-2*u)/w**2)


def cell_laplacian():
    count = edge = 0
    # Normalise coordinates by t. The exact interior Laplacian is exp(-x).
    def v(x, y):
        return exp(-x)*(1-cos(y)) if 0 < y < tau else 0.
    h = .0004
    for x in (.01, .3, 1., 2., 5.):
        for j in range(1, 101):
            y = tau*j/101
            lap = (v(x+h,y)+v(x-h,y)+v(x,y+h)+v(x,y-h)-4*v(x,y))/h**2
            close(lap, exp(-x), 1.e-7)
            count += 1
        for y in (0., tau):
            for shift in (-h, h):
                assert abs(v(x, y+shift)/shift) < h
                edge += 1
    for t in (.001, .03, .08):
        for ystar in (-104., .33, 4.8, 158.):
            for phi in (-1., 0., .3, 2., 25.):
                lo = ((t*ystar-1-phi)//tau*tau+phi)/t
                hi = (((t*ystar+1-phi)//tau+1)*tau+phi)/t
                assert lo <= ystar-1/t and hi >= ystar+1/t
                assert ystar-lo <= (1+tau)/t and hi-ystar <= (1+tau)/t
                count += 1
    return count, edge


def green(z, alpha, xs):
    # z is measured from the target height. log1p avoids deep cancellation.
    P = csinh(alpha*z)
    a = sinh(alpha*xs)
    val = .5*log1p(-4*a*P.real/abs(P+a)**2)
    der = 2*a*alpha*ccosh(alpha*z)/((P-a)*(P+a))
    return val, der


def half_strip():
    near = far = 0
    # Independent mean-value test across the single simple zero.
    for alpha, xs in ((.07, 2.), (.13, 1.5), (.4, 1.), (6., 1.2)):
        for rad in (.02, .05, .1):
            mean = fsum(green(xs+rad*cexp(1j*tau*j/1000), alpha, xs)[0]
                        for j in range(1000))/1000
            close(mean, log(rad*alpha*ccosh(alpha*xs).real/
                            (2*sinh(alpha*xs))), 3.e-10)
    angle = lambda y: abs(remainder(y, pi))
    delta = 1/100
    lam = pi/(pi-2*delta)
    assert 16 > lam*lam
    for ys in (-7*pi+.099, -pi/2, -.15, 0., .101, 2*pi+.03, 42.7):
        low, high = ((.02, .05) if angle(ys) >= .1 else (.16, .20))
        for x in (1., 1.5, 2., 4., 21.):
            for j in range(1, 50):
                for sign in (-1, 1):
                    w = low+(high-low)*j/50
                    y = ys+sign*w
                    assert angle(y) >= .05 and w < pi/12
                    g, dg = green(complex(x, sign*w), 6., 1.5)
                    _, hp, hpp = cutoff(w, low, high)
                    lap_f = hpp*g-2*sign*hp*dg.imag
                    lap_v = (16-lam*lam)*exp(-4*x)*sin(lam*(y % pi-delta))
                    assert g < 0 and lap_v > 0 and lap_f+1.e9*lap_v > 0
                    near += 1
    lam = pi/(4.5-.05)
    assert 1-lam*lam > 0
    for t in (1.e-5, .0003, .002, .01, .04):
        for x in (1., 2., 4., 1/t, 3/t, 10/t):
            for xs in (1., 2., 3.):
                for j in range(1, 50):
                    w = .25+.25*j/50
                    g, dg = green(complex(x, w/t), 2*t, xs)
                    _, hp, hpp = cutoff(w, .25, .5)
                    lap_f = hpp*t*t*g - 2*hp*t*dg.imag
                    lap_v = (1-lam*lam)*t*t*exp(-t*x)*sin(lam*(w-.05))
                    assert abs(g)+abs(dg.imag)/t <= 500*t*exp(-2*t*x)
                    assert g < 0 and lap_v > 0 and lap_f+1.e6*t*lap_v > 0
                    far += 1
    return near, far


def all_phase_check(points, t):
    # Every excluded angle is one arc on R/(pi Z). Maximise its weight
    # over arbitrary rotations by sliding the two endpoints cyclically.
    pairs = sorted(((t*y) % pi, exp(-2*t*x)) for x, y in points)
    weight = fsum(w for _, w in pairs)
    second = sum(w*cexp(-2j*u) for u, w in pairs)
    assert abs(second) <= weight/10
    width = 2*asin(1/3)
    n = len(pairs)
    pairs += [(u+pi, w) for u, w in pairs]
    end = 0
    heaviest = current = 0.
    for j in range(n):
        while end < j+n and pairs[end][0]-pairs[j][0] <= width:
            current += pairs[end][1]
            end += 1
        heaviest = max(current, heaviest)
        current -= pairs[j][1]
    assert weight-heaviest >= weight/5


def packet():
    # One m=-1 family with |b|=exp(-gamma*n); never form a tiny b.
    checked = 0
    for n in (64, 128, 256):
        for gamma in (1., 3.):
            size = n*n
            rad = exp((-gamma*n+log(.1)-log(n)/2)/size)
            points = []
            for j in range(size):
                angle = (pi/2+tau*j)/size
                x = 1+n*(1-rad*cos(angle))
                y = -n*rad*sin(angle)
                points.append((x,y))
            count = sum(abs(y)<=pi+.2 and abs(remainder(y, pi))>=.01
                        for x,y in points)
            assert count >= n/2
            for t in (.125, .25, .5, 1.):
                A = fsum(exp(-t*x) for x,y in points)
                B = sum(cexp(-t*(x+1j*y)) for x,y in points)
                close(B, size*exp(-t*(1+n)), 5.e-9)
                band = fsum(exp(-t*x) for x,y in points if .05<=abs(y)*t<=4.5)
                assert band >= .01*n/t and A-abs(B) >= .01*n/t
                all_phase_check(points, t)
                checked += 1
    return checked


if __name__ == '__main__':
    print("integer changes of basis", period_changes())
    print("Fourier rows, aliases, phase losses", fourier_rows())
    print("Poisson densities plus mass one", real_measure())
    print("period cells and edge checks", cell_laplacian())
    print("half-strip source means 12, fixed and moving cutoffs", half_strip())
    print("Packet bands, single-mark losses and all angular rotations", packet())
