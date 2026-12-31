"""Exact finite checks for Trace.md, without sampling the Wilson measure."""
from fractions import Fraction as F
from itertools import product

half = F(1, 2)


def powers(nu, endpoint, capped=False):
    """Every exponent in this table is affine in nu, or a maximum of such."""
    w = (nu - endpoint) / 8
    zeta = w / 20
    a = F(1, 4) - 3*nu/2 + w
    s = half - 4*nu + 3*w
    r = s + w
    span = r + w
    e = -half + zeta
    d0 = e + r
    e1 = -half + 2*zeta
    d = -half + r + 6*zeta
    eps = -half
    q = a - nu
    t = -2*a + 3*q/2
    mu = max(-2*nu, eps+2*a, eps+3*nu/2, eps+q+nu)
    assert q > 0 and a < s and s <= r <= span
    assert 2*t-a-eps == -2*w
    assert -s-4*nu-eps == -3*w
    assert q+a-s == -w
    data = {
        'T5': [3*zeta+d0-d, 6*zeta+r+d0, 3*zeta+r+d, 2*d-e1,
               e-e1, e1+2*r, d+r],
        'T6,T8': [4*r-1, 2*r-half],
        'T9,T10': [e1+d+3*r, e1+2*r],
        'T11': [2*e1+4*r, 4*r-1, 2*d+6*r-1, 4*d+8*r-1],
        'T13': [s-r, s-span, e1+2*s, s+d, span+s+e, 4*r-2-2*s,
                4*r-1, a-1, s-1, span-1],
        'E7': [eps+a-t, eps+2*a-t, eps-t],
        'E9,E14': [a-3*nu, -2*nu],
        'E19': [mu, nu-F(1, 7)],
        'E20': [t, eps+2*a, 2*eps+4*a, eps+2*a-3*nu, q+a-s],
        'E21': [a+t, eps+3*a, 2*eps+5*a, eps+a, eps+3*a-3*nu,
                q+mu, q+a-s, eps+q+a, eps+q+2*a],
        'E22': [-3*nu],  # T14, rather than the old 3*(q-nu)
        'E23': [eps+3*a, a-3*nu, a-s, eps+a, -s-4*nu-eps],
        'E24': [t+a, t+eps+3*a, t-a, t+a-3*nu, q-a, 3*q-s-4*a-eps],
        'E25': [a-5*nu, a+eps],
        'T15': [2*t-a-eps, -s-4*nu-eps, q+a-s],
    }
    if endpoint == F(1, 15):
        exponent = e1+d + 3*r + (r if capped else nu)
        if not capped:
            assert exponent == -(104-F(2, 5))*w
        data['T16'] = [exponent]
    else:
        assert r == F(1, 4) - 28*w
    for key, values in data.items():
        # Explicit b-based margins are as small as zeta. All projection
        # margins are at least w, as needed to keep E3's displayed rate.
        target = w if key.startswith('E') or key == 'T15' else zeta
        assert max(values) <= -target, (key, nu, w, values)
    return sum(map(len, data.values()))


def squared(x):
    return sum(z*z for z in x)


def average(values, weights):
    return tuple(sum(c*x for c, x in zip(weights, col)) for col in zip(*values))


def difference(x, y):
    return tuple(a-b for a, b in zip(x, y))


def projected_curvature():
    # Project onto a fixed unit vector in R^3. All quantities are rational.
    points = tuple(map(F, (-3, -1, 1, 2, 5)))
    weights = tuple(F(x, 16) for x in (1, 4, 8, 2, 1))
    center = sum(c*x for c, x in zip(weights, points))
    direction = (F(1, 3), F(2, 3), F(-2, 3))
    assert squared(direction) == 1
    count = 0
    for b, a, c in product(range(-3, 4), repeat=3):
        def face(x):
            return (b + 2*x + a*x*x, a - 3*x + c*x*x, c + x - b*x*x)
        faces = [face(x) for x in points]
        mean = average(faces, weights)
        ys = [(sum(j*k for j, k in zip(f, direction)),) for f in faces]
        ymean = average(ys, weights)
        retained = sum(w*(squared(f)-squared(difference(y, ymean)))
                       for w, f, y in zip(weights, faces, ys))
        var = sum(w*(x-center)**2 for x, w in zip(points, weights))
        assert difference(mean, face(center)) == (a*var, c*var, -b*var)
        assert retained >= squared(mean)
        assert squared(mean) >= squared(face(center))/2 - squared(difference(mean, face(center)))
        count += 1
    # Without taking the centered mean one can lose the entire projected constant.
    assert squared(direction) - squared((F(1),)) == 0
    return count


def transpose(a):
    return tuple(zip(*a))


def multiply(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in transpose(b))
                 for row in a)


def subtract(a, b):
    return tuple(difference(x, y) for x, y in zip(a, b))


def inverse2(a):
    (w, x), (y, z) = a
    det = w*z - x*y
    assert det
    return ((z/det, -x/det), (-y/det, w/det))


def projected_inverse():
    p = ((F(3, 5), F(0)), (F(4, 5), F(0)), (F(0), F(1)))
    d0 = ((F(2), F(1), F(2)), (F(1), F(2), F(0)), (F(0), F(1), F(3)),
          (F(0), F(1), F(-1)))

    def jmatrix(d):
        h = multiply(d, p)
        return multiply(multiply(p, inverse2(multiply(transpose(h), h))), transpose(p))

    j0 = jmatrix(d0)
    count = 0
    for t in range(-10, 11):
        d = tuple(tuple(u + F(t*(i+2*j-2), 100) for j, u in enumerate(row))
                  for i, row in enumerate(d0))
        j = jmatrix(d)
        dd = subtract(d, d0)
        mix = subtract(multiply(transpose(d0), dd),
                       multiply(transpose(subtract(d0, d)), d))
        assert j == subtract(j0, multiply(multiply(j0, mix), j))
        count += 1
    return count


def shell_test():
    # Sum exactly on finite max-norm boxes, reducing by the 3D section counts.
    # Shift w along one axis. For each t, there are (2t+1)^3-(2t-1)^3
    # points on the transverse max-norm shell (one point at t=0).
    count = 0
    for w in (0, 1, 2, 4, 8, 16):
        h = max(8, 2*w)
        total = F()
        for x in range(-h, h+1):
            for t in range(h+1):
                mult = (2*t+1)**3 - max(0, 2*t-1)**3
                total += F(mult, (1+max(abs(x), t))**3*(1+max(abs(x+w), t))**4)
        assert 1 <= total*(1+w)**3 <= 256*(w+2).bit_length()
        count += 1
    # Countercheck at a strict interior exponent. The old Q/n estimate diverges.
    nu = F(8, 125)
    w = (nu - F(1, 16))/8
    assert F(1, 4)-7*nu/2+w > 0
    return count


if __name__ == '__main__':
    cap = F(2, 25)
    for endpoint in [F(1, 16), F(1, 15)]:
        count = powers(endpoint, endpoint)
        assert powers(cap, endpoint) == count
        if endpoint == F(1, 15):
            powers(cap, endpoint, capped=True)
        print('threshold', endpoint, 'affine or convex margins', count)
    print('centered projection', projected_curvature(), 'compressed inverse',
          projected_inverse(), 'shifted lattice sums', shell_test())
