"""Finite checks of (95)--(107), including a real open bridge, Q8.

All Q8 posterior integrals use binary gauge-invariant tags and the S^0
version of the radial formula.  These floating calculations are diagnostics.
"""
from math import sqrt
import numpy as np
from scipy.special import roots_legendre
from arm_check import kernel8
from ribbon_check import Circle, mi


def table_check(rng, bias):
    # Joint probability on A,C,D,hidden. F has three real coordinates.
    p = rng.random((3, 4, 4, 3))
    p *= np.eye(4)[None, :, :, None]+bias
    p /= p.sum()
    p = p[..., None]
    def norm(f):
        return np.sum(p*f**2)
    def inner(f, g):
        return np.sum(p*f*g)
    def post(f, key):
        axes = tuple(j for j in (1, 2, 3) if j not in key)
        return np.sum(p*f, axis=axes, keepdims=True)/np.sum(p, axis=axes, keepdims=True)
    f = rng.uniform(-.2, .2, p.shape[:-1]+(3,)) + rng.uniform(-.5, .5, (1, 4, 1, 1, 3))
    m = post(f, [])
    u, v, w = [post(f, k)-m for k in ([1], [2], [1, 2])]
    J, a, d = norm(w), norm(u)+norm(v), norm(u-v)
    assert abs(2*J-a-norm(w-u)-norm(w-v)) < 1e-12
    t = min(1., (2*J-a)/J)
    assert t+1e-10 >= min(1., d/a)
    assert abs(a-inner(w, u+v)) < 1e-12
    test_k = []
    for noise in (0., .012, .3, 1.):
        def perturb(g):
            return g+noise*rng.uniform(-.2, .2, g.shape)
        def K(key, f):
            return noise*.7*f+(1-noise*.7)*post(f, [key])
        phi = perturb(m)
        hand = {1: perturb(u), 2: perturb(v)}
        h, l = hand.values()
        a0, d0 = norm(h)+norm(l), norm(h-l)
        E = sum(norm(K(i, f)-phi-hand[i]) for i in hand)
        assert t+1e-10 >= min(1., (max(0., sqrt(d0)-sqrt(2*E))/(sqrt(a0)+sqrt(E)))**2)
        q = rng.uniform(.002, 1.)
        eta = rng.uniform(.1, 2.)
        res = 2*inner(h, l)-q*a0+(1-q+eta)*E
        wrong = 0.
        for i in hand:
            g = perturb(post(hand[3-i], [i]))
            res += 2*inner(f-phi-hand[i], g-q*hand[i])+norm(K(i, hand[3-i])-g)/eta
            wrong += inner(K(i, f)-phi-hand[i], hand[3-i])
        actual = 2*inner(u, v)-q*a
        assert a-(1+q)*J <= actual/(1+q)+1e-12
        assert res+1e-12 >= actual
        if not noise:
            assert abs(actual-res) < 1e-11
        # A real conditional law preserving A,D, with incomplete refresh.
        def P(g):
            return .32*g+.68*post(g, [2])
        def L(g):
            return norm(g)-norm(P(g))
        chi = L(u)/norm(u)
        assert 0 <= chi <= 1+1e-12
        assert t+1e-10 >= 1-sqrt(max(0., 1-chi))
        H, e = norm(h), norm(K(1, f)-phi-h)
        assert chi+1e-10 >= (max(0., sqrt(L(h))-sqrt(e))/(sqrt(H)+sqrt(e)))**2
        x = rng.random()
        assert (L(u)-x*norm(u)+1e-12 >= (1-eta)*L(h)-x*(1+eta)*H
                -(1/eta+x*(1+1/eta))*e)
        test_k.append(wrong)
    # Check the threshold/coarea argument by direct integration of all cells.
    weight = dis = 0.
    for i in range(3):
        h, l = u[..., i:i+1], v[..., i:i+1]
        levels = np.unique(np.r_[h.ravel(), l.ravel(), -2, 2])
        for x, y in zip(levels, levels[1:]):
            e, g = h > (x+y)/2, l > (x+y)/2
            inc = y*abs(y)-x*abs(x)
            weight += inc*norm(e-post(e, []))
            dis += inc*np.sum(p*(e != g))
    assert weight+1e-12 >= norm(u)/2 and dis <= sqrt(2*a*d)+1e-12
    return min(test_k), max(test_k)


def bridge_q8(gamma=.8):
    # A class tag on the exact 176-dimensional orbit space. The first eight
    # canonical orbit indices suffice as a fixed measurable conjugacy invariant.
    c = Circle(kernel8(), 4, 1)
    F = 2.*(np.arange(len(c.pi)) < 8)-1.
    # Radial S^0 weight cosh(r)^2*(tanh(gamma)-tanh(r)).
    r, dr = roots_legendre(32)
    r, dr = .5*gamma*(r+1), .5*gamma*dr
    weights = dr*np.cosh(r)**2*(np.tanh(gamma)-np.tanh(r))
    assert abs(sum(weights)-gamma*np.tanh(gamma)/2) < 2e-14
    ans = []
    for k in (2, 3):
        def tag_pair(t, l):
            u = c.P(l)
            w = ((c.at(t)*F) @ c.at(c.s-t-l))*c.at(l)/c.z
            assert np.max(np.abs(w)-u) < 1e-13
            return u, w
        def info(pair):
            p, d = pair
            p = np.array([(p+b*np.tanh(gamma)*d)/2 for b in (-1, 1)]).reshape(2, -1)
            return mi(p)
        raw = tag_pair(k, 1)
        outer = tag_pair(k-1, 2)
        y = tuple(a.sum(1) for a in raw)
        z = tuple(a.sum(0) for a in raw)
        assert np.max(abs(y[1]-F@c.P(k))) < 1e-12
        joint, left, right = map(info, (raw, y, z))
        calc = loss = 0.
        K, denom = c.at(1), c.at(2)
        for t, w in zip(np.tanh(r), weights):
            for b in (-1, 1):
                py = (y[0]+b*t*y[1])/2
                fy = (y[1]+b*t*y[0])/(2*py)
                u = fy-np.dot(py, fy)/py.sum()
                g = (K*u) @ K / denom
                qout = (outer[0]+b*t*outer[1])/2
                assert abs(g.ravel()@qout.ravel()) < 2e-12
                a = py@(u*u)
                calc += w*a
                loss += w*(a-np.sum(qout*g*g))
        chi = loss/calc
        assert 0 < chi < 1 and abs(calc-left) < 5e-12
        t = (2*joint-left-right)/joint
        assert t+1e-8 >= 1-sqrt(1-chi)
        ans.append((k, left, chi, t, abs(calc-left)))
    return ans


def test():
    rng = np.random.default_rng(912033)
    results = [table_check(rng, 10.**(-j)) for _ in range(24) for j in range(6)]
    print("Projection", len(results)*4, "posterior updates and", len(results), "coarea checks")
    for k, value, chi, rate, err in bridge_q8():
        print("Q8 open slab k", k, "I", value, "chi", chi, "t", rate, "quadrature error", err)


if __name__ == "__main__":
    test()

