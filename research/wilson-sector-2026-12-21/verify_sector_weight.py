"""Finite algebra checks for SW3 and SW9–11. No estimate of Wilson tail constants."""
import numpy as np

rng = np.random.default_rng(202612215)
n = 8


def bridge_check():
    # H on discrete slices, with a differentiable perturbation of the two
    # exterior kernel rows. A constant shift of their scores cancels.
    t = rng.uniform(0.1, 10.)
    H = np.exp(-t)*np.ones((n,n))/n + (1-np.exp(-t))*np.eye(n)
    x, y = rng.integers(n, size=2)
    left = H[x]
    right = H[:,y]
    u, v = rng.uniform(-1,1,(2,n))
    a, b = rng.uniform(-1,1,2)
    raw = left[:,None]*H*right[None,:]
    z = raw.sum()
    K = raw/z
    score = u[:,None]+v[None,:]
    score -= (score*K).sum()
    fisher = (score**2*K).sum()
    bound = 4*((abs(u-a)*left)@(H@right) + (left@H)@(right*abs(v-b)))
    assert fisher*z <= bound + 1e-14
    label = rng.uniform(0,1,(n,n))
    mean = (K*label).sum()
    var = (K*(label-mean)**2).sum()
    grad = (K*score*label).sum()
    derivative = (raw*(u[:,None]+v[None,:])).sum()
    direct = (raw*label*(u[:,None]+v[None,:])).sum()/z - mean*derivative/z
    assert grad**2 <= fisher*var+1e-14
    return max(abs(z-(H@H@H)[x,y]), abs(direct-grad), abs((score*K).sum()))


def sector_check(t, exponent):
    # A discrete leaking eight-label transfer, checking the tilt, likelihood
    # threshold and interpolation interval. No velocity or derivative in state.
    H = np.exp(-t)*np.ones((n,n))/n + (1-np.exp(-t))*np.eye(n)
    power = lambda j: np.linalg.matrix_power(H,j)
    X = np.trace(power(4))**2/np.trace(power(8))
    pi = H*power(3)/np.trace(power(4))
    q = power(2)[0,:,None]*H*power(3)[None,:,0]/power(6)[0,0]
    assert abs(pi.sum()-1)+abs(q.sum()-1)<1e-13
    psi = np.log(q/pi)
    event = psi >= np.log(X)-1
    def tilt(s):
        mu = pi*np.exp(s*psi)
        return mu/mu.sum()
    def prob(s):
        return tilt(s)[event].sum()
    pmax = prob(4/7)
    def solve(target):
        assert prob(0)<target<pmax
        lo, hi = 0., 4/7
        for _ in range(60):
            mid = (lo+hi)/2
            if prob(mid)<target:
                lo = mid
            else:
                hi = mid
        return (lo+hi)/2
    s1, sc = solve(pmax/4), solve(pmax/2)
    # F = P{first inner slice has label 0 | x,y}. Verify the actual
    # 4-step loop marginal and the angular ramp along this interpolation.
    F = H[:,0,None]*power(2)[None,0,:]/power(3)
    assert abs((pi*F).sum()-1/n)<1e-12
    delta = np.log(X)**(-exponent)
    lo, hi = np.sin(delta/2)**2, np.sin(delta)**2
    ramp = np.clip((F-lo)/(hi-lo),0.,1.)
    change = ((tilt(sc)-tilt(s1))*ramp).sum()
    mass = (tilt(sc)*((lo<F)&(F<hi))).sum()
    assert abs(change-.25)<.015 and 0.1 < t*(sc-s1) < 2
    # Derivative of the ramp expectation integrated over D.
    nodes, weights = np.polynomial.legendre.leggauss(24)
    check = 0.
    for u, w in zip(nodes, weights):
        law = tilt((sc+s1)/2 + (sc-s1)*u/2)
        check += (law*ramp*(psi-(law*psi).sum())).sum()*w*(sc-s1)/2
    assert abs(check-change)<1e-12
    return t*(sc-s1), change, mass


if __name__ == '__main__':
    err = max(bridge_check() for _ in range(256))
    assert err<1e-12
    print('SW3 256 normalized scores, bridge identities and Fisher Cauchy. Max error',err)
    for label, exponent in [(240, 7/192), (253, 49/768)]:
        for t in (10.,20.,40.,80.):
            width,change,mass = sector_check(t, exponent)
            print(f'SW9–11 ({label}) discrete check at t={t:g}: t*width={width:.7g}, ramp change={change:.7g}, band={mass:.3g}')
