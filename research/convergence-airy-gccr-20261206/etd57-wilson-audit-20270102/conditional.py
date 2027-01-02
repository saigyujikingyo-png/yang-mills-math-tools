"""Exact summation over finite toy mixtures, plus a Wilson envelope diagnostic."""
from math import comb, exp, sqrt
import numpy as np
from scipy.special import i1e


def check(t, depth, flip):
    k = t @ t
    rho = np.diag(k) / np.trace(k)
    target = np.trace(k @ k) / np.trace(k)**2
    pred = t**2 / np.diag(k)[:, None]
    assert np.max(abs(rho @ pred - rho)) < 1e-13
    # Prefix probabilities. Each binary conditional is a mixture of
    # two kernels (1-flip, flip) and (flip, 1-flip) relative to counting.
    stages = []
    for width in range(depth):
        pr = pred.reshape(len(rho), 2**width, 2, -1).sum(axis=-1)
        pr /= pr.sum(axis=-1, keepdims=True)
        w = (pr[:, :, 1] - flip)/(1-2*flip)
        assert w.min() > 0 and w.max() < 1
        stages.append(w)
    prev = 0.
    values = []
    for n in [1, 2, 3, 5, 9, 17, 33, 65]:
        g = np.ones((len(rho), 1))
        i = np.arange(n+1)
        coeff = np.array([float(comb(n,j)) for j in i])
        phat = flip + (1-2*flip) * i/n
        for w in stages:
            weights = coeff * w[..., None]**i * (1-w[..., None])**(n-i)
            gm = weights @ np.sqrt(np.column_stack((1-phat, phat)))
            g = (g[..., None]*gm).reshape(len(rho), -1)
        f = np.sqrt(pred)
        survival = rho @ ((g @ g.T)**2) @ rho
        delta = depth*(1-2*flip)/n
        assert np.max(g-f) < 1.e-13
        assert np.min((g*f).sum(axis=1)) >= 1-delta/2-1.e-13
        assert prev-1.e-13 <= survival <= target+1.e-13
        assert target-survival <= 2*delta + 2*sqrt(delta*max(0.,1-target))+1.e-13
        values.append(float(survival))
        prev = survival
    return target, values


def factory_check():
    # Sum over posterior signs, then over the square-root stopping rule.
    for n in [2, 3, 5, 17, 65]:
        for p, q in [(.1,.9), (.8,.2), (.8,.8), (.29,.13)]:
            a = p/(p+q)
            r = sum(comb(n,i)*a**i*(1-a)**(n-i)*(1-(2*i/n-1)**2)
                    for i in range(n+1))
            reach, prob, cost = 1., 0., 0.
            for k in range(1,1000):
                cost += reach
                prob += reach*r
                reach *= (1-r)*(1-1/(2*k))
            assert reach < 1.e-14
            assert abs(cost-1/sqrt(r)) < 1.e-13
            assert abs((p+q)*prob/2-sqrt((1-1/n)*p*q)) < 1.e-13
    print("20 posterior-coin and square-root stopping sums.")


def run():
    factory_check()
    # In the rank-one control p=q. Reusing the same random mixture
    # across the two sides yields a different answer than independent draws.
    target, values = check(np.ones((8,8)), 3, .1)
    assert abs(target-1) < 1.e-13
    assert abs(values[0]-.8**6) < 1.e-13
    print(f"Rank one: true {target:.6f}, n=1 {values[0]:.6f}, n=65 {values[-1]:.6f}")
    rng = np.random.default_rng(5757)
    for depth in range(1, 5):
        for _ in range(12):
            h = rng.uniform(.4,1.,size=(2**depth, 2**depth))
            check(h @ h.T, depth, .01)
    # Direct integration under the empirical half-mixture proposal.
    p,q = rng.dirichlet(np.ones(5),size=(2,50))
    assert np.max(abs(((p+q)/2)*(2*np.sqrt(p*q)/(p+q))-np.sqrt(p*q))) < 1.e-14
    b = 6*2.299188
    cap = b/(2*i1e(b))
    print("48 positive matrices x 8 sample sizes, 50 proposal identities.")
    print(f"Wilson envelope {cap:.6f}, m(C-1) {1025*(cap-1):.3f}, target > {exp(-.023):.9f}.")
    print("No Wilson ensemble sampled.")


if __name__ == '__main__':
    run()
