"""Positive Gaussian midpoint checks for the Wilson electric factor and odd circles."""

from itertools import product
from math import factorial

import numpy as np
from scipy.special import eval_hermitenorm, logsumexp, roots_hermitenorm


def physical_electric_check():
    rng = np.random.default_rng(173911)

    def haar(count):
        raw = rng.normal(size=(count, 4))
        return raw/np.linalg.norm(raw, axis=1, keepdims=True)

    def multiply(u, v):
        scalar = u[:, 0]*v[:, 0] - np.einsum("ij,ij->i", u[:, 1:], v[:, 1:])
        vector = u[:, :1]*v[:, 1:] + v[:, :1]*u[:, 1:] + np.cross(u[:, 1:], v[:, 1:])
        return np.column_stack((scalar, vector))

    def gauged(field, vertices, source, target):
        inverse = vertices[target]*np.array([1., -1., -1., -1.])
        return multiply(multiply(vertices[source], field), inverse)

    points = list(product(range(2), repeat=3))
    sources = np.repeat(np.arange(8), 3)
    targets = [points.index(tuple((z+int(i == j))%2 for j, z in enumerate(x)))
               for x in points for i in range(3)]
    xs, ys = haar(24), haar(24)
    u = gauged(xs, haar(8), sources, targets)
    v = gauged(ys, haar(8), sources, targets)
    common = haar(8)
    p = np.einsum("ij,ij->i", u, v)
    np.testing.assert_allclose(p, np.einsum("ij,ij->i", gauged(u, common, sources, targets),
                                           gauged(v, common, sources, targets)), atol=1e-13)
    nodes, weights = roots_hermitenorm(56)
    weights = weights/np.sqrt(2*np.pi)
    for beta in (.03125, 2.510363, 8.):
        amplitude = np.sqrt(beta)*np.linalg.norm(u+v, axis=1)
        midpoint = logsumexp(np.log(weights) + amplitude[:, None]*nodes, axis=1)-2*beta
        target = -beta*(1-p)
        np.testing.assert_allclose(midpoint, target, atol=8e-13)
        print(f"24 genuine SU(2) electric faces, beta={beta}: log-action error "
              f"{abs(midpoint.sum()-target.sum()):.2g}")


def circle_check():
    # The two spaces have 9 and 18 states. The auxiliary half-step has genuinely different type.
    sites = np.array(list(product(range(3), repeat=2)))
    difference = np.cos(2*np.pi*(sites[:, None]-sites[None, :])/3)
    bridge = np.vstack([np.exp(h*difference[:, :, 0]+k*difference[:, :, 1])
                        for h, k in [(1.0, .9), (.6, 1.35)]])
    bridge /= np.linalg.norm(bridge, ord=2)
    transfer = bridge.T @ bridge
    translation = [np.array([3*((x[0]+dx)%3)+(x[1]+dy)%3 for x in sites])
                   for dx, dy in product(range(2), repeat=2)]

    def half_kernel(n):
        base = np.linalg.matrix_power(transfer, n//2)
        return bridge @ base if n%2 else base

    def pair(n):
        kernel = half_kernel(n)
        kernels = np.stack([kernel[:, shift] for shift in translation])
        return kernels.mean(axis=0), (kernels*np.array([1, -1, -1, 1])[:, None, None]).mean(axis=0)

    def advance(n, length):
        steps = np.eye(len(half_kernel(n)))
        for j in range(length):
            steps = (bridge.T if (n+j)%2 else bridge) @ steps
        return steps

    for n, length in [(2, 1), (3, 1), (3, 3), (4, 2), (5, 2)]:
        s, c = pair(n)
        center, center_signed = pair(n+length)
        later, _ = pair(n+2*length)
        w0, w1, w2 = (np.sum(a*a) for a in (s, center, later))
        u = np.sum(center_signed**2)/w1
        g = c/s
        np.testing.assert_allclose(half_kernel(n).T @ half_kernel(n+2*length),
                                   np.linalg.matrix_power(transfer, n+length), atol=1e-14)
        posterior = ((s*s/w0)*(w0*later/(w1*s))**2).sum()
        np.testing.assert_allclose(posterior, w0*w2/w1**2)
        step = advance(n, length)
        np.testing.assert_allclose(step @ s, center, atol=1e-14)
        early_law = s*later/w1
        variance = np.sum(early_law*g**2)
        mean = center_signed/center
        joint = center[:, None, :]*step[:, :, None]*s[None, :, :]/w1
        cost = np.sum(joint*(g[None, :, :]-mean[:, None, :])**2)
        np.testing.assert_allclose(cost, variance-u, atol=1e-14)
        print(f"n={n}, extension={length}, half-layer loss={cost/variance:.9f}")


def noise_projection_check():
    # One SU(2) loop with endpoints confined to two central quaternions (+1 and -1).
    nodes, weights = roots_hermitenorm(200)
    weights = weights/np.sqrt(2*np.pi)
    same = (1+np.tanh(1.))/2
    noise_loss = linear = 0.
    degrees = np.arange(1, 13)
    energy = np.zeros(len(degrees))
    for shift, probability in ((2., same), (0., 1-same)):
        score = np.tanh(nodes+shift)
        derivative = 1-score**2
        np.testing.assert_allclose(weights @ (nodes*score), weights @ derivative, atol=1e-12)
        noise_loss += probability*(weights @ score**2-(weights @ score)**2)
        linear += probability*(weights @ derivative)**2
        for i, degree in enumerate(degrees):
            coefficient = weights @ (eval_hermitenorm(degree, nodes)*score)
            energy[i] += probability*coefficient**2/factorial(degree)
    actual = np.tanh(1.)-np.tanh(1.)**2
    cumulative = np.cumsum(energy)
    assert np.all(np.diff(cumulative) > 0) and 0 < linear <= cumulative[-1] < noise_loss < actual
    np.testing.assert_allclose([linear, noise_loss, actual], [
        .07509530019853, .10307056080762, .18156849756979], atol=1e-11)
    selected = cumulative[[0, 1, 3, 7, 11]]
    np.testing.assert_allclose(selected, [
        .0750953001985, .0951598463988, .1011618319139, .1029576519445, .1030499366333], atol=1e-11)
    print(f"One-loop central endpoints: Hermite bound {linear:.10f}, "
          f"conditional noise {noise_loss:.10f}, true loss {actual:.10f}")
    print("Hermite bounds through degrees 1, 2, 4, 8, 12:", np.round(selected, 10))


def local_energy_check():
    # Each factor has four unit quaternions in a plane and a positive magnetic weight.
    # Two independent factors select a joint translation sector. Each factor has two odd modes.
    beta = .95
    direction = np.array([[1., 0.], [.45, np.sqrt(1-.45**2)]])
    x = np.vstack((direction, -direction))
    magnetic = np.array([1., .76, 1., .76])
    transfer = magnetic[:, None]*np.exp(beta*(x @ x.T))*magnetic[None, :]
    transfer /= np.linalg.eigvalsh(transfer)[-1]
    flip = np.eye(4)[[2, 3, 0, 1]]
    plus, minus = (np.eye(4)+flip)/2, (np.eye(4)-flip)/2
    values, vectors = np.linalg.eigh(minus @ transfer @ minus)
    odd, first = values[-1], np.outer(vectors[:, -1], vectors[:, -1])
    _, vectors = np.linalg.eigh(transfer)
    vacuum = np.outer(vectors[:, -1], vectors[:, -1])
    rho = odd**2

    nodes, w = roots_hermitenorm(52)
    noise = np.array(np.meshgrid(nodes, nodes, indexing="ij")).reshape(2, -1).T
    weights = np.outer(w, w).ravel()/(2*np.pi)
    shifts = np.sqrt(beta)*(x[:, None, :]+x[None, :, :])
    exponent = np.sqrt(beta)*((shifts[:, :, None, :]+noise) @ x.T)
    bridge = np.exp(exponent-exponent.max(axis=-1, keepdims=True))*magnetic

    def evaluate(s, c):
        s_next, c_next = transfer @ s, transfer @ c
        joint = s[:, None, :]*transfer[:, :, None]*s_next[None, :, :]
        joint /= joint.sum()
        post = (bridge @ c)/(bridge @ s)
        mean = np.einsum("ijkz,k->ijz", post, weights)
        stein = np.einsum("ijkz,kd->ijzd", post, weights[:, None]*noise)
        linear = np.sum(joint*np.sum(stein**2, axis=-1))
        squared_mean = np.sum(joint*mean**2)
        half = np.sum(joint*np.einsum("ijkz,k->ijz", post**2, weights))
        center = np.sum(c_next**2)/np.sum(s_next**2)
        return 2*linear*squared_mean, half**2-center**2

    limit, true_limit = evaluate(vacuum, first)
    np.testing.assert_allclose(true_limit, rho*(1-rho), atol=3e-9, rtol=0.)
    assert 0 < limit < true_limit
    s, c = plus.copy(), minus.copy()
    scales = []
    for b in range(13):
        value, loss = evaluate(s, c)
        assert 0 < value < loss
        scales.append(value)
        s, c = transfer @ s, (transfer @ c)/odd
    np.testing.assert_allclose(scales[-1], limit, rtol=8e-7)
    observed = rho**2*scales[-1]/scales[-2]
    np.testing.assert_allclose(observed, rho**2, rtol=2e-6)
    print(f"Two translated factors: rho={rho:.9f}, rescaled one-Hermite bounds "
          f"b=0,2,6,12 {np.round(np.asarray(scales)[[0, 2, 6, 12]], 8)}")
    print(f"Local spectral limit {limit:.9f}, true loss limit {true_limit:.9f}, "
          f"asymptotic fraction {limit/true_limit:.6f}, last ratio {observed:.9f}")


if __name__ == "__main__":
    physical_electric_check()
    circle_check()
    noise_projection_check()
    local_energy_check()
