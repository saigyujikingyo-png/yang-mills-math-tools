#!/usr/bin/env python3
"""Finite-dimensional checks of the heat-variance59 identities. No data files."""
from fractions import Fraction as Fr
from itertools import product
from math import log
from pathlib import Path
import re
import numpy as np
from scipy.special import roots_genlaguerre

ROOT = Path(__file__).resolve().parent


def close(x, y, tol=1e-9):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def positive(x, tol=2e-10):
    assert np.linalg.eigvalsh((x+x.swapaxes(-2, -1))/2).min() >= -tol


def notes():
    ranges = {"POSTERIOR": (1, 13), "UNIFORM": (14, 23),
              "JOINT": (24, 29), "CONTROL": (30, 36), "EARLY": (37, 43),
              "MARKER": (44, 50), "BOUNDARY": (51, 56), "COMPRESSION": (57, 64)}
    for name, (a, b) in ranges.items():
        source = (ROOT/f"{name}.md").read_text()
        tags = re.findall(r"\\tag\{([0-9]+)\}", source)
        assert tags == [str(n) for n in range(a, b+1)], (name, tags)
    audit = (ROOT/"AUDIT.md").read_text()
    assert re.findall(r"\\tag\{(A[0-9]+)\}", audit) == [f"A{i}" for i in range(1, 7)]
    for path in ROOT.glob("*.md"):
        source = path.read_text()
        for target in re.findall(r"\]\(([^)]+\.md)\)", source):
            assert (path.parent/target).is_file(), (path.name, target)
    print("notes: equations (1)-(64) and file links present")


def heat_formula(t, details=False):
    # The latent law has correlations and the output has two independent
    # unit-circle heat coordinates per latent point. This tests differential
    # identities only. No Ricci lower bound is used for this torus.
    q = np.array([[-.3, .1], [.2, .8], [1.4, 2.2], [2.8, 1.1],
                  [-2.0, .3], [.45, 2.1]])
    mu = np.array([.11, .17, .19, .14, .21, .18])
    f = np.array([-.8, .2, 1., -.5, -.25, .4])
    f -= mu@f
    label = np.array([.71, .27, .62, .88, .33, .42])
    size = 64
    grid = np.arange(size)*2*np.pi/size
    output = np.stack(np.meshgrid(grid, grid), axis=-1).reshape((-1, 2))
    angles = output[:, None, :]-q[None, :, :]
    k = np.ones_like(angles)
    dk = np.zeros_like(k)
    ddk = np.zeros_like(k)
    for n in range(1, 18):
        w = 2*np.exp(-n*n*t/2)
        k += w*np.cos(n*angles)
        dk -= n*w*np.sin(n*angles)
        ddk -= n*n*w*np.cos(n*angles)
    kernel = k.prod(-1)
    close(kernel.mean(axis=0), 1.)
    density = kernel@mu
    weight = density/len(output)
    post = kernel*mu[None, :]/density[:, None]
    z = dk/k
    h = np.zeros((*k.shape, 2))
    h[..., 0, 0] = ddk[..., 0]/k[..., 0]-z[..., 0]**2
    h[..., 1, 1] = ddk[..., 1]/k[..., 1]-z[..., 1]**2
    def average(x):
        return np.einsum("nq,nq...->n...", post, x)
    zbar = average(z)
    hess = average(h+z[..., :, None]*z[..., None, :])-zbar[..., :, None]*zbar[..., None, :]
    m = post@f
    centered = f[None, :]-m[:, None]
    dm = average(z*centered[..., None])
    ddm = average(centered[..., None, None]*(h+z[..., :, None]*z[..., None, :]))
    ddm -= dm[..., :, None]*zbar[..., None, :]+zbar[..., :, None]*dm[..., None, :]
    lm = np.trace(ddm, axis1=-2, axis2=-1)+(zbar*dm).sum(-1)
    w = weight@(m*m)
    energy = weight@(dm*dm).sum(-1)
    curvature = weight@np.einsum("ni,nij,nj->n", dm, hess, dm)
    generator = weight@(lm*lm)
    close(energy, -weight@(m*lm))
    assert generator*w >= energy**2-1e-10
    information = 0.
    relative_fisher = 0.
    external = np.zeros_like(dm)
    residual = np.zeros_like(dm)
    for a in [label, 1-label]:
        prob = post@a
        post_j = post*a[None, :]/prob[:, None]
        z_j = np.einsum("nq,nqi->ni", post_j, z)
        m_j = post_j@f
        dm_j = np.einsum("nq,nqi->ni", post_j*(f[None, :]-m_j[:, None]), z)
        external += (prob*(m_j-m))[:, None]*(z_j-zbar)
        residual += prob[:, None]*dm_j
        information += (weight*prob)@np.log(prob/(mu@a))
        relative_fisher += (weight*prob)@((z_j-zbar)**2).sum(-1)
    close(external+residual, dm)
    if details:
        # Deliberately redundant columns test the pseudoinverse Schur step.
        table = np.column_stack([f, label, f+2*label])
        ft = table[None, :, :]-(post@table)[:, None, :]
        ct = average(ft[..., :, None]*ft[..., None, :])
        cross = average(z[..., :, None]*ft[..., None, :])
        covz = average(z[..., :, None]*z[..., None, :])-zbar[..., :, None]*zbar[..., None, :]
        positive(covz-cross@np.linalg.pinv(ct, rcond=1e-11)@cross.swapaxes(-2, -1))
        close(hess, average(h)+covz)
    return np.array([w, energy, information]), np.array([-energy, curvature-generator, -.5*relative_fisher])


def heat_check():
    t = 1.15
    step = 2.e-5
    values, derivative = heat_formula(t, True)
    numeric = (heat_formula(t+step)[0]-heat_formula(t-step)[0])/(2*step)
    close(derivative, numeric, 1.e-8)
    print("heat: w,I,I(label;Y) =", np.round(values, 8),
          "max derivative error %.2g" % np.max(np.abs(numeric-derivative)))


def early():
    size = 512
    x = 2*np.pi*np.arange(size)/size
    beta, t = 1.7, .012
    k = np.fft.fftfreq(size, 1/size)
    p = np.exp(beta*np.cos(x))
    p /= p.mean()
    def heat(a, d=0):
        return np.fft.ifft(np.fft.fft(a)*np.exp(-.5*t*k*k)*(1j*k)**d).real
    pt = heat(p)
    score = heat(p, 1)/pt
    curvature = heat(p, 2)/pt-score**2
    conditional = lambda u: heat(p*u)/pt
    raw_score = -beta*np.sin(x)
    close(score, conditional(raw_score))
    close(curvature, conditional(-beta*np.cos(x)+raw_score**2)-score**2)
    assert np.max(abs(curvature)) < 24*beta/(1-24*beta*t)
    f = 2+np.sin(3*x)-.5*np.cos(5*x)
    df = 3*np.cos(3*x)+2.5*np.sin(5*x)
    dm = heat(p*f, 1)/pt-conditional(f)*score
    assert np.max(abs(dm)-conditional(abs(df))/(1-24*beta*t)) < 1.e-10
    vf = conditional(f**2)-conditional(f)**2
    entropy = conditional(f**2*np.log(f**2))-conditional(f**2)*np.log(conditional(f**2))
    bound = t*conditional(df**2)/(1-24*beta*t)
    assert np.max(vf-bound) < 1.e-10 and np.max(entropy-2*bound) < 1.e-10
    print("early: conditional force covariance, gradient and entropy signs verified")


def constants():
    # Check every possible p/Delta in [0,1] by the exact quadratic vertex.
    for length in range(1, 81):
        midpoints = {length//2, (length-1)//2}
        for i in range(length):
            ap, aq, noise = Fr(), Fr(), Fr()
            for m in midpoints:
                ap += Fr((i+1-length*(m <= i))**2, len(midpoints))
                aq += Fr((i-length*(m < i))**2, len(midpoints))
                noise += Fr(2*length*(m == i)-1, len(midpoints))
            noise = max(Fr(), noise)
            points = [Fr(), Fr(1)]
            if noise:
                vertex = (ap-aq+noise)/(2*noise)
                if 0 < vertex < 1:
                    points.append(vertex)
            cost = max(ap*x+aq*(1-x)+noise*x*(1-x) for x in points)
            assert cost <= Fr(length**2, 4), (length, i, cost)
        total = Fr(length*(length**2+2), 12)
        for shift in [0, 1]:
            assert sum((i+shift-Fr(length, 2))**2 for i in range(length)) == total
    assert 4+12 == 16 and 16*Fr(1, 4) == 4
    assert Fr(1, 2) < log(2)
    print("marker: exact worst-case midpoint and boundary coefficients through length 80")


def weighted_var(f, key, weights):
    _, inverse = np.unique(key, axis=0, return_inverse=True)
    masses = np.bincount(inverse, weights=weights)
    sums = np.bincount(inverse, weights=weights*f)
    return weights@(f*f)-np.sum(sums**2/masses)


def markov_check():
    # A finite hidden Markov chain with true intervening observations.
    b = 6
    path = np.array(list(product([-1., 1.], repeat=2*b+1)))
    x, marker = path[:, ::2], path[:, 1::2]
    a = np.array([.63, .82, .9, .75, .52, .67])
    c = np.array([.72, .38, .47, .89, .62, .88])
    mu = .5*np.prod(.25*(1+a*x[:, :-1]*marker)*(1+c*marker*x[:, 1:]), axis=1)
    close(mu.sum(), 1.)
    amplitude = np.r_[1., np.cumprod(a*c)]
    f = x*amplitude
    H = amplitude[:-1]*a*marker
    h = amplitude[:-1]*a*(a*x[:, :-1]+c*x[:, 1:])/(1+a*c*x[:, :-1]*x[:, 1:])
    F = h.mean(axis=1)
    p, q = H-f[:, 1:], f[:, :-1]-H
    components = np.column_stack((p, q))
    gram = (components.T*mu)@components
    close(gram, np.diag(gram.diagonal()))
    delta = amplitude[:-1]**2-amplitude[1:]**2
    D = delta.sum()
    noise = mu@((H-h)**2)
    close(mu@(p*p)+mu@(q*q), delta)
    assert np.all(noise <= delta/4+1e-12)
    for r in range(1, b+1):
        sections = [list(range(j, min(j+r, b))) for j in range(0, b, r)]
        centers = [sorted({s[len(s)//2], s[(len(s)-1)//2]}) for s in sections]
        err, var, draws = 0., 0., 0
        for choice in product(*centers):
            estimate = sum(len(s)*H[:, i] for s, i in zip(sections, choice))/b
            err += mu@((F-estimate)**2)
            var += weighted_var(F, marker[:, choice], mu)
            draws += 1
        assert var <= err+1e-10 and err/draws <= D*(r/b)**2/4+1e-10
        total = 0.
        for off in range(r):
            groups = [list(range(j, j+r)) for j in range(1, b-r+1) if j % r == off]
            assigned = set().union(*(set(group) for group in groups))
            groups.extend([[j] for j in range(b+1) if j not in assigned])
            for group in groups:
                outside = [i for i in range(b+1) if i not in group]
                total += weighted_var(F, x[:, outside], mu)
        bound = 1+(r+1)*((r+1)**2+2)/(12*r)
        if r == 1:
            bound = 1-2*noise.sum()/D
        assert total/r <= bound*D/b**2+1e-10, (r, total, bound)
    # The resampled source projected onto an observation has the same
    # conditional mean as F. The index of the intermediate label is uniform.
    channel = np.column_stack((.5+.12*x[:, 1]+.08*x[:, -1], .5-.12*x[:, 1]-.08*x[:, -1]))
    from_resampling = np.zeros(2)
    for j in range(b):
        for value in [-1., 1.]:
            joint = mu*(marker[:, j] == value)
            conditional_source = (joint@x[:, 0])/joint.sum()
            from_resampling += conditional_source*(joint@channel)/b
    close(from_resampling, (mu*F)@channel)
    print("chain: exact finite-state resampling and all temporal partitions, states =", len(mu))


def kl(p, q):
    return float(np.sum(p*np.log(p/q)))


def compression():
    mu = np.array([.24, .31, .45])
    features = np.array([[-.84, .46, -.07], [.67, .36, .82], [.24, -.89, -.32]])
    signs = np.array(list(product([-1., 1.], repeat=features.shape[1])))
    s = .32
    channel = np.prod((1+np.sqrt(s)*features[:, None, :]*signs[None, :, :])/2, axis=2)
    alternative = .81*channel+.19/len(signs)
    reference = np.linspace(.7, 1.3, len(signs))/len(signs)
    nu = mu@channel
    post = channel.T*mu[None, :]/nu[:, None]
    recovery = nu@np.sum((post@features)**2, axis=1)
    model_error = sum(u*kl(row, ref) for u, row, ref in zip(mu, channel, alternative))
    ent = [0.]
    for k in range(1, 7):
        idx = np.array(list(product(range(len(mu)), repeat=k)))
        prodmu = np.prod(mu[idx], axis=1)
        q = prodmu*np.sum(np.prod(channel[idx], axis=1)/nu[None, :]**(k-1), axis=1)
        close(q.sum(), 1.)
        cross = np.sum(np.prod(alternative[idx], axis=1)/reference[None, :]**(k-1), axis=1)
        d = kl(q, prodmu)
        ent.append(d)
        assert d+(k-1)*kl(nu, reference) <= q@np.log(cross)+k*model_error+1e-11
        if k == 2:
            assert d+kl(nu, 1/len(nu)) <= s*recovery+1e-11
        if k > 1:
            f = features[idx]
            error = np.sum((f[:, 0]-f[:, 1:].mean(axis=1))**2, axis=1)
            close(q@error, (1+1/(k-1))*(mu@(features**2).sum(-1)-recovery))
    assert np.min(np.diff(np.diff(ent))) >= -1e-10
    for d in range(1, 8):
        walsh = np.array(list(product([0, 1], repeat=d)))
        table = (-1.)**(walsh@walsh[1:].T)
        close(table.T@table/len(table), np.eye(len(table)-1))
        close(table.mean(axis=0), 0.)
    print("compression: KL comparison and monotone increments =", np.round(np.diff(ent), 7))


def control():
    # Change variables to rate*z in the exact Haar integral for beta*(1-x).
    nodes, weights = roots_genlaguerre(96, .5)
    def moments(beta, sign):
        rate = 2*(1+sign*beta**(-1/3))
        z = nodes/rate
        w = weights*np.sqrt(np.maximum(0., 2-z/beta))
        w /= w.sum()
        mean = w@z
        return mean, w@((z-mean)**2)
    for beta in [1000., 1.e6, 1.e9]:
        m, v = moments(beta, 0)
        difference = (moments(beta, -1)[0]-moments(beta, 1)[0])*beta**(1/3)
        assert abs(m-.75)+abs(v-.375) < 2/beta
        assert abs(difference-1.5) < 4*beta**(-2/3)
        print("control: beta=%g  E A=%.8f  Var A=%.8f  beta^(4/3) delta x=%.8f" %
              (beta, m, v, difference))
    c, beta, logn = 3., 200., 600.
    t = (logn-(8/3)*log(beta))/(4*c)
    close(logn-4*c*t-(8/3)*log(beta), 0.)
    assert (.5*(1-np.exp(-.75))) > .25


def main():
    notes()
    heat_check()
    early()
    constants()
    markov_check()
    compression()
    control()
    print("all finite checks passed")


if __name__ == "__main__":
    main()
