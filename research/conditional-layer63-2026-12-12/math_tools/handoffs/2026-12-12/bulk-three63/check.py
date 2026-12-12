"""Run all finite bulk-three63 checks from any working directory."""
from collections import Counter
from pathlib import Path
import os
import re
import subprocess
import sys
import numpy as np


def audit(here):
    tags = Counter()
    links = 0
    for doc in here.glob("*.md"):
        text = doc.read_text(encoding="utf-8")
        for opening, closing in [(r"\[", r"\]"), (r"\(", r"\)")]:
            assert text.count(opening) == text.count(closing), (doc.name, opening)
        tags.update(int(i) for i in re.findall(r"\\tag\{(\d+)\}", text))
        for link in re.findall(r"\]\(([^)\s]+)\)", text):
            if "://" not in link:
                assert (here/link.split("#")[0]).is_file(), (doc.name, link)
                links += 1
    assert tags == Counter(range(391, 476)), tags
    print("equations and relative links", len(tags), links)


def divergence(p, q):
    return -2*np.log(np.sqrt(p*q).sum())


def triangular(p, q):
    return .5*((p-q)**2/(p+q)).sum()


def sequential(p, q):
    """Binary tree of conditional observations with its true bridge law."""
    if not p.shape:
        return 1., 1., 0., 0.
    pm = p.reshape(p.shape[0], -1).sum(axis=-1)
    qm = q.reshape(q.shape[0], -1).sum(axis=-1)
    bridge = np.sqrt(pm*qm)
    aff = bridge.sum()
    bridge /= aff
    logratio = np.log(pm/qm)
    quantity = np.cosh((logratio[:, None]-logratio[None, :])/2.)
    cost = -2*np.log(aff)
    assert abs(cost-np.log(bridge @ quantity @ bridge)) < 2.e-13
    oscillation = np.ptp(logratio)
    assert cost <= 2*np.log(np.cosh(oscillation/4))+1.e-13
    assert cost <= oscillation**2/16+1.e-13
    children = np.array([sequential(p[i]/pm[i], q[i]/qm[i])
                         for i in range(p.shape[0])])
    branch = bridge @ children
    exact, direct = aff*branch[0], np.sqrt(p*q).sum()
    conditional = cost+branch[2]
    assert abs(exact-direct) < 1.e-13
    assert -2*np.log(exact) <= conditional+1.e-13
    return exact, direct, conditional, oscillation**2/16+branch[3]


def transfer():
    rng = np.random.default_rng(6312)
    n = 7
    rates = rng.uniform(.04, .3, size=(n, n))
    rates += rates.T.copy()
    h = np.diag(rates.sum(axis=1)+rng.uniform(0., .7, n))-rates
    energy, vecs = np.linalg.eigh(h)
    energy -= energy[0]
    delta = .013
    b, c, m = 41, 103, 5
    t, R = 2*b, b+c
    def ker(j):
        return (vecs*np.exp(-j*delta*energy)) @ vecs.T
    def z(j):
        return np.exp(-j*delta*energy).sum()
    def cost(u):
        return np.log(z(u)*z(2*R-u)/z(R)**2)
    def amp(j):
        a = ker(b+j)/np.sqrt(z(2*b))
        d = ker(c+j)/np.sqrt(z(2*c))
        return (a+d)*.5, (a-d)*.5
    def joint(i, l, k):
        return ker(i-2*k)*ker(l+2*k)/z(i+l)
    def score(k):
        m1, d1 = amp(-2*k)
        m2, _ = amp(+2*k)
        law = m1*m2/mass
        assert abs(law.sum()-1) < 2.e-13
        return law, d1/m1

    target = cost(t)
    x, weights = np.polynomial.legendre.leggauss(40)
    integrated = 0.
    for begin, end in [(t, R), (R, 2*R-t)]:
        for node, weight in zip(x, weights):
            u = .5*(begin+end)+.5*(end-begin)*node
            eu = np.exp(-u*delta*energy)/z(u)
            centered = energy-(eu @ energy)
            phi = ker(u/2)/np.sqrt(z(u))
            dphi = -.5*((vecs*(centered*np.sqrt(eu))) @ vecs.T)
            fisher = ((2*dphi/phi)**2*phi**2).sum()
            assert abs(fisher-eu @ (centered**2)) < 2.e-13
            integrated += (delta**2*.5*(end-begin)*weight
                           *min(u-t, 2*R-t-u)*fisher)
    assert abs(integrated-target) < 2.e-13
    cross = np.exp(-target/2)
    mass = (1+cross)*.5
    assert abs(np.sum(amp(0)[0]**2)-mass) < 2.e-13
    assert abs(divergence(joint(b, b, 0), joint(c, c, 0))-target) < 2.e-13
    values, maxdefect = [], 0.
    for k in range(16):
        law, r = score(k)
        v = np.sum(law*r*r)
        values.append(v)
        plus = (joint(b, b, k)+cross*joint(b, c, k))/(1+cross)
        minus = (joint(c, c, k)+cross*joint(c, b, k))/(1+cross)
        assert np.max(abs((plus+minus)/2-law)) < 2.e-13
        assert np.max(abs((plus-minus)/(plus+minus)-r)) < 2.e-13
        assert abs(v-triangular(plus, minus)) < 2.e-13
        for step in (1, 2):
            law2, r2 = score(k+step)
            # Four physical seam variables, moving inward by step on both ends.
            bridge = np.einsum("ad,ab,bc,cd->abcd", amp(2*k)[0], ker(step),
                               amp(-2*(k+step))[0], ker(step))/mass
            defect = max(np.max(abs(bridge.sum(axis=(1, 2))-law)),
                         np.max(abs(bridge.sum(axis=(0, 3))-law2)),
                         np.max(abs(np.einsum("abcd,bc->ad", bridge, r2)-law*r)))
            diff2 = np.sum(bridge*(r[:, None, None, :]-r2[None, :, :, None])**2)
            assert abs(diff2-(np.sum(law2*r2**2)-v)) < 1.e-13
            maxdefect = max(maxdefect, defect)
    assert maxdefect < 2.e-13
    assert abs(values[0]-np.tanh(target/4)) < 1.e-13
    values = np.array(values)
    assert np.min(np.diff(values)) > 0
    for step in (1, 2, 3):
        assert sum(values[m+step:2*m+step]-values[m:2*m]) <= step*(1-values[0])
    # The positive difference in (422) is computed in two independent ways.
    eta = 24
    for step in (1, 2, 3):
        diff = values[step]-values[0]
        wm, dm = amp(-2*step)
        print("posterior increment and ratio to widened curvature",
              step, diff, diff*eta/(2*step*cost(t-eta)))
        assert diff <= 10*2*step*cost(t-eta)/eta
        assert abs(diff-(np.sum(amp(2*step)[0]/wm*dm**2)
                         -np.sum(amp(0)[1]**2))/mass) < 1.e-13
    probs = {(i, l): np.stack([joint(i, l, k) for k in range(m, 2*m)])/m
             for i in (b, c) for l in (b, c)}
    pure = divergence(probs[b, b], probs[c, c])
    shifted = divergence(probs[b, c], probs[c, b])
    assert target <= 4*max(pure, shifted)+1.e-13
    assert target <= 2*pure+2*np.log(2)+1.e-13
    for p, q in ((probs[b, b], probs[c, c]), (probs[b, c], probs[c, b])):
        exact, _, jbound, osc = sequential(p, q)
        assert -2*np.log(exact) <= jbound+1.e-13 <= osc+1.e-12
        # Full support of the seam observation. Additive intercepts drop out.
        for k in range(m, 2*m):
            u, v = b-2*k, b+2*k
            u1, v1 = c-2*k, c+2*k
            def w(i, l):
                return np.log(ker(i)*ker(l))+.1*i-.07*l
            half1 = w(u, v)-w(u1, v)
            half2 = w(u1, v)-w(u1, v1)
            loglik = np.log(joint(b, b, k)/joint(c, c, k))
            assert np.ptp(half1+half2-loglik) < 1.e-12
    print("integrated Fisher and spectral J", integrated, target)
    print("direct bridge defect, pure and same-circle shifted costs",
          maxdefect, pure, shifted)
    # Keep a four-endpoint collar on both sides of the moved cuts.
    # Directly build every labelled law, then hide all but two short codes.
    v0 = values[0]
    indices = np.indices((n,)*4)
    groups = ((indices[0]+indices[1]) % 4)*4+(indices[2]+indices[3]) % 4
    def cells(law):
        return np.bincount(groups.ravel(), weights=law.ravel(), minlength=16)
    max_lost_cov = 0.
    max_cross = 0.
    second = []
    for j in range(1, 15):
        law, first = score(j)
        wp, dp = amp(2*j)
        other = dp/wp
        assert abs(np.sum(first*other*law)-v0) < 1.e-13
        second.append(np.sum(law*other**2))
    assert np.min(second) >= v0**2 and np.max(np.diff(second)) < 0
    for j in range(m, 2*m):
        d = 2
        inner, outer = 2*(j+d), 2*(j-d)
        single = {}
        for i in (b, c):
            for l in (b, c):
                single[i, l] = np.einsum("ad,ab,bc,cd->abcd",
                                         ker(l+outer), ker(2*d),
                                         ker(i-inner), ker(2*d))/z(i+l)
                assert abs(single[i, l].sum()-1) < 1.e-13
        full = ((single[b, b]+single[c, c])
                +cross*(single[b, c]+single[c, b]))/(2*(1+cross))
        first = (amp(-inner)[1]/amp(-inner)[0])[None, :, :, None]
        other = (amp(outer)[1]/amp(outer)[0])[:, None, None, :]
        pi = cells(full)
        a, u = cells(first*full)/pi, cells(other*full)/pi
        cov = cells(first*other*full)/pi-a*u
        p, q = cells(single[b, b]), cells(single[c, c])
        error = max(np.max(abs((1+v0)*p/pi-(1+a)*(1+u)-cov)),
                    np.max(abs((1+v0)*q/pi-(1-a)*(1-u)-cov)))
        max_lost_cov = max(max_lost_cov, error)
        loss = np.sum(full*(first**2+other**2))-pi @ (a*a+u*u)
        assert pi @ abs(cov) <= .5*loss+1.e-13
        assert pi @ ((a+u)/2)**2 <= triangular(p, q)/(1+cross)+1.e-13
        lam = loss/(1-v0)
        hz = divergence(p, q)
        assert target <= 2*hz+2*np.log1p(2*lam)+1.e-13
        assert target <= hz+4*np.arcsinh(3*np.sqrt(lam)*np.exp(hz/4))+1.e-13
        r, s = cells(single[b, c]), cells(single[c, b])
        hr = divergence(r, s)
        max_cross = max(max_cross, np.max(abs(
            (1+v0)**2*(p*q-cross**2*r*s)/pi**2-4*cov)))
        assert abs(hz-hr-target) <= 4*np.arcsinh(
            np.sqrt(lam)*np.exp((hz+hr)/4))+1.e-13
        zfull = np.sqrt(single[b, b]*single[c, c]).sum()
        rfull = np.sqrt(single[b, c]*single[c, b]).sum()
        assert abs(zfull-cross*rfull) < 1.e-13
        mix = np.sqrt((1-first**2)*(1-other**2))
        assert abs(np.sum(full*mix)-(1+v0)*zfull) < 1.e-13
        assert abs(np.sum(full*first*other)-v0) < 1.e-13
        diff = np.sum(full*(first-other)**2)
        assert diff <= values[j+d]-v0+1.e-13
        assert (1+v0)*(cross-zfull) <= np.sqrt(diff)+1.e-13
    assert max_lost_cov < 2.e-13
    assert max_cross < 2.e-13
    print("two-label posterior identity defect", max_lost_cov)
    print("four-branch covariance identity defect", max_cross)


def barrier():
    # Check the conjugated operator and the exact Bochner identity in 1D.
    # Endpoints are deep inside the region where the smooth weight vanishes.
    x, weights = np.polynomial.legendre.leggauss(420)
    x *= .965
    weights *= .965
    t = x*x
    y = np.maximum(0., t-.25)
    a = 1./(1.-t)
    ex = np.exp(a)
    b = ex*y**6
    b1 = ex*(6*y**5+y**6*a**2)
    b2 = ex*(30*y**4+12*y**5*a**2+y**6*(a**4+2*a**3))
    phi = 1.9*t-.43*x+b
    dphi = 3.8*x-.43+2*x*b1
    hess = 3.8+2*b1+4*t*b2
    g1 = np.cos(2.7*x)
    g2 = -2.7*np.sin(2.7*x)
    weight = np.exp(-phi)*weights
    lg = -g2+dphi*g1
    lhs = weight @ lg**2
    rhs = weight @ (g2**2+hess*g1**2)
    error = max(abs(lhs-rhs), abs(weight @ lg),
                abs(weight @ (g2**2-(g2-.5*dphi*g1)**2
                              -(.25*dphi**2-.5*hess)*g1**2)))
    assert error < 2.e-9, error
    print("weighted Bochner and conjugated operator defect", error)


def positive_staircase():
    # Cartesian overlapping factors. The two exterior choices give two separate
    # conditional laws relative to a common uniform law on the reported cells.
    n = 48
    x = (np.arange(n)+.5)/n
    union = []
    last = 4
    for amplitude in (.21, -.33):
        f = np.exp(amplitude*x)
        prev = np.zeros(n)
        decomposition = []
        for level in range(last+1):
            lower = np.repeat(f.reshape(2**level, -1).min(axis=1), n//2**level)
            value = (1.-2**(-1-level/2))*lower
            decomposition.append(value-prev)
            prev = value
            assert np.min(decomposition[-1]) > 0
            assert np.max((f-prev)/f) <= 2.*2**(-level/2)
        decomposition.append(f-prev)
        assert np.max(abs(sum(decomposition)-f)) < 1.e-15
        union.append(decomposition)
    worst = 0.
    for j, f in enumerate(union[0]):
        for k, g in enumerate(union[1]):
            level = min(last, max(j, k))
            product = (f*g).reshape(2**level, -1)
            ratio = np.log(product.max(axis=1)/product.min(axis=1))
            worst = max(worst, ratio.max())
            if j <= last and k <= last:
                assert ratio.max() < 1.e-15
    assert 0. < worst < 1.
    print("overlapping positive-steps maximum log oscillation", worst)


def count_counterexample():
    from math import comb
    p, q = 1./(1+np.exp(.27)), 1./(1+np.exp(1.73))
    size = 125
    def distribution(t):
        return np.array([comb(size, j)*t**j*(1-t)**(size-j)
                         for j in range(size+1)])
    first, second = distribution(p), distribution(q)
    full = -2*size*np.log(np.sqrt(p*q)+np.sqrt((1-p)*(1-q)))
    assert abs(divergence(first, second)-full) < 2.e-12
    print("count-only and complete Bernoulli costs", divergence(first, second), full)


if __name__ == "__main__":
    home = Path(__file__).resolve().parent
    audit(home)
    transfer()
    barrier()
    positive_staircase()
    count_counterexample()
    sys.stdout.flush()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    subprocess.run([sys.executable, "-B", str(home/"geometry_check.py")],
                   env=env, check=True)
