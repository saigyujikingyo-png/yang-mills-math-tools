"""Independent finite tests for threshold compression and signed score costs."""
import numpy as np
from markov_check import entropy, info


def binary(p):
    return entropy([p, 1-p])


def compress():
    n = 72
    a, b, c, nuisance = np.indices((3, 3, 2, 4)).reshape(4, -1)
    w = (a+1)*(4-b)*(c+2)*(2*nuisance+1)
    prior = w / w.sum()
    targets = np.stack([np.cos(.3+a), b/2, c, .85*np.sign(b-a), .9*np.sin(2*a+c)])
    label = (a*3+b)*2 + c
    rng = np.random.default_rng(6503)
    noise = rng.uniform(size=(n, 18))
    noise /= noise.sum(axis=1)[:, None]
    channel = (1-2e-9)*np.eye(18)[label]+2e-9*noise
    joint = prior[:, None]*channel
    conditional = joint / joint.sum(axis=0)
    delta = .015
    Delta = np.max(np.sum(prior*(targets**2), axis=1) -
                   np.sum((targets @ conditional)**2*joint.sum(axis=0), axis=1))
    eta = 16*np.sqrt(Delta/delta)
    theta = eta*(1+np.log(1/eta)/np.log(2))
    assert eta < 1/16

    leaves = [np.arange(n)]
    depth = 0
    max_ratio = 0.
    while True:
        losses = np.zeros(len(targets))
        for leaf in leaves:
            w = prior[leaf]
            gl = targets[:, leaf]
            losses += np.sum(w*(gl - ((gl@w)/w.sum())[:, None])**2, axis=1)
        if losses.max() <= delta:
            break
        g = targets[losses.argmax()]
        new = []
        bits = 0.
        for leaf in leaves:
            w = prior[leaf]/prior[leaf].sum()
            vals = g[leaf]
            order = np.argsort(vals)
            med = vals[order[np.searchsorted(np.cumsum(w[order]), .5)]]
            cond = joint[leaf]/prior[leaf].sum()
            p_w = cond.sum(axis=0)
            given = cond/p_w
            var = np.dot(w, (vals-w@vals)**2)
            gap = np.sum(p_w * ((vals**2) @ given - (vals @ given)**2))
            ip, iq, best_p, best = 0., 0., 0., None
            breaks = np.unique(np.r_[-1., vals, med, 1.])
            for lft, rgt in zip(breaks, breaks[1:]):
                z = (lft+rgt)/2
                mask = vals > z if z >= med else vals < z
                p = w @ mask
                rw = mask @ given
                q = np.dot(p_w, 2*rw*(1-rw))
                assert p <= .5 + 1e-12
                weight = (rgt-lft)*abs(z-med)
                ip += p*weight
                iq += q*weight
                if q <= eta*p and p > best_p:
                    best_p, best = p, mask
                    cond_ent = sum(j*binary(r) for j, r in zip(p_w, rw))
                    assert cond_ent <= theta*binary(p)+1e-12
                    max_ratio = max(max_ratio, cond_ent/binary(p))
            assert ip >= var/2-1e-12
            assert iq <= np.sqrt(max(0., 6*var*gap)) + 1e-12
            if best is None:
                new.append(leaf)
            else:
                new += [leaf[best], leaf[~best]]
                bits += prior[leaf].sum()*binary(best_p)
        assert bits > delta/16
        leaves = new
        depth += 1
        assert depth < n
    reduced = np.stack([joint[leaf].sum(axis=0) for leaf in leaves])
    h = entropy(reduced.sum(axis=1))
    assert h-info(reduced) <= theta*h+1e-11
    assert h <= info(joint)/(1-theta)+1e-11
    assert len(leaves) < n
    print("deterministic threshold tree depth/leaves, residual and conditional entropy ratio",
          depth, len(leaves), losses.max(), max_ratio)


def scores():
    # Dependent latent coordinates and an independent product given a hidden slice.
    rng = np.random.default_rng(6504)
    n = 80
    prior = rng.lognormal(size=n)
    prior /= prior.sum()
    joint_features = rng.uniform(size=(n, 12))
    joint_features /= joint_features.sum(axis=1)[:, None]
    j = prior[:, None]*joint_features
    g = rng.choice(2, size=(12, 3))
    prefix = np.zeros(12, dtype=int)
    mart = []
    for bit in g.T:
        center = np.empty(12)
        for k in np.unique(prefix):
            mask = prefix == k
            center[mask] = np.average(bit[mask], weights=j.sum(axis=0)[mask])
        mart.append(bit-center)
        prefix = prefix*2 + bit
    h = joint_features @ np.stack(mart, axis=1)
    assert np.max(abs(prior @ h)) < 1e-14
    # True symmetric positive contraction on L^2(prior).
    p = .96*np.eye(n) + .04*np.repeat(prior[None, :], n, axis=0)
    corr = lambda t: np.sum(h * (np.linalg.matrix_power(p, t) @ h)*prior[:, None], axis=0)
    assert min(corr(1)) > .001
    for t in (2, 7, 19, 36):
        assert np.min(corr(t)-corr(1)**t/corr(0)**(t-1)) >= -1e-13
        cp = prior[:, None]*np.linalg.matrix_power(p, t)
        score = h @ h.T
        gain = np.sum(cp*score)
        l = gain/(16*h.shape[1])
        trial = l*gain-np.log(np.sum(prior[:, None]*prior[None, :]*np.exp(l*score)))
        assert 0 < trial <= info(cp) + 1e-12
        assert trial >= gain**2/(32*h.shape[1]) - 1e-12

    # A fully sample-dependent signed estimator with the correct pair marginal.
    t = 10
    target = prior[:, None]*np.linalg.matrix_power(p, t)
    decoder = j.T / j.sum(axis=0)[:, None]
    q = np.einsum("xy,yz->xzy", j, decoder)
    q0 = q.sum(axis=2)
    w = target/q0
    # Add an independent symmetric sign with zero mean.
    amplitude = 2.0
    signed = np.stack((w+amplitude, w-amplitude), axis=2)
    assert signed.min() < 0 and np.max(abs(signed.mean(axis=2)*q0-target)) < 1e-13
    w2 = np.sum(q0*(w*w+amplitude**2))
    assert np.log(12*w2) >= info(target) - 1e-13
    tilt = q*w[:, :, None]
    assert np.max(abs(tilt.sum(axis=2)-target)) < 1e-13
    kl = np.sum(tilt*np.log(tilt/q))
    assert info(target) <= entropy(tilt.sum(axis=(0, 1)))+kl+1e-12
    scores = h @ h.T
    norm = np.linalg.norm(h, axis=1)
    unit_score = scores / norm[None, :]
    mgf = np.sum(prior[:, None]*q0.sum(axis=0)[None, :]*np.exp(unit_score**2/16))
    assert mgf <= 3.
    second = np.sum(q0*unit_score**2)
    upper = 16*(np.log(3)+info(j))
    assert second <= upper
    assert np.sum(target*scores)**2 <= upper*np.sum(q0*(w*w+amplitude**2)*norm[None, :]**2)
    print("signed unbiased test, target information, second moment and tilted program entropy",
          info(target), w2, entropy(tilt.sum(axis=(0, 1))))


if __name__ == "__main__":
    compress()
    scores()
