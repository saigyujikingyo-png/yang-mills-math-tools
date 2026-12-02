"""Wilson pressure, eight link colours and temporal projection checks."""

import argparse
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy.special import ive


# Slab::snapshot stores (time,z,y,x,direction,quaternion), with dir=(t,x,y,z).
AXES = (0, 3, 2, 1)


def vecnorm(q):
    return np.sqrt(np.einsum("...a,...a->...", q, q))


def multiply(q, p):
    z = np.empty_like(q)
    z[..., 0] = q[..., 0]*p[..., 0] - np.einsum("...a,...a->...", q[..., 1:], p[..., 1:])
    z[..., 1:] = q[..., :1]*p[..., 1:]+p[..., :1]*q[..., 1:]+np.cross(q[..., 1:], p[..., 1:])
    return z


def adjoint(q):
    return q*np.array([1., -1., -1., -1.])


def shift(q, direction, delta=1):
    return np.roll(q, -delta, axis=AXES[direction])


def wilson_projection(links, beta):
    box = links.shape[:4]
    if any(length % 2 or length < 4 for length in box) or links.shape[4:] != (4, 4):
        raise ValueError("expected four even periods >=4 and final (4 directions, 4 quaternion components)")
    coords = np.indices(box)
    colour_totals = np.zeros(8)
    layer_residuals = np.zeros((box[0], 8))
    raw_layer = np.zeros(box[0])
    smooth_layer = np.zeros(box[0])
    plaquettes = electric = conditional = 0.
    for mu in range(4):
        link = links[..., mu, :]
        staple = np.zeros_like(link)
        past = np.zeros_like(link)
        for nu in range(4):
            if nu == mu:
                continue
            other = links[..., nu, :]
            upper = multiply(multiply(other, shift(link, nu)), adjoint(shift(other, mu)))
            lower = shift(multiply(multiply(adjoint(other), link), shift(other, mu)), nu, -1)
            staple += upper+lower
            if nu == 0:
                past = lower
            if mu < nu:
                face = np.einsum("...a,...a->...", link, upper)
                plaquettes += face.sum()
                raw_layer += face.sum(axis=(1,2,3))
        weight = np.einsum("...a,...a->...", link, staple)
        r = vecnorm(staple)
        k = beta*r
        local = np.zeros_like(r)
        mask = k > 0
        local[mask] = r[mask]*ive(2,k[mask])/ive(1,k[mask])
        coefficient = np.zeros_like(r)
        coefficient[mask] = local[mask]/r[mask]**2
        raw_past = np.einsum("...a,...a->...",link,past)
        smooth_past = coefficient*np.einsum("...a,...a->...",staple,past)
        smooth_layer += (local-smooth_past).sum(axis=(1,2,3))/4
        smooth_layer += np.roll(smooth_past.sum(axis=(1,2,3)),-1)/4
        electric += weight.sum()
        conditional += local.sum()
        parity = (np.sum(coords, axis=0)-coords[AXES[mu]]) % 2
        for p in range(2):
            selector = parity == p
            colour_totals[2*mu+p] = np.sum((weight-local)[selector])
            res_past = (raw_past-smooth_past)*selector
            res_now = (weight-local)*selector-res_past
            layer_residuals[:,2*mu+p] = res_now.sum(axis=(1,2,3))+np.roll(res_past.sum(axis=(1,2,3)),-1)
    conditionals = plaquettes-colour_totals
    smoothed = conditional/4
    centered = colour_totals-np.mean(colour_totals)
    gain = centered@centered/2
    layer_gain = np.sum((layer_residuals-layer_residuals.mean(axis=1,keepdims=True))**2,axis=1)/2
    errors = [
        abs(electric/4-plaquettes),
        abs(np.sum(conditionals)/4-plaquettes-smoothed),
        abs(np.sum((conditionals[:, None]-conditionals[None, :])**2)/32-gain),
        abs(smooth_layer.sum()-smoothed),
        np.max(np.abs(raw_layer-layer_residuals.sum(axis=1)/4-smooth_layer)),
    ]
    return {
        "S": float(plaquettes), "Q_S": float(smoothed),
        "colour_residual_sums": colour_totals.tolist(), "variance_gain_term": float(gain),
        "layer_raw": raw_layer.tolist(), "layer_smooth": smooth_layer.tolist(),
        "layer_variance_gain_term": layer_gain.tolist(),
        "max_algebra_discrepancy": float(max(errors)),
    }


def temporal_score_check(r, h, interaction=.44):
    beta, external = .83, .17
    spin = np.array([-1., 1.])
    bond = interaction*spin[:, None]*spin[None, :]+external*(spin[:, None]+spin[None, :])/2
    t = np.exp(beta*bond)
    dt = bond*t

    def kernel_score(d):
        powers = [np.linalg.matrix_power(t, i) for i in range(d+1)]
        return sum(powers[i]@dt@powers[d-1-i] for i in range(d))/powers[d]

    short, long = kernel_score(h), kernel_score(2*h)
    masses, rows = [], []
    for path in product(range(2), repeat=r):
        x = np.array(path)
        next_x = np.roll(x, -1)
        masses.append(np.prod(t[x, next_x]))
        complete = np.sum(bond[x, next_x])
        z = x[::h]
        sh = short[z, np.roll(z,-1)]
        lg = long[z, np.roll(z,-2)]
        a, b, c = sh.sum(), lg[::2].sum(), lg[1::2].sum()
        y = lg+np.roll(lg,-1)-sh-np.roll(sh,-2)
        assert abs(r*y.mean()/(2*h) - (b+c-a)) < 1e-12
        rows.append([complete, a, b, c, b+c-a])
    weights = np.array(masses)/sum(masses)
    values = np.array(rows)
    means = weights@values
    assert np.max(np.abs(means-means[0])) < 1e-11
    full, a, b, c, matched = (values-means).T
    vfull = weights@(full*full)
    fine = weights@((full-a)**2)
    parity = weights@((b-c)**2)
    vmatched = weights@(matched*matched)
    assert abs(vmatched+parity+fine-vfull) < 3e-11
    return {
        "time_steps": r, "separation": h, "raw_score_variance": float(vfull),
        "fine_conditional_reduction": float(fine), "parity_reduction": float(parity),
        "matched_variance": float(vmatched),
    }


def reference_layer(links, beta, layer):
    """Use complex 2x2 matrices and the four link basis values for each oriented face."""
    basis = np.array([
        [[1,0],[0,1]], [[1j,0],[0,-1j]], [[0,1],[-1,0]], [[0,1j],[1j,0]],
    ], dtype=complex)
    matrices = np.einsum("...b,bij->...ij", links,basis)
    all_staples = np.zeros_like(links)
    target_staples = np.zeros_like(links)
    box = links.shape[:4]
    raw = 0.
    for site in np.ndindex(box):
        def neighbour(mu):
            v = list(site)
            ax = AXES[mu]
            v[ax] = (v[ax]+1)%box[ax]
            return tuple(v)
        for mu in range(4):
            for nu in range(mu+1,4):
                edges = (site+(mu,),neighbour(mu)+(nu,),neighbour(nu)+(mu,),site+(nu,))
                mat = [matrices[e] if j<2 else matrices[e].conj().T for j,e in enumerate(edges)]
                is_target = site[0] == layer
                if is_target:
                    raw += np.trace(mat[0]@mat[1]@mat[2]@mat[3]).real/2
                for j,e in enumerate(edges):
                    rest = mat[(j+1)%4]@mat[(j+2)%4]@mat[(j+3)%4]
                    test = basis if j<2 else basis.conj().transpose(0,2,1)
                    h = np.einsum("bij,ji->b",test,rest).real/2
                    all_staples[e] += h
                    if is_target:
                        target_staples[e] += h
    r = vecnorm(all_staples)
    k = beta*r
    active = k>0
    smoothed = np.sum(np.einsum("...a,...a->...",all_staples,target_staples)[active]
                      *ive(2,k[active])/(r[active]*ive(1,k[active])))/4
    return raw, smoothed


def self_check():
    beta = 2.299188
    box = (4, 4, 4, 4)
    rng = np.random.default_rng(284110)
    u = rng.normal(size=box+(4, 4))
    u /= vecnorm(u)[..., None]
    g = rng.normal(size=box+(4,))
    g /= vecnorm(g)[..., None]
    gauged = np.empty_like(u)
    for mu in range(4):
        gauged[...,mu,:] = multiply(multiply(g, u[...,mu,:]), adjoint(shift(g,mu)))
    one, two = wilson_projection(u,beta), wilson_projection(gauged,beta)
    for name in ("S", "Q_S", "colour_residual_sums", "variance_gain_term"):
        np.testing.assert_allclose(one[name], two[name], rtol=1e-12, atol=1e-11)
    assert one["max_algebra_discrepancy"] < 1e-9
    reference = reference_layer(u,beta,1)
    np.testing.assert_allclose(reference,[one["layer_raw"][1],one["layer_smooth"][1]],
                               rtol=1e-12,atol=1e-12)
    long_box = rng.normal(size=(6,4,4,4,4,4))
    long_box /= vecnorm(long_box)[...,None]
    inside = wilson_projection(long_box,beta)
    # Change all links outside [0,3], including outgoing temporal links of time 3.
    long_box[3,...,0,:] = np.array([1.,0.,0.,0.])
    long_box[4:] = np.array([1.,0.,0.,0.])
    outside = wilson_projection(long_box,beta)
    for name in ("layer_raw","layer_smooth","layer_variance_gain_term"):
        assert abs(inside[name][1]-outside[name][1]) < 1e-10
    assert wilson_projection(u,0)["Q_S"] == 0
    flat = np.zeros_like(u)
    flat[...,0] = 1
    a = np.array(wilson_projection(flat,beta)["colour_residual_sums"])
    flat[0,0,0,0,0,0] = -1
    b = np.array(wilson_projection(flat,beta)["colour_residual_sums"])
    def A(r):
        return ive(2,r)/ive(1,r)
    d = 4-4*A(4*beta)-6+6*A(6*beta)
    expected = np.array([-12, 6*d]+[2*d]*6)
    np.testing.assert_allclose(b-a, expected, atol=1e-12)
    assert np.linalg.norm(expected-expected.mean())**2 >= 1152/13
    return {
        "gauge_invariance_max_error": float(max(
            np.max(np.abs(np.asarray(one[k])-np.asarray(two[k])))
            for k in ("S","Q_S","colour_residual_sums","variance_gain_term"))),
        "single_centre_link_class_change": (b-a).tolist(),
        "independent_oriented_matrix_layer_max_error": float(max(
            abs(reference[0]-one["layer_raw"][1]),abs(reference[1]-one["layer_smooth"][1]))),
        "temporal_projections": [temporal_score_check(6,1), temporal_score_check(12,1),
                                 temporal_score_check(12,2),
                                 temporal_score_check(6,1,interaction=0)],
    }


def independent_chain_variance(rows):
    means = rows.mean(axis=1)
    k = len(means)
    # Centring before multiplication avoids subtracting two large pressure squares.
    centered = rows-means.mean()
    per_chain = centered.mean(axis=1)
    cross = (per_chain.sum()**2-per_chain@per_chain)/(k*(k-1))
    return float(np.mean(centered**2)-cross)


def layer_variance_summary(values, key):
    rows = np.array([v[key] for v in values]).reshape(8,-1)
    estimate = independent_chain_variance(rows)
    leave_one = np.array([independent_chain_variance(np.delete(rows,j,axis=0)) for j in range(8)])
    return {"independent_chain_variance_estimate": estimate,
            "chain_jackknife_working_se": float(np.sqrt(7*np.mean((leave_one-leave_one.mean())**2)))}


def analyse_snapshots(directory):
    expected = [(c,d) for c in range(8) for d in (16,48)]
    results = []
    for c,d in expected:
        path = directory/f"chain{c}_draw{d}.f32"
        buf = path.read_bytes()
        if len(buf) != 663552:
            raise ValueError(f"unexpected byte count: {path}")
        links = np.frombuffer(buf,dtype="<f4").astype(float).reshape(6,12,12,12,4,4)
        norm = vecnorm(links)
        deviation = float(np.max(np.abs(norm-1)))
        if deviation > 1e-6:
            raise ValueError(f"unexpected quaternion norm: {path}")
        links /= norm[...,None]
        result = wilson_projection(links,2.299188)
        result.update(chain=c, draw=d, hot=bool(c%2), file=path.name,
                      sha256=hashlib.sha256(buf).hexdigest(), max_float32_norm_error=deviation)
        results.append(result)
    gains = np.array([r["variance_gain_term"] for r in results]).reshape(8,2)
    chain = gains.mean(axis=1)
    nface = 6*6*12**3
    both = np.array([[r["S"],r["Q_S"]] for r in results]).reshape(8,2,2)/nface
    layer_gain = np.array([r["layer_variance_gain_term"] for r in results]).reshape(8,-1).mean(axis=1)
    return {
        "box": [6,12,12,12], "beta": 2.299188, "nface": nface,
        "records": results, "chain_mean_variance_gain": chain.tolist(),
        "mean_variance_gain": float(chain.mean()),
        "working_se_across_eight_chain_means": float(chain.std(ddof=1)/np.sqrt(8)),
        "gain_min_max": [float(gains.min()), float(gains.max())],
        "cold_hot_gain_means": [float(chain[::2].mean()), float(chain[1::2].mean())],
        "early_late_gain_means": gains.mean(axis=0).tolist(),
        "mean_per_plaquette_raw_and_smooth": both.mean(axis=(0,1)).tolist(),
        "se_raw_and_smooth_across_eight_chain_means": (both.mean(axis=1).std(axis=0,ddof=1)/np.sqrt(8)).tolist(),
        "raw_minus_smooth_per_plaquette_working_se": float(
            np.diff(both.mean(axis=1),axis=1).std(ddof=1)/np.sqrt(8)),
        "largest_algebra_error": max(r["max_algebra_discrepancy"] for r in results),
        "single_layer": {"raw": layer_variance_summary(results,"layer_raw"),
                         "smooth": layer_variance_summary(results,"layer_smooth"),
                         "mean_variance_gain": float(layer_gain.mean()),
                         "gain_working_se_across_chain_means": float(layer_gain.std(ddof=1)/np.sqrt(8))},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot-dir", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    results = {"checks": self_check()}
    if args.snapshot_dir is not None:
        results["short_circle"] = analyse_snapshots(args.snapshot_dir)
    output = json.dumps(results, indent=2)
    if args.output is None:
        print(output)
    else:
        args.output.write_text(output+"\n")
        print(args.output)


if __name__ == "__main__":
    main()
