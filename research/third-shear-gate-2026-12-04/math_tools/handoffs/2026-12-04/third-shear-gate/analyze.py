"""Rebuild the joint whole-chain event from the two fingerprint-matched Wilson archives."""
import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.stats import t as student

HERE = Path(__file__).resolve().parent
DAY = HERE.parent
READERS = "PBM"
PAIRS = [(i, j) for i in range(3) for j in range(i, 3)]
SIDES = (4, 6)
PAD = 1e-9
CRIT = np.ceil(1e6 * student.ppf(1 - .05 / 132, 23)) / 1e6
MOMENTS = [f"MM{j}" for j in range(2, 7)]
NAMES = ([f"C{g}{i}" for g in READERS for i in (1, 2, 3)] + MOMENTS +
         [a + READERS[i] + READERS[j] for a in ("H", "W") for i, j in PAIRS] +
         ["C" + g + "c" for g in READERS] + ["Dc", "Cgc", "Hg", "Wg"])


def unpack(x):
    m = np.empty((*x.shape[:-1], 3, 3))
    for a, (i, j) in enumerate(PAIRS):
        m[..., i, j] = m[..., j, i] = x[..., a]
    return m


def training():
    with np.load(DAY / "paired-prefix/source.npz", allow_pickle=False) as f:
        raw = f["frames"]
    out = {}
    for k, (side, path) in enumerate(zip(SIDES, ("physical37-measure/magnetic.npz",
                                              "physical38-measure/frames.npz"))):
        means = raw[k, :, :, 48:57].reshape(32, 32, 3, 3).mean(axis=(0, 1))
        old = np.array([means[:, 0], means[:, 1] - 17 * means[:, 0] / 16]) / np.sqrt(side)
        cross = np.cross(*old)
        source = np.rint(4096 * cross / cross[-1]).astype(int)
        with np.load(DAY / path, allow_pickle=False) as f:
            h = unpack(f["frames"][..., :6].mean(axis=(0, 1))) * 1e6
        old_cost = h[1:, 1:]
        ridge = 2 + max(0., -np.linalg.eigvalsh(old_cost)[0])
        adjust = np.linalg.solve(old_cost + ridge * np.eye(2), -h[1:, 0])
        reader = np.r_[1024, np.rint(1024 * np.clip(adjust, -2, 2)).astype(int)]
        expected = ((13, -842, 4096), (1024, -50, -354)) if side == 4 else (
                    (17, -659, 4096), (1024, 129, 250))
        assert tuple(source) == expected[0] and tuple(reader) == expected[1]
        out[str(side)] = dict(source_numerators=source.tolist(), reader_numerators=reader.tolist(),
                              response_MB=old.tolist(), rounded_MB=(old @ (source / 4096)).tolist())
    return out


def readout(side, source, cost, design):
    if source.shape != (24, 24, 60) or cost.shape != (24, 24, 27):
        raise ValueError("incomplete cohort")
    np.testing.assert_array_equal(source[..., 58:60], cost[..., 25:27])
    assert len(np.unique(cost[..., 25:27].reshape(-1, 2), axis=0)) == 576
    assert np.min(np.linalg.eigvalsh(unpack(cost[..., 18:24]))) > -1e-12
    assert np.min(np.linalg.eigvalsh(unpack(cost[..., 6:12]))) > -1e-12
    assert np.all(cost[..., 24] == 128)
    c = np.array(design["source_numerators"]) / 4096
    g = np.array(design["reader_numerators"]) / 1024
    # Source archive order is (time, M B P), in volume normalization.
    raw_c = source[..., :9].reshape(24, 24, 3, 3)
    corr = np.take(raw_c, [2, 1, 0], axis=-1).swapaxes(-2, -1) / np.sqrt(side)
    moments = source[..., 3:18:3]
    h, w = cost[..., :6], cost[..., 18:24]
    cc = corr @ c
    hg = np.einsum("i,...ij,j->...", g, unpack(h), g)
    wg = np.einsum("i,...ij,j->...", g, unpack(w), g)
    extra = np.stack([source[..., 19], cc @ g, hg, wg], axis=-1)
    columns = np.concatenate([corr.reshape(24, 24, 9), moments, h, w, cc, extra], axis=-1)
    chain = columns.mean(axis=1)
    assert chain.shape == (24, len(NAMES)) == (24, 33)
    l1, g1 = np.abs(c).sum(), np.abs(g).sum()
    pads = PAD * np.r_[np.ones(9) / np.sqrt(side), np.ones(17),
                       np.full(3, l1 / np.sqrt(side)), l1**2, g1 * l1 / np.sqrt(side),
                       g1**2, g1**2]
    covariance = np.cov(chain, rowvar=False, ddof=1) / len(chain)
    avg = chain.mean(axis=0)
    se = chain.std(axis=0, ddof=1) / np.sqrt(len(chain))
    radius = CRIT * se + pads
    lo, hi = np.nextafter(avg - radius, -np.inf), np.nextafter(avg + radius, np.inf)
    stats = {n: dict(mean=float(v), se=float(s), lo=float(a), hi=float(b))
             for n, v, s, a, b in zip(NAMES, avg, se, lo, hi)}
    jack = (24 * avg - chain) / 23
    diag = dict(cold=chain[::2].mean(axis=0).tolist(), hot=chain[1::2].mean(axis=0).tolist(),
                leave_one_min=jack.min(axis=0).tolist(), leave_one_max=jack.max(axis=0).tolist())
    # Same labelled wave, alternative unanchored moment estimator, only diagnostic.
    gram_steps = np.add.outer(range(3), range(3))
    delta = np.einsum("i,...ij,j->...", c, moments[..., gram_steps], c) - source[..., 19]
    delta = delta.mean(axis=1)
    diag["direct_vs_moments"] = dict(moments_minus_direct=float(delta.mean()),
                                     paired_se=float(delta.std(ddof=1) / np.sqrt(24)))
    ahead = source[..., 6:15].reshape(24, 24, 3, 3)
    ahead = np.take(ahead, [2, 1, 0], axis=-1).swapaxes(-2, -1) / np.sqrt(side)
    time_diff = ((corr - ahead) @ c).mean(axis=1)
    time_diff = np.column_stack((time_diff, time_diff @ g))
    diag["two_step_source_difference_exploratory"] = {
        name: dict(mean=float(v.mean()), se=float(v.std(ddof=1) / np.sqrt(24)))
        for name, v in zip(("P", "B", "M", "g"), time_diff.T)}
    gates = {name: gate(stats[cn], stats["Dc"], stats[hn], stats[wn])
             for name, cn, hn, wn in [("P", "CPc", "HPP", "WPP"), ("g", "Cgc", "Hg", "Wg")]}
    def interval_matrix(names):
        return [np.array([stats[n][key] for n in names]) for key in ("lo", "hi")]
    cl, cu = [x.reshape(3, 3) for x in interval_matrix(NAMES[:9])]
    dl, du = [x[gram_steps] for x in interval_matrix(MOMENTS)]
    def norm_upper(width):
        return np.sqrt(np.linalg.norm(width, 1) * np.linalg.norm(width, np.inf))
    def eig_bounds(lower, upper):
        mid, rad = (upper + lower) / 2, norm_upper((upper - lower) / 2)
        eig = np.linalg.eigvalsh(mid)
        return [float(eig[0] - rad), float(eig[-1] + rad)]
    singular = np.linalg.svd((cl + cu) / 2, compute_uv=False)[-1]
    sigma = max(0., singular - norm_upper((cu - cl) / 2))
    dvals = eig_bounds(dl, du)
    hvals = eig_bounds(*[unpack(x) for x in interval_matrix(NAMES[14:20])])
    wvals = eig_bounds(*[unpack(x) for x in interval_matrix(NAMES[20:26])])
    share = max(0., sigma / np.sqrt(dvals[1]) - np.sqrt(hvals[1]))**2 / wvals[1]
    rank = dict(sigma_center=float(singular), sigma_lower=float(sigma), D_eig=dvals,
                H_eig=hvals, W_eig=wvals, uniform_share_lower=float(share))
    return dict(rows=stats, gates=gates, full=rank, diagnostics=diag,
                covariance_of_mean=covariance.tolist(), chain_means=chain.tolist())


def gate(c, d, h, w):
    abs_lo, abs_hi = max(0., c["lo"], -c["hi"]), max(abs(c["lo"]), abs(c["hi"]))
    if min(d["hi"], h["hi"], w["lo"]) <= 0:
        raise ValueError("event inconsistent or norm upper/lower unavailable")
    dlo = max(0., d["lo"], abs_lo**2 / w["hi"])
    hh = min(h["hi"], w["hi"])
    return dict(lower=abs_lo**2 - d["hi"] * hh,
                upper=abs_hi**2 - dlo * max(0., h["lo"]),
                source_lower=dlo,
                share_lower=max(0., abs_lo / np.sqrt(d["hi"]) - np.sqrt(hh))**2 / w["hi"],
                response_required=np.sqrt(d["hi"] * hh))


def make():
    train = training()
    with np.load(DAY / "physical39-measure/frames.npz", allow_pickle=False) as f:
        source = f["frames"]
    with np.load(HERE / "costs.npz", allow_pickle=False) as f:
        cost = f["frames"]
    if np.unique(cost[..., 25:27].reshape(-1, 2), axis=0).shape[0] != 1152:
        raise ValueError("field fingerprints repeated between cohorts")
    sets = {str(s): readout(s, source[i], cost[i], train[str(s)]) for i, s in enumerate(SIDES)}
    return dict(schema=1, names=NAMES, training=train, confirmation=sets,
                t23_upper=float(CRIT), margins=66, nominal_failure_upper=.05,
                source_frame_sha256=sha256(source.tobytes()).hexdigest(),
                cost_frame_sha256=sha256(cost.tobytes()).hexdigest(), matched_frames=1152)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path)
    args = parser.parse_args()
    result = make()
    if args.save:
        with args.save.open("x") as out:
            json.dump(result, out, ensure_ascii=False, indent=1, allow_nan=False)
            out.write("\n")
    print("matched", result["matched_frames"], "t upper", result["t23_upper"])
    for side, rows in result["confirmation"].items():
        print(side, rows["gates"], rows["full"])
