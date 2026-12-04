"""Rebuild all 49 signed whole-chain intervals and the old-plane cost bounds."""
import argparse
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t

HERE = Path(__file__).resolve().parent
WORDS = ("M", "B", "P", "h")
C = np.array([1/256, -11/64, 1.])
G = np.array([-6/5, 0., 1., 0.])
C1 = np.abs(C).sum()
G1 = np.abs(G).sum()
PAD = 1.e-9
DESIGN_HASH = "63af5ed8fa17d4e51d840e68773c64eec5a7f50a73b1fa4c2b77a9521841c42c"
FRAME_HASH = "2bd8389a95634615010cb8b6d99af083a04974cb2825928d6746781accd60c26"


def triangles(entries, n):
    i, j = np.triu_indices(n)
    matrix = np.empty((*entries.shape[:-1], n, n))
    matrix[..., i, j] = matrix[..., j, i] = entries
    return matrix


def band(chain, alpha, weight):
    crit = float(np.ceil(t.ppf(1 - alpha/2, len(chain) - 1)*1.e9)/1.e9)
    mean = float(chain.mean())
    se = float(chain.std(ddof=1)/sqrt(len(chain)))
    radius = crit*se + PAD*weight
    return dict(mean=mean, se=se, lo=float(np.nextafter(mean-radius, -np.inf)),
                hi=float(np.nextafter(mean+radius, np.inf)), alpha=alpha,
                critical=crit, numerical_pad=PAD*weight)


def distance(row):
    return max(0., row["lo"], -row["hi"])


def calculate():
    assert sha256((HERE/"design.json").read_bytes()).hexdigest() == DESIGN_HASH
    with np.load(HERE/"frames.npz", allow_pickle=False) as archive:
        raw = archive["frames"]
    assert raw.shape == (24,16,54) and np.isfinite(raw).all()
    assert sha256(raw.tobytes()).hexdigest() == FRAME_HASH
    assert (raw[...,51] == 6).all() and len(np.unique(raw[...,52:].reshape(-1,2), axis=0)) == 384
    r = raw[...,:12].reshape(24,16,4,3)
    w = triangles(raw[...,12:22], 4)
    h = triangles(raw[...,22:32], 4)
    d = triangles(raw[...,32:38], 3)
    np.testing.assert_allclose(C@d@C, raw[...,38], rtol=0, atol=4.e-15)
    np.testing.assert_array_equal(w[...,3,:], h[...,3,:])
    for matrix in (w, w+h, w-h):
        assert np.linalg.eigvalsh(matrix).min() >= -1.e-12

    frames, weights = {}, {}
    def add(name, value, weight=1.):
        frames[name], weights[name] = value, weight
    for i, word in enumerate(WORDS):
        for j in range(3):
            add(f"R_{word}{j+1}", r[...,i,j])
    for i, word in enumerate(WORDS):
        add(f"R_{word}c", r[...,i,:]@C, C1)
    for tag, matrix in (("W", w), ("H", h)):
        for i,j in zip(*np.triu_indices(4)):
            add(f"{tag}_{WORDS[i]}{WORDS[j]}", matrix[...,i,j])
    for i,j in zip(*np.triu_indices(3)):
        add(f"D_{i+1}{j+1}", d[...,i,j])
    add("D_c", raw[...,38], C1*C1)
    for tag, matrix in (("W", w), ("H", h)):
        add(tag+"_GG", G@matrix@G, G1*G1)
    gr = np.einsum("i,...ij->...j", G, r)
    for j in range(3):
        add(f"R_G{j+1}", gr[...,j], G1)
    assert len(frames) == 48
    add("R_Gc", gr@C, C1*G1)
    names = list(frames)
    values = np.stack(list(frames.values()), axis=-1)
    chain = values.mean(axis=1)
    rows = {n:band(v, .025 if n=="R_Gc" else .025/48, weights[n])
            for n,v in zip(names, chain.T)}
    gates = {}
    for lag in ("1", "2", "3", "c"):
        drow = rows["D_c" if lag=="c" else "D_"+lag+lag]
        dupper = drow["hi"]
        gates[lag] = {}
        for word in (*WORDS, "G"):
            response = rows["R_"+word+lag]
            upper = rows["W_"+word+word]["hi"]
            old = min(upper, rows["H_"+word+word]["hi"])
            assert dupper > 0 and upper > 0 and old >= 0
            rho = distance(response)
            translated = max(0., rho/sqrt(dupper) - sqrt(old))**2/upper
            # Deterministic 6^3 three-slab original-action comparison in innovation41.
            orbit = (2*5.8968e-269/3) * ((rho*rho)/(dupper*upper))
            gates[lag][word] = dict(response_distance=rho, required=sqrt(dupper*old),
                signed_threshold_margin=rho*rho-dupper*old,
                old_upper=old, bare_upper=upper, source_upper=dupper,
                old_subtracted_share=max(0., float(np.nextafter(translated, 0.))),
                orbit_share=max(0., float(np.nextafter(orbit, 0.))),
                source_lower=max(0.,drow["lo"],rho*rho/upper))
    diagnostics = {}
    for n in ("R_Mc", "R_Bc", "R_Pc", "R_hc", "R_Gc", "D_c"):
        x = frames[n]
        leave1 = (24*x.mean()-x.mean(axis=1))/23
        diagnostics[n] = dict(cold=float(x[::2].mean()), hot=float(x[1::2].mean()),
            first_frames=float(x[:,:8].mean()), last_frames=float(x[:,8:].mean()),
            first_chains=float(x[:12].mean()), last_chains=float(x[12:].mean()),
            leave_one_chain_range=[float(leave1.min()),float(leave1.max())])
    return dict(design_sha256=DESIGN_HASH, frame_sha256=FRAME_HASH, shape=list(raw.shape),
        chain_df=23, nominal_joint_failure=.05, names=names, rows=rows, gates=gates,
        diagnostics=diagnostics, chain_means=chain.tolist(),
        covariance_of_mean=(np.cov(chain.T)/24).tolist())


def check_equal(actual, stored):
    if isinstance(actual, dict):
        assert actual.keys() == stored.keys()
        for k in actual:
            check_equal(actual[k], stored[k])
    elif isinstance(actual, list) and actual and isinstance(actual[0], (float,list)):
        np.testing.assert_allclose(actual, stored, rtol=2.e-11, atol=1.e-23)
    elif isinstance(actual, float):
        np.testing.assert_allclose(actual, stored, rtol=2.e-11, atol=1.e-23)
    else:
        assert actual == stored


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="create report.json once")
    args = parser.parse_args()
    result = calculate()
    if args.write:
        with (HERE/"report.json").open("x") as out:
            json.dump(result, out, indent=1, allow_nan=False)
            out.write("\n")
    else:
        check_equal(result, json.loads((HERE/"report.json").read_text()))
    for name in ("R_Pc", "R_Gc", "D_c", "W_GG", "H_GG"):
        print(name, result["rows"][name])
    print("old-plane gates", result["gates"]["c"])
