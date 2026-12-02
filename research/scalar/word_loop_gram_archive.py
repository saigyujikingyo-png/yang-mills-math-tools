"""Two-by-two time-difference forms from the frozen six-slice Wilson fields."""
import json
import sys
import csv
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from local_word_slab import SOURCE, name, read_sources
from wilson_exchange_parity import (AXIS, INVERSE, SHAPE, four_link_moments,
                                    incident_staples, moments_from_fields, multiply)


def features(u, staples, i, j, check):
    a, d = u[..., i, :], u[..., j, :]
    b = np.roll(d, -1, axis=AXIS[i])
    c = np.roll(a, -1, axis=AXIS[j])
    ab, dc = multiply(a, b), multiply(d, c)
    f = (ab*dc).sum(axis=-1)
    fields = (staples[i]-multiply(dc, b*INVERSE),
              np.roll(staples[j], -1, axis=AXIS[i])-multiply(a*INVERSE, dc),
              np.roll(staples[i], -1, axis=AXIS[j])-multiply(d*INVERSE, ab),
              staples[j]-multiply(ab, c*INVERSE))
    mean, var = moments_from_fields(fields)
    if check and (i,j) == (1,2):
        ref_mean, ref_var = four_link_moments(u)
        assert np.max(abs(mean[:, :, :-1, 0]-ref_mean)) < 1e-13
        assert np.max(abs(var[:, :, :-1, 0]-ref_var)) < 1e-13
    raw = np.stack([f-.5, f*f-1/3], axis=-1)
    conditional = np.stack([mean-.5, var+mean*mean-1/3], axis=-1)
    return raw, conditional


def cross(left, right, k):
    a = left.reshape(-1,2)
    b = np.roll(right, -k, axis=0).reshape(-1,2)
    m = a.T @ b / len(a)
    return (m+m.T)/2


def forms(cs):
    c1,c2,c3 = cs
    return np.stack([c1-2*c2+c3, 2*(c2-c3)])


def run_field(path, check):
    u = np.fromfile(path, dtype="<f4").reshape(SHAPE).astype(float)
    norms = np.linalg.norm(u, axis=-1, keepdims=True)
    assert np.max(abs(norms-1)) < 2e-6
    u /= norms
    staples = {i:incident_staples(u,i) for i in (1,2,3)}
    raw_cs, conditional_cs = [], []
    for i,j in combinations(staples,2):
        raw, m = features(u, staples, i, j, check)
        raw_cs.append([cross(raw,raw,k) for k in (1,2,3)])
        conditional_cs.append([(cross(m,raw,1)+cross(raw,m,1))/2,
                               cross(m,m,2),cross(m,m,3)])
        diff = raw-np.roll(raw, -1, axis=0)
        assert np.allclose(-cross(diff,diff,3), forms(raw_cs[-1])[1],
                           rtol=0, atol=1e-14)
    return np.stack([forms(np.mean(cs,axis=0)) for cs in (raw_cs,conditional_cs)])


def summarize(pair):
    near,far = pair
    ratios = eigvalsh(far,near).tolist() if eigvalsh(near)[0]>0 else None
    return dict(near=near.tolist(),far=far.tolist(),generalized=ratios,
                contrast_eigenvalues=eigvalsh(near/2-far).tolist())


def main():
    source_hash = read_sources()
    chains = np.array([np.mean([run_field(SOURCE/(name(chain,draw)+".f32"),
                                         (chain,draw)==(0,16)) for draw in (16,48)],
                              axis=0) for chain in range(8)])
    out = dict(source_sha256=source_hash, chain_matrices=chains.tolist(),
               order=["raw","conditioned"])
    for i, key in enumerate(out["order"]):
        items = chains[:,i]
        out[key] = summarize(items.mean(axis=0))
        out[key]["leave_one_out"] = [summarize(np.delete(items,j,axis=0).mean(axis=0))
                                     for j in range(len(items))]
    (HERE/"word_loop_gram_archive.json").write_text(json.dumps(out,indent=2)+"\n")
    for key in out["order"]:
        print(key,{k:v for k,v in out[key].items() if k!="leave_one_out"})
        print("leave-one-chain ratios:",[s["generalized"] for s in out[key]["leave_one_out"]])


def matched_local_forms():
    """Local magnetic plaquette and fixed-size loop, with equal chain weights."""
    for filename in ("nt4.csv","nt6.csv","nt8.csv","replication/nt4.csv",
                     "larger-space/nt4.csv","longer-time/nt4.csv"):
        chains = defaultdict(list)
        with (HERE/"matched"/filename).open() as stream:
            for row in csv.DictReader(stream):
                differences = []
                for k in (1,2):
                    terms = {p:float(row[f"d{k}{p}"])-float(row[f"d{k+1}{p}"])
                             for p in ("pp","pw","ww")}
                    differences.append([[terms["pp"],terms["pw"]],[terms["pw"],terms["ww"]]])
                chains[row["rep"],row["start"]].append(differences)
        near,far = np.mean([np.mean(rows,axis=0) for rows in chains.values()],axis=0)
        print(filename,"minimum near eigenvalue",eigvalsh(near)[0],
              "ratios",summarize((near,far))["generalized"])


if __name__ == "__main__":
    if sys.argv[1:] == ["--matched"]:
        matched_local_forms()
    elif not sys.argv[1:]:
        main()
    else:
        raise SystemExit("usage: word_loop_gram_archive.py [--matched]")
