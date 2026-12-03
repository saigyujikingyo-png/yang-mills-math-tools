"""Same-frame three-axis paired audit. No fresh acceptance event."""
from hashlib import sha256
from pathlib import Path
import argparse
import json
import numpy as np

HERE = Path(__file__).resolve().parent
FILES = {
    "reflected-fourth/cyclic.npz": "347d00b93e153ed3124810ee05d15a8f300f9fd1d3732f0eaf23bdf35931afdc",
    "reflected-fourth/moments.npz": "56f5afff28bbbca740c5da5ea1bcb9b9bf912463eb6fdda40838807a79a266a9",
    "reflected-fourth/orbit.npz": "4be00f4c837622140450def41ed79565e202abc95fed5196e85be752ee63b43b",
    "reflected-fourth/report.json": "bdff3a26d96c66ff697e5d694e2307a95ca4903e53963ca4122d564982e41abf",
    "joint-field/bridge-validation.npz": "d715ea8371c4570fa3eae410ffdebedbbf6e3b3b347d8297f82bc3f8ad0bc6dd",
    "joint-field/validation.npz": "2927ad22ecd72af3415c1fdef9566086e1e8588e17e1c9cbd11a58f261630e0b"
}


def tr(a):
    return np.trace(a, axis1=-1, axis2=-2)/3


def extract(root):
    arrays = {}
    for f, h in FILES.items():
        p = root/f
        assert sha256(p.read_bytes()).hexdigest() == h, f
        if p.suffix == ".npz":
            with np.load(p, allow_pickle=False) as z:
                a = z["frames"]
                assert np.isfinite(a).all()
                arrays[p.stem] = a
        else:
            ref = json.loads(p.read_bytes())
    short = arrays["cyclic"]
    old = arrays["validation"]
    assert short.shape == (192,96,5,3,3)
    err = abs(4096*tr(short[...,2:4,:,:])-old[:,:,0,[6,9]]).max()
    assert err < 1e-11
    B = arrays["orbit"]
    X = arrays["moments"]
    J = arrays["bridge-validation"]
    assert B.shape == (2,48,64,6,2,3,3) and X.shape == (2,48,64,149)
    assert np.array_equal(X[...,:16], J[:,:,:,0])
    err2 = max(np.max(abs(tr(B[:,:,:,k,q])-X[...,66+15*k+7*q]))
               for k in range(6) for q in range(2))
    assert err2 < 1e-11
    # Keep each 3x3 matrix and every chain, including the original common W.
    data = dict(short=short.mean(1), W=J[:,:,:,1,15].mean(2),
                B=B[:,:,:,2].mean(2), trace_errors=np.array([err,err2]))
    out = analyze(**data)
    reference = ref["h_equals_a"]["gain"]
    for key in ("mean","chain_se"):
        assert abs(out["a"]["gain"][key]-reference[key]) < 1.e-18
    for L in ("4","6"):
        for label in ("equal","delayed"):
            match = ref["h_equals_4a"][L]["filters"]["off2"][label]
            for name in ("averaged_squares","paired_tangent"):
                for key in ("mean","chain_se"):
                    assert abs(out["4a"][L][label][name][key]-match[name][key]) < 1.e-16
    return data


def stat(x):
    return dict(mean=float(x.mean()), chain_se=float(x.std(ddof=1)/np.sqrt(len(x))))


def paired(x, w):
    # Across-chain covariance of the mean. All within-chain dependence survives.
    x = x.reshape(len(x),-1)
    C = np.cov(x, rowvar=False)/len(x)
    cost = float(w@C@w)
    diag = float(w@(C.diagonal()*w))
    assert np.isclose(cost,stat(x@w)["chain_se"]**2, rtol=1e-11, atol=1e-37)
    return dict(variance=cost, diagonal_cost=diag, off_diagonal_cost=cost-diag,
                se_ratio_to_false_independence=float(np.sqrt(cost/diag)))


def analyze(short, W, B, trace_errors):
    weights = np.array([9/8,3/2,1/2])
    a = short.mean((-2,-1))
    gain = a[:,2:]@weights
    diag = tr(short)[:,2:]@weights
    r = dict(A=[stat(x) for x in a.T], gain=stat(gain),
             trace_only=stat(diag), gain_minus_trace=stat(gain-diag),
             cost27=paired(short[:,2:], np.repeat(weights/9,9)))
    long = {}
    for i,L in enumerate(("4","6")):
        d = dict(W=stat(W[i]))
        for q,label in enumerate(("equal","delayed")):
            matrix = B[i,:,q]
            cap = ((49.36,5.63),(108.71,11.13))[i][q]
            v = matrix.mean((1,2))
            mult = 1+.43**36
            test = cap*(2e-4*W[i]-1e-8)-mult*v
            columns = np.column_stack((W[i],matrix.reshape(len(v),9)))
            d[label] = dict(averaged_squares=stat(v), trace=stat(tr(matrix)),
                            trace_minus_average=stat(tr(matrix)-v), threshold=cap,
                            paired_tangent=stat(test),
                            full_cost=paired(columns,np.r_[2e-4*cap,np.full(9,-mult/9)]))
        d["equal_minus_delayed"] = stat((B[i,:,0]-B[i,:,1]).mean((1,2)))
        long[L] = d
    return {"a":r, "4a":long, "max_frame_trace_errors":trace_errors.tolist(),
            "status":"Paired descriptive replay. M0 and M4 only have population upper estimators."}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources",type=Path,help="parent of reflected-fourth and joint-field")
    ap.add_argument("--create",action="store_true",help="only for a fresh reduction")
    opt = ap.parse_args()
    path = HERE/"axis_chains.npz"
    if opt.sources:
        full = extract(opt.sources)
        if opt.create:
            with path.open("xb") as f:
                np.savez_compressed(f,**full)
    else:
        assert not opt.create
    with np.load(path,allow_pickle=False) as z:
        if opt.sources:
            assert set(z.files)==set(full) and all(np.array_equal(v,z[k]) for k,v in full.items())
        print(json.dumps(analyze(**z),indent=2,allow_nan=False))
