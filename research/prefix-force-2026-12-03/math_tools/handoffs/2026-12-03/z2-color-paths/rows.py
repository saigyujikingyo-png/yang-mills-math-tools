"""Ordered frame schema and frozen-ruler fitting for the same-source colour experiment."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
E = np.eye(7)
FEATURES = ("PM", "PR", "PS", "P2M", "Pv", "P5v", "P9v")
BLOCKS = (("score",3,0), ("transfer",7,3), ("realnorm",7,0), ("endpoint",3,0),
          ("color",7,0), ("bias",7,0), ("trialnorm",7,0), ("with_endpoint",7,3),
          ("pairs",7,0), ("bare",2,0))
SHAPES = {}
beg = 0
for name, m, n in BLOCKS:
    length = m*n if n else m*(m+1)//2
    SHAPES[name] = slice(beg, beg+length), m, n
    beg += length
assert beg == 197


def unpack(values, name):
    sl, m, n = SHAPES[name]
    if n:
        return values[sl].reshape(m, n)
    ans = np.empty((m, m))
    inds = np.triu_indices(m)
    ans[inds] = values[sl]
    ans[inds[::-1]] = values[sl]
    return ans


def bil(name, x, y):
    """197-field linear row for x^T G y; upper triangles store raw cross entries."""
    sl, m, n = SHAPES[name]
    if len(x) != m or len(y) != (n or m):
        raise ValueError(name)
    row = np.zeros(197)
    product = np.outer(x, y)
    if n:
        row[sl] = product.ravel()
    else:
        product += np.tril(product, -1).T
        row[sl] = product[np.triu_indices(m)]
    return row


def envelope(side):
    src = np.array([2,2,2,2,6,6,6], dtype=float)
    # Sphere-gradient norm per link <=2, |staple|<=6; fixed colour has V/2 links.
    score = np.full(3, 3+6*2.299188)
    ep = np.full(3, 2.)
    sizes = [(score,score,1), (src,score,1), (src,src,1), (ep,ep,1),
             (src,src,2), (src,src,4), (src,src,1), (src,ep,1),
             (src,src,4), (ep[:2],ep[:2],2)]
    result = np.empty(197)
    for (name,m,n),(a,b,factor) in zip(BLOCKS, sizes):
        sl = SHAPES[name][0]
        arr = np.outer(a,b)*factor*side**3
        result[sl] = arr.ravel() if n else arr[np.triu_indices(m)]
    return result


def filehash(path):
    return sha256(path.read_bytes()).hexdigest()


def read(split):
    path = HERE / (split+".npz")
    with np.load(path, allow_pickle=False) as a:
        assert a["source"].item() == filehash(HERE/"observe.cpp")
        assert a["design"].item() == filehash(HERE/"design.json")
        assert a["build"].item() == filehash(HERE/"build.py")
        ids = tuple(range(4) if split=="train" else range(4,20))
        assert tuple(a["ids"]) == ids
        out = a["frames"]
        assert out.shape == (2,len(ids),32,197) and np.isfinite(out).all()
        return out


def solve(A, b):
    # Stabilization is confined to choosing trial vectors on the training chains.
    eig, vec = np.linalg.eigh(A)
    ridge = max(.00003, .001*np.max(abs(eig)))
    return vec @ ((vec.T@b).T/np.maximum(eig,ridge)).T


def quant(x):
    return np.round(np.clip(x, -4, 4)*4096)/4096


def target(u):
    return E[6]+u*(E[5]-E[4])


def fit():
    frames = read("train")
    ref = json.loads((HERE/"reference.json").read_text())
    out = {"train_sha256":filehash(HERE/"train.npz"), "boxes":{}}
    for side, data in zip((4,6), frames):
        avg = data.mean((0,1))
        g, j, nn, ep, jo = [unpack(avg,k) for k in
                             ("score","transfer","realnorm","endpoint","with_endpoint")]
        u0 = float(np.mean(ref["boxes"][str(side)]["u"]))
        fc = target(u0)
        pivots = []
        for k in (2,3):
            c = E[k] - quant(solve(nn[:2,:2], nn[:2,k])) @ E[:2]
            # Conditional L2 pivot in the source direction, with a noise floor on training only.
            denom = max(c@nn@c, 0.0003)
            gain = float((c@nn@fc)**2/denom)
            pivots.append(dict(k=k, residual=c.tolist(), score=gain,
                               training_pivot=float(c@nn@c)))
        third = max(pivots,key=lambda item: item["score"])["k"]
        fits = []
        for ix in ([0,1],[0,1,third]):
            a = quant(solve(nn[np.ix_(ix,ix)], nn[ix,:]))
            fits.append((a.T @ E[ix]).tolist())
        out["boxes"][str(side)] = {
            "u0":u0, "third":third, "pivots":pivots, "fits":fits,
            "scorefit":quant(solve(g,j.T).T).tolist(),
            "linear_endpoint":quant(solve(ep[:2,:2], nn[:2,:]).T).tolist(),
            "product_endpoint":quant(solve(ep,jo.T).T).tolist()
        }
    return out


if __name__ == "__main__":
    if sys.argv[1:] != ["fit"]:
        raise SystemExit("usage: rows.py fit")
    print(json.dumps(fit(), indent=2, allow_nan=False))
