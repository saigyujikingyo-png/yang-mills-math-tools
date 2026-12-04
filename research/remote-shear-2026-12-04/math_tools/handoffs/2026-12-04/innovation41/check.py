"""Recompute the preregistered signed responses and original two-wall cost gates."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t as student

HERE = Path(__file__).resolve().parent
READERS = ("M", "B", "Q", "h")
C = np.array([1/256, -11/64, 1.])
G = np.array([0., 0., 1., -.5])
PAIR = [(i, j) for i in range(4) for j in range(i, 4)]
TPAIR = [(i, j) for i in range(3) for j in range(i, 3)]
PAD = 1.e-9
CANONICAL_ALPHA = .0175/94


def united(x, pairs):
    n = pairs[-1][-1]+1
    out = np.zeros((*x.shape[:-1], n, n))
    for k,(i,j) in enumerate(pairs):
        out[..., i,j] = out[..., j,i] = x[..., k]
    return out


def band(series, alpha, pad, sign=0):
    """For sign=+/-1 return the single confidence endpoint in the original sign."""
    n = len(series)
    critical = float(np.ceil(1.e9*student.ppf(1-alpha/(1 if sign else 2), n-1))/1.e9)
    value = float(np.mean(series))
    se = float(np.std(series, ddof=1)/sqrt(n))
    lo = float(np.nextafter(value-critical*se-pad, -np.inf)) if sign>=0 else None
    hi = float(np.nextafter(value+critical*se+pad, np.inf)) if sign<=0 else None
    return dict(mean=value, se=se, lo=lo, hi=hi, alpha=alpha, critical=critical, pad=float(pad))


def column_table(frames, side):
    r = frames[..., :12].reshape(*frames.shape[:2], 4, 3)
    w = united(frames[..., 12:22], PAIR)
    h = united(frames[..., 22:32], PAIR)
    d = united(frames[..., 32:38], TPAIR)
    direct = frames[..., 38]
    np.testing.assert_allclose(np.einsum("i,...ij,j->...", C, d, C), direct, rtol=0, atol=8e-16)
    np.testing.assert_array_equal(h[..., :, 3], w[..., :, 3])
    for m in (w, w-h, w+h):
        assert np.linalg.eigvalsh(m).min() >= -1.e-12
    pl = np.array([13, -842, 4096] if side==4 else [17, -659, 4096])/4096
    names, columns, pads = [], [], []
    def add(name, x, cost=1.):
        names.append(name)
        columns.append(x)
        pads.append(cost*PAD)
    for i, name in enumerate(READERS):
        for j in range(3):
            add(f"R_{name}{j+1}", r[..., i, j])
    for i, name in enumerate(READERS):
        add("R_"+name+"c", r[..., i,:]@C, np.abs(C).sum())
    for label, matrix in (("W", w), ("H", h)):
        for i,j in PAIR:
            add(label+"_"+READERS[i]+READERS[j], matrix[...,i,j])
    for i,j in TPAIR:
        add(f"D_{i+1}{j+1}", d[...,i,j])
    add("D_c", direct, np.abs(C).sum()**2)
    for name, matrix in (("W",w), ("H",h)):
        add(name+"_GG", np.einsum("i,...ij,j->...", G, matrix, G), np.abs(G).sum()**2)
    for i,name in enumerate(READERS[:2]):
        add("R_"+name+"p", r[...,i,:]@pl, np.abs(pl).sum())
    assert len(names) == 47
    return names, np.stack(columns,axis=-1), pads, (r@C)@G


def interval(stats):
    return (stats["lo"],stats["hi"])


def distance(i):
    return max(0., i[0], -i[1])


def difference(x, y, factor):
    return (float(np.nextafter(x[0]-factor*y[1],-np.inf)),
            float(np.nextafter(x[1]-factor*y[0],np.inf)))


def sharp(i, newer):
    return (max(i[0],newer["lo"]) if newer["lo"] is not None else i[0],
            min(i[1],newer["hi"]) if newer["hi"] is not None else i[1])


def gate(response, d_row, w_row, h_row, epsilon):
    d_hi, w_hi, h_hi = d_row["hi"], w_row["hi"], min(h_row["hi"], w_row["hi"])
    if min(d_hi,w_hi) <= 0 or h_hi < 0:
        raise ValueError("empty intersection with required PSD/domain")
    rdist = distance(response)
    null_cost = sqrt(d_hi*h_hi)
    improve = max(0., rdist/sqrt(d_hi)-sqrt(h_hi))**2/w_hi
    tree = (2*epsilon/3)*(rdist**2/(w_hi*d_hi))
    return dict(response=list(response), response_distance=rdist, denominator_upper=d_hi,
                bare_upper=w_hi, old_upper=h_hi, response_required=null_cost,
                test_margin=rdist**2-d_hi*h_hi,
                reflection_share_lower=float(np.nextafter(improve,0.)),
                orbit_share_lower=float(np.nextafter(tree,0.)),
                denominator_lower=max(0.,d_row["lo"],rdist**2/w_hi))


def rank_check(rows):
    # A rectangular interval perturbation with row rescaling. A positive lower
    # bound certifies all realizations; zero leaves the test unresolved.
    lower = np.array([[rows[f"R_{g}{j}"]["lo"] for j in (1,2,3)] for g in READERS])
    upper = np.array([[rows[f"R_{g}{j}"]["hi"] for j in (1,2,3)] for g in READERS])
    center, radius = (upper+lower)/2, (upper-lower)/2
    center_scale = np.linalg.norm(center, axis=1)
    scale = np.maximum(center_scale,1.e-12)
    mid = center/scale[:,None]
    err = radius/scale[:,None]
    sigma = np.linalg.svd(mid,compute_uv=False)[-1]
    bound = sqrt(np.linalg.norm(err,1)*np.linalg.norm(err,np.inf))
    return dict(center_min_singular=float(sigma), perturbation_upper=float(bound),
                scaled_min_singular_lower=max(0.,float(sigma-bound)-1.e-12),
                row_scale=scale.tolist())


def analyze_box(frames, side):
    names, values, pads, gc = column_table(frames,side)
    chain = values.mean(axis=1)
    rows = {n:band(x, CANONICAL_ALPHA, p) for n,x,p in zip(names,chain.T,pads)}
    prim = "R_Mc" if side==4 else "R_Bc"
    directed = band(chain[:,names.index(prim)], .00625, np.abs(C).sum()*PAD,
                    1 if side==4 else -1)
    gb = band(gc.mean(axis=1), .005, np.abs(G).sum()*np.abs(C).sum()*PAD)
    eps = 6.8703e-127 if side==4 else 5.8968e-269
    gates = {}
    for j in ("1","2","3","c"):
        drow = rows["D_c" if j=="c" else "D_"+j+j]
        gates[j] = {}
        for word in ("M","B","Q","G"):
            if word=="G":
                ri = (interval(gb) if j=="c" else difference(interval(rows["R_Q"+j]),
                                                            interval(rows["R_h"+j]), .5))
            else:
                name = "R_"+word+j
                ri = interval(rows[name])
                if name==prim:
                    ri = sharp(ri,directed)
            gates[j][word] = gate(ri,drow,rows["W_"+word+word],rows["H_"+word+word],eps)
    select = ["R_"+w+"c" for w in READERS] + ["D_c"]
    idx = [names.index(s) for s in select]
    select = [*select,"R_Gc"]
    diag = np.concatenate((values[...,idx],gc[...,None]),axis=-1)
    leave1 = (32*diag.mean(axis=(0,1))-diag.mean(axis=1))/31
    info = dict(names=names, rows=rows, direct_primary=prim, primary=directed, Gc=gb,
                gates=gates, rank=rank_check(rows), diagnostics={
                    "names":select,"cold":diag[::2].mean(axis=(0,1)).tolist(),
                    "hot":diag[1::2].mean(axis=(0,1)).tolist(),
                    "early":diag[:,:16].mean(axis=(0,1)).tolist(),
                    "late":diag[:,16:].mean(axis=(0,1)).tolist(),
                    "leave_one_range":[leave1.min(axis=0).tolist(),leave1.max(axis=0).tolist()]},
                chain_means=chain.tolist(), covariance_of_mean=(np.cov(chain.T)/32).tolist(),
                raw_double_sha256=sha256(frames.tobytes()).hexdigest())
    return info, chain[:,names.index(prim)]


def calculate():
    design = (HERE/"design.json").read_bytes()
    assert sha256(design).hexdigest()=="cdb8726f02ca64d28a573a2650c1d6a21590a4674e6c1c47b6b83adb6d95b5fb"
    with np.load(HERE/"frames.npz",allow_pickle=False) as archive:
        a = archive["frames"]
    assert a.shape==(2,32,32,54) and np.isfinite(a).all()
    assert len(np.unique(a[...,52:].reshape(-1,2),axis=0))==2048
    assert all(np.all(x[...,51]==s) for x,s in zip(a,(4,6)))
    four, r4 = analyze_box(a[0],4)
    six, r6 = analyze_box(a[1],6)
    cross = band(r4-r6, .01, 2*np.abs(C).sum()*PAD,1)
    assert F("0.01")+2*F("0.00625")+2*F("0.005")+F("0.0175")==F(1,20)
    return dict(wave=["1/256","-11/64","1"],raw_frame_count=2048,
                design_sha256=sha256(design).hexdigest(), nominal_joint_failure=.05,
                canonical_symmetric_margins=94, primary_one_sided=3, primary_two_sided=2,
                cross_box_M4_minus_B6=cross, boxes={"4":four,"6":six})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    report=calculate()
    if args.write:
        with (HERE/"report.json").open("x") as out:
            json.dump(report,out,indent=1,allow_nan=False)
            out.write("\n")
    else:
        stored=json.loads((HERE/"report.json").read_text())
        # LAPACK and Student quantile implementations may differ below print precision.
        def check(x,y):
            if isinstance(x,dict):
                assert x.keys()==y.keys()
                for key in x:check(x[key],y[key])
            elif isinstance(x,list) and x and isinstance(x[0],(float,list)):
                np.testing.assert_allclose(x,y,rtol=5.e-12,atol=0)
            elif isinstance(x,float):
                np.testing.assert_allclose(x,y,rtol=5.e-12,atol=0)
            else:
                assert x==y
        check(report,stored)
    print("M4-B6 on c*:",report["cross_box_M4_minus_B6"])
    for side,box in report["boxes"].items():
        print(side,box["direct_primary"],box["primary"],"G",box["Gc"])
        print("c* cost gates",box["gates"]["c"])


if __name__=="__main__":
    main()
