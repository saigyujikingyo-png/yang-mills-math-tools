"""Use archival whole chains for the two different geometries and their own risks."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import numpy as np
from scipy.stats import t
from angular import coefficients
from spectral import c, C

HERE = Path(__file__).resolve().parent


def vacuum():
    ref = HERE.parent/"time42"
    old = run_path(str(ref/"check.py"))
    assert sha256((ref/"inputs.json").read_bytes()).hexdigest() == "cf940efe6e802e8fb498221e7a4b84b346b43cd988c5d521ad55701a46b62d3d"
    archive = json.loads((ref/"inputs.json").read_text())
    assert archive == old["source"](ref.parent)
    bounds = {}
    for key, group in archive["groups"].items():
        l = int(key)
        mean,cov = old["mean_cov"]([[Q(x) for x in row] for row in group])
        assert len(group) == 24
        err = Q(1,10**9)+24*l**3*(old["tail"](l,283)+old["tail"](l,288))
        def band(row,pad):
            avg = old["dot"](row,mean)
            se = old["root"](old["bilinear"](row,cov,row),upper=True)
            return avg-6*se-pad*err, avg+6*se+pad*err
        m2 = [int(i==2) for i in range(10)]
        w4 = [int(i==8)-int(i==2) for i in range(10)]
        mlo = band(m2,2)[0]
        whi = band(w4,3)[1]
        assert mlo > 0 and whi > 0
        low, high = Q(str(c))*mlo,Q(str(C))*whi
        bounds[key] = dict(m2_lo=float(mlo),w4_hi=float(whi),relative_lo=float(low/(low+high)),
                           absolute_lo=float(low),vacuum_pad_per_W=float(err))
    risk = Q(3,100)+4*old["beta_tail_upper"](Q(23,59),11,0)
    assert risk < Q(".030017")
    return dict(boxes=bounds, working_risk_upper=float(risk))


def circle():
    old_dir = HERE.parent / "cone-shear"
    assert sha256((old_dir/"frames.npz").read_bytes()).hexdigest()=="0cecdee6cfaca7a6164969b924beab3ff48414a763501365d3b3c1f26f7a4faf"
    design = json.loads((old_dir/"design.json").read_text())
    coeffs = {}
    def diff(j,z):
        term = np.zeros((5,3))
        term[j:j+3,z] = [1,-2,1]
        return term
    mid = diff(1,0)
    q1 = 2*(mid-diff(1,1))
    q2 = 6*mid-8*diff(1,1)+2*diff(1,2)
    coeffs.update(D=mid,Q2=q2,Q2_minus_affine=q2-q1/2+mid/16)
    for ratio in (2,4):
        ch,a,b = (float(v[0]) for v in coefficients(Q(ratio)))
        previous = (diff(0,0)+diff(2,0))/2-ch*mid-a*q1
        coeffs[f"one_{ratio}"] = previous
        coeffs[f"two_{ratio}"] = previous-b*q2
    assert len(coeffs) == 7
    critical = t.isf(.05/(2*4*len(coeffs)),15)
    result = {}
    with np.load(old_dir/"frames.npz",allow_pickle=False) as old, np.load(HERE/"second-neighbour.npz",allow_pickle=False) as extra:
        for side,n,d,beta in design["boxes"]:
            key = str(side)
            stream = np.concatenate((old[key],extra[key][...,None]),axis=-1)
            assert stream.shape == (16,16,2,5,3) and np.isfinite(stream).all()
            chains = stream.mean(axis=1)
            rows = {}
            for name,coef in coeffs.items():
                values = np.einsum("nsij,ij->ns",chains,coef)
                mu,raw = values.mean(axis=0)
                se,raw_se = values.std(ddof=1,axis=0)/4
                # Same 2e-9 per bare point; 1e-15 further padding per coefficient.
                price = (2e-9+1e-15)*np.abs(coef).sum()
                rows[name] = dict(mean=mu,lo=mu-critical*se-price,hi=mu+critical*se+price,
                                  se=se,raw_mean=raw,raw_se=raw_se,cold=values[::2,0].mean(),
                                  hot=values[1::2,0].mean(),roundoff=price)
            result[key] = dict(period=n,width=d,beta=beta,rows=rows)
    return dict(boxes=result,critical=critical,endpoint_count=28,working_risk=.05)
