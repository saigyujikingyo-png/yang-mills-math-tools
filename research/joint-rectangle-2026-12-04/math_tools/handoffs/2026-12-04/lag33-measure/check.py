"""Read the frozen frames and archived chain means, checking their seven joint rows."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
ARCHIVE = ROOT.parents[1]/"2026-12-03/corner-team/seed32-evidence-chains.json"
PINS = {
    ROOT/"design.json": "13c3ca78c90bc5bc18c965e8326d030122686ce80882e5f5d0fddb9ecc590c8d",
    ROOT/"bridge.cpp": "1d6cd421aa517bee354e1e19011c3779c82f8416677380f65686b289d465c14f",
    ROOT/"produce.py": "12166013b10e14f7c56910277947df93eb0bd95b29c108326f7647d827a76576",
    ROOT/"pilot.npz": "21a84a53218f9920c3030df5277668dc5e0fdd29c2d686056e8b40b10e8a194f",
    ARCHIVE: "fb092c32a7e22175c2cd03d5298ee9b695f0f4de095e577ec6a08c7f11575ced",
}


def exact_bridge():
    w, q = 6, F(2, 5)
    def mu(u, v, j):
        return (u*q**j+v*q**(w-j))/(1+u*v*q**w)
    def weight(u, v):
        return (1+u*v*q**w)**2/(4*(1+q**(2*w)))
    signs = (-1, 1)
    for lag in range(1, 7):
        l, r = divmod(lag, 2)
        r += l
        mixed = sum(weight(u,v)*mu(v,u,w-l)*mu(u,v,r) for u in signs for v in signs)
        assert mixed == (q**lag+q**(2*w-lag))/(1+q**(2*w))
    wrong = sum(weight(u,v)*mu(u,v,1)*mu(u,v,2) for u in signs for v in signs)
    right = (q+q**(2*w-1))/(1+q**(2*w))
    assert wrong != right
    return dict(same_slab_product=str(wrong), true_same_slab_lag1=str(right))


def seven(chains):
    diff = chains[:, :-2]-chains[:, 2:]
    return np.column_stack((diff[:, :3, 0], diff[:, :4, 1]))


def sample_cov(rows):
    return np.cov(rows, rowvar=False, ddof=1)/len(rows)


def matrix(x):
    n0, n1, n2, h0, h1, h2, h3 = x
    moment = np.array([[n0, n1, n2], [h0, h1, h2], [h1, h2, h3]])
    b = moment[1:, 1:] - np.outer(moment[1:, 0], moment[0, 1:])/n0
    assert np.isclose(np.linalg.det(b)*n0, np.linalg.det(moment), rtol=1e-11, atol=1e-20)
    a, v, c, d = b.ravel()
    pivot = h1*n2/n0+v*c/a
    assert np.isclose(a*(h3-pivot), np.linalg.det(b), rtol=1e-11, atol=1e-20)
    return b, pivot


def triple(a, b, c):
    return (a*np.cross(b, c)).sum(axis=-1)


def unbiased_numerator(rows):
    # Distinct outer chains independently supply the three primitive rows.
    n = len(rows)
    a, b, c = rows[:, :3], rows[:, 3:6], rows[:, 4:7]
    sa, sb, sc = a.sum(0), b.sum(0), c.sum(0)
    total = triple(sa, sb, sc) - (triple(a, b, sc)+triple(a, sb, c)+triple(sa, b, c)).sum()
    return (total + 2*triple(a, b, c).sum())/(n*(n-1)*(n-2))


def statistic(chains):
    x = seven(chains)
    mean = x.mean(0)
    b, pivot = matrix(mean)
    return np.r_[b.ravel(), np.linalg.det(b), np.linalg.svd(b, compute_uv=False)[-1],
                 pivot, mean[-1]-pivot, unbiased_numerator(x)]


def main_grams(chains):
    diff = (chains[:, :-2]-chains[:, 2:]).mean(0)
    n, h, g = diff.T
    test = np.array([[g[0],g[1]],[g[1],g[2]]])-np.outer(h[:2],h[:2])/n[0]
    source = np.array([[n[2],n[3]],[n[3],n[4]]])-np.outer(n[1:3],n[1:3])/n[0]
    b, _ = matrix(seven(chains).mean(0))
    test_eig = np.linalg.eigvalsh(test)
    source_eig = np.linalg.eigvalsh(source)
    joint = np.block([[test,b],[b.T,source]])
    out = dict(test=test.tolist(), source=source.tolist(), test_eigenvalues=test_eig.tolist(),
               source_eigenvalues=source_eig.tolist(), joint_eigenvalues=np.linalg.eigvalsh(joint).tolist())
    if min(test_eig[0], source_eig[0])>0:
        l = np.linalg.cholesky(test)
        m = np.linalg.cholesky(source)
        canonical = np.linalg.solve(m, np.linalg.solve(l, b).T).T
        out["canonical_squared_plug_in"] = (np.linalg.svd(canonical, compute_uv=False)**2).tolist()
    return out


def summary(chains):
    n = len(chains)
    x = seven(chains)
    small = x[:5]
    reference = sum(triple(small[i,:3],small[j,3:6],small[k,4:7])
                    for i,j,k in permutations(range(5),3))/60
    assert np.isclose(reference,unbiased_numerator(small),rtol=2e-11,atol=2e-19)
    point = statistic(chains)
    dels = np.array([statistic(np.delete(chains,i,axis=0)) for i in range(n)])
    cov_jk = (n-1)**2*sample_cov(dels)
    se = np.sqrt(np.diag(cov_jk))
    c35 = chains[:, [3,5],1]
    lagcov = sample_cov(c35)
    h3_var = (lagcov[0,0]+lagcov[1,1]-2*lagcov[0,1])
    joint = sample_cov(x)
    assert np.isclose(h3_var,joint[6,6],rtol=1e-12)
    return dict(
        chains=n, joint_mean=x.mean(0).tolist(), joint_cov_mean=joint.tolist(),
        C3_C5_means=c35.mean(0).tolist(), C3_C5_cov_mean=lagcov.tolist(),
        h3_se=float(np.sqrt(h3_var)), B=point[:4].reshape(2,2).tolist(),
        B_cov_jackknife=cov_jk[:4,:4].tolist(), det=float(point[4]), det_se=float(se[4]),
        sigma_min=float(point[5]), sigma_min_se=float(se[5]),
        # Descriptive bound conditional on the four entries each lying within 4 SE.
        sigma_min_4se_frobenius_lower=float(max(0,point[5]-4*np.linalg.norm(se[:4]))),
        h3_for_rank_one=float(point[6]), h3_minus_rank_one=float(point[7]),
        h3_minus_rank_one_se=float(se[7]), unbiased_bordered=float(point[8]),
        unbiased_bordered_se=float(se[8]), grams=main_grams(chains))


def main():
    for f, pin in PINS.items():
        assert sha256(f.read_bytes()).hexdigest()==pin, f
    design = json.loads((ROOT/"design.json").read_text())
    payload = json.loads(ARCHIVE.read_text())
    frames = np.load(ROOT/"pilot.npz", allow_pickle=False)["frames"]
    assert frames.shape == (2,8,12,4,7,3) and np.isfinite(frames).all()
    assert np.allclose(frames[:,:,:,0,0],frames[:,:,:,1,0],rtol=0,atol=1e-14)
    n, f, warm, stride = [design[k] for k in ("chains","frames","warmup_sweeps","stride_sweeps")]
    cost = (warm+stride*f)*4*288+f*(16-1)*(4*288-3*288//6)
    result = {"design_sha256": PINS[ROOT/"design.json"], "exact_check": exact_bridge(),
              "pilot":{}, "archive":{},
              "single_link_updates_per_box":{str(s):int(n*s**3*cost) for s in design["sides"]}}
    for k,s in enumerate(design["sides"]):
        modes = {}
        chain = frames[k].mean(axis=1)
        for m,label in enumerate(("raw","cut1","cut4","cut16")):
            modes[label] = summary(chain[:,m])
        diff = seven(chain[:,3])-seven(chain[:,0])
        d35 = seven(chain[:,3])[:,-1]
        other = d35[::2]-d35[1::2]
        # Hot/cold streams are independent, so use an unpaired standard error.
        split_se = np.sqrt(np.var(d35[::2],ddof=1)/(n//2)+np.var(d35[1::2],ddof=1)/(n//2))
        modes["paired_h3_cut16_minus_raw"] = [float(diff[:,-1].mean()),float(np.sqrt(sample_cov(diff)[-1,-1]))]
        modes["cold_minus_hot_h3"] = [float(other.mean()),float(split_se)]
        modes["h3_variance_ratio_raw_over_cut16"] = (modes["raw"]["h3_se"]/modes["cut16"]["h3_se"])**2
        sidekey = str(s)
        result["pilot"][sidekey] = modes
        run = next(r for r in payload["runs"] if r["side"]==s and r["period"]==288)
        result["archive"][sidekey] = {}
        for mode in ("raw","conditional"):
            table = np.array([row[mode] for row in run["rows"]])
            # Cycle subtraction is exact for all MR rows after the three-polarization average.
            centered = np.stack([table[:,:,0],table[:,:,1],table[:,:,2]-table[:,:,3]],axis=-1)
            result["archive"][sidekey][mode] = summary(centered)
        ref = result["archive"][sidekey]["conditional"]
        expected = (-6.620927547,7.376645335) if s==4 else (7.848403123,7.204956737)
        assert np.allclose([ref["det"]*1e8,ref["det_se"]*1e8],expected,rtol=1e-9)
    print(json.dumps(result, ensure_ascii=False, indent=2,allow_nan=False))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    main()
