"""Offline backward checks on the original short ladders and the one-step Gauss kernel."""
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from scipy.stats import t


HERE = Path(__file__).resolve().parent
PURITY_HASH = "81efdf2700a780002d69966fa60f7164a4eecaea1859156c85fd07de7a269697"
KERNEL_RATIO = 4942143838170504840726240111553979019236822602469005564


def bridge_comparison_check():
    # Positive reversible finite chain, nonuniform reference law and a sign-changing test.
    F = Fraction
    trans = [[F(4,5),F(1,5)], [F(1,3),F(2,3)]]
    pi, nu = [F(5,8),F(3,8)], [F(1,2),F(1,2)]
    eps = min(trans[y][z]/nu[z] for y in range(2) for z in range(2))
    g, f = [F(5),F(-3)], [F(-4),F(7)]
    pg = [sum(trans[x][y]*g[y] for y in range(2)) for x in range(2)]
    signed = cost = baseline = source_loss_row = F(0)
    for x in range(2):
        for z in range(2):
            test_moment = F(0)
            for y in range(2):
                h = g[y]-pg[x]
                w = eps*nu[z]/trans[y][z]
                assert 0 < w <= 1
                s = w*h
                probability = pi[x]*trans[x][y]*trans[y][z]
                test_moment += probability*s
                signed += probability*s*f[y]
                cost += probability*s*s
                baseline += probability*h*h
                source_loss_row += probability*h*f[y]
            assert test_moment == 0
    assert signed == eps*source_loss_row and signed != 0 and cost <= eps*baseline


def kernel():
    bundle=HERE/"gauss-kernel.zip"
    assert sha256(bundle.read_bytes()).hexdigest()=="eccb99a6a75b0140f48c7d82d3fcafe47209aef9a1cf0f6b69cacaf7d6dbb0dc"
    sys.path.insert(0, str(bundle))
    from scalar.shear_gauss_floor import floor_certificate
    result = floor_certificate()
    assert result["U_over_L_upper_integer"] == KERNEL_RATIO
    return str(KERNEL_RATIO)


def bar(scores):
    k=scores.shape[-1]
    influence=np.zeros(scores.shape[:-1])
    total=0.
    overlaps=[]
    for j in range(k-1):
        a,b=scores[...,j]/(k-1), scores[...,j+1]/(k-1)
        def balance(d):
            return expit(a-d).mean()-expit(d-b).mean()
        delta=brentq(balance,min(a.min(),b.min())-40,max(a.max(),b.max())+40,xtol=3e-13)
        left,right=expit(a-delta),expit(delta-b)
        influence+=(left-right)/((left*(1-left)).mean()+(right*(1-right)).mean())
        total+=delta
        overlaps.append(left.mean())
    return total,influence,min(overlaps)


def purity():
    archive=HERE/"purity-ladders.zip"
    assert sha256(archive.read_bytes()).hexdigest()==PURITY_HASH
    plan=json.loads((HERE/"purity-design.json").read_text())
    assert (plan["spatial_side"],plan["short_period"],Fraction(plan["coupling"]))==(4,8,Fraction("2.299188"))
    scores,trips=[],[]
    with ZipFile(archive) as z:
        assert z.namelist()==[f"ladder-{i:02d}.txt.gz" for i in range(16)]
        for i,name in enumerate(z.namelist()):
            lines=decompress(z.read(name)).splitlines()
            keys=lines[0].decode().split()[1:]
            meta=dict(zip(keys[::2],keys[1::2],strict=True))
            expected={"L":4,"T":8,"K":33,"warm":1024 if i<8 else 2048,"measured":4096,
                      "stride":4,"hot":i%2,"seed":plan["seed_base"]+i*plan["seed_stride"],"sewn":1}
            assert Fraction(meta["beta"])==Fraction("2.299188")
            assert all(int(meta[key])==value for key,value in expected.items())
            vals=np.loadtxt(BytesIO(b"\n".join(lines[2:-1])))
            assert vals.shape==(1024,38) and np.isfinite(vals).all()
            np.testing.assert_array_equal(vals[:,0],np.arange(4,4097,4))
            scores.append(vals[:,1:34])
            seen=np.full(33,-1)
            changes=np.zeros(33,dtype=int)
            for row in vals[:,-2:].astype(int):
                for endpoint,label in enumerate(row):
                    if seen[label]!=-1 and seen[label]!=endpoint:
                        changes[label]+=1
                    seen[label]=endpoint
            trips.append(changes//2)
    scores=np.stack(scores)
    pooled,influence,overlap=bar(scores)
    deleted=np.array([bar(np.delete(scores,i,axis=0))[0] for i in range(16)])
    errors=[float(deleted.std()*np.sqrt(15))]
    for width in (512,1024,2048):
        panel=influence.reshape(16,-1,width//4).mean(2)
        errors.append(float(panel.std(ddof=1)/np.sqrt(panel.size)))
    se=max(errors)
    lower=float(np.exp(pooled-t.ppf(.985,15)*se))
    assert .583473007 < lower < .583473009
    assert int(np.min(trips))==0
    assert Fraction(1) + Fraction(".420")**2 < Fraction(".583473007")*(1+Fraction(".420"))**2
    assert Fraction(".898")**8 > Fraction(".420")
    return dict(log_ratio=pooled,working_se=se,purity_lower_985=lower,
                minimum_recorded_roundtrips=int(np.min(trips)),min_overlap=overlap)


if __name__=="__main__":
    bridge_comparison_check()
    print(json.dumps(purity(),indent=2))
    print("one-step upper/lower Gauss kernel ratio strictly below",kernel())
