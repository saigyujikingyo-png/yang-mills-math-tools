"""Wilson three-slice products. Generate frozen long-circle frames or replay them."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
import json
from itertools import product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student
from columns.certificate import bessel, endpoint_ratio, lower, upper

ROOT = Path(__file__).resolve().parents[1]
OLD = ROOT / "math_tools/handoffs/2026-12-02/signed-shift-audit"
DATA = Path(__file__).with_name("shear_three_slice_frames.npz")
DEGREE = 12


def generate(workers):
    spec = json.loads((OLD / "seam-design.json").read_text())
    old_path = OLD / "seam-frames.npz"
    assert sha256(old_path.read_bytes()).hexdigest() == "ca41055c51351d1605dbd407fddb2198a42eca35547a8b0daabe8af105af6919"
    with np.load(old_path) as archive:
        baseline = archive["frames"]
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "observe"
        original = Path(__file__).with_name("shear_seam_signed.cpp").read_text()
        entry = "\nint main(int argc,char** argv) {"
        if original.count(entry) != 1:
            raise ValueError("the frozen observer driver changed")
        (Path(tmp)/"seam_observer.hpp").write_text(original.partition(entry)[0])
        subprocess.run(["g++","-std=c++17","-O3","-march=native","-I",tmp,"-I",ROOT/"scalar",
                        Path(__file__).with_suffix(".cpp"),"-o",exe],check=True)
        def chain(i):
            table = np.loadtxt(BytesIO(subprocess.check_output([exe, str(i), *(
                str(spec[k]) for k in ("frames","warmup","stride","seed"))])), delimiter=",")
            assert table.shape == (48, 66) and np.all(np.isfinite(table))
            assert np.all(table[:,0] == i) and np.array_equal(table[:,1], np.arange(48))
            assert np.max(np.abs(table[:,-15:] - baseline[i])) < 1e-12
            new = table[:,2:-15]
            assert np.max(np.abs(new[:,38:49:2] - baseline[i,:,:6])) < 1e-12
            return new
        with ThreadPoolExecutor(workers) as pool:
            frames = np.stack(list(pool.map(chain, range(16))))
    np.savez_compressed(DATA, frames=frames)
    return {"frames":list(frames.shape), "sha256":sha256(DATA.read_bytes()).hexdigest()}


def inverse_coefficients(k):
    # T_k(1+2t) has positive coefficients. Divide its difference at t=1 by 1-t.
    prev, poly = [1], [1,2]
    for _ in range(1,k):
        after = [0]*(len(poly)+1)
        for i,x in enumerate(poly):
            after[i] += 2*x
            after[i+1] += 4*x
        for i,x in enumerate(prev):
            after[i] -= x
        prev,poly = poly,after
    norm = sum(poly)
    return [F((-1)**i * sum(poly[i+1:]), norm) for i in range(k)], F(1,norm)


def loop_parity_check(side):
    def boundary(origin,axis,height):
        pos=list(origin)
        edges=set()
        for direction,step in [(axis,1)]+[(2,1)]*height+[(axis,-1)]+[(2,-1)]*height:
            if step<0:
                pos[direction]=(pos[direction]-1)%side
            edges.add((tuple(pos),direction))
            if step>0:
                pos[direction]=(pos[direction]+1)%side
        assert tuple(pos)==origin and len(edges)==2+2*height
        return edges
    origin=(0,0,0)
    a,b,c=boundary(origin,0,1),boundary((0,0,1),0,1),boundary(origin,0,2)
    for height,target in ((1,b^c),(2,a^b)):
        matches=[(z,i) for z in product(range(side),repeat=3) for i in (0,1)
                 if boundary(z,i,height)==target]
        assert matches==[(origin,0)]
    # Signed coordinate quaternions are exact for the required second moments.
    basis=[tuple(sign*int(i==k) for i in range(4)) for sign in (-1,1) for k in range(4)]
    integral=sum(F(u[0]*v[0]*(u[0]*v[0]-sum(u[i]*v[i] for i in (1,2,3))),64)
                 for u in basis for v in basis)
    assert integral==F(1,16)


def electric():
    for side in (4,5,6):
        loop_parity_check(side)
    out=[]
    magnetic=F(1,500_000_000)
    for beta in (F("2.299188"),F("2.510363")):
        one,two=bessel(1,beta),bessel(2,beta)
        r,s=lower(two[0]/one[1]),upper(two[1]/one[0])
        xl,xh,yl,yh=r**4,s**4,r**6,s**6
        fixed_rows=[xl*(yl-xh**2)*(1-yh)/(16*(1+xh**2)),
                    xl**2*(1-yh)**2/(16*(1+yh**2))]
        for name,edges,base,eig in zip(("plaquette","rectangle"),(4,6),fixed_rows,(xh,yh)):
            errors=[]
            for width in range(18,43):
                log_ratio=endpoint_ratio(beta,width)-1
                # A signed central loop and the two loops on one endpoint placement.
                q=7+edges
                three_width=8*q*(2*width+1)*magnetic+2*q*log_ratio
                # Pointwise one-step conditional comparison for a single loop.
                one_step=4*edges*width*magnetic+edges*log_ratio/2
                errors.append(((1+2*eig)*three_width+4*one_step,width))
            err,width=min(errors)
            assert base>err
            row={"beta_t":str(beta),"beta_s_upper":str(magnetic),"central":name,
                 "electric_lower":float(base),"width":width,
                 "positive_magnetic_lower":str(F(((base-err)*10**12).__floor__(),10**12))}
            if name=="plaquette":
                delta1=4*width*magnetic+(endpoint_ratio(beta,width)-1)/2
                approximation=4*delta1+(1+xh)*4*delta1
                ward_lower=(1-xh**2)*(base-err)/2-approximation
                assert ward_lower > 0
                row["bond_difference_positive_lower"]=str(F((ward_lower*10**12).__floor__(),10**12))
            out.append(row)
    return out


def analyze():
    with np.load(DATA) as archive:
        frames = archive["frames"]
    assert frames.shape == (16,48,49)
    means = frames.mean(axis=1)
    coeff, err = inverse_coefficients(DEGREE)
    coeff = np.array(list(map(float,coeff)))
    response = np.stack([means[:,k]-2*means[:,k+1:k+13]@coeff for k in (0,19)],axis=1)
    # Both tails on the two responses, one upper bound for the physical source,
    # and the separate established purity event. Reanalysis of existing chains.
    crit=student.isf(.05/5,15)
    margin = crit*response.std(axis=0,ddof=1)/4
    envelope = 128*(1+2*sum(abs(coeff)))
    correction = envelope*(.43**((224-26)//8)+.43**28) + 256*float(err)
    result = []
    for i,name in enumerate(("plaquette","rectangle")):
        value = response[:,i].mean()
        result.append({"source":name, "mean":value, "chain_se":response[:,i].std(ddof=1)/4,
                       "vacuum_working_interval":[value-margin[i]-correction, value+margin[i]+correction]})
    # Descriptive source/surrogate Gram; no finite-sample sign assigned to a ratio.
    w=means[:,38:].mean(axis=0)
    w0=means[:,38]
    residual=w0-means[:,15]+means[:,13]/4
    thermal=.43**27+.43**28
    def upper_test(r):
        row=residual-r*w0
        return row.mean()+crit*row.std(ddof=1)/4+(2304*abs(1-r)+832)*thermal
    assert w0.mean()>crit*w0.std(ddof=1)/4+2304*thermal
    lo,hi=0.,1.
    assert upper_test(lo)>0>upper_test(hi)
    for _ in range(52):
        mid=(lo+hi)/2
        if upper_test(mid)>0:
            lo=mid
        else:
            hi=mid
    ww=w[0]-2*w[2]+w[4]
    overlaps={}
    for k,name in ((0,"plaquette"),(19,"rectangle")):
        h0,h1,h2,h5=means[:,k+15:k+19].mean(axis=0)
        overlaps[name]={"norm":means[:,k+13].mean(),
                        "raw_mixed_v_lags_0_1_2_5":[h0,h1,h2,h5],
                        "raw_projected_at_n0":h1-(w[1]-w[3])*(h0-h2)/ww,
                        "raw_projected_at_n1":h5-(w[5]-w[7])*(h0-h2)/ww}
    return {"degree":DEGREE, "coefficient_l1":sum(abs(coeff)),
            "combined_deterministic_padding_on_purity_event":correction,
            "two_responses":result, "magnetic_half_relative_squared_error_upper":hi,
            "source_magnetic_squared_overlap_lower":1-hi,"descriptive_surrogates":overlaps}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("generate","archive","electric"))
    parser.add_argument("--workers",type=int,default=8)
    options=parser.parse_args()
    if options.mode=="generate":
        result=generate(options.workers)
    else:
        result=electric() if options.mode=="electric" else analyze()
    print(json.dumps(result,indent=2))
