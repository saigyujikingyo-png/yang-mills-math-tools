"""Short-time spatial Ritz tests on the frozen 224-slice Wilson shear chains."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.linalg import eigvalsh
from scipy.stats import t as student


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ARCHIVE = ROOT/"math_tools/handoffs/2026-12-02/signed-shift-audit"
DATA = HERE/"wilson_spatial_ritz_frames.npz"


def generate(workers):
    design = json.loads((ARCHIVE/"seam-design.json").read_text())
    old_file = HERE/"shear_three_slice_frames.npz"
    assert sha256(old_file.read_bytes()).hexdigest() == "2938e15824f66f5ae4d522e2ee3843a12944388563b657c7bbc13810536ebb77"
    with np.load(old_file) as a:
        old = a["frames"]
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        driver = (HERE/"shear_three_slice.cpp").read_text()
        original = (HERE/"shear_seam_signed.cpp").read_text()
        marker = "\nint main(int argc,char** argv) {"
        assert original.count(marker) == 1
        (folder/"seam_observer.hpp").write_text(original.partition(marker)[0])
        marker = "    observe(field);"
        assert driver.count(marker) == 1
        replacement = (HERE/"wilson_spatial_ritz.inc").read_text()+"\n"+marker
        (folder/"observer.cpp").write_text(driver.replace(marker,replacement))
        exe = folder/"observer"
        subprocess.run(["g++","-O3","-std=c++17","-march=native","-I",HERE,
                        folder/"observer.cpp","-o",exe],check=True)
        def run(i):
            args = [str(design[k]) for k in ("frames","warmup","stride","seed")]
            data = np.loadtxt(BytesIO(subprocess.check_output([exe,str(i),*args])),delimiter=",")
            assert data.shape == (48,85) and np.all(np.isfinite(data))
            assert np.all(data[:,0] == i) and np.array_equal(data[:,1],np.arange(48))
            assert np.max(abs(data[:,2:51]-old[i])) < 1e-12
            rows = data[:,51:70]
            assert np.max(abs(rows[:,0]-old[i,:,13])) < 1e-13
            assert np.max(abs(rows[:,2]-old[i,:,32])) < 1e-13
            return rows
        with ThreadPoolExecutor(workers) as pool:
            frames = np.stack(list(pool.map(run,range(design["chains"]))))
    np.savez_compressed(DATA,frames=frames)
    return {"shape":list(frames.shape),"sha256":sha256(DATA.read_bytes()).hexdigest()}


def matrix(row):
    return np.array([[row[0],row[1]],[row[1],row[2]]])


def certificate_kernel(g0, g1, g2, lambdas, rho, q):
    """Entrywise Gram of the propagated residual with its stable scalar weights."""
    if not max(lambdas) <= q < rho <= 1:
        raise ValueError("expected max(lambda) <= q < rho <= 1")
    return [[(g2[i][j]-(l+r)*g1[i][j]+l*r*g0[i][j])
             /((rho-q)*(rho+q-l-r))
             for j,r in enumerate(lambdas)] for i,l in enumerate(lambdas)]


def linear_row(coeff,lambdas,rho,q,t):
    if not coeff or len(coeff)!=len(lambdas) or not 0<=min(lambdas)<=max(lambdas)<=q<rho<=1 or t<=0:
        raise ValueError("expected equally many coefficients and centers, 0<=lambda<=q<rho<=1, t>0")
    row={"source_norm":1+t}
    for i,(c,l) in enumerate(zip(coeff,lambdas,strict=True)):
        row[f"source_word_{i}"]=-2*(1+t)*c
        for j in range(i,len(coeff)):
            r=lambdas[j]
            weight=c*coeff[j]*(1 if i==j else 2)
            residual=weight*(1+1/t)/((rho-q)*(rho+q-l-r))
            row[f"G0_{i}_{j}"]=(1+t)*weight+l*r*residual
            row[f"G1_{i}_{j}"]=-(l+r)*residual
            row[f"G2_{i}_{j}"]=residual
    return {label:str(value) for label,value in row.items() if value}


def exact_check():
    # Nonorthogonal spatial words, one common slow atom, signed coefficients.
    x = [F(1,12),F(1,4),F(3,8),F(4,5),F(15,16)]
    words = [[F(2),F(-1),F(3,5),F(1,8),F(2,19)],
             [F(-1,2),F(3,4),F(1,7),F(2,5),F(-1,4)]]
    def gram(j):
        return [[sum(l*r*t**j for l,r,t in zip(u,v,x,strict=True))
                 for u in words] for v in words]
    checks = 0
    for rho in (F(1,2),F(4,5),F(7,8)):
        kernel = certificate_kernel(gram(0),gram(1),gram(2),[F(1,4),F(1,3)],rho,F(3,8))
        actual = [[sum(l*r for l,r,t in zip(u,v,x,strict=True) if t>=rho)
                   for u in words] for v in words]
        diff = [[kernel[i][j]-actual[i][j] for j in (0,1)] for i in (0,1)]
        assert diff[0][0]>=0 and diff[1][1]>=0 and diff[0][0]*diff[1][1]>=diff[0][1]**2
        coeff=[F(-1,3),F(2,5)]
        v=[F(1,7),F(2,9),F(4,11),F(1,10),F(1,8)]
        row=linear_row(coeff,[F(1,4),F(1,3)],rho,F(3,8),F(1,2))
        data={"source_norm":sum(t*t for t in v)}
        for i in (0,1):
            data[f"source_word_{i}"]=sum(a*b for a,b in zip(v,words[i],strict=True))
            for j in range(i,2):
                for k in (0,1,2):
                    data[f"G{k}_{i}_{j}"]=gram(k)[i][j]
        mismatch=sum((a-sum(c*f[k] for c,f in zip(coeff,words,strict=True)))**2 for k,a in enumerate(v))
        direct=F(3,2)*mismatch+3*sum(coeff[i]*coeff[j]*kernel[i][j] for i in (0,1) for j in (0,1))
        assert sum(F(a)*data[key] for key,a in row.items())==direct
        checks += 1
    return checks


def analyze():
    assert sha256(DATA.read_bytes()).hexdigest() == "5bc61e51e74dd8a0adf85a89acda43313b17a4b108c73e81375547cd95770d9a"
    with np.load(DATA) as a:
        raw = a["frames"]
    with np.load(HERE/"shear_three_slice_frames.npz") as a:
        old = a["frames"]
    assert raw.shape==(16,48,19) and old.shape==(16,48,49)
    assert np.max(abs(raw[:,:,[0,2]]-old[:,:,[13,32]]))<1e-13
    obs, base = raw.mean(axis=1),old.mean(axis=1)
    # Two tails per scalar observable, plus the old .015 purity event.
    # Count the actual endpoints below so changes cannot silently enlarge the family.
    rows = {}
    w0=base[:,38]
    w=lambda lag:base[:,38+lag]
    rows["source_norm"]=(w0,4096)
    rows["w_norm"]=(w0-2*w(2)+w(4),4*4096)
    words = ["plaquette","rectangle"]
    for j,offset in enumerate((0,19)):
        rows["w_pair_"+words[j]]=(base[:,15+offset]-base[:,17+offset],2048)
    for n,lag in ((1,5),(2,9)):
        term2=w(7) if n==1 else obs[:,17]
        norm2=w(10) if n==1 else obs[:,18]
        rows[f"w_shift_{n}"]=(w(lag)-term2,2*4096)
        rows[f"shift_norm_{n}"]=(norm2,4096)
        for j,offset in enumerate((0,19)):
            resp=base[:,18+offset] if n==1 else obs[:,15+j]
            rows[f"shift_pair_{n}_"+words[j]]=(resp,1024)
    # Fixed choices independent of individual chain observations. The larger
    # simultaneous family accounts for post hoc reporting among these choices.
    proposed=[("M",np.array([.5,0.]),np.array([1/32,1/32])),
              ("MR",np.array([.5,1/16]),np.array([1/32,1/16]))]
    for label,c,unit_lambdas in proposed:
        f2=obs[:,0]*c[0]**2+2*obs[:,1]*c[0]*c[1]+obs[:,2]*c[1]**2
        vf=base[:,15]*c[0]+base[:,34]*c[1]
        approximation=w0-2*vf+f2
        env0=4096+2048*np.sum(abs(c))+256*np.sum(abs(c))**2
        for steps,lags in ((1,(0,1,2)),(4,(0,3,4))):
            lambdas=unit_lambdas**steps
            for edge in (.5,.8):
                rho,q=edge**steps,max(lambdas)
                costs=[]
                for chain in obs:
                    grams=[matrix(chain[i*3:i*3+3]) for i in lags]
                    kernel=np.array(certificate_kernel(*grams,lambdas,rho,q))
                    costs.append(c@kernel@c)
                cost_bound=256*(np.sum(abs(c))*(1+q)/(rho-q))**2
                # Young's inequality with a fixed rational t=1/2.
                rows[f"tail_{label}_{steps}_{edge}"]=(1.5*approximation+3*np.array(costs),
                                                      1.5*env0+3*cost_bound)
    tcrit=student.isf(.035/(2*len(rows)),15)
    thermal=.43**24+.43**28
    intervals={}
    for key,(x,env) in rows.items():
        width=tcrit*x.std(ddof=1)/4+env*thermal
        intervals[key]=(x.mean()-width,x.mean()+width)
    def sub(x,y):
        return (x[0]-y[1],x[1]-y[0])
    def mul(x,y):
        values=[a*b for a in x for b in y]
        return min(values),max(values)
    den=intervals["w_norm"]
    assert den[0]>0 and intervals["source_norm"][0]>0
    g_results={}
    for n in (1,2):
        factor=mul(intervals[f"w_shift_{n}"],(1/den[1],1/den[0]))
        pairs={key:sub(intervals[f"shift_pair_{n}_"+key],mul(factor,intervals["w_pair_"+key]))
               for key in words}
        norm_interval=intervals[f"shift_norm_{n}"]
        g_results[str(n)]={"pair_intervals":pairs,"norm_squared_upper":max(0,norm_interval[1])}
    tails={key:min(1,hi/intervals["source_norm"][0])
           for key,(_,hi) in intervals.items() if key.startswith("tail_")}
    lag_means=obs[:,:15].mean(axis=0).reshape(5,3)
    ritz={lag:eigvalsh(matrix(lag_means[i]),matrix(lag_means[0])).tolist()
          for i,lag in ((1,1),(3,4))}
    return {"exact_matrix_checks":exact_check(),"frames_sha256":sha256(DATA.read_bytes()).hexdigest(),
            "working_scalar_rows":len(rows),"statistical_two_sided_total":.035,
            "separate_purity_tail":.015,"ritz_descriptive_only":ritz,"relative_tail_uppers":tails,
            "projected_residues":g_results,"source_norm_interval":intervals["source_norm"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["generate","archive","row"])
    parser.add_argument("--workers",type=int,default=12)
    parser.add_argument("--centers",nargs="+",type=F,default=[F(1,32),F(1,16)])
    parser.add_argument("--coefficients",nargs="+",type=F,default=[F(1,2),F(1,16)])
    parser.add_argument("--rho",type=F,default=F(4,5))
    parser.add_argument("--q",type=F)
    parser.add_argument("--young",type=F,default=F(1,2))
    args = parser.parse_args()
    if args.mode=="row":
        result=linear_row(args.coefficients,args.centers,args.rho,
                          max(args.centers) if args.q is None else args.q,args.young)
    elif args.mode=="generate":
        result=generate(args.workers)
    else:
        result=analyze()
    print(json.dumps(result,indent=2))
