"""Unequal finite-temperature Wilson overlaps and dimension-free buffered projection."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import subprocess
from time import monotonic

import numpy as np
from scipy.stats import t as student
from scipy.stats import ttest_ind

from scalar.mixed_wilson_measure import bar, load_chain, path_summary


DIR = Path(__file__).with_name("mixed_paired_buffered_overlap_data")
ARMS = ((2,4), (4,4), (2,2), (2,6))
BASE = {"A": 7849343107, "B": 8967154381}
WARM = {"A": 512, "B": 1024}


def archive(batch, arm, chain):
    a, b = ARMS[arm]
    return DIR / f"{batch}-{a}-{b}-chain{chain}.txt.gz"


def parameters(batch, arm, chain):
    if arm==3:
        base = {"A":9783312501, "B":10133522451}[batch]
        return [*ARMS[arm], 13, 2*WARM[batch], 12288, 2, base+104729*chain, chain%2]
    return [*ARMS[arm], 13, WARM[batch], 4096, 2,
            BASE[batch]+100003*arm+104729*chain, chain%2]


def read(batch, arm, chain):
    c = load_chain(archive(batch,arm,chain))
    keys = ("T","T2","K","warm","measured","stride","seed","hot")
    assert [int(c["meta"][k]) for k in keys] == parameters(batch,arm,chain)
    assert c["score"].shape == (parameters(batch,arm,chain)[4]//2,13) and np.isfinite(c["score"]).all()
    assert int(c["meta"]["L"]) == 2 and float(c["meta"]["beta"]) == 2.299188
    assert abs(c["plaquette"]).max() <= 1.000001
    c["batch"] = batch
    return c


def produce(exe, arms):
    DIR.mkdir(exist_ok=True)
    started=monotonic()
    def one(job):
        batch, arm, chain=job
        path=archive(*job)
        if not path.exists():
            result=subprocess.check_output([exe,*map(str,parameters(*job))])
            tmp=path.with_suffix(".partial")
            tmp.write_bytes(gzip.compress(result,mtime=0,compresslevel=6))
            tmp.replace(path)
        read(*job)
        print(path.name, f"{monotonic()-started:.1f}s", flush=True)
    jobs=[(batch,arm,chain) for batch in ("A","B") for chain in range(4) for arm in arms]
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(one,jobs))


def theory_checks():
    rng=np.random.default_rng(116052782)
    # A strictly positive symmetric transfer with nonconstant spatial boundary factors.
    s=np.array([[2,.5,.4],[.5,1.7,.25],[.4,.25,1.5]])
    magnetic=np.diag([.23,1.,1.7])
    transfer=magnetic@s@magnetic
    for i,j in ((1,1),(1,2),(2,3)):
        ki=np.linalg.matrix_power(transfer,i)
        kj=np.linalg.matrix_power(transfer,j)
        z1, z2 = (np.trace(k @ k) for k in (ki,kj))
        marginal1=(ki**2).sum(axis=1)/z1
        marginal2=(kj**2).sum(axis=1)/z2
        midpoint1=ki**2/(ki**2).sum(axis=1)[:,None]
        midpoint2=kj**2/(kj**2).sum(axis=1)[:,None]
        aff=(np.sqrt(midpoint1) @ np.sqrt(midpoint2).T)**2
        exact=np.trace(ki @ ki @ kj @ kj)/(z1*z2)
        assert abs(marginal1 @ aff @ marginal2 - exact) < 2e-14
    # Explicit residual polynomial is stable even if the thermal Gram has small eigenvalues.
    for d in (1,2,3,5,10,20):
        pol=np.polynomial.Chebyshev.basis(2*d+1)
        coeff=(-1)**d*pol.convert(kind=np.polynomial.Polynomial).coef[1::2]/(2*d+1)
        assert abs(coeff[0]-1)<1e-12
        expected=np.sinh((2*d+1)*np.arcsinh(1))/(2*d+1)-1
        assert np.isclose(np.abs(coeff[1:]).sum(),expected,rtol=2e-13)
        y=np.linspace(0,1,10001)
        assert np.max(np.abs(pol(y))) <= 1+1e-12
        for n in (2,11,53,719):
            for scale in (.08,1,10):
                z=rng.normal(size=n)*scale
                w=np.exp(z-z.max());w/=w.sum()
                residual=(-1)**d*np.sqrt(w)*pol(np.sqrt(w))/(2*d+1)
                direct=float(residual@residual)
                assert direct <= (2*d+1)**-2+2e-13
                ordered=np.sort(w)[::-1]
                for k in {1,min(3,d)}:
                    if k >= len(w): continue
                    rest=ordered[k:]
                    height=rest[0]
                    power=2*(d-k)+1
                    cheb=np.polynomial.Chebyshev.basis(power)
                    signed=np.sqrt(height*rest)*cheb(np.sqrt(rest/height))/power
                    for top in ordered[:k]:
                        signed*=1-rest/top
                    err=float(signed@signed)
                    assert err <= 1/(4*k*power**2)+2e-13
                cold=np.array([w**k/sum(w**k) for k in range(2,d+2)])
                if d<=3:
                    # Compare with an orthogonal span without squaring its condition number.
                    u,sing,_=np.linalg.svd(cold.T, full_matrices=False)
                    valid=sing>sing[0]*1e-13
                    err=np.linalg.norm(w-u[:,valid]@(u[:,valid].T@w))**2
                    assert err <= direct+3e-11
    # Strictly positive centre-equivariant finite transfer with hidden magnetic variables.
    single=np.array([[1,.19],[.19,1.]])
    group=np.kron(np.kron(single,single),single)
    internal=np.array([[1,.41],[.41,1.]])
    magnetic=np.diag(np.tile([.65,1.3],8))
    T=magnetic@np.kron(group,internal)@magnetic
    eig=np.linalg.eigvalsh(T)
    def ratio(i,j):
        return sum(eig**(2*(i+j)))/(sum(eig**(2*i))*sum(eig**(2*j)))
    assert abs(ratio(1,1)-ratio(1,3)*ratio(1,4)/ratio(2,3))<2e-14
    kernel=T@T
    endpoint_joint=kernel**2/np.sum(kernel**2)
    flip=np.zeros(8)
    for i in range(16):
        for j in range(16):
            flip[(i//2)^(j//2)]+=endpoint_joint[i,j]
    radial=[sum(flip[g] for g in range(8) if g.bit_count()==k) for k in range(4)]
    assert ratio(2,2) <= center_bound(radial)+1e-13
    return True


def summarize(group):
    out=path_summary(group)
    out.pop("shift",None);out.pop("shift_order",None)
    second=int(group[0]["meta"]["T2"])
    out.update(T2=second, joined_time=out["T"]+second, projected=False)
    score=np.stack([c["score"] for c in group])
    n=score.shape[1]//2
    splits=np.array([bar(s[n:])[0]-bar(s[:n])[0] for s in score])
    out["paired_half_difference"]=float(splits.mean())
    out["paired_half_se"]=float(splits.std(ddof=1)/np.sqrt(len(group)))
    log=np.array([r["log_ratio"] for r in out["per_chain"]])
    hot=np.array([r["start"]=="hot" for r in out["per_chain"]])
    out["hot_minus_cold"]=float(log[hot].mean()-log[~hot].mean())
    out["hot_minus_cold_se"]=float(np.sqrt(log[hot].var(ddof=1)/hot.sum()+log[~hot].var(ddof=1)/(~hot).sum()))
    return out


def analyze():
    summaries={}
    for arm,(a,b) in enumerate(ARMS[:3]):
        packs=[[read(batch,arm,k) for k in range(4)] for batch in ("A","B")]
        modes={name:summarize(x) for name,x in zip(("A","B","AB"), [*packs,packs[0]+packs[1]])}
        vals=[[e["log_ratio"] for e in modes[batch]["per_chain"]] for batch in ("A","B")]
        modes["AB"]["batch_welch_p"]=float(ttest_ind(*vals,equal_var=False).pvalue)
        summaries[f"{a}+{b}"]=modes
    intervals={}
    for key,mode in summaries.items():
        obj=mode["AB"]
        center,se=obj["log_ratio"],obj["se_working"]
        tcrit=student.ppf(1-.05/6,7)
        box=[center-tcrit*se,center+tcrit*se]
        intervals[key]=box
        print(key, center, se, "p=",np.exp(center), "simultaneous interval",np.exp(box),
              "min overlap",min(obj["adjacent_overlap"]), "A vs B p",obj["batch_welch_p"])
    a=summaries["2+4"]["AB"];b=summaries["4+4"]["AB"];p=summaries["2+2"]["AB"]
    log_bound=2*a["log_ratio"]-b["log_ratio"]
    err=np.hypot(2*a["se_working"],b["se_working"])
    ci=np.exp([2*intervals["2+4"][0]-intervals["4+4"][1],
               2*intervals["2+4"][1]-intervals["4+4"][0]])
    truth=np.exp(intervals["2+2"])
    derived=dict(L1=np.exp(log_bound),L1_log_se=err,L1_joint_ci=ci,
                 target_from_cold=[ci[0],min(1.,ci[1]+1/9)],
                 direct_target=np.exp(p["log_ratio"]),target_joint_ci=truth,
                 difference_point=np.exp(p["log_ratio"])-np.exp(log_bound),
                 difference_joint_ci=[truth[0]-ci[1],truth[1]-ci[0]],
                 A_B={batch:np.exp(2*summaries["2+4"][batch]["log_ratio"]-summaries["4+4"][batch]["log_ratio"])
                      for batch in ("A","B")})
    print("cold-only and independent direct",derived)
    out={"geometry":{"space":[2,2,2],"beta":2.299188,"projection":"ordinary full gauge-invariant trace"},
         "branches":summaries,"derived":derived}
    (DIR/"results.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.tolist())+"\n")


def extension():
    data=json.loads((DIR/"results.json").read_text())["branches"]
    batches=[[read(batch,3,k) for k in range(4)] for batch in ("A","B")]
    late={name:summarize(group) for name,group in zip(("A","B","AB"),[*batches,batches[0]+batches[1]])}
    vals=[[e["log_ratio"] for e in late[b]["per_chain"]] for b in ("A","B")]
    late["AB"]["batch_welch_p"]=float(ttest_ind(*vals,equal_var=False).pvalue)
    data["2+6"]=late
    numbers={tag:(v["AB"]["log_ratio"],v["AB"]["se_working"]) for tag,v in data.items()}
    tcrit=student.ppf(1-.05/8,7)
    def result(weights):
        point=sum(c*numbers[k][0] for k,c in weights.items())
        se=np.sqrt(sum((c*numbers[k][1])**2 for k,c in weights.items()))
        radius=tcrit*sum(abs(c)*numbers[k][1] for k,c in weights.items())
        return dict(log=point,independent_log_se=se,point=np.exp(point),
                    joint_interval=np.exp([point-radius,point+radius]))
    checks={
        "prospective_prediction":result({"2+2":1,"4+4":1,"2+4":-1}),
        "fresh_measurement":result({"2+6":1}),
        "positive_product":result({"2+4":1,"2+6":1}),
        "without_hot_hot":result({"2+4":1,"2+6":1,"4+4":-1}),
        "held_out_direct":result({"2+2":1}),
        "reconstruction_over_direct":result({"2+4":1,"2+6":1,"4+4":-1,"2+2":-1})}
    output={"fourth_branch":late,"results":checks}
    for k,v in checks.items(): print(k,v)
    (DIR/"extension.json").write_text(json.dumps(output,indent=2,allow_nan=False,default=lambda x:x.tolist())+"\n")


def winding_path(batch,chain):
    return DIR/f"winding-{batch}-{chain}.txt.gz"


def produce_windings(exe):
    def one(job):
        batch,chain=job
        target=winding_path(batch,chain)
        if target.exists():return
        seed={"A":11071100451,"B":12091330519}[batch]+104729*chain
        args=["--windings",1536 if batch=="A" else 3072,seed,chain%2]
        raw=subprocess.check_output([exe,*map(str,args)])
        tmp=target.with_suffix(".partial")
        tmp.write_bytes(gzip.compress(raw,mtime=0))
        tmp.replace(target)
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(one,[(b,i) for b in "AB" for i in range(8)]))


def center_bound(radial):
    degree=[1,3,3,1]
    root=np.sqrt([radial[i.bit_count()]/degree[i.bit_count()] for i in range(8)])
    cross=[min(1.,float(sum(root[h]*root[h^u] for h in range(8)))) for u in range(1,8)]
    return (1+sum(x*x for x in cross))/8


def analyze_windings():
    columns=[]
    for b in "AB":
        for i in range(8):
            seed={"A":11071100451,"B":12091330519}[b]+104729*i
            with gzip.open(winding_path(b,i),"rt") as fin:
                head=fin.readline()
                assert "seed "+str(seed) in head and head.rstrip().endswith("hot "+str(i%2))
                a=np.loadtxt(fin,dtype=int)
            assert a.shape==(6144,5) and np.all(a[:,0]==4*np.arange(1,6145))
            assert np.all(a[:,1:].sum(axis=1)==64)
            columns.append(a[:,1:]/64)
    x=np.stack(columns)
    per=x.mean(axis=1)
    bins=per.mean(axis=0)
    errors=[per.std(axis=0,ddof=1)/4]
    for span in (512,1024,2048):
        size=span//4
        panels=x.reshape(16,-1,size,4).mean(axis=2).reshape(-1,4)
        errors.append(panels.std(axis=0,ddof=1)/np.sqrt(len(panels)))
    se=np.max(errors,axis=0)
    upper_bins=np.minimum(1,bins+student.ppf(1-.05/6,15)*se)
    raw=json.loads((DIR/"results.json").read_text())["branches"]["2+4"]["AB"]
    late=json.loads((DIR/"extension.json").read_text())["fourth_branch"]["AB"]
    inputs=[raw,late]
    low_product=np.exp(sum(r["log_ratio"]-student.ppf(1-.05/6,7)*r["se_working"] for r in inputs))
    p_product=np.exp(sum(r["log_ratio"] for r in inputs))
    u_mean=center_bound(bins)
    u_upper=center_bound(upper_bins)
    hot=per[1::2].mean(axis=0)-per[::2].mean(axis=0)
    half=x[:,3072:].mean(axis=1)-x[:,:3072].mean(axis=1)
    out=dict(bins=bins,se=se,individual_upper_bins=upper_bins,upper_proxy_point=u_mean,
             joint_cold_purity_upper=u_upper,positive_product_lower=low_product,
             lower_point=p_product/u_mean,hot_hot_purity_joint_lower=low_product/u_upper,
             chains=per,batch_bins={"A":per[:8].mean(axis=0),"B":per[8:].mean(axis=0)},
             hot_minus_cold=hot,late_minus_early=half.mean(axis=0),
             late_minus_early_se=half.std(axis=0,ddof=1)/4,
             notes="six one-sided Bonferroni endpoints with working Student uncertainties")
    (DIR/"windings.json").write_text(json.dumps(out,indent=2,default=lambda v:v.tolist())+"\n")
    print("ordinary signature bins, working SE",bins,se)
    print("ordinary-only denominator point/upper",u_mean,u_upper,"target point/lower",p_product/u_mean,low_product/u_upper)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run",metavar="EXECUTABLE")
    parser.add_argument("--theory",action="store_true")
    parser.add_argument("--extension",action="store_true")
    parser.add_argument("--windings",action="store_true")
    args=parser.parse_args()
    assert theory_checks()
    if args.run:
        if args.windings:produce_windings(args.run)
        else:produce(args.run,(3,) if args.extension else range(3))
    if not args.theory:
        if args.windings:analyze_windings()
        elif args.extension:extension()
        else:analyze()
