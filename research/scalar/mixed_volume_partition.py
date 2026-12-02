"""Two independent positive seam paths on the L=T=5 Wilson box."""

import argparse
import concurrent.futures
import gzip
import hashlib
import json
import math
import pathlib
import subprocess
import tempfile
import time

import numpy as np
from scipy.stats import t as student

if __package__:
    from .mixed_wilson_measure import bar, load_chain, round_trips
else:
    from mixed_wilson_measure import bar, load_chain, round_trips


ROOT=pathlib.Path(__file__).resolve().parent
DATA=ROOT/"mixed_volume_partition_data"
SIDE=5
BETA=2.299188
REGISTERED={
    "pilot":(1031000007,2,96,256,2),
    "production_a":(1053100007,4,4096,16384,4),
    "production_b":(1157100007,4,8192,16384,4),
    "drift_axis_c":(1255100007,6,8192,32768,4),
}


def build(args):
    source=(ROOT/"mixed_wilson_measure.cpp").read_text()
    entry="int main(int argc,char** argv) {"
    assert source.count(entry)==1
    add=r'''
    if(argc==2 && std::string(argv[1])=="--check-volume-five") {
        Random rng(76619317);
        for(int p=0;p<2;++p) seam::Geometry(5,5,p,1).check(rng);
        std::cout<<"L=T=5: raw old/new Wilson geometries, local gauge and each link check passed\n";
        return 0;
    }
'''
    # The simulation body is unchanged. Add only the exact geometry test to the usual driver.
    source=source.replace(entry,entry+add)
    source=source.replace('"../slabs/heatbath.cpp"',json.dumps(str(ROOT.parent/"slabs"/"heatbath.cpp")))
    with tempfile.TemporaryDirectory() as place:
        cpp=pathlib.Path(place)/"volume.cpp"
        cpp.write_text(source)
        subprocess.run(["g++","-std=c++17","-O3","-march=native","-DNDEBUG",str(cpp),"-o",args.binary],check=True)
    subprocess.run([args.binary,"--check-volume-five"],check=True)


def run(args):
    out=DATA/args.batch
    out.mkdir(parents=True,exist_ok=True)
    def one(item):
        branch,index=item
        seed=args.seed+10000019*branch+104729*index
        target=out/f"path{branch}-chain{index:02d}.txt.gz"
        if target.exists():
            raise FileExistsError(target)
        command=[args.binary,SIDE,SIDE,BETA,branch,args.windows,args.warm,args.measured,
                 args.stride,seed,index%2,1]
        start=time.monotonic()
        result=subprocess.run(list(map(str,command)),capture_output=True,check=True)
        target.write_bytes(gzip.compress(result.stdout,compresslevel=6,mtime=0))
        print(f"{target.name} {time.monotonic()-start:.1f} s",flush=True)
    branches=(0,1) if args.branch is None else (args.branch,)
    jobs=[(branch,index) for index in range(args.chains) for branch in branches]
    with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(one,jobs))


def spread_modes(logs,errors,dfs,order,alpha=.05):
    """One-sided, two-coordinate Bonferroni rectangle intersected with the momentum moment bound."""
    a,b=logs
    lower_a=a-student.ppf(1-alpha/2,dfs[0])*errors[0]
    upper_b=b+student.ppf(1-alpha/2,dfs[1])*errors[1]
    lower_x=math.exp(lower_a)
    d=math.cos(2*math.pi*(order//2)/order)
    rectangle=u_value(lower_a,upper_b)
    momentum=(1-d)*(1-lower_x)/((1-d)+(3+d)*lower_x)
    upper=min(1.,rectangle,momentum)
    return dict(alpha=alpha,lower_log_axis=lower_a,upper_log_next=upper_b,
                min_cosine=d,upper_rectangle=rectangle,upper_momentum=momentum,
                upper=upper if upper>=0 and lower_x<=1 else None)


def u_value(a,b):
    excess=math.expm1(-a)+math.expm1(b)
    return excess/(4+excess)


def lower_u(logs,errors,dfs,alpha):
    upper_a=min(0.,logs[0]+student.ppf(1-alpha/2,dfs[0])*errors[0])
    lower_b=logs[1]-student.ppf(1-alpha/2,dfs[1])*errors[1]
    return max(0.,u_value(upper_a,lower_b))


def joint(logs,errors,dfs,order):
    a,b=logs
    x,t=math.exp(a),math.exp(b)
    y=x*t
    four=1+2*x+y
    denom=2+math.exp(-a)+t
    u=u_value(a,b)
    gradient=np.array([[x,0],[0,t],[y,y],[-4*math.exp(-a)/denom**2,4*t/denom**2],
                       [y-2*x,y],[y+2*x,y]])
    cov=(gradient*np.square(errors))@gradient.T
    se=np.sqrt(cov.diagonal())
    critical=student.ppf(.975,min(dfs))
    probabilities=np.array([1.,2*x,y])/four
    log_grad=np.array([[0.,0.],[1.,0.],[1.,1.]])
    prob_grad=probabilities[:,None]*(log_grad-probabilities@log_grad)
    prob_cov=(prob_grad*np.square(errors))@prob_grad.T
    return dict(log_ratios=list(logs),log_covariance=np.diag(np.square(errors)).tolist(),
                df_by_path=list(dfs),joint_order=["Zaxis/Z","Zdiag/Zaxis","Zdiag/Z","u","D","1+2Rx+Rxy"],
                joint_point=[x,t,y,u,1-2*x+y,four],joint_covariance=cov.tolist(),joint_se=list(se),
                class_order=["ordinary","all_axis","face_diagonal"],class_probabilities=list(probabilities),
                class_covariance=prob_cov.tolist(),
                grad_u=list(gradient[3]),u=u,u_se=se[3],u_linear_two_sided_95=[u-critical*se[3],u+critical*se[3]],
                u_bounds={f"{(1-alpha)*100:g}":spread_modes(logs,errors,dfs,order,alpha) for alpha in (.05,.025,.01)})


def block_errors(influence,stride):
    count,rows=influence.shape
    result={}
    for width in (16,32,64,128,256,512,1024,2048):
        length=max(1,width//stride)
        blocks_per=rows//length
        if blocks_per>=3:
            blocks=influence[:,:blocks_per*length].reshape(count*blocks_per,length).mean(axis=1)
            result[width]=float(blocks.std(ddof=1)/math.sqrt(len(blocks)))
    return result


def jackknife(loo):
    loo=np.asarray(loo)
    return math.sqrt((len(loo)-1)*np.mean((loo-loo.mean())**2))


def beta_corrections(plaquettes,stride):
    face_count=6*SIDE**4
    records=[]
    for delta in (-.000061,.000061):
        weights=np.exp(delta*face_count*(plaquettes-.6))
        means=weights.mean(axis=(0,1))
        logs=np.log(means)
        paired=weights[:,:,1]/means[1]-weights[:,:,0]/means[0]
        chain_means=weights.mean(axis=1)
        leave=(chain_means.sum(axis=0)-chain_means)/(len(chain_means)-1)
        leave_log=np.log(leave[:,1]/leave[:,0])
        se=max([jackknife(leave_log),*block_errors(paired,stride).values()])
        records.append(dict(delta_beta=delta,log_ratio_change=logs[1]-logs[0],paired_se=se,
                            ess_fraction=list(means**2/(weights**2).mean(axis=(0,1)))))
    return records


def welch(variances,dfs):
    variances=np.asarray(variances)
    return float(variances.sum()**2/np.sum(variances**2/np.asarray(dfs))) if variances.any() else float(min(dfs))


def compare_points(first,second,first_se,second_se,dfs):
    var=np.square([first_se,second_se])
    se=math.sqrt(sum(var))
    df=welch(var,dfs)
    diff=second-first
    return dict(difference=diff,se=se,df=df,t=diff/se if se else 0.,
                p_two_sided=2*student.sf(abs(diff)/se,df) if se else 1.)


def analyze_path(batch_names,path):
    chains=[]
    for batch in batch_names:
        raw_files=sorted((DATA/batch).glob(f"path{path}-chain*.txt.gz"))
        design=REGISTERED.get(batch)
        if design and len(raw_files)!=design[1]:
            raise ValueError(f"{batch} requires all {design[1]} independent ladders on each path")
        for index,raw_file in enumerate(raw_files):
            chain=load_chain(raw_file)
            if design:
                seed,_,warm,measured,stride=design
                if [int(chain["meta"][k]) for k in ("seed","hot","warm","measured","stride","K")]!=[
                        seed+10000019*path+104729*index,index%2,warm,measured,stride,17]:
                    raise ValueError(f"header differs from registered design in {raw_file}")
            chain["archive"]=str(raw_file.relative_to(DATA))
            chains.append(chain)
    if len(chains)<2:
        raise ValueError("each path needs two or more independent ladders")
    signatures=set()
    for chain in chains:
        meta=chain["meta"]
        signatures.add(tuple(meta[k] for k in ("L","T","beta","branch","K","measured","stride","shift")))
        if (int(meta["L"]),int(meta["T"]),float(meta["beta"]),int(meta["branch"]),int(meta["shift"]))!=(SIDE,SIDE,BETA,path,1):
            raise ValueError("geometry does not match L=T=5, beta=2.299188 and shift 1")
    if len(signatures)!=1:
        raise ValueError("inhomogeneous ladder metadata")
    score=np.stack([item["score"] for item in chains])
    count,rows,windows=score.shape
    stride=int(chains[0]["meta"]["stride"])
    f,over,infl=bar(score)
    skip,skip_over,skip_infl=bar(score,2)
    leave=[bar(np.delete(score,i,axis=0))[0] for i in range(count)]
    skip_leave=[bar(np.delete(score,i,axis=0),2)[0] for i in range(count)]
    jk=jackknife(leave)
    block=block_errors(infl,stride)
    skip_check=max([jackknife(np.subtract(leave,skip_leave)),*block_errors(infl-skip_infl,stride).values()])
    individual=np.array([bar(item)[0] for item in score])
    half_scores=[score[:,:rows//2],score[:,rows//2:]]
    half=np.array([[bar(s)[0] for s in part] for part in half_scores])
    half_diff=half[1]-half[0]
    half_se=float(half_diff.std(ddof=1)/math.sqrt(count))
    hot=np.array([int(c["meta"]["hot"]) for c in chains],dtype=bool)
    starts={name:bar(score[mask])[0] for name,mask in (("cold",~hot),("hot",hot)) if mask.any()}
    start_check=None
    if min(sum(hot),sum(~hot))>=2:
        group=[individual[mask] for mask in (~hot,hot)]
        start_check=compare_points(*[x.mean() for x in group],
                                   *[x.std(ddof=1)/math.sqrt(len(x)) for x in group],
                                   [len(x)-1 for x in group])
    swaps=np.sum([c["swaps"] for c in chains],axis=0)
    rates=swaps[:,0]/swaps[:,1]
    plaquettes=np.stack([c["plaquette"] for c in chains])
    plaquette_means=plaquettes.mean(axis=(0,1))
    plaquette_ses=[]
    for endpoint in range(2):
        obs=plaquettes[:,:,endpoint]
        chain_se=obs.mean(axis=1).std(ddof=1)/math.sqrt(count)
        plaquette_ses.append(max([chain_se,*block_errors(obs,stride).values()]))
    ladder=[]
    for i,c in enumerate(chains):
        trips=round_trips(c["labels"],windows)
        ladder.append(dict(raw=c["archive"],seed=int(c["meta"]["seed"]),hot=bool(hot[i]),
                           warm_sweeps=int(c["meta"]["warm"]),log_ratio=individual[i],
                           halves=list(half[:,i]),round_trips=int(trips.sum()),
                           min_round_trips_per_label=int(trips.min()),max_round_trips_per_label=int(trips.max())))
    return dict(log_ratio=f,se_working=max([jk,*block.values()]),df=count-1,se_jackknife=jk,
                se_by_block_sweeps=block,overlap_range=[min(over),max(over)],swap_range=[min(rates),max(rates)],
                median_swap=float(np.median(rates)),skip_one_log=skip,paired_skip_difference=f-skip,
                paired_skip_se=skip_check,skip_overlap_min=min(skip_over),cold_hot=starts,
                cold_hot_ladder_contrast=start_check,temporal_halves=[bar(s)[0] for s in half_scores],
                temporal_quarters=[bar(part)[0] for part in np.array_split(score,4,axis=1)],
                endpoint_plaquettes=list(plaquette_means),endpoint_plaquette_ses=plaquette_ses,
                beta_reweighting=beta_corrections(plaquettes,stride),
                last_minus_first_paired=dict(difference=half_diff.mean(),se=half_se,df=count-1,
                    p_two_sided=2*student.sf(abs(half_diff.mean())/half_se,count-1) if half_se else 1.),
                ladders=ladder,measured_sweeps_per_ladder=int(chains[0]["meta"]["measured"]),stride=stride,windows=windows)


def batch_result(names):
    paths=[analyze_path(names,j) for j in (0,1)]
    seeds=[row["seed"] for p in paths for row in p["ladders"]]
    if len(seeds)!=len(set(seeds)):
        raise ValueError("independent ladders and independent paths require disjoint seeds")
    sources=[ROOT/"mixed_wilson_measure.cpp",ROOT.parent/"slabs"/"heatbath.cpp"]
    hashes={str(file.relative_to(ROOT.parent)):hashlib.sha256(file.read_bytes()).hexdigest() for file in sources}
    a,b=paths
    common=compare_points(a["endpoint_plaquettes"][1],b["endpoint_plaquettes"][0],
                          a["endpoint_plaquette_ses"][1],b["endpoint_plaquette_ses"][0],[a["df"],b["df"]])
    logs=np.array([p["log_ratio"] for p in paths])
    errors=np.array([p["se_working"] for p in paths])
    dfs=[p["df"] for p in paths]
    result=joint(logs,errors,dfs,SIDE)
    sensitivities=[]
    for shifts in zip(*(p["beta_reweighting"] for p in paths)):
        correction=np.array([info["log_ratio_change"] for info in shifts])
        moved=joint(logs+correction,errors,dfs,SIDE)
        # The central BAR and its endpoint reweighting are correlated within one path.
        # Cauchy-Schwarz gives the per-path bound without imposing an estimated sign.
        changed_grad=np.array(moved["grad_u"])-result["grad_u"]
        error_cap=abs(changed_grad)*errors+np.abs(moved["grad_u"])*[info["paired_se"] for info in shifts]
        sensitivities.append(dict(delta_beta=shifts[0]["delta_beta"],u_change=moved["u"]-result["u"],
                                  cauchy_linearized_working_se=float(np.linalg.norm(error_cap))))
    return dict(batches=names,L=SIDE,N=SIDE,beta=BETA,shift=1,sampler_sha256=hashes,paths=paths,
                common_axis_endpoint_plaquette_second_path_minus_first=common,
                beta_scale_sensitivity=sensitivities,**result)


def comparison_five_three(five):
    archive=ROOT/"mixed_wilson_measure_data"/"calibrated-t3.json"
    old=json.loads(archive.read_text())
    old_paths=old["paths"]
    if any((p["L"],p["T"],p["beta"],p["shift"])!=(3,3,BETA,1) for p in old_paths):
        raise ValueError("incompatible historic calibration")
    early_seeds={entry["seed"] for path in old_paths for entry in path["per_chain"]}
    later_seeds={entry["seed"] for path in five["paths"] for entry in path["ladders"]}
    if early_seeds & later_seeds:
        raise ValueError("cross-volume contrast requires independent simulation seeds")
    old_se=[p["se_working"] for p in old_paths]
    three=joint([p["log_ratio"] for p in old_paths],old_se,[len(p["per_chain"])-1 for p in old_paths],3)
    variances=np.r_[(np.asarray(three["grad_u"])*old_se)**2,
                    np.asarray(five["grad_u"])**2*np.diag(five["log_covariance"])]
    df=welch(variances,three["df_by_path"]+five["df_by_path"])
    difference=five["u"]-three["u"]
    se=math.sqrt(sum(variances))
    radius=student.ppf(.975,df)*se
    # An overall one-sided 95% bound for a decrease can use two scalar
    # one-sided 97.5% bounds, hence four one-sided coordinate statements.
    old_lower=lower_u(three["log_ratios"],old_se,three["df_by_path"],.025)
    new_upper=five["u_bounds"]["97.5"]["upper"]
    return dict(three_archive=str(archive.relative_to(ROOT)),three_u=three["u"],three_se=three["u_se"],
                five_minus_three=difference,se=se,welch_df=df,linear_two_sided_95=[difference-radius,difference+radius],
                old_one_sided_lower_97p5=old_lower,five_one_sided_upper_97p5=new_upper,
                physical_upper_five_minus_three_95=None if new_upper is None else new_upper-old_lower)


def analyze(args):
    value=batch_result([args.batch])
    value["size_comparison"]=comparison_five_three(value)
    (DATA/args.output).write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")
    print(args.output,"logs",value["log_ratios"],"u",value["u"],"SE",value["u_se"])


def combine(args):
    first,second=[json.loads((DATA/name).read_text()) for name in args.summaries]
    contrasts=[]
    persistent=[]
    for a,b in zip(first["paths"],second["paths"]):
        contrasts.append(compare_points(a["log_ratio"],b["log_ratio"],a["se_working"],b["se_working"],[a["df"],b["df"]]))
        for name in ("cold_hot_ladder_contrast","last_minus_first_paired"):
            ca,cb=a[name],b[name]
            if ca and cb and ca["p_two_sided"]<.05 and cb["p_two_sided"]<.05 and ca["difference"]*cb["difference"]>0:
                persistent.append(dict(path=len(contrasts)-1,check=name))
    okay=all(c["p_two_sided"]>=.025 for c in contrasts) and not persistent
    value=dict(summaries=args.summaries,contrasts=contrasts,persistent_drift=persistent,suitable_for_pooling=okay)
    if okay:
        value.update(batch_result(first["batches"]+second["batches"]))
        value["size_comparison"]=comparison_five_three(value)
    (DATA/args.output).write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")
    print(args.output,"poolable",okay,"two independent path discrepancies",contrasts)


def validate_drift(args):
    reference=json.loads((DATA/args.reference).read_text())
    before=reference["paths"][0]["last_minus_first_paired"]
    path=analyze_path([args.batch],0)
    after=path["last_minus_first_paired"]
    if {v["seed"] for p in reference["paths"] for v in p["ladders"]} & {v["seed"] for v in path["ladders"]}:
        raise ValueError("independent drift validation needs fresh seeds")
    delta=compare_points(before["difference"],after["difference"],before["se"],after["se"],[before["df"],after["df"]])
    radius=student.ppf(.975,after["df"])*after["se"]
    value=dict(primary_reference=args.reference,validation_batch=args.batch,branch=0,path=path,
               original_paired=before,validation_paired=after,
               validation_drift_two_sided_95=[after["difference"]-radius,after["difference"]+radius],
               independent_validation_minus_primary=delta,included_in_primary=False)
    (DATA/args.output).write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")
    print("validation paired drift",after,"contrast with original",delta)


def self_check():
    rng=np.random.default_rng(36325974)
    for order in (3,5):
        c=np.cos(2*np.pi*np.arange(order)/order)
        for _ in range(300):
            weights=rng.random((order,order))
            weights+=weights.T.copy()
            weights[0,0]+=rng.uniform(5,50)
            weights/=weights.sum()
            x=(weights*c[:,None]).sum()
            y=(weights*(c[:,None]*c[None,:])).sum()
            if min(x,y)<=0:
                continue
            a,b=math.log(x),math.log(y/x)
            u=(1-2*x+y)/(1+2*x+y)
            res=joint([a,b],[.01,.02],[3,3],order)
            assert abs(u_value(a,b)-u)<5e-15
            assert abs(1-2*res["class_probabilities"][1]-u)<5e-15
            assert abs(4*res["class_covariance"][1][1]-res["u_se"]**2)<1e-14
            for i in (0,1):
                d=1e-6
                A=d if i==0 else 0.
                B=d if i==1 else 0.
                grad=(u_value(a+A,b+B)-u_value(a-A,b-B))/(2*d)
                assert abs(res["grad_u"][i]-grad)<2e-9
            assert u>=-1e-14 and u<=res["u_bounds"]["95"]["upper"]+1e-14
    print("Fifth- and third-order momentum inequalities, signs and signed ratio derivatives passed")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    subs=parser.add_subparsers(required=True)
    compile_cmd=subs.add_parser("build")
    compile_cmd.add_argument("--binary",required=True)
    compile_cmd.set_defaults(handler=build)
    sample=subs.add_parser("run")
    sample.add_argument("batch")
    sample.add_argument("--binary",required=True)
    sample.add_argument("--windows",type=int,default=17)
    sample.add_argument("--warm",type=int,required=True)
    sample.add_argument("--measured",type=int,required=True)
    sample.add_argument("--stride",type=int,default=4)
    sample.add_argument("--chains",type=int,required=True)
    sample.add_argument("--workers",type=int,default=3)
    sample.add_argument("--seed",type=int,required=True)
    sample.add_argument("--branch",type=int,choices=(0,1))
    sample.set_defaults(handler=run)
    summary=subs.add_parser("analyze")
    summary.add_argument("batch")
    summary.add_argument("--output",required=True)
    summary.set_defaults(handler=analyze)
    both=subs.add_parser("combine")
    both.add_argument("summaries",nargs=2)
    both.add_argument("--output",required=True)
    both.set_defaults(handler=combine)
    drift=subs.add_parser("check-drift")
    drift.add_argument("batch")
    drift.add_argument("--reference",required=True)
    drift.add_argument("--output",required=True)
    drift.set_defaults(handler=validate_drift)
    subs.add_parser("check").set_defaults(handler=lambda _:self_check())
    args=parser.parse_args()
    args.handler(args)


if __name__=="__main__":
    main()
