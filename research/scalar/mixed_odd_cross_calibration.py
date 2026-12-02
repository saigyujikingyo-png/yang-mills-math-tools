"""Positive Wilson seam 10 -> 12 and its independent finite-volume BAR calibration."""

import argparse
import concurrent.futures
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np
from scipy.stats import t as student

if __package__:
    from . import mixed_volume_partition as volume
    from .mixed_wilson_measure import bar, load_chain, path_summary, round_trips
else:
    import mixed_volume_partition as volume
    from mixed_wilson_measure import bar, load_chain, path_summary, round_trips


ROOT = Path(__file__).resolve().parent
DATA = ROOT/"mixed_odd_cross_calibration_data"
SHARED = ROOT/"mixed_wilson_measure.cpp"
PRODUCTION_SOURCE = DATA/"production-sampler.cpp.gz"
PRODUCTION_SHA = "5c22325e7464b2f285723cec3b50d6b9d8c83cf45da02dad433119157090d7c8"
CHECK = ROOT/"mixed_odd_cross_calibration.cpp"
BINARY = "/tmp/ym-five-cross-20261129"
BETA = 2.299188
# base seed, independent ladders, warmup, measured, saved stride
DESIGN = {"pilot": (2033090027, 2, 256, 512, 2),
          "a": (2050390027, 8, 8192, 73728, 4),
          "b": (2083490027, 8, 16384, 73728, 4)}


def write(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n")


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError("Original seam source changed at "+old)
    return source.replace(old, new)


def build(binary):
    raw=gzip.decompress(PRODUCTION_SOURCE.read_bytes())
    if hashlib.sha256(raw).hexdigest()!=PRODUCTION_SHA:
        raise ValueError("The archived production sampler source has changed")
    src = raw.decode()
    src = replace_once(src, '"../slabs/heatbath.cpp"', json.dumps(str(ROOT.parent/"slabs/heatbath.cpp")))
    # branch 1 in the general sampler has its previous shift equal to its new
    # displacement. Our isolated path has a one-step base and a two-step addition.
    src = replace_once(src, "return branch==0?x:displaced(x,1);", "return shift(x,1);")
    main = "int main(int argc,char** argv) {"
    check = '#include '+json.dumps(str(CHECK))+'\n'
    src = replace_once(src, main, check+main+'''
        if(argc==2 && std::string(argv[1])=="--check-cross") return cross_check::run();
        if(argc!=12 || std::string(argv[1])!="5" || std::string(argv[2])!="5" ||
           std::string(argv[4])!="1" || std::string(argv[11])!="2")
            throw std::invalid_argument("specialized five-site 10 -> 12 path only");
    ''')
    marker='<<" shift "<<distance<<"\\n";'
    src=replace_once(src,marker,'<<" shift "<<distance<<" basex 1 basey 0 addx 0 addy 2\\n";')
    with tempfile.TemporaryDirectory() as root:
        file=Path(root)/"cross.cpp"
        file.write_text(src)
        subprocess.run(["g++","-O3","-march=native","-DNDEBUG","-std=c++17",str(file),"-o",binary],check=True)
    tested=subprocess.run([binary,"--check-cross"],capture_output=True,check=True,text=True)
    result=json.loads(tested.stdout)
    write(DATA/"geometry.json",result)
    print(tested.stdout.strip(),flush=True)


def sample(names,binary,workers):
    if not 1<=workers<=8:
        raise ValueError("Up to eight concurrent ladders are registered")
    k=17 if names==["pilot"] else pilot()["windows"]
    jobs=[(b,i) for i in range(max(DESIGN[b][1] for b in names)) for b in names if i<DESIGN[b][1]]
    for b in names:
        (DATA/b).mkdir(parents=True,exist_ok=True)
    if any((DATA/b/f"cross-chain{i:02d}.txt.gz").exists() for b,i in jobs):
        raise FileExistsError("A requested raw ladder already exists")

    def one(job):
        b,i=job
        seed,_,warm,n,stride=DESIGN[b]
        cmd=[binary,5,5,BETA,1,k,warm,n,stride,seed+104729*i,i%2,2]
        start=time.monotonic()
        proc=subprocess.run(list(map(str,cmd)),capture_output=True,check=True)
        path=DATA/b/f"cross-chain{i:02d}.txt.gz"
        path.write_bytes(gzip.compress(proc.stdout,compresslevel=6,mtime=0))
        print(f"{b}/{path.name}: {time.monotonic()-start:.1f} s",flush=True)

    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        list(pool.map(one,jobs))


def read(names,k):
    data=[]
    for b in names:
        base,count,warm,n,stride=DESIGN[b]
        for i in range(count):
            path=DATA/b/f"cross-chain{i:02d}.txt.gz"
            c=load_chain(path)
            keys=("L","T","branch","K","warm","measured","stride","seed","hot","shift",
                  "basex","basey","addx","addy")
            want=(5,5,1,k,warm,n,stride,base+104729*i,i%2,2,1,0,0,2)
            if (tuple(int(c["meta"][key]) for key in keys)!=want or float(c["meta"]["beta"])!=BETA or
                    c["score"].shape!=(n//stride,k)):
                raise ValueError(f"Wrong registered geometry or run in {path}")
            c["batch"]=b
            c["path"]=path
            data.append(c)
    return data


def pilot():
    data=read(["pilot"],17)
    _,over,_=bar(np.stack([c["score"] for c in data]))
    swaps=np.sum([c["swaps"] for c in data],axis=0)
    median=np.median(swaps[:,0]/swaps[:,1])
    return dict(min_overlap=float(min(over)),median_swap=float(median),
                windows=17 if min(over)>=.18 and median>=.15 else 25)


def errors_by_block(influence,stride):
    errors=volume.block_errors(influence,stride)
    count,rows=influence.shape
    width=4096
    length=width//stride
    per=rows//length
    if per>=3:
        blocks=influence[:,:length*per].reshape(count*per,length).mean(axis=1)
        errors[width]=float(blocks.std(ddof=1)/math.sqrt(len(blocks)))
    return errors


def finite_bar_check():
    # Exact populations on two states. Their three unnormalised weights are
    # (4,1), (4,2), (4,4), giving a known nonconstant positive seam ratio.
    grid=np.zeros((1,30,3))
    for j,count in enumerate((6,10,15)):
        grid[0,:count,j]=math.log(4)
    positive=bar(grid)[0]
    inverse=bar(-grid[...,::-1])[0]
    wanted=math.log(8/5)
    if max(abs(positive-wanted),abs(inverse+wanted))>5e-12:
        raise ArithmeticError("Unequal two-state BAR sign or interval endpoints")
    return dict(known=wanted,forward=positive,reverse=inverse)


def summarize(names,windows):
    data=read(names,windows)
    legacy=path_summary(data)
    score=np.stack([c["score"] for c in data])
    count,rows,_=score.shape
    stride=int(data[0]["meta"]["stride"])
    d,over,infl=bar(score)
    skipped,skip_over,skip_infl=bar(score,step=2)
    reverse=bar(-score[...,::-1])[0]
    if abs(d-legacy["log_ratio"])>2e-11 or abs(d+reverse)>2e-9:
        raise ValueError("Independent reductions or BAR reversal disagree")
    blocked=errors_by_block(infl,stride)
    jk=legacy["se_full_chain"]
    se=max(jk,*blocked.values())
    skip_leave=[]
    for i in range(count):
        left=np.delete(score,i,axis=0)
        skip_leave.append(bar(left)[0]-bar(left,2)[0])
    skip_se=max(volume.jackknife(skip_leave),*errors_by_block(infl-skip_infl,stride).values())
    critical=student.ppf(.975,count-1)
    interval=[d-critical*se,d+critical*se]
    halves=np.array([[bar(part)[0] for part in pair]
                     for pair in zip(score[:,:rows//2],score[:,rows//2:])])
    change=halves[:,1]-halves[:,0]
    change_se=change.std(ddof=1)/math.sqrt(count)
    indiv=np.array([c["log_ratio"] for c in legacy["per_chain"]])
    hot=np.array([int(c["meta"]["hot"]) for c in data],dtype=bool)
    groups=[indiv[m] for m in (~hot,hot)]
    start_test=volume.compare_points(*[x.mean() for x in groups],
                                     *[x.std(ddof=1)/math.sqrt(len(x)) for x in groups],
                                     [len(x)-1 for x in groups])
    ramps=[]
    for i,c in enumerate(data):
        file=c["path"]
        trips=round_trips(c["labels"],windows)
        ramps.append(dict(raw=str(file.relative_to(DATA)),sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
                          seed=int(c["meta"]["seed"]),hot=bool(hot[i]),log_ratio=indiv[i],
                          time_halves=halves[i].tolist(),round_trips=int(trips.sum()),
                          smallest_label_round_trips=int(trips.min()),largest_label_round_trips=int(trips.max())))
    plaquette=np.stack([c["plaquette"] for c in data])
    p_se=[max(x.mean(axis=1).std(ddof=1)/math.sqrt(count),*errors_by_block(x,stride).values())
          for x in plaquette.transpose(2,0,1)]
    return dict(batches=names,ladders=count,saved_rows=count*rows,df=count-1,log_ratio=d,se=se,
                log_interval=interval,ratio=math.exp(d),ratio_delta_se=math.exp(d)*se,
                ratio_interval=[math.exp(x) for x in interval],se_full_ladder=jk,se_blocks=blocked,
                standard_bar_se_512_to_2048=legacy["se_working"],overlap=over.tolist(),
                swap=legacy["mean_swap_acceptance"],min_skip_overlap=min(skip_over),
                skipped=skipped,paired_skip_difference=d-skipped,paired_skip_se=skip_se,reversed=reverse,
                cold_hot=legacy["hot_cold"],hot_minus_cold_test=start_test,pooled_halves=legacy["temporal_half"],
                last_minus_first_test=dict(difference=change.mean(),se=change_se,
                    p_two_sided=2*student.sf(abs(change.mean()/change_se),count-1) if change_se else 1.),
                plaquettes=plaquette.mean(axis=(0,1)).tolist(),plaquette_se=p_se,per_chain=ramps)


def old_seeds():
    archives=[]
    for directory,pattern,names in (
        (ROOT/"mixed_volume_partition_data","path?-chain*.txt.gz",("production_a","production_b")),
        (ROOT/"mixed_odd_axis_two_data","path0-chain*.txt.gz",("a","b"))):
        for name in names:
            for file in sorted((directory/name).glob(pattern)):
                with gzip.open(file,"rt") as stream:
                    tokens=stream.readline().split()[1:]
                archives.append((str(file.relative_to(ROOT)),int(dict(zip(tokens[::2],tokens[1::2]))["seed"])))
    return archives


def report():
    pilot_stats=pilot()
    windows=pilot_stats["windows"]
    results={name:summarize([name],windows) for name in ("a","b")}
    a,b=results["a"],results["b"]
    difference=volume.compare_points(a["log_ratio"],b["log_ratio"],a["se"],b["se"],[a["df"],b["df"]])
    merged=summarize(["a","b"],windows)
    prior=old_seeds()
    seeds={x["seed"] for x in merged["per_chain"]}
    if len(seeds)!=len(merged["per_chain"]) or seeds.intersection(n for _,n in prior):
        raise ValueError("Duplicate production RNG seed")
    problems=[]
    for key in ("hot_minus_cold_test","last_minus_first_test"):
        x,y=a[key],b[key]
        if max(x["p_two_sided"],y["p_two_sided"])<.05 and x["difference"]*y["difference"]>0:
            problems.append(key)
    separate=difference["p_two_sided"]<.05 or bool(problems)
    envelope=[min(x["log_interval"][0] for x in results.values()),
              max(x["log_interval"][1] for x in results.values())]
    files=(Path(__file__),CHECK,PRODUCTION_SOURCE,ROOT/"mixed_wilson_measure.py",ROOT/"mixed_volume_partition.py",
           ROOT.parent/"slabs/heatbath.cpp",DATA/"design.md")
    data=dict(L=5,N=5,beta=BETA,base=[1,0,0],destination=[1,2,0],equivalent_destination=[2,1,0],
              pilot=pilot_stats,windows=windows,batches=results,pooled=merged,b_minus_a_welch=difference,
              finite_bar_check=finite_bar_check(),
              persistent_diagnostics=problems,primary_reporting="separate_batches" if separate else "pooled",
              batch_envelope_log=envelope,log_interval_for_report=envelope if separate else merged["log_interval"],
              old_ladder_headers=prior,independent_of_old_paths=True,
              production_sampler_uncompressed_sha256=PRODUCTION_SHA,
              live_sampler_sha256_when_analyzed=hashlib.sha256(SHARED.read_bytes()).hexdigest(),
              source_sha256={x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in files})
    # A and the new D are independently sampled coordinates. These illustrative
    # numbers use the pre-existing A archive, not a newer or pooled axis update.
    old_file=volume.DATA/"combined.json"
    if old_file.exists():
        archived=json.loads(old_file.read_text())
        first,second=archived["paths"]
        da,sa,na=first["log_ratio"],first["se_working"],first["df"]
        total=da+merged["log_ratio"]
        variances=[sa**2,merged["se"]**2]
        df=volume.welch(variances,[na,merged["df"]])
        s_total=math.sqrt(sum(variances))
        crit=student.ppf(.975,df)
        data["supplementary_absolute_with_archived_A"]=dict(old_A=da,old_A_se=sa,df_old_A=na,
                   log_R21=total,se=s_total,welch_df=df,ratio=math.exp(total),
                   ratio_interval=list(np.exp(total+crit*s_total*np.array([-1,1]))),
                   cov_logR21_with_A=sa**2,
                   log_cov_A_Bold_C_D_diagonal=[sa**2,second["se_working"]**2,None,merged["se"]**2])
        axis_file=ROOT/"mixed_odd_axis_two_data/results.json"
        if axis_file.exists():
            c=json.loads(axis_file.read_text())["pooled"]
            data["supplementary_absolute_with_archived_A"]["log_cov_A_Bold_C_D_diagonal"][2]=c["se"]**2
        data["supplementary_common_ten_plaquette"]=[
            volume.compare_points(p["endpoint_plaquettes"][i],merged["plaquettes"][0],
                                  p["endpoint_plaquette_ses"][i],merged["plaquette_se"][0],[p["df"],merged["df"]])
            for p,i in ((first,1),(second,0))]
    write(DATA/"results.json",data)
    for key,v in [*results.items(),("pooled",merged)]:
        print(key,v["log_ratio"],v["se"],v["df"],v["ratio_interval"])
    print("pooled reporting:",not separate,"Welch p:",difference["p_two_sided"])


def verify():
    saved=json.loads((DATA/"results.json").read_text())
    merged=saved["pooled"]
    records=read(["a","b"],saved["windows"])
    n=0
    largest=0.
    for raw,expected in zip(records,merged["per_chain"],strict=True):
        digest=hashlib.sha256(raw["path"].read_bytes()).hexdigest()
        if (digest!=expected["sha256"] or str(raw["path"].relative_to(DATA))!=expected["raw"] or
                int(raw["meta"]["seed"])!=expected["seed"]):
            raise ValueError(f"Raw archive digest, ordering or seed differs: {raw['path']}")
        n+=len(raw["score"])
        largest=max(largest,float(np.abs(raw["score"]).max()))
    old={seed for _,seed in saved["old_ladder_headers"]}
    new={x["seed"] for x in merged["per_chain"]}
    if (n!=merged["saved_rows"] or len(records)!=merged["ladders"] or
            largest>500*BETA+1e-5 or new.intersection(old)):
        raise ValueError("Archive count, physical score bound or old seed audit failed")
    score=np.stack([x["score"] for x in records])
    k=score.shape[-1]
    check=0.
    for j in range(k-1):
        # For two equally sampled windows, Bennett's equation is exactly the
        # zero of the mean of tanh((work-f)/2) over both work populations.
        work=score[...,j:j+2].reshape(-1)/(k-1)
        lower,upper=float(work.min()),float(work.max())
        for _ in range(46):
            f=(lower+upper)/2
            if np.tanh((work-f)/2).mean()>0:
                lower=f
            else:
                upper=f
        check+=(lower+upper)/2
    discrepancy=abs(check-merged["log_ratio"])
    if discrepancy>2e-10:
        raise ValueError("Independent equal-window tanh bisection disagrees with archived BAR")
    print(f"{len(records)} ladders, {n} synchronous rows, maximum absolute recorded score {largest:.8g}; "
          f"independent BAR difference {discrepancy:.3g}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary",default=BINARY)
    sub=parser.add_subparsers(dest="mode",required=True)
    sub.add_parser("build")
    sampler=sub.add_parser("sample")
    sampler.add_argument("batches",nargs="+",choices=tuple(DESIGN))
    sampler.add_argument("--workers",default=8,type=int)
    sub.add_parser("pilot")
    sub.add_parser("analyze")
    sub.add_parser("verify")
    a=parser.parse_args()
    if a.mode=="build":
        build(a.binary)
    elif a.mode=="sample":
        sample(a.batches,a.binary,a.workers)
    elif a.mode=="pilot":
        result=pilot()
        write(DATA/"pilot.json",result)
        print(result)
    elif a.mode=="analyze":
        report()
    else:
        verify()


if __name__=="__main__":
    main()
