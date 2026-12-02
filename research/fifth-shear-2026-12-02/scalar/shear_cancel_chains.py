"""Replay frozen chains with spatial resolution and fit rulers on separate chains."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from itertools import permutations, product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from .ir_fifth_chains import ARCHIVE,DATA
from .shear_spatial_cancel import geometry, exterior_geometry


DEST = Path(__file__).with_name("shear_cancel_chain_means.json")


def read_chain(binary,design,old,chain,frames,split):
    inner = design["slab_sweeps"] if split else 0
    args = [chain,frames,design["warmup_sweeps"],design["outer_stride"],design["seed_base"],inner]
    total = np.zeros((2,4,4,4))
    max_error = 0.
    with subprocess.Popen([binary,*map(str,args)],stdout=subprocess.PIPE) as p:
        for begin in range(0,frames,16):
            n = min(16,frames-begin)
            fields = 1+int(split)
            data = p.stdout.read(n*fields*12*64*3*8)
            data = np.frombuffer(data,dtype=np.float64).reshape(n,fields,12,4,4,4,3)
            local = data[:,0]
            avg = local.mean(axis=(2,3,4))
            obs = np.stack([64*(avg*np.roll(avg,-k,axis=1)).sum(axis=-1).mean(axis=1)/3
                            for k in range(1,7)],axis=1)
            max_error = max(max_error,float(np.abs(obs-old[chain,begin:begin+n,:6]).max()))
            if max_error>1.e-10:
                raise ArithmeticError(f"chain {chain} archived raw shear mismatch {max_error}")
            fourier = np.fft.rfftn(local,axes=(2,3,4))
            for idx,lag in enumerate((0,3)):
                if split and lag:
                    # For lag 3 the deepest opposite-half origins lie at 4 and 10.
                    # Both one-link-wide sources only share the frozen boundary.
                    origins = (chain+np.arange(begin,begin+n)[:,None]+[4,10])%12
                    rows = np.arange(n)[:,None]
                    source = data[rows,1,origins]
                    dest = data[rows,1,(origins+lag)%12]
                    sa,da = (field.mean(axis=(2,3,4)) for field in (source,dest))
                    observed = 64*(sa*da).sum(axis=-1).mean(axis=1)/3
                    expected = old[chain,begin:begin+n,6+lag-1]
                    max_error = max(max_error,float(np.max(np.abs(observed-expected))))
                    if max_error>1.e-10:
                        raise ArithmeticError(f"chain {chain} archived split shear mismatch {max_error}")
                    left,right = (np.fft.rfftn(field,axes=(2,3,4)) for field in (source,dest))
                    norigin = origins.shape[1]
                else:
                    left,right = fourier,np.roll(fourier,-lag,axis=1)
                    if lag:
                        observed = obs[:,lag-1]
                    norigin = 12
                cov = (left.conj()*right).sum(axis=(0,1,5))
                spatial = np.fft.irfftn(cov,s=(4,4,4),axes=(0,1,2)).transpose(2,1,0)/(norigin*64*3)
                if lag:
                    assert abs(spatial.sum()-observed.sum())<1.e-10
                total[idx]+=spatial
        if p.wait():
            raise RuntimeError(f"original field generator failed for chain {chain}")
    return {"chain":chain,"max_raw_error":max_error,"C":(total/frames).tolist()}


def fit(records):
    selected,_ = geometry()
    ordered = sorted(selected)
    a,b = [],[]
    for rec in records:
        c0,c3 = np.array(rec["C"])
        numerator,denominator = [],[]
        for z in ordered:
            w = selected[z]
            plus = tuple((x+y)%4 for x,y in zip(w,z))
            minus = tuple((x-y)%4 for x,y in zip(w,z))
            numerator.append(2*c3[w]-c3[plus]-c3[minus])
            denominator.append(c0[0,0,0]-c0[z])
        a.append(numerator)
        b.append(denominator)
    a,b = np.asarray(a),np.asarray(b)
    half = len(records)//2
    designs = {"common":np.zeros(len(ordered),int),
               "two_groups":np.array([int(any(selected[z])) for z in ordered])}
    assert half>=2 and half%2==0
    result = {}
    # Three held-out signed scores, plus six endpoints for the two-group ceiling.
    tcrit = student.ppf(1-.05/9,len(records)-half-1)
    for name,groups in designs.items():
        rulers = []
        for label in sorted(set(groups)):
            keep = groups==label
            num = a[:half,keep].sum()
            den = b[:half,keep].sum()
            assert den>0
            rulers.append(int(np.rint(10**7*num/(2*den))))
        weights = np.asarray(rulers)[groups]/10**7
        values = a@weights-b@(weights**2)
        hold = values[half:]
        se = hold.std(ddof=1)/np.sqrt(len(hold))
        lower = hold.mean()-tcrit*se
        result[name] = dict(ruler_numerators=rulers,denominator=10**7,
                            training_mean=float(values[:half].mean()),holdout_mean=float(hold.mean()),
                            holdout_se=float(se),joint_one_sided_working_lower=float(lower))
    def endpoints(x):
        center = x.mean()
        error = tcrit*x.std(ddof=1)/np.sqrt(len(x))
        return center-error,center+error
    upper = 0.
    group_endpoints = []
    for label in (0,1):
        cols = designs["two_groups"]==label
        low,high = endpoints(a[half:,cols].sum(axis=1))
        den,_ = endpoints(b[half:,cols].sum(axis=1))
        group_endpoints.append([float(low),float(high),float(den)])
        upper += max(abs(low),abs(high))**2/(4*den) if den>0 else float("inf")
    result["two_group_optimum"] = dict(working_upper=float(upper),
                                       numerator_interval_den_lower=group_endpoints)
    result["third_sheet"] = sheet_fit(records,half,tcrit)
    return result


def sheet_fit(records,half,tcrit):
    """Fit one linear projection per z using every measurable site at time 3."""
    sites = list(product(range(4),repeat=3))
    idx = {w:i for i,w in enumerate(sites)}
    c = np.asarray([r["C"] for r in records],dtype=float)
    # Coordinate permutations and time reflection preserve the true dot pairing.
    sym = np.mean([c.transpose(0,1,*(2+i for i in p)) for p in permutations(range(3))],axis=0)
    neg = [0,3,2,1]
    sym = (sym+sym[:,:,neg,:,:][:,:,:,neg,:][:,:,:,:,neg])/2
    c0,c3 = sym.reshape(len(c),2,64).transpose(1,0,2)
    weights0 = np.zeros(64)
    weights3 = np.zeros(64)
    counts = []
    worst_eigenvalue = None
    for z,exterior in exterior_geometry().items():
        if not any(z) or not exterior:
            continue
        counts.append(len(exterior))
        indices = [idx[w] for w in exterior]
        reflected = [idx[tuple((x-y)%4 for x,y in zip(z,w))] for w in exterior]
        differences = np.asarray([[idx[tuple((x-y)%4 for x,y in zip(w,v))]
                                   for v in exterior] for w in exterior])
        gram = c0[:half].mean(axis=0)[differences]
        smallest = float(np.linalg.eigvalsh(gram)[0])
        worst_eigenvalue = smallest if worst_eigenvalue is None else min(smallest,worst_eigenvalue)
        if smallest<=0:
            raise ValueError("singular training Gram")
        cross = c3[:half,indices].mean(axis=0)-c3[:half,reflected].mean(axis=0)
        rulers = np.rint(10**7*np.linalg.solve(gram,cross))/10**7
        np.add.at(weights3,indices,rulers)
        np.add.at(weights3,reflected,-rulers)
        np.add.at(weights0,differences.ravel(),-(rulers[:,None]*rulers).ravel()/2)
    score = c0@weights0+c3@weights3
    hold = score[half:]
    se = hold.std(ddof=1)/np.sqrt(len(hold))
    return dict(displacements=len(counts),total_placements=sum(counts),
                smallest_training_gram_eigenvalue=worst_eigenvalue,
                training_mean=float(score[:half].mean()),holdout_mean=float(hold.mean()),
                holdout_se=float(se),joint_one_sided_working_lower=float(hold.mean()-tcrit*se))


def independent_bounds(records,extra_endpoints=0):
    """Frozen two-group lower and unrestricted third-sheet upper on a separate archive."""
    selected,_ = geometry()
    c = np.asarray([r["C"] for r in records])
    c0,c3 = c.transpose(1,0,2,3,4)
    score = np.zeros(len(c))
    for z,w in selected.items():
        ruler = (2154 if not any(w) else 153)/10**7
        plus = tuple((x+y)%4 for x,y in zip(w,z))
        minus = tuple((x-y)%4 for x,y in zip(w,z))
        at = lambda series,site: series[(slice(None),*site)]
        score += ruler*(2*at(c3,w)-at(c3,plus)-at(c3,minus))
        score -= ruler**2*(at(c0,(0,0,0))-at(c0,z))
    modes = {}
    for k in product(range(4),repeat=3):
        if any(k):
            key = min(tuple(sorted(k)),tuple(sorted((-i)%4 for i in k)))
            modes.setdefault(key,[]).append(k)
    tcrit = student.ppf(1-.05/(1+2*len(modes)+extra_endpoints),len(c)-1)
    err = lambda x: tcrit*x.std(ddof=1)/np.sqrt(len(x))
    f0,f3 = np.fft.fftn(c,axes=(2,3,4)).real.transpose(1,0,2,3,4)
    upper = 0.
    for orbit in modes.values():
        x,y = (np.mean([field[(slice(None),*k)] for k in orbit],axis=0) for field in (f0,f3))
        den = x.mean()-err(x)
        num = y.mean()+err(y)
        if num<0 or den<=0:
            return {"unusable_orbit":orbit}
        upper += len(orbit)*num**2/den
    return dict(chains=len(c),momentum_classes=len(modes),critical=float(tcrit),ruler_numerators=[2154,153],
                ruler_denominator=10**7,fixed_mean=float(score.mean()),
                fixed_lower=float(score.mean()-err(score)),full_sheet_upper=float(upper),
                max_archive_error=max(r["max_raw_error"] for r in records))


def block_test(train,records,w1):
    sites=list(product(range(4),repeat=3))
    index={w:i for i,w in enumerate(sites)}
    c0=np.asarray([r["C"][0] for r in train]).mean(axis=0)
    c0=np.mean([c0.transpose(p) for p in permutations(range(3))],axis=0).ravel()
    hold=np.asarray([r["C"][0] for r in records]).reshape(len(records),64)
    total=np.zeros(64)
    block_means=[]
    for r,ext in exterior_geometry(True).items():
        ids=[index[w] for w in ext]
        diffs=np.array([[index[tuple((a-b)%4 for a,b in zip(w,v))] for v in ext] for w in ext],dtype=int)
        coeff=np.zeros(64)
        if ids:
            lam=np.rint(10**7*np.linalg.solve(c0[diffs],c0[ids]))/10**7
            coeff[ids]=2*lam
            np.add.at(coeff,diffs.ravel(),-(lam[:,None]*lam).ravel())
        total+=(13,44,7)[r-1]*coeff
        block_means.append([r,len(ext),float((hold@coeff).mean())])
    out=independent_bounds(records,extra_endpoints=1)
    eta=184528125/111889600832
    diff=hold@total-eta*w1
    lower=diff.mean()-out["critical"]*diff.std(ddof=1)/np.sqrt(len(diff))
    return dict(blocks=block_means,eta_w1_mean=float(eta*w1.mean()),
                weighted_blocks_minus_anchor_mean=float(diff.mean()),working_lower=float(lower),
                full_sheet_working_upper=out["full_sheet_upper"],
                residual_working_lower=float(lower-out["full_sheet_upper"]))


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--replay",action="store_true")
    p.add_argument("--split",action="store_true",help="replay both conditional half circles for lag three")
    p.add_argument("--midpoint",action="store_true",help="apply the fixed two-group rule to the independent midpoint archive")
    p.add_argument("--confirmation",action="store_true",help="audit block budgets on the separate 24-chain confirmation archive")
    p.add_argument("--block-test",action="store_true",help="fit equal-time exterior block probes on the target archive")
    p.add_argument("--frames",type=int)
    p.add_argument("--chains",type=int)
    p.add_argument("--workers",type=int,default=8)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    if args.midpoint and args.confirmation:
        p.error("choose one data archive")
    if args.midpoint or args.confirmation:
        args.split=True
    design_name=("midpoint-source-design.json" if args.midpoint else "fifth-confirmation-design.json"
                 if args.confirmation else "fifth-target-design.json")
    archive=DATA/"midpoint-source.npz" if args.midpoint else ARCHIVE
    design=json.loads((DATA/design_name).read_text())
    if args.chains is None:
        args.chains=design["chains"]
    if args.frames is None:
        args.frames=design["frames_per_chain"]
    if args.output is None:
        if args.midpoint:
            args.output=DEST.with_name("shear_cancel_midpoint_means.json")
        elif args.confirmation:
            args.output=DEST.with_name("shear_cancel_confirmation_means.json")
        elif args.split:
            args.output=DEST.with_name("shear_cancel_full_split_means.json")
        else:
            args.output=DEST
        if args.replay and (args.frames!=design["frames_per_chain"] or args.chains!=design["chains"]):
            args.output=args.output.with_stem(f"{args.output.stem}-{args.chains}x{args.frames}")
    if args.replay:
        if not (1<=args.frames<=design["frames_per_chain"] and 4<=args.chains<=design["chains"] and args.chains%4==0):
            p.error("use a recorded prefix of frames and a balanced multiple of four chains")
        with TemporaryDirectory() as tmp,np.load(archive,allow_pickle=False) as ar:
            binary=Path(tmp)/"local_shear"
            subprocess.run(["g++","-O3","-march=native","-std=c++17",
                            str(Path(__file__).with_name("shear_cancel_observer.cpp")),"-o",binary],check=True)
            old=ar["midpoint" if args.midpoint else "confirm" if args.confirmation else "target"]
            with ThreadPoolExecutor(max_workers=args.workers) as pool:
                records=list(pool.map(lambda i:read_chain(binary,design,old,i,args.frames,args.split),range(args.chains)))
        result=dict(frames=args.frames,chain_design=design_name,records=records,split=args.split)
        args.output.write_text(json.dumps(result,separators=(",",":"))+"\n")
    else:
        records=json.loads(args.output.read_text())["records"]
    if args.block_test:
        if not (args.midpoint or args.confirmation):
            p.error("block probes need an archive separate from the training data")
        train=json.loads(DEST.read_text())["records"]
        meta=json.loads(args.output.read_text())
        with np.load(archive,allow_pickle=False) as ar:
            w1=ar["midpoint" if args.midpoint else "confirm"][:len(records),:meta["frames"],0].mean(axis=1)
        report=block_test(train,records,w1)
    else:
        report=independent_bounds(records) if args.midpoint or args.confirmation else fit(records)
        if args.midpoint or args.confirmation:
            meta=json.loads(args.output.read_text())
            combined=independent_bounds(records,extra_endpoints=1)
            with np.load(archive,allow_pickle=False) as ar:
                w1=ar["midpoint" if args.midpoint else "confirm"][:len(records),:meta["frames"],0].mean(axis=1)
            near=w1*(184528125/111889600832)
            near_lo=near.mean()-combined["critical"]*near.std(ddof=1)/np.sqrt(len(near))
            report["with_anchor"]=dict(anchor_working_lower=float(near_lo),
                                       full_sheet_upper=combined["full_sheet_upper"],
                                       fraction_upper=combined["full_sheet_upper"]/near_lo if near_lo>0 else None)
    print(json.dumps(report,indent=2))
