"""Recompute the frozen 29 rows, both archived vacuum boxes and exact negative controls."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.stats import t as student

from replay import DESIGN_HASH, ENGINE_HASH, LONG_HASH, verified_file

HERE = Path(__file__).resolve().parent
BETA = F(574797,250000)
DIAMETER_HASH = "a24ef3c8ccc5ea2994d1f289d853d5e8e41fdea75e1660eb9ab29364c0966680"
FRAMES_HASH = "b02756a77bdacb881ae4edc6bcb2891d6f2f616cc373689d85946d7196df1a0e"
ARCHIVE_HASH = "811ab4ec4c287865766a6d5a7b4d9ad8cf9cc65122850a9ab88d6f14b0648971"
OBSERVER_HASH = "1b63c8e2d19a7430ff2ca322939f249027eb98b086e0e2f91538bf19fa66ad1e"
SPACE_HASH = "314f5a3d188a5a3e7d58e1a8380e4a96a23889e129007f3f43893f7d2cfbb408"
LONG_FRAMES_HASH = "57106e2f688871e32af548a284c444ff2ff98a4379fc949602ea5b8aa2e1484d"
PAD = float(BETA**2)*1e-9


def band(samples, critical, pad):
    x = np.asarray(samples)
    n = len(x)
    mean = float(x.mean())
    se = float(x.std(ddof=1)/np.sqrt(n))
    return dict(mean=mean,se=se,lo=mean-critical*se-pad,hi=mean+critical*se+pad,
                cold=float(x[::2].mean()),hot=float(x[1::2].mean()),n=n)


def diameter_weights(side):
    return np.array([(-1)**m * (1 if m in (0,side//2) else 2)
                     for m in range(side//2+1)])


def verify_real_space():
    errors = {}
    with np.load(BytesIO(verified_file(HERE/"diameter.npz",SPACE_HASH)),allow_pickle=False) as direct, \
         np.load(BytesIO(verified_file(HERE/"frames.npz",FRAMES_HASH)),allow_pickle=False) as waves:
        assert set(direct.files)==set(waves.files)
        for name in direct.files:
            side=int(name.split("_")[0][1:])
            k=1+side//2
            w=waves[name]
            d=direct[name]
            assert d.shape==(*w.shape[:2],5) and np.array_equal(d[:,:,-2:],w[:,:,-2:])
            weights=diameter_weights(side)
            via_modes=np.stack([w[:,:,:k]@weights,w[:,:,0],w[:,:,:k]@abs(weights)],axis=-1)
            err=np.max(np.abs(d[:,:,:3]-via_modes),axis=(0,1))*float(BETA**2)
            assert np.max(err)<1e-12
            errors[name]=err.tolist()
    return errors


def measurements():
    cfg = json.loads(verified_file(HERE/"design.json", DESIGN_HASH))
    verified_file(HERE/"diameter-design.json", DIAMETER_HASH)
    verified_file(HERE/"observe.cpp", OBSERVER_HASH)
    verified_file(HERE/"engine.zip", ENGINE_HASH)
    crit = float(student.isf(.05/(2*29),cfg["chains"]-1))
    crit23 = float(student.isf(.05/(2*23),cfg["chains"]-1))
    q = {}
    detail = {}
    main = {}
    primary23 = {}
    fingerprints = set()
    def confirm(name, values, cost=1, extra=False):
        main[name] = band(values,crit,cost*PAD)
        if not extra:
            primary23[name]=band(values,crit23,cost*PAD)
    with np.load(BytesIO(verified_file(HERE/"frames.npz",FRAMES_HASH)),allow_pickle=False) as z:
        geoms = [(l,n,f"L{l}_N{n}") for l,n in cfg["geometries"]]
        assert set(z.files)=={name for l,n,name in geoms}
        for l,n,name in geoms:
            raw=z[name]
            k=1+l//2
            assert raw.shape==(cfg["chains"],cfg["frames"],5*k+4) and np.isfinite(raw).all()
            fingerprint=raw[:,:,5*k+2:]
            assert np.array_equal(fingerprint,fingerprint.astype(np.uint32))
            for a,b in fingerprint.reshape(-1,2):
                value=(int(a)<<32)+int(b)
                assert value not in fingerprints
                fingerprints.add(value)
            by_frame=float(BETA**2)*raw[:,:,:5*k].reshape(*raw.shape[:2],5,k)
            chains=by_frame.mean(axis=1)
            q[name]=chains[:,0]
            # The same pure-imaginary-zero endpoints must cancel in this geometry.
            assert np.max(np.abs(chains[:,4,0]))<1e-12
            assert np.max(np.abs(chains[:,4,-1]))<1e-12
            assert raw[:,:,5*k+1].max()<1e-12
            for m in (0,1):
                confirm(f"{name}/Q{m}",q[name][:,m])
            confirm(f"{name}/Q0_minus_Q1",q[name][:,0]-q[name][:,1],2)
            weights=diameter_weights(l)
            assert sum(abs(weights))==l and weights.sum()==0
            confirm(f"{name}/diameter",q[name]@weights,l,extra=True)
            # The axis, momentum and frame averages are taken inside each outer chain.
            # Unprotected diagnostics display the original signed coordinates at one SE.
            detail[name] = dict(
                modes={kind:[band(chains[:,e,m],1,0) for m in range(k)]
                       for e,kind in enumerate(("primary","one_draw","bare","equal_time","imag"))},
                pair_cov=np.cov(q[name].T,ddof=1).tolist(),
                raw_minus_primary=band(chains[:,2,0]-q[name][:,0],1,0),
                half_difference=band(by_frame[:,cfg["frames"]//2:,0,0].mean(1)
                                     -by_frame[:,:cfg["frames"]//2,0,0].mean(1),1,0),
                plaquette=band(raw[:,:,5*k].mean(1),1,0),
                spatially_centered_zero_mode_max=float(raw[:,:,5*k+1].max()),
                frames_sha256=sha256(raw.tobytes()).hexdigest())
    for first,second in (("L6_N48","L4_N48"),("L8_N48","L6_N48"),("L10_N48","L8_N48"),
                         ("L8_N4","L8_N48"),("L8_N96","L8_N48")):
        confirm(f"{first}_minus_{second}/Q0",q[first][:,0]-q[second][:,0],2)
    assert len(main)==29 and len(primary23)==23 and len(fingerprints)==2880
    return dict(critical_29=crit,critical_23=crit23,primary29=main,
                original23=primary23,diagnostics=detail)


def thermal_tail(side,k):
    ell,r,z=(8,F(".420"),F(".898")) if side==4 else (6,F(".256"),F(".797"))
    assert r<z**ell and k>=ell
    return r**(k//ell)*z**(k%ell)


def long_holdout():
    cfg=json.loads(verified_file(HERE/"long-design.json",LONG_HASH))
    critical=float(student.isf(.05/(2*5),cfg["chains"]-1))
    means,half,all_modes,diagnostics={},{},{},{}
    fingerprints=set()
    with np.load(BytesIO(verified_file(HERE/"long-frames.npz",LONG_FRAMES_HASH)),allow_pickle=False) as z:
        for l,n in cfg["geometries"]:
            key=f"L{l}_N{n}"
            raw=z[key]
            nframes=cfg["short_frames"] if n==4 else cfg["frames"]
            modes=1+l//2
            assert raw.shape==(cfg["chains"],nframes,5*modes+4) and np.isfinite(raw).all()
            assert raw[:,:,-3].max()<1e-12
            for a,b in raw[:,:,-2:].reshape(-1,2):
                word=(int(a)<<32)+int(b)
                assert word not in fingerprints
                fingerprints.add(word)
            x=float(BETA**2)*raw[:,:,:modes]
            all_modes[key]=x.mean(1)
            means[key]=all_modes[key][:,0]
            half[key]=x[:,nframes//2:,0].mean(1)-x[:,:nframes//2,0].mean(1)
            diagnostics[key]=dict(Q0=band(means[key],1,0),half=band(half[key],1,0),
                                  plaquette=band(raw[:,:,-4].mean(1),1,0))
    assert len(fingerprints)==4608
    with np.load(HERE/"frames.npz",allow_pickle=False) as first:
        for key in first.files:
            for a,b in first[key][:,:,-2:].reshape(-1,2):
                assert (int(a)<<32)+int(b) not in fingerprints
    rows={"short_minus_48":band(means["L8_N4"]-means["L8_N48"],critical,2*PAD),
          "diameter_four":band(all_modes["L4_N48"]@diameter_weights(4),critical,4*PAD),
          "long_circle_half_shift":band(np.stack([v for k,v in half.items()
                                               if k!="L8_N4"]).mean(0),critical,2*PAD),
          "ten_minus_four":band(means["L10_N48"]-means["L4_N48"],critical,2*PAD),
          "ninety_six_minus_48":band(means["L8_N96"]-means["L8_N48"],critical,2*PAD)}
    shift=rows["long_circle_half_shift"]
    return dict(critical=critical,primary5=rows,
                within_preassigned_half_drift=bool(-.00030<shift["lo"] and shift["hi"]<.00030),
                diagnostics=diagnostics)


def historical():
    with ZipFile(BytesIO(verified_file(HERE/"archive.zip",ARCHIVE_HASH))) as z:
        summary=json.loads(z.read("time42/inputs.json"))
        old=np.load(BytesIO(z.read("transverse-mode/frames.npz")),allow_pickle=False)["streams"]
    assert old.shape==(2,24,32,15) and np.array_equal(old[:,:,:,2:4],old[:,:,:,4:6])
    c=float(student.isf(.02/(2*8),23))
    result={}
    for i,l in enumerate((4,6)):
        exact=[F(row[8]) for row in summary["groups"][str(l)]]
        precise=np.array([float(BETA**2*t) for t in exact])
        modes=float(BETA**2)*old[i,:,:,2:4].mean(1)
        # The exact thermal correction has positive numerator background and an
        # oppositely signed normalization. Bound the larger, separately per box.
        therm=float(4*BETA**2*l**3*thermal_tail(l,286))
        rows={"pooled_Q0":band(precise,c,PAD+therm),
              "Fourier_Q0":band(modes[:,0],c,PAD+therm),
              "Fourier_Q1":band(modes[:,1],c,PAD+therm),
              "Fourier_Q0_minus_Q1":band(modes[:,0]-modes[:,1],c,2*(PAD+therm))}
        # Each pooled row contains both hot and cold chains from the largest
        # archive, as well as the same index from the other archives.
        rows["pooled_Q0"].pop("cold")
        rows["pooled_Q0"].pop("hot")
        result[str(l)]=dict(working_vacuum_pad_per_Q=therm,rows=rows)
    return dict(critical=c,old_purity_union=.03,moment_union=.02,boxes=result)


def verify_historical_raw():
    """Recover the precise W2 coordinate in every old group from five original archives."""
    with ZipFile(BytesIO(verified_file(HERE/"archive.zip",ARCHIVE_HASH))) as z:
        summary=json.loads(z.read("time42/inputs.json"))
    sides=(4,6)
    totals={l:[F(0)]*24 for l in sides}
    counts={l:[0]*24 for l in sides}
    for name,digest in summary["archives"].items():
        legacy=name.split("/")[0] in {"rest-pair","paired-prefix"}
        with np.load(BytesIO(verified_file(HERE.parent/name,digest)),allow_pickle=False) as z:
            fields=z["frames"]
        for side_index,side in enumerate(sides):
            if fields.ndim==3 and side==4:
                continue
            data=fields if fields.ndim==3 else fields[side_index]
            for i in range(24):
                part=data[2*i:2*i+2] if data.shape[0]==48 else data[i:i+1]
                # In the old offset-45 MM,MR,RR table lag two is column 51.
                # The new offset-zero MM,MR,MC table starts at lag one.
                values=part[:,:,51 if legacy else 3].ravel()
                totals[side][i]+=sum((F.from_float(float(x)) for x in values),F(0))
                counts[side][i]+=len(values)
    for side in sides:
        target=[F(row[8]) for row in summary["groups"][str(side)]]
        assert [v/n for v,n in zip(totals[side],counts[side])]==target


def controls():
    # A spatially uniform slow spin plus independent site spins; all local
    # variables can be bounded by 2/beta and the two Wilson moment bounds hold.
    uniform={}
    for l in (4,6,8,10,100):
        v=l**3
        r=F(v-1,v)
        contact=v*(1-r*r)+F(3,4)
        inverse=v*(1-r*r)/r+F(3,2)
        rest=v*r*r+F(1,4)
        assert F(19,486)<contact and inverse<F(379,2)
        uniform[str(l)] = dict(Q0=str(rest),Q_nonzero="1/4",contact=str(contact),inverse=str(inverse))
    r,e,n=F(1,2),F(1,100),8
    vacuum=(1-e)*r*r
    signs={}
    # A strictly positive reversible three-state transfer in a parity-adapted
    # basis, with the same real diagonal observable (1,-1,0) for both choices.
    for s in (F(1,2),F(3,4)):
        assert 0<s<1 and 1-e+s*e>r
        thermal=((1-e)*(r*r+r**(n-2))
                 +e*(s**(n-2)*r*r+r**(n-2)*s*s))/(1+r**n+s**n)
        signs[str(s)]=dict(vacuum=str(vacuum),thermal=str(thermal),difference=str(thermal-vacuum))
    assert F(signs["1/2"]["difference"])>0>F(signs["3/4"]["difference"])
    # Diameter inversion, including the Nyquist factor, using independent actual
    # plane arrays. Omitting the true zero mode shifts the numerator by -Q0.
    rng=np.random.default_rng(37250984)
    ferr=0.
    for l in (4,6,8,10):
        x=rng.normal(size=(5,l))
        y=rng.normal(size=(5,l))
        waves=np.conj(np.fft.rfft(x,axis=1))*np.fft.rfft(y,axis=1)/l
        direct=(x*np.roll(y,-l//2,axis=1)).sum(1)
        fourier=waves.real@diameter_weights(l)
        ferr=max(ferr,float(np.max(np.abs(direct-fourier))))
    assert ferr<1e-13
    return dict(uniform_spin=uniform,normalized_thermal_trace=signs,
                independent_real_space_DFT_max_error=ferr)


def conditional_vacuum_caps(primary):
    # A sufficient, still unmeasured, same-box short-period purity.  All
    # exponents below concern the full transfer spectrum of that spatial box.
    r=F(9,11)
    purity=(1+r*r)/(1+r)**2
    assert purity==F(101,200)
    caps={}
    for key,n,q in (("L8_N48",48,1623),("L10_N48",48,1488),("L8_N96",96,1524)):
        upper=F(q,10**6)
        assert F.from_float(primary[key+"/Q0"]["hi"])<upper
        cap=upper*(1+r**(n//6))
        assert cap<F(2,1000)
        caps[key]=dict(short_purity_hypothesis=str(purity),r=str(r),
                       rounded_thermal_upper=str(upper),conditional_vacuum_upper=float(cap))
    return caps


def compare(current,saved):
    if isinstance(current,dict):
        assert current.keys()==saved.keys()
        for key in current:
            compare(current[key],saved[key])
    elif isinstance(current,list):
        assert len(current)==len(saved)
        for x,y in zip(current,saved):
            compare(x,y)
    elif isinstance(current,float):
        np.testing.assert_allclose(current,saved,rtol=1e-11,atol=2e-14)
    else:
        assert current==saved


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record",action="store_true",help="write the computed report")
    parser.add_argument("--raw-history",action="store_true",help="also read the five sibling historical raw archives")
    args=parser.parse_args()
    if args.raw_history:
        verify_historical_raw()
        print("48 retrospective high-precision zero-mode groups match their five original archives exactly")
    result=dict(fresh=measurements(),real_space_max_errors=verify_real_space(),
                archived=historical(),controls=controls(),long_holdout=long_holdout())
    result["conditional_vacuum_caps"]=conditional_vacuum_caps(result["fresh"]["primary29"])
    report=HERE/"report.json"
    if args.record:
        report.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    else:
        compare(result,json.loads(report.read_text()))
    print("120 fresh full chains, 2,880 outer frames, 29 simultaneous rows; independent archival vacuum and exact controls verified")
    print("geometry            Q0 (joint interval)           Q1 (joint interval)       L Gamma_H (joint interval), all x 1e3")
    for l,n in json.loads((HERE/"design.json").read_text())["geometries"]:
        name=f"L{l}_N{n}"
        row=result["fresh"]["primary29"]
        def fmt(s):
            d=row[f"{name}/{s}"]
            return f"{1000*d['mean']:.4f} [{1000*d['lo']:.4f},{1000*d['hi']:.4f}]"
        print(f"{name:12s} {fmt('Q0'):27s} {fmt('Q1'):27s} {fmt('diameter')}")
    for name,val in result["fresh"]["primary29"].items():
        if "_minus_L" in name or "Q0_minus_Q1" in name:
            print(name,*(round(val[key]*1000,5) for key in ("mean","lo","hi")))
    for name,obj in result["archived"]["boxes"].items():
        print("N288 time-vacuum",name,{k:tuple(round(v[t]*1000,5) for t in ("mean","lo","hi"))
                                     for k,v in obj["rows"].items()})
    print("held-out 96 full chains, 4,608 outer frames; five simultaneous rows x 1e3")
    for key,row in result["long_holdout"]["primary5"].items():
        print(key,*(round(row[t]*1000,5) for t in ("mean","lo","hi")))
    print("whole long-circle half-shift interval inside +/-0.00030:",
          result["long_holdout"]["within_preassigned_half_drift"])


if __name__=="__main__":
    main()
