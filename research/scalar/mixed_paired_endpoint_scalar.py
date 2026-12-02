"""One-feature lower bound on reflected variance, including a coarse-to-fine frozen coefficient."""
import json
import numpy as np

from mixed_paired_endpoint_measure import error_bars, independent_product
from mixed_paired_endpoint_measure_run import DESIGN, OUT, read, training


def features(a):
    return {"spatial plaquette": (a[:,:,0,5]+a[:,:,0,6])/2,
            "smeared spatial plaquette": (a[:,:,0,7]+a[:,:,0,8])/2}


def fit(a,m):
    F=a[...,4].mean(2)
    return {k:m**4*np.mean((F-F.mean())*(x-x.mean()))/x.std() for k,x in features(a).items()}


def read_short(tag):
    n=DESIGN[tag][3]
    a=np.stack([read(tag,1,i) for i in range(n)])
    mask=np.array([training(i) for i in range(n)])
    return a[mask],a[~mask]


def scaled_gain(F,x,c,m):
    xm=x.mean(1); ym=F.mean(1)
    cov=(x*F).mean()-independent_product(xm,ym)
    var=(x*x).mean()-independent_product(xm,xm)
    return 2*c*m**4*cov-c*c*var


def analyze():
    coarse,_=read_short("cold6")
    transfer=fit(coarse,6)
    all_results={}
    for tag in ("cold6","cold12","hot6"):
        tr,held=read_short(tag)
        m=DESIGN[tag][0]
        own=fit(tr,m)
        F=held[...,4].mean(2)
        for key,X in features(held).items():
            source=features(tr)[key]
            x=(X-source.mean())/source.std()
            def calc(ids):
                return {label:scaled_gain(F[ids],x[ids],coeff[key],m)
                        for label,coeff in [("own",own),("cold6_frozen",transfer)]}
            ids=np.arange(len(x))
            r=error_bars(calc(ids),[[calc(ids[ids!=i]) for i in ids]])
            r["own_training_coefficient"]=own[key]
            r["cold6_training_coefficient"]=transfer[key]
            all_results.setdefault(tag,{})[key]=r
            print(tag,key,"cross-scale",r["cold6_frozen"],flush=True)
    (OUT/"single_scalar_results.json").write_text(json.dumps(all_results,indent=2,allow_nan=False)+"\n")


def signed_mode():
    coarse,_=read_short("cold6")
    coefficient=fit(coarse,6)["smeared spatial plaquette"]
    confirm=json.loads((OUT/"fine_scalar_confirmation.json").read_text())["main"]
    fine_slope=confirm["smeared spatial plaquette gamma"]["value"]/confirm["smeared spatial plaquette variance"]["value"]
    results={}
    for tag,(m,_,_,n,*_) in DESIGN.items():
        tr,s=read_short(tag)
        l=np.stack([read(tag,2,i) for i in range(n) if not training(i)])
        xt=features(tr)["smeared spatial plaquette"]
        def summaries(a):
            X=((a[...,7]+a[...,8])/2-xt.mean())/xt.std()
            return np.stack([X.mean((1,2)),a[...,4].mean((1,2))],axis=1)
        short,long=summaries(s),summaries(l)
        def calc(sh,lg):
            dx,dF=sh.mean(0)-lg.mean(0)
            part=96*coefficient*dx
            out=dict(short_minus_long_X=dx,coarse_fixed_part=part,
                     residual_after_fixed=96*m**4*dF-part)
            if tag=="cold12":
                # Conditional on the independent fine confirmation sample.
                out["confirmation_slope_part"]=96*fine_slope*dx
            return out
        si,li=np.arange(len(s)),np.arange(len(l))
        d1=[calc(short[si!=i],long) for i in si]
        d2=[calc(short,long[li!=i]) for i in li]
        out=error_bars(calc(short,long),[d1,d2])
        results[tag]=out
        print(tag,"signed coarse-coefficient contribution",out["coarse_fixed_part"])
    (OUT/"signed_single_scalar.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


def fine_signed_recheck():
    from mixed_paired_endpoint_scalar_confirm import CHAINS, read as confirmation
    c=fit(read_short("cold6")[0],6)["smeared spatial plaquette"]
    train,_=read_short("cold12")
    scale=features(train)["smeared spatial plaquette"].std()
    si=np.arange(CHAINS);li=np.array([i for i in range(DESIGN["cold12"][3]) if training(i)])
    # These entire long-circle chains are disjoint from the first signed evaluation.
    s=np.stack([confirmation(i)[:,2]+.99 for i in si])
    l=np.stack([read("cold12",2,i)[...,7].mean(1) for i in li])
    def summarize(S,L):
        S=S.mean(1);L=L.mean(1)
        def calc(a,b):
            dx=(a.mean()-b.mean())/scale
            return dict(difference=dx,signed=96*c*dx,short=a.mean(),long=b.mean())
        d1=[calc(np.delete(S,i),L) for i in range(len(S))]
        d2=[calc(S,np.delete(L,i)) for i in range(len(L))]
        return error_bars(calc(S,L),[d1,d2])
    result=dict(main=summarize(s,l),short_chains=si.tolist(),long_chains=li.tolist())
    for name,sm,lm in [("hot",si%2==1,li%2==1),("cold",si%2==0,li%2==0),
                       ("shorter_burn",si%4<2,li%4<2),("longer_burn",si%4>=2,li%4>=2)]:
        result[name]=summarize(s[sm],l[lm])
    for name,early in [("early",True),("late",False)]:
        s0=s[:,:s.shape[1]//2] if early else s[:,s.shape[1]//2:]
        l0=l[:,:l.shape[1]//2] if early else l[:,l.shape[1]//2:]
        result[name]=summarize(s0,l0)
    (OUT/"fine_signed_recheck.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("separate short and long chains",result["main"]["signed"])


if __name__=="__main__":
    import sys
    if sys.argv[1:]==["--signed"]:
        signed_mode()
        fine_signed_recheck()
    else:
        analyze()
