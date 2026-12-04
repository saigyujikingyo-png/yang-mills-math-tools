"""Inference on the independently drawn hit batch; re-read costs remain on their original event."""
import argparse
import json
import numpy as np
from confirm_audit import compare
from audit import means,angle,corrected_fraction
from sample import HERE
from hit_sample import NAMES

def result():
    cases={}
    with np.load(HERE/"hit.npz",allow_pickle=False) as hf,np.load(HERE/"slab.npz",allow_pickle=False) as sf:
        assert list(hf["columns"])==NAMES
        for stage in ("revisit","fresh"):
            for li,l in enumerate((4,6)):
                a=(244 if l==4 else 232)/4096
                arr=hf[stage][li].mean(1);n=len(arr)
                d=arr[:,11]-2*a*arr[:,10]+a*a*arr[:,9]
                c=arr[:,1]-a*arr[:,0];ch=arr[:,3]-a*arr[:,2]
                cs=arr[:,6]-a*arr[:,5];hc=arr[:,8]-a*arr[:,7]
                extra={}
                if stage=="fresh":
                    w,hh,hw,hg=arr[:,12:16].T
                else:
                    ref=sf["test"][li].mean(1)
                    w,hh,hw,hg=ref[:,5],ref[:,11],ref[:,10],ref[:,8]
                    extra["difference_from_first_estimator"]=means(c-(ref[:,1]-a*ref[:,0]))
                def lower(u,v,p,q):
                    cm,dm,wm,hm=map(means,(u,v,p,q))
                    cl=max(0.,abs(cm[0])-4*cm[1]-1e-9)
                    du=dm[0]+4*dm[1]+1e-9;wl=wm[0]-4*wm[1]-1e-9;wu=wm[0]+4*wm[1]+1e-9
                    raw=cl*cl/(du*wu) if du>0 and wl>0 else 0.
                    return {"raw":raw,"complete_three_layer":corrected_fraction(raw,l,2),
                            "mirror":angle(raw,max(0.,hm[0]+4*hm[1]+1e-9)/wl) if wl>0 else 0.}
                vec=np.column_stack((arr[:,0],c,arr[:,2],ch,arr[:,9],arr[:,10]-a*arr[:,9],d,w,hh,hw,hg))
                cases[stage+str(l)]={"side":l,"chains":n,"C":means(c),"C_old_word":means(ch),"D":means(d),
                    "g_W":means(w),"g_H":means(hh),"old_W":means(hw),"g_old_W":means(hg),
                    "first":lower(arr[:,0],arr[:,9],w,hh),"weak":lower(c,d,w,hh),
                    "single_arm_weak":means(cs),"two_minus_single":means(c-cs),
                    "old_two_minus_single":means(ch-hc),
                    "columns":["G1","Gweak","h1","hweak","D11","D1weak","Dweak","W00","H00","Whh","W0h"],
                    "means":vec.mean(0).tolist(),"joint_covariance":(np.cov(vec,rowvar=False)/n).tolist(),**extra}
    return cases

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--write");a=p.parse_args();r=result()
    if a.write:
        with open(a.write,"x") as f: json.dump(r,f,indent=2,allow_nan=False)
    else:compare(r,json.loads((HERE/"hit-report.json").read_text()))
    for k,v in r.items():print(k,v["C"],v["C_old_word"],v["D"],v["first"],v["weak"])
