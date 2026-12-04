"""Same-frame, same-wave physical rectangle tests and all matrix entries."""
import argparse
import json
import numpy as np
from scipy.stats import t as student
from audit import means,angle,signed,corrected_fraction,raw_bound
from confirm_audit import compare
from sample import HERE
from slab_sample import NAMES

def data(stages,src,l):
    x=stages.mean(1)
    z=src.mean(1)
    a=(244 if l==4 else 232)/4096
    def mats(field):
        p=(5,6,7) if field=="W" else (11,12,13)
        t=(14,15,16,17) if field=="W" else (18,19,16,20)
        out=np.zeros((len(x),4,4))
        for (i,j),v in zip(((0,0),(0,1),(1,1),(0,2),(1,2),(2,2),(0,3),(1,3),(2,3),(3,3)),
                            (*p,8,9,10,*t),strict=True):
            out[:,i,j]=out[:,j,i]=x[:,v]
        return out
    c=np.zeros((len(x),4,2));c[:,0,:]=x[:,:2];c[:,1,:]=x[:,:2];c[:,2,:]=x[:,2:4]
    c[:,:,1]-=a*c[:,:,0]
    d=np.stack((z[:,4],z[:,5]-a*z[:,4],z[:,6]-2*a*z[:,5]+a*a*z[:,4]),axis=1)
    assert np.isfinite(d).all()
    return c,d,mats("W"),mats("H")

def fit(case,kind):
    c,d,w,h=case
    best=None
    for i in range(9):
        for j in range(-8,9):
            v=i/8;u=j/8
            a=np.array([1-v,v,-u if kind=="old" else 0.,u if kind=="shift" else 0.])
            cv=c[:,:,1]@a;hv=np.einsum("i,cij,j->c",a,h,a)
            score=signed(cv,d[:,2],hv)
            if best is None or score>best[0]:best=(score,a.tolist())
    return best[1]

def assess(case,a,l,col):
    c,d,w,h=case
    cv=c[:,:,col]@a;dv=d[:,col*2]
    wv=np.einsum("i,cij,j->c",a,w,a);hv=np.einsum("i,cij,j->c",a,h,a)
    cm,dm,wm,hm=map(means,(cv,dv,wv,hv))
    pad=1e-9*(sum(abs(a))+1)**2
    cl=max(0.,abs(cm[0])-4*cm[1]-pad)
    du=dm[0]+4*dm[1]+pad;wl=wm[0]-4*wm[1]-pad;wu=wm[0]+4*wm[1]+pad
    hu=max(0.,hm[0]+4*hm[1]+pad)
    raw=cl*cl/(du*wu) if du>0 and wu>0 else 0.
    g=signed(cv,dv,hv)
    n=len(cv);jr=np.array([signed(np.delete(cv,j),np.delete(dv,j),np.delete(hv,j)) for j in range(n)])
    se=np.sqrt(n-1)*jr.std(ddof=0)
    return {"coefficients":list(a),"C":cm,"D":dm,"W":wm,"H":hm,"raw_lower":raw,
            "area_corrected":corrected_fraction(raw,l,2),
            "direct_mirror_lower":angle(raw,hu/wl) if wl>0 else 0.,
            "distinct_chain_gate":g,"gate_jackknife_se":se,
            "risk_upper_working":float(8*student.sf(4,n-1))}

def result():
    output={}
    with np.load(HERE/"slab.npz",allow_pickle=False) as arcs:
        assert list(arcs["columns"])==NAMES
        for li,l in enumerate((4,6)):
            sets={}
            for s,f,k in (("train","weak.npz","new"),("test","confirm.npz","data")):
                with np.load(HERE/f,allow_pickle=False) as tar:
                    raw=arcs[s][li];data0=tar[k][li]
                    assert abs(raw[...,4]-data0[...,list(tar["columns"]).index("rawD11")]).max()<1e-13
                    sets[s]=data(raw,data0,l)
            chosen={kind:fit(sets["train"],kind) for kind in ("old","shift")}
            test=sets["test"];c,d,w,h=test
            # Use distinct response rows g0,h into the two source columns; keep all Gram costs.
            prim=np.column_stack((c[:,0,0],c[:,0,1],c[:,2,0],c[:,2,1],d,
                                  w[:,0,0],w[:,0,2],w[:,2,2]))
            # Flip only h if needed, using training, to enclose the oriented determinant.
            tc=sets["train"][0].mean(0)
            sign=1 if np.linalg.det(tc[[0,2]])>=0 else -1
            prim[:,[2,3,8]]*=sign
            mu=prim.mean(0);rad=4*prim.std(0,ddof=1)/np.sqrt(len(prim))+5e-9
            bnd=np.column_stack((mu-rad,mu+rad))
            frac=raw_bound(bnd)
            stats={name:assess(test,np.array(a),l,1) for name,a in chosen.items()}
            for i,name in ((0,"unchanged_first"),(1,"unchanged_weak")):
                stats[name]=assess(test,np.array([1.,0.,0.,0.]),l,i)
            prim0=arcs["test"][li].mean(1)
            flatten=lambda p:p.mean(0).tolist()
            output[str(l)]={"training_coefficients":chosen,"holdout":stats,
                "all_weak_and_first_C":flatten(c),"D":flatten(d),"W":flatten(w),"H":flatten(h),
                "raw_14_or_21_columns":NAMES,"original_means":flatten(prim0),
                "covariance_of_original_means":(np.cov(prim0,rowvar=False)/len(prim0)).tolist(),
                "two_word_oriented_intervals":bnd.tolist(),"two_time_area_fraction":corrected_fraction(frac,l,2),
                "two_word_all_time_raw_fraction":frac}
    return output

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--write",type=str);a=p.parse_args();r=result()
    if a.write:
        with open(a.write,"x") as out:json.dump(r,out,indent=2,allow_nan=False)
    else:compare(r,json.loads((HERE/"slab-report.json").read_text()))
    for l,a in r.items():
        print("box",l,"all-time raw",a["two_word_all_time_raw_fraction"])
        for k,v in a["holdout"].items():
            print(k,v["coefficients"],v["C"],v["D"],v["W"],v["H"],v["direct_mirror_lower"],v["area_corrected"])
