"""Two-time Wilson working intervals on single batches; no division by small measured norms."""
import argparse
from decimal import Decimal, localcontext
from hashlib import sha256
from fractions import Fraction as F
from math import sqrt, floor, log10, log
from pathlib import Path
import json
import numpy as np
from scipy.stats import t as student

HERE = Path(__file__).resolve().parent
from sample import NAMES, verify_replay
from directions import analyze,schur

def sqmat(v):
    a,b,c=v
    return np.array([[a,b],[b,c]],float)
def entries(a):
    return np.array([a[0,0],a[0,1],a[1,1]])
def signed(c,d,h):
    n=len(c)
    return float((c.sum()**2-c@c-d.sum()*h.sum()+d@h)/(n*(n-1)))
def means(y):
    return [float(y.mean()),float(y.std(ddof=1)/sqrt(len(y)))]
def angle(a,b):
    a,b=np.clip([a,b],0.,1.)
    return max(0.,sqrt(a*(1-b))-sqrt(b*(1-a)))**2

def ext(i,e):
    a,b=i
    return max(abs(a),abs(b)) if e=="abs" else (b if e=="hi" else a)

def raw_bound(bounds):
    c1,c2,c3,c4,d1,d2,d3,w1,w2,w3=bounds
    cross=min(i*j for i in c1 for j in c4)-max(i*j for i in c2 for j in c3)
    if cross<=0:return 0.
    va=ext(c4,"abs")**2*d1[1]+2*ext(c3,"abs")*ext(c4,"abs")*ext(d2,"abs")+ext(c3,"abs")**2*d3[1]
    vb=ext(c2,"abs")**2*d1[1]+2*ext(c1,"abs")*ext(c2,"abs")*ext(d2,"abs")+ext(c1,"abs")**2*d3[1]
    if min(va,vb)<0:raise ArithmeticError("incompatible upper variance")
    cost=w1[1]*va+w3[1]*vb+2*ext(w2,"abs")*sqrt(va*vb)
    return cross**2/cost

def corrected_fraction(r,l,times):
    # Use exp(-8 beta s (L^2+1))/3 times the complete captured fraction.
    if r<=0:return None
    with localcontext() as ctx:
        ctx.prec=52
        b=Decimal("2.299188")
        lo=(-8*b*times*(l*l+1)).exp()*Decimal.from_float(float(r))/3
        e=lo.adjusted()
        m=lo.scaleb(-e)
        # Round down two significant digits, including slack for ordinary matrix arithmetic.
        trunc=(m*100-Decimal("0.00000001")).to_integral_value(rounding="ROUND_FLOOR")/100
        return f"{trunc}e{e}"

def prior_rows(item):
    width=item["side"];period=item["period"];n=item["chains"]
    q=F(17,16);alpha=F(244 if width==4 else 232,4096)
    trial=np.array([[1,0],[-q,1]],dtype=object)
    source=np.array([[1,-alpha],[0,1]],dtype=object)
    def transform(v):
        c=trial@np.array(v[:4],object).reshape(2,2)@source
        vv=lambda a:np.array([[a[0],a[1]],[a[1],a[2]]],object)
        d=source.T@vv(v[4:7])@source;w=trial@vv(v[7:10])@trial.T
        return np.array([*c.flat,d[0,0],d[0,1],d[1,1],w[0,0],w[0,1],w[1,1]],object)
    transform=np.array([transform(v) for v in np.eye(16,dtype=int)],dtype=float).T
    mats=item["matrices"]
    v=np.r_[np.ravel(mats["C"]),entries(np.array(mats["D"])),entries(np.array(mats["W"])),
            entries(np.array(mats["H"])),entries(np.array(mats["global_shear_W"]))]
    mu=transform@v
    cov=transform@np.array(item["matrix_mean_covariance"])@transform.T
    se=np.sqrt(np.diag(cov))
    eps=np.abs(transform).sum(1)*1e-9
    ans={}
    for times in (2,1):
        # Sup norms of the two local trials <=2; of M <=2 sqrt(V).
        # W is not spatially averaged. C and D are on this same circle.
        tail=(F(43,100) if width==4 else F(27,100))**((period-4)//(8 if width==4 else 6))
        mag=2*sqrt(width**3)
        thermal=2*float(tail)*np.r_[np.full(4,2*mag),np.full(3,mag**2),np.full(3,4),np.zeros(6)]
        corrections=abs(transform)@thermal if times==1 else np.zeros(10)
        rad=4*se+eps+corrections
        bounds=np.stack((mu-rad,mu+rad),axis=1)
        weak_min=max(0.,bounds[3,0],-bounds[3,1])
        weak=weak_min**2/(bounds[6,1]*bounds[9,1]) if bounds[6,1]>0 else 0.
        whole=raw_bound(bounds)
        ans["circle" if times==2 else "vacuum"]={
            "intervals":bounds.tolist(),"complete_table_lower":whole,"weak_lower":weak,
            "three_layer_table_lower":corrected_fraction(whole,width,times),
            "three_layer_weak_lower":corrected_fraction(weak,width,times),
            "marginal_risk_sum":float(20*student.sf(4,n-1))+(0.015 if times==1 else 0.)}
    return {"batch":item["batch"],"side":width,"period":period,"n":n,
            "means":mu.tolist(),"se":se.tolist(),**ans}

def plane_row(data,side,batch):
    alpha=(244 if side==4 else 232)/4096
    x=data.mean(axis=1);n=len(x)
    d=x[:,6]-2*alpha*x[:,5]+alpha**2*x[:,4]
    c=x[:,[1,3]]-alpha*x[:,[0,2]]
    means_m=x.mean(0);se=x.std(axis=0,ddof=1)/sqrt(n)
    detail={}
    for j,name in enumerate(("M","Q")):
        v=c[:,j]; w=x[:,7+2*j]
        outcomes={}
        for start,label in ((10,"color"),(13,"tube2"),(16,"tube6"),(19,"mirror")):
            h=x[:,start+2*j]
            gate=signed(v,d,h)
            deleted=np.array([signed(np.delete(v,i),np.delete(d,i),np.delete(h,i)) for i in range(n)])
            gs=float(deleted.std(ddof=1)*(n-1)/sqrt(n))
            m,ds,ws,hs=map(means,(v,d,w,h))
            cl=max(0.,abs(m[0])-4*m[1]-1e-9)
            du=ds[0]+4*ds[1]+1e-9;wl=ws[0]-4*ws[1]-1e-9;wu=ws[0]+4*ws[1]+1e-9
            hu=max(0.,hs[0]+4*hs[1]+1e-9)
            lower=angle(cl**2/(du*wu),hu/wl) if cl>0 and du>0 and wl>0 else 0.
            outcomes[label]={"cost":hs,"distinct_chain_gate":gate,"jackknife_se":gs,
                             "gate_lower_four_se":gate-4*gs,"angle_lower":lower}
        detail[name]={"C":means(v),"W":means(w),"costs":outcomes}
    anchors={}
    for i,j in ((0,22),(1,23),(2,24),(3,25),(3,26),(4,27)):
        anchors[NAMES[i]+"-"+NAMES[j]]=means(x[:,i]-x[:,j])
    one_time=[]
    for j in (0,1):
        c0=x[:,j*2];d0=x[:,4];w0=x[:,7+j*2];hh=x[:,16+j*2]
        cl=max(0.,abs(means(c0)[0])-4*means(c0)[1]-1e-9)
        dl=means(d0)[0]+4*means(d0)[1]+1e-9
        wl,wu=means(w0)[0]-4*means(w0)[1]-1e-9,means(w0)[0]+4*means(w0)[1]+1e-9
        hu=max(0.,means(hh)[0]+4*means(hh)[1]+1e-9)
        one_time.append(angle(cl**2/(dl*wu),hu/wl) if wl>0 and dl>0 else 0.)
    # If zero is feasible for C under the complete two marginal intervals, no simultaneous
    # positive certificate based on this rectangular error set is possible from those rows alone.
    return {"batch":batch,"side":side,"chains":n,"frames":data.shape[1],"means":means_m.tolist(),
            "se":se.tolist(),"covariance_of_means":(np.cov(x,rowvar=False)/n).tolist(),
            "D":means(d),"weak":detail,"Q_residual_after_raw_M":schur(c,x[:,7:10]),
            "two_word_tests":{lab:analyze(c,d,x[:,j:j+3],x[:,7:10]) for j,lab in ((10,"color"),(13,"tube2"),(16,"tube6"),(19,"mirror"))},"first_time_tube6_angle_lower":one_time,"estimator_differences":anchors}

def result():
    previous=HERE.parent/"rectangle-prefix/report.json"
    pinned=json.loads((HERE/"inputs.json").read_text())["rectangle-prefix"]
    assert sha256(previous.read_bytes()).hexdigest()==pinned
    with np.load(HERE/"weak.npz",allow_pickle=False) as arc:
        assert list(arc["columns"])==NAMES
        assert max(verify_replay(arc["replay"]))<3e-13
        live=[plane_row(v,l,k) for k in ("replay","new") for l,v in zip((4,6),arc[k])]
    return {"coordinate_order":NAMES,"plane":live,
            "prior":[prior_rows(s) for s in json.loads(previous.read_text())]}

if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("--write",type=Path);opt=parser.parse_args()
    data=result()
    if opt.write:
        with opt.write.open("x") as f:json.dump(data,f,indent=2,allow_nan=False)
    else:
        from numpy.testing import assert_allclose
        ref=json.loads((HERE/"report.json").read_text())
        def compare(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for key,val in a.items():compare(val,b[key])
            elif isinstance(a,list):
                assert len(a)==len(b)
                for val,other in zip(a,b):compare(val,other)
            elif isinstance(a,(float,int)):assert_allclose(a,b,rtol=1e-10,atol=1e-19)
            else:assert a==b
        compare(data,ref)
    for p in data["prior"]:
        print(p["batch"],p["side"],*[p[u]["three_layer_weak_lower"] for u in ("circle","vacuum")])
    for p in data["plane"]:
        print(p["batch"],p["side"],*[p["weak"][k]["costs"]["tube6"]["angle_lower"] for k in ("M","Q")])
