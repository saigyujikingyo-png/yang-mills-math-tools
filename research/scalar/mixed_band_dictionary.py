"""Splitting Wilson path ensembles to train and validate five center-force directions."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import itertools
import json
from pathlib import Path
import random
import subprocess
from time import monotonic

import numpy as np
from scipy.stats import t as student
from scalar.mixed_slice_measure import Estimator

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_band_dictionary_data"
EXE="/tmp/ym-band-dictionary-20261129"
BATCH={"a":(946318702642,2048),"b":(983145612574,4096)}
COUNT,STRIDE,BLOCK,CHAINS=49152,12,16,8
NAMES=("plaquette","rectangle","square","low_square","adjoint")
K=len(NAMES);TR=K*(K+1)//2
QQ,M,D,FQ,EARLY=20,35,50,65,90
TOTAL=EARLY+2
UNIT=np.eye(TOTAL)
ETA=19.160772132225226
JOBS=[(b,c,i) for i in range(CHAINS)for b in BATCH for c in range(3)]
IJ=np.triu_indices(K)


def settings(b,c,i):
    first,warm=BATCH[b]
    return c,warm,COUNT,STRIDE,BLOCK,first+20000018*c+104729*i


def filename(folder,b,c,i):return folder/b/f"seam{c}-chain{i}.csv.gz"


def run(folder,binary,workers):
    if not 1<=workers<=6:raise ValueError("one to six workers")
    folder.mkdir(parents=True,exist_ok=False)
    for b in BATCH:(folder/b).mkdir()
    (folder/"design.json").write_text(json.dumps(dict(
        shapes=NAMES,eta=ETA,training="A .85(D+.03 diagD)^−1 a, geometric weights 1/4,1/2,1/4",
        primary="independent B residual fixed direction",parameters={str(j):settings(*j)for j in JOBS},
        offsets=dict(mean_q=0,mean_F=5,A=10,Q=15,qq=QQ,grad_gram=M,force_gram=D,force_q=FQ,
                     early_mark_H=EARLY,early_H2=EARLY+1)),indent=2)+"\n")
    subprocess.run([binary,"--check"],check=True)
    def one(j):
        p=subprocess.run([binary,*map(str,settings(*j))],capture_output=True,check=True)
        if len(p.stdout.splitlines())!=COUNT//(STRIDE*BLOCK)+1:raise ValueError("incomplete chain")
        filename(folder,*j).write_bytes(gzip.compress(p.stdout,compresslevel=4,mtime=0))
        return j
    start=monotonic()
    with ThreadPoolExecutor(max_workers=workers)as pool:
        for t in as_completed([pool.submit(one,j)for j in JOBS]):print(t.result(),f"{monotonic()-start:.1f}s",flush=True)
    (folder/"runtime.txt").write_text(f"{monotonic()-start:.2f} seconds\n")


def read(folder,b,c,i):
    with gzip.open(filename(folder,b,c,i),"rt")as f:
        kv=f.readline().split()[1:];meta=dict(zip(kv[::2],kv[1::2]))
        a=np.loadtxt(f,ndmin=2)
    expected=dict(zip(("seam","warm","count","stride","block","seed"),settings(b,c,i)))
    assert all(float(meta[k])==v for k,v in {**expected,"L":6,"N":6,"beta":2.510363,"hot":i%2}.items())
    assert a.shape==(COUNT//(STRIDE*BLOCK),TOTAL+1)and np.isfinite(a).all()
    np.testing.assert_array_equal(a[:,0],STRIDE*BLOCK*np.arange(1,len(a)+1))
    m=a[:,1:]
    if c!=1:assert np.max(np.abs(m[:,2*K:3*K]))<1e-13
    for offset in (QQ,M,D):
        mat=np.zeros((len(m),K,K));mat[:,IJ[0],IJ[1]]=m[:,offset:offset+TR]
        mat[:,IJ[1],IJ[0]]=m[:,offset:offset+TR]
        assert np.linalg.eigvalsh(mat).min()>-1e-12
    return dict(batch=b,meta=meta,m=m[:,None,:])


def sym_basis(offset):
    basis=np.zeros((K,K,TOTAL))
    for z,(i,j) in enumerate(zip(*IJ)):basis[i,j]=basis[j,i]=UNIT[offset+z]
    return basis


QB,MB,DB=sym_basis(QQ),sym_basis(M),sym_basis(D)
AV=UNIT[2*K:3*K];RV=AV-ETA*UNIT[3*K:4*K]
BV=ETA*UNIT[EARLY]-.5*ETA*ETA*UNIT[EARLY+1]
WTRAIN=np.array([.25,.5,.25])


def data_arrays(center,ac):
    return ac@center,QB@center,MB@center,DB@center


def train(est,ac):
    center=WTRAIN@est.mean[:,0]
    a,g,m,d=data_arrays(center,ac)
    c=.85*np.linalg.solve(d+.03*np.diag(np.diag(d)),a)
    ev,v=np.linalg.eigh(m)
    if ev[0]<=0:raise ArithmeticError("nonpositive training gradient Gram")
    whiten=(v*ev**-.5)@v.T
    _,rot=np.linalg.eigh(whiten@g@whiten.T)
    s=rot.T@whiten
    return c,s,np.linalg.solve(s@m@s.T,s@a)


def value(est,v):return est.linear(0,v)


def linear_variational(c,ac):
    return 2*c@ac-np.einsum("i,ijn,j->n",c,DB,c)


def regular_report(training,testing,ac):
    c,s,y=train(training,ac);cv=linear_variational(c,ac)
    val=value(testing,cv);early=value(testing,BV)
    base=np.zeros(K);tc=WTRAIN@training.mean[:,0]
    base[2]=.85*(ac[2]@tc)/(1.03*(DB[2,2]@tc))
    actual,gg,mm,dd=data_arrays(testing.center[0],ac)
    raw=float(actual@np.linalg.solve(dd,actual))
    solved=np.linalg.solve(mm,actual);ideal=float(solved@gg@solved)
    # Delta diagnostics accompany independent working bounds from the raw moments.
    co=np.linalg.solve(dd,actual)
    derv=linear_variational(co,ac)
    z=np.linalg.solve(mm,gg@solved)
    ideal_derv=2*z@ac+np.einsum("i,ijn,j->n",solved,QB,solved)-2*np.einsum("i,ijn,j->n",z,MB,solved)
    single=linear_variational(base,ac)
    # A two-moment interval covers the complete scalar line along this fixed training direction.
    corr=value(testing,c@ac);den=value(testing,np.einsum("i,ijn,j->n",c,DB,c))
    z95=student.ppf(.975,testing.df)
    corrlo=max(0.,corr["value"]-z95*corr["se"]);denhi=den["value"]+z95*den["se"]
    scalar=dict(correlation=corr,cost=den,lambda_from_lower=corrlo/denhi,
                simultaneous_95_lower=corrlo**2/denhi)
    return dict(c=c.tolist(),fixed=val,fixed_95one=val["value"]-student.ppf(.95,testing.df)*val["se"],
                early=early,fixed_plus_early=value(testing,cv+BV),fixed_bare=value(testing,single),
                improvement_over_bare=value(testing,cv-single),raw_oracle_point=raw,
                raw_oracle_delta_se=value(testing,derv)["se"],ideal_cap_point=ideal,
                ideal_cap_delta_se=value(testing,ideal_derv)["se"],upper_scalar_point=[
                float(actual[i]**2*gg[i,i]/mm[i,i]**2) for i in range(K)],whitener=s.tolist(),
                same_direction_rescaling=scalar)


def weight_corners(rat,alpha,count):
    intervals=[]
    for r in rat["paths"]:
        log_q=student.ppf(1-alpha/(2*count),len(r["per_chain"])-1)
        intervals.append((r["log_ratio"]-log_q*r["se_working"],r["log_ratio"]+log_q*r["se_working"]))
    w=[]
    for a,b in itertools.product(*intervals):
        tmp=np.array([1.,2*np.exp(a),np.exp(a+b)]);w.append(tmp/tmp.sum())
    return np.stack(w)


def class_box(est,rat,alpha,count,weighted=False):
    """Simultaneous t intervals, with the original unlinearized partition-ratio rectangle."""
    q=float(student.ppf(1-alpha/(2*count),est.mc_df))
    weights=weight_corners(rat,alpha,count)
    def bound(coeff):
        obs=value(est,coeff)
        mu=np.array(obs["by_class"]);err=q*np.array(obs["by_class_mc_se"])
        if weighted:
            centers=weights@mu;width=np.sqrt((weights*weights)@(err*err))
            return float(min(centers-width)),float(max(centers+width))
        return float(np.min(weights@(mu-err))),float(np.max(weights@(mu+err)))
    return bound,q


def matrix_envelope(training,test,rat,ac,alpha=.025,weighted=False):
    # All changes of basis, and the reference solution in the residual, use only training data.
    if training is None:s,y0=np.eye(K),np.zeros(K)
    else:_,s,y0=train(training,ac)
    mb=np.einsum("ia,abn,jb->ijn",s,MB,s,optimize=True)
    gb=np.einsum("ia,abn,jb->ijn",s,QB,s,optimize=True)
    rb=s@ac-np.einsum("ijn,j->in",mb,y0)
    num_events=2+(4 if weighted else 3)*(2*TR+K)
    box,q=class_box(test,rat,alpha,num_events,weighted)
    center=test.center[0];m=mb@center;g=gb@center;r=rb@center
    def matrix_radius(b,avg):
        err=np.zeros((K,K))
        for i,j in zip(*IJ):
            lo,hi=box(b[i,j]);err[i,j]=err[j,i]=max(avg[i,j]-lo,hi-avg[i,j])
        return err
    em=matrix_radius(mb,m);eg=matrix_radius(gb,g)
    er=np.array([max(r[i]-lo,hi-r[i])for i,(lo,hi) in enumerate(map(box,rb))])
    small=float(np.linalg.eigvalsh(m)[0]-np.linalg.norm(em,2))
    large=float(np.linalg.eigvalsh(g)[-1]+np.linalg.norm(eg,2))
    out=dict(alpha=alpha,events=num_events,t=q,m_sample_eigen=np.linalg.eigvalsh(m).tolist(),
             g_sample_eigen=np.linalg.eigvalsh(g).tolist(),m_radii=em.tolist(),g_radii=eg.tolist(),
             residual_radii=er.tolist(),m_min_lower=small,g_max_upper=large)
    if small<=0:
        out["upper"]=None;return out
    dy=np.linalg.solve(m,r);yc=y0+dy
    rad=er+em@np.abs(dy)
    ball=float(np.linalg.norm(rad)/small)
    fixed_hi=yc@g@yc+abs(yc)@eg@abs(yc)
    bound=(np.sqrt(max(0,fixed_hi))+np.sqrt(large)*ball)**2
    out.update(ball_upper=float(bound),solution_center=yc.tolist(),solution_radius=ball)
    abs_inv=np.abs(np.linalg.inv(m));h=abs_inv@em
    rho=float(max(abs(np.linalg.eigvals(h))));out["inverse_box_spectral_radius"]=rho
    if rho<1:
        wid=np.linalg.solve(np.eye(K)-h,abs_inv@rad)
        assert wid.min()>=0
        corners=[yc+np.array(sign)*wid for sign in itertools.product((-1,1),repeat=K)]
        val=max(z@g@z+np.abs(z)@eg@np.abs(z)for z in corners)
        out.update(component_upper=float(val),solution_width=wid.tolist())
        bound=min(bound,val)
    out["upper"]=float(bound)
    return out


def complete_test(training,test,rat,ac):
    rep=regular_report(training,test,ac)
    c,_,_=train(training,ac)
    box,_=class_box(test,rat,.025,2+3)
    rep["fixed_97p5_class_lower"]=box(linear_variational(c,ac))[0]
    rep["upper_envelope"]=matrix_envelope(training,test,rat,ac)
    return rep


def older_square_lower(rat,validation):
    # Earlier independent Wilson sample, same A_res(k=2) and central-side-zero D.
    old=json.loads((ROOT/"mixed_band_smooth_data/summary.json").read_text())["full"]["raw"]
    a,d=old["2"]["rem"],old["1"]["D"]
    count=8;alpha=.025;t=student.ppf(1-alpha/(2*count),15)
    ws=weight_corners(rat,alpha,count)
    lo=float(np.min(ws@(np.asarray(a["by_class"])-t*np.asarray(a["by_class_mc_se"]))))
    hi=float(np.max(ws@(np.asarray(d["by_class"])+t*np.asarray(d["by_class_mc_se"]))))
    c=np.zeros(K);c[2]=max(0.,lo)/hi
    obs=value(validation,linear_variational(c,RV))
    return dict(events=count,alpha=alpha,t=float(t),a_lower=lo,d_upper=hi,coefficient=float(c[2]),
                attainable_lower=max(0.,lo)**2/hi,validation_fixed=obs,
                validation_working_95one=obs["value"]-student.ppf(.95,validation.df)*obs["se"])


def matrix_report(e):
    ret={}
    for name,b in (("q_gram",QB),("gradient_gram",MB),("force_gram",DB)):
        x=b@e.center[0];sd=np.asarray([[value(e,b[i,j])["se"]for j in range(K)]for i in range(K)])
        sc=np.sqrt(np.diag(x));cor=x/(sc[:,None]*sc[None,:])
        ret[name]=dict(value=x.tolist(),se=sd.tolist(),correlation=cor.tolist(),
                       correlation_eigen=np.linalg.eigvalsh(cor).tolist())
    ret["raw_short_arm"]=[value(e,v)for v in AV];ret["residual_short_arm"]=[value(e,v)for v in RV]
    closing=[[value(e,UNIT[FQ+i*K+j]-MB[i,j])for j in range(K)]for i in range(K)]
    ret["ibp_closure"]=closing
    ret["mean_q"]=[value(e,v) for v in UNIT[:K]]
    return ret


def rank_certificate():
    """Exact mod-1009 rank of the rational five-field center gradient at one configuration."""
    p=1009
    inv=lambda a:pow(int(a)%p,-1,p)
    randomizer=random.Random(4567729457221)
    def mul(a,b):
        w,x,y,z=a;f,g,h,i=b
        return ((w*f-x*g-y*h-z*i)%p,(w*g+x*f+y*i-z*h)%p,
                (w*h-x*i+y*f+z*g)%p,(w*i+x*h-y*g+z*f)%p)
    conj=lambda a:(a[0],-a[1],-a[2],-a[3])
    Id=(1,0,0,0);axes=[(0,1,0,0),(0,0,1,0),(0,0,0,1)]
    ref=[1 if randomizer.getrandbits(1) else -1 for _ in range(648)]
    links=[]
    for _ in range(648):
        u=[1,2,2,4];randomizer.shuffle(u)
        links.append(tuple((a*(1 if randomizer.getrandbits(1) else -1)*inv(5))%p for a in u))
    def sh(r,mu,k):
        st=6**mu;x=r//st%6;return r+((x+k)%6-x)*st
    def ring(r,mu,nu,a,b):
        result=[]
        for dr,n,sign in ((mu,a,1),(nu,b,1),(mu,a,-1),(nu,b,-1)):
            for _ in range(n):
                x=sh(r,dr,sign);result.append((3*(r if sign==1 else x)+dr,sign));r=x
        return result
    def reftrace(loop):
        a=1
        for e,sign in loop:a*=ref[e]
        return a
    rows=list(range(18))
    grads=np.zeros((len(rows),K),dtype=np.int64)
    coords=np.arange(216);x=coords%6;y=coords//6%6
    twocos=np.array([2,1,-1,-2,-1,1])
    low=twocos[(x[:,None]-x[None,:])%6]*twocos[(y[:,None]-y[None,:])%6]*inv(216)%p
    for mu,nu in ((0,1),(0,2),(1,2)):
        refs=[reftrace(ring(r,mu,nu,2,2))for r in range(216)]
        weight=np.array([refs[r]-refs[sh(r,0,2)]-refs[sh(r,1,2)]+refs[sh(sh(r,0,2),1,2)]for r in range(216)])
        loww=low@weight%p
        for r in range(216):
            m,n=sh(r,mu,-1),sh(r,nu,-1);w=weight[r]
            ww=[(w+weight[m]+weight[n]+weight[sh(m,nu,-1)])*inv(4),
                (w+weight[n])*inv(4),(w+weight[m])*inv(4),w]
            for j,(a,b)in enumerate(((1,1),(2,1),(1,2),(2,2))):
                loop=ring(r,mu,nu,a,b)
                if not any(e<len(rows) for e,sg in loop):continue
                us=[links[e] if s>0 else conj(links[e])for e,s in loop]
                pref=[Id]
                for q in us:pref.append(mul(pref[-1],q))
                suffix=Id
                for loc in range(len(loop)-1,-1,-1):
                    e,sg=loop[loc]
                    if e<len(rows):
                        du=mul(axes[e%3],links[e]);du=du if sg>0 else conj(du)
                        deriv=mul(mul(pref[loc],du),suffix)[0]
                        k=(0,1,1,2)[j];grads[e,k]=(grads[e,k]+ww[j]*deriv)%p
                        if j==3:
                            grads[e,3]=(grads[e,3]+loww[r]*deriv)%p
                            grads[e,4]=(grads[e,4]+(w*8*pref[-1][0]*inv(3)%p)*deriv)%p
                    suffix=mul(us[loc],suffix)
    a=grads.copy();ids=rows.copy();pivots=[]
    for i in range(K):
        hits=np.flatnonzero(a[i:,i]%p)
        if not len(hits):raise ArithmeticError("rational rank witness failed")
        j=i+int(hits[0]);a[[i,j]]=a[[j,i]];ids[i],ids[j]=ids[j],ids[i]
        pivots.append(int(a[i,i]))
        for k in range(i+1,len(a)):a[k]=(a[k]-(a[k,i]*inv(a[i,i])%p)*a[i])%p
    det=1
    for v in pivots:det=(det*v)%p
    return dict(prime=p,field_seed=4567729457221,rows=ids[:K],gradient_matrix=grads[ids[:K]].tolist(),
                determinant_mod_prime=det,field_scale=648)


def analyze(folder):
    rat=json.loads((ROOT/"mixed_wilson_measure_data/refine-t6.json").read_text())
    assert abs(json.loads((ROOT/"mixed_slice_smearing_data/frozen6.json").read_text())["coefficients"]["ape"]["eta"]-ETA)<1e-13
    classes=[[read(folder,b,c,i)for b in BATCH for i in range(CHAINS)]for c in range(3)]
    seeds={int(a["meta"]["seed"])for cl in classes for a in cl}
    old={int(x["seed"]) for p in rat["paths"] for x in p["per_chain"]}
    for filename in ("mixed_band_current_data","mixed_band_smooth_data","mixed_band_checkerboard_data"):
        old.update(json.loads((ROOT/filename/"summary.json").read_text())["seeds"])
    assert len(seeds)==len(JOBS) and not(seeds&old)
    make=lambda pred:Estimator(6,[[x for x in cl if pred(x)]for cl in classes],rat)
    tr,te=(make(lambda x:x["batch"]==b)for b in BATCH)
    full=make(lambda x:True)
    hold=complete_test(tr,te,rat,RV)
    plain=complete_test(tr,te,rat,AV)
    return dict(primary=hold,plain=plain,reverse={name:regular_report(te,tr,v)for name,v in (("residual",RV),("plain",AV))},
                full=matrix_report(full),validation=matrix_report(te),all_early=value(full,BV),
                original_coordinate_envelopes={name:matrix_envelope(None,full,rat,v) for name,v in (("residual",RV),("plain",AV))},
                weighted_vertex_upper=matrix_envelope(tr,te,rat,RV,weighted=True),
                earlier_square=older_square_lower(rat,te),
                training_weights=WTRAIN.tolist(),weights=te.w.tolist(),df=te.df,chains=len(seeds),
                configs=len(seeds)*COUNT//STRIDE,blocks=len(seeds)*COUNT//(BLOCK*STRIDE),
                seeds=sorted(seeds),rank_certificate=rank_certificate())


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command",choices=("run","analyze","certify"));parser.add_argument("--data",type=Path,default=DATA)
    parser.add_argument("--binary",default=EXE);parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--save",action="store_true");args=parser.parse_args()
    if args.command=="run":run(args.data,args.binary,args.workers)
    elif args.command=="certify":print(json.dumps(rank_certificate(),indent=2))
    else:
        res=analyze(args.data)
        if args.save:(args.data/"summary.json").write_text(json.dumps(res,indent=2)+"\n")
        for tag in ("primary","plain"):
            obs=res[tag]
            print(tag,"fixed",obs["fixed"]["value"],obs["fixed"]["se"],
                  "ideal point",obs["ideal_cap_point"],"working upper",obs["upper_envelope"]["upper"])
        print("independent earlier square lower",res["earlier_square"]["attainable_lower"])
