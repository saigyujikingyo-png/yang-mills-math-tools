"""Fit on independent chains, then bound the two directed slice divergences on held-out chains."""
import argparse
import gzip
import json

import numpy as np
from scipy.fft import fftn
from scipy.optimize import minimize
from scipy.stats import t

try:
    from .mixed_paired_spatial_information_probe_run import DIR,ENTRIES,name
except ImportError:
    from mixed_paired_spatial_information_probe_run import DIR,ENTRIES,name


TRAIN=np.array([0,3,6,9,12,15,18,21])
TEST=np.array([i for i in range(24) if i not in TRAIN])
FREQ=(np.fft.fftfreq(6)*6).round().astype(int)
VECTORS=np.stack(np.meshgrid(FREQ,FREQ,FREQ,indexing="ij"),axis=-1).reshape(-1,3)
KEEP=np.sum(VECTORS*VECTORS,axis=1)<=6
WAVE=VECTORS[KEEP]
SHELLS=[]
for shape in sorted({tuple(map(int,k)) for k in np.sort(abs(WAVE),axis=1)},key=lambda k:(sum(x*x for x in k),k)):
    SHELLS.append((shape,np.flatnonzero(np.all(np.sort(abs(WAVE),axis=1)==shape,axis=1))))
COMPONENTS=("scalar_zero","scalar_nonzero","tensor_zero","tensor_nonzero")
DICS={"main":((0,1),(2,3)),"scalars":((0,1),()),"zero":((0,),(2,)),"nonzero":((1,),(3,))}
LIMIT=1.5


def transform_chain(m,c):
    ndraw=384 if m==6 else 256
    with gzip.open(name(m,c),"rb") as f:
        raw=np.frombuffer(f.read(),dtype="<f4").reshape(ndraw,2,3+2*ENTRIES)
    assert np.array_equal(raw[:,:,0],np.broadcast_to(np.arange(ndraw)[:,None],(ndraw,2)))
    assert np.all(raw[:,:,2]-raw[:,:,1]==m//2) and np.all(raw[:,0,1]!=raw[:,1,1])
    assert np.all((raw[:,:,1]>=0)&(raw[:,:,1]<m//2)) and np.all(np.isfinite(raw))
    data=raw[:,:,3:].reshape(2*ndraw,2,ENTRIES)
    assert np.max(abs(data))<=1.000001
    b=data[:,:,:1080].reshape(-1,2,5,216)
    mid=b[:,:,1:4].mean(axis=2);spread=((b[:,:,1:4]-mid[:,:,None])**2).mean(axis=2)
    fields=np.stack([b[:,:,0],mid,b[:,:,4],spread,(b[:,:,1]-b[:,:,2])/np.sqrt(2),
                    (b[:,:,1]+b[:,:,2]-2*b[:,:,3])/np.sqrt(6)],axis=2).astype(np.float32)
    levels=fields.mean(axis=(0,1,3)).tolist()
    fft=fftn(fields.reshape(-1,2,6,6,6,6),axes=(3,4,5),norm="ortho").reshape(-1,2,6,216)
    z=np.moveaxis(fft[:,:,:,KEEP],2,-1).copy()
    return z,data[:,:,-3:].copy(),levels


def sym(a):
    return ((a+a.T)/2).real


def fit_basis(z,ids):
    nobs=z.shape[1]
    models=[]
    for shape,ix in SHELLS:
        x=z[ids][:,:,:,ix,:].astype(np.complex128)
        pooled=x.reshape(-1,6)
        mean=np.zeros(6)
        if sum(shape)==0:mean[:4]=pooled[:,:4].mean(axis=0).real
        x-=mean
        x0=x[:,:,0].reshape(-1,6);x1=x[:,:,1].reshape(-1,6);n=len(x0)
        cov=sym(x0[:,:4].conj().T@x0[:,:4]+x1[:,:4].conj().T@x1[:,:4])/(2*n)
        sd=np.sqrt(np.maximum(np.diag(cov),1e-18));corr=cov/np.outer(sd,sd)
        ell,Q=np.linalg.eigh(.96*corr+.04*np.eye(4))
        whiten=((Q/np.sqrt(ell))@Q.T)/sd[:,None]
        cross=sym(x0[:,:4].conj().T@x1[:,:4])/n
        vals,vec=np.linalg.eigh(sym(whiten.T@cross@whiten))
        noise=1/np.sqrt((len(ids)*(nobs/2)/2)*len(ix))
        rho=np.clip(vals-noise,0,.65)
        ten_sd=np.sqrt((np.sum(abs(x0[:,4:])**2)+np.sum(abs(x1[:,4:])**2))/(4*n))
        tr=(np.vdot(x0[:,4:],x1[:,4:]).real/(2*n*ten_sd**2))
        models.append(dict(shape=shape,ix=ix,mean=mean,W=whiten@vec,rho=rho,raw=vals,
                           tensor_sd=ten_sd,tensor_rho=float(np.clip(tr-noise,0,.65)),tensor_raw=float(tr),
                           noise=noise,sd=sd,cov=cov,cross=cross))
    return models


def components(z,ids,models):
    # Four complete Gaussian scores, one for each part of the frozen dictionary.
    n=z.shape[1]
    store=[[] for _ in range(4)]
    terms=np.zeros((4,len(ids),n,2),np.float64);const=np.zeros(4)
    for model in models:
        ix=model["ix"];zero=sum(model["shape"])==0
        zx=np.take(z[ids],ix,axis=3)
        # Normalize each real degree; retaining the full complex FFT counts conjugate pairs correctly.
        for part,v,rho in [(0 if zero else 1,(zx[...,:4]-model["mean"][:4])@model["W"],model["rho"]),
                         (2 if zero else 3,zx[...,4:]/model["tensor_sd"],np.repeat(model["tensor_rho"],2))]:
            active=rho>0
            if not np.any(active):continue
            r=rho[active];v=v[...,active]
            cross=r/(1-r*r)
            self_coeff=-.5*r*r/(1-r*r)
            const[part]-=.5*len(ix)*np.log1p(-r*r).sum()
            terms[part]+=(abs(v)**2*self_coeff).sum(axis=(-2,-1))
            embedded=np.ascontiguousarray(v*np.sqrt(cross),dtype=np.complex64)
            store[part].append(embedded.view(np.float32).reshape(len(ids),n,2,-1))
    joint=np.zeros((len(ids),n,4),np.float32)
    product=np.zeros((len(ids),len(ids),4,n,4),np.float32)
    for p in range(4):
        if not store[p]:continue
        s=np.concatenate(store[p],axis=-1)
        lhs=np.ascontiguousarray(s[:,:,0].transpose(1,0,2))
        rhs=np.ascontiguousarray(s[:,:,1].transpose(1,2,0))
        left=terms[p,:,:,0];right=terms[p,:,:,1]
        for j,offset in enumerate((0,n//4,n//2,3*n//4)):
            y=np.roll(rhs,-offset,axis=0)
            dot=(lhs@y).transpose(1,2,0)
            values=dot+const[p]+left[:,None,:]+np.roll(right,-offset,axis=1)[None,:,:]
            product[:,:,j,:,p]=values
            if j==0:joint[:,:,p]=values[np.arange(len(ids)),np.arange(len(ids))]
    return joint,product


def code_values(row,parts):
    arr=[]
    for section in parts:
        if section:arr.append(row[...,section].sum(axis=-1))
    return np.stack(arr,axis=-1)


def train(p,q,parts):
    xp=code_values(p,parts).reshape(-1,len([s for s in parts if s])).astype(float)
    fake=q[~np.eye(len(q),dtype=bool)]
    xq=code_values(fake,parts).reshape(-1,xp.shape[-1]).astype(float)
    def obj(w):
        lp=w[0]+xp@w[1:];lq=w[0]+xq@w[1:]
        fp=np.clip(lp,-LIMIT,LIMIT);fq=np.clip(lq,-LIMIT,LIMIT)
        score=fp.mean()-np.expm1(-fp).mean()-fq.mean()-np.expm1(fq).mean()
        wp=(1+np.exp(-fp))*(abs(lp)<LIMIT);wq=-(1+np.exp(fq))*(abs(lq)<LIMIT)
        grad=np.r_[wp.mean()+wq.mean(),xp.T@wp/len(wp)+xq.T@wq/len(wq)]
        return -score,-grad
    candidates=[np.zeros(1+xp.shape[1])]
    for init in (np.r_[0.,np.ones(xp.shape[1])],np.zeros(1+xp.shape[1])):
        sol=minimize(obj,init,method="L-BFGS-B",jac=True,bounds=[(-1.5,1.5)]+[(0,2)]*xp.shape[1],
                     options={"ftol":1e-11,"gtol":1e-7,"maxiter":50})
        candidates.append(sol.x)
    w=min(candidates,key=lambda v:obj(v)[0])
    return w,-float(obj(w)[0])


def apply(row,parts,w):
    v=code_values(row,parts)
    return np.clip(w[0]+v@w[1:],-LIMIT,LIMIT)


def contributions(f,p):
    if p:
        forward=f;reverse=-np.expm1(-f);u=np.tanh(f/2)
        tri=4*u-2*u*u
    else:
        forward=-np.expm1(f);reverse=-f;u=np.tanh(f/2)
        tri=-4*u-2*u*u
    return np.stack((forward,reverse,forward+reverse,tri,f,(f>0).astype(float),
                     (abs(f)>=LIMIT-1e-7).astype(float)),axis=-1)


KEYS=("forward","reverse","sum","triangular","mean_score","event_probability","clipped_fraction")


def functional(a,b,ids):
    pp=a[ids].mean(axis=0);subset=b[np.ix_(ids,ids)];qq=subset[~np.eye(len(ids),dtype=bool)].mean(axis=0)
    return np.concatenate((pp[:4]+qq[:4],pp[4:],qq[4:],np.array([pp[4]-qq[4]])))


def jackknife(a,b,ids):
    ids=np.asarray(ids);k=len(ids);v=functional(a,b,ids)
    reps=np.stack([functional(a,b,np.delete(ids,i)) for i in range(k)])
    se=reps.std(axis=0,ddof=0)*np.sqrt(k-1);crit=t.ppf(.95,k-1);crit2=t.ppf(.975,k-1)
    keys=KEYS[:4]+("P_score","P_event","P_clip","Q_score","Q_event","Q_clip","P_minus_Q_score")
    return {key:dict(value=float(x),se=float(s),lower95=float(x-crit*s),lower975=float(x-crit2*s),
                     upper975=float(x+crit2*s)) for key,x,s in zip(keys,v,se)}


def summarize(p,q,ids):
    cp=contributions(p,True);cq=contributions(q,False)
    a=cp.mean(axis=1);b=cq.mean(axis=(2,3));k=len(a)
    allids=np.arange(k)
    result={"main":jackknife(a,b,allids),"groups":{}}
    for key,sel in {"first_chains":allids[:k//2],"last_chains":allids[k//2:],"hot":allids[ids%2==1],
                    "cold":allids[ids%2==0],"short_burn":allids[ids%4<2],"long_burn":allids[ids%4>=2]}.items():
        result["groups"][key]=jackknife(a,b,sel)["sum"]
    for key,ss in (("first_records",slice(0,p.shape[1]//2)),("last_records",slice(p.shape[1]//2,None))):
        result["groups"][key]=jackknife(cp[:,ss].mean(axis=1),cq[:,:,0,ss].mean(axis=2),allids)["sum"]
    result["P_chain_moments"]=a.tolist()
    result["Q_ordered_chain_pair_moments"]=b.tolist()
    prod_diff=q[:,:,0].mean(axis=-1)-q[:,:,2].mean(axis=-1)
    def offdiag(sub):
        matrix=prod_diff[np.ix_(sub,sub)]
        return matrix[~np.eye(len(sub),dtype=bool)].mean()
    null=offdiag(allids);reps=np.array([offdiag(np.delete(allids,i)) for i in allids])
    result["product_offset_sham"]={"value":float(null),"se":float(np.sqrt(k-1)*reps.std())}
    # Inequalities for the very same frozen score and its predeclared zero-cut event.
    # Keep their nonlinear population definitions separate from the linear primary result.
    pm=np.stack([(p>0).mean(axis=1),p.mean(axis=1),(p*p).mean(axis=1)],axis=-1)
    qm=np.stack([(q>0).mean(axis=(2,3)),q.mean(axis=(2,3)),(q*q).mean(axis=(2,3))],axis=-1)
    def moment_vals(sub):
        pe,ps,pv=pm[sub].mean(axis=0);matrix=qm[np.ix_(sub,sub)]
        qe,qs,qv=matrix[~np.eye(len(sub),dtype=bool)].mean(axis=0)
        dv=pe-qe;ds=ps-qs;ms=pv+qv
        je=dv*(np.log(pe/(1-pe))-np.log(qe/(1-qe))) if 0<pe<1 and 0<qe<1 else 0.0
        return np.array([dv,je,ds,ms,2*ds*ds/ms if ms else 0.0])
    mv=moment_vals(allids);mr=np.stack([moment_vals(np.delete(allids,i)) for i in allids]);ms=np.sqrt(k-1)*mr.std(axis=0)
    one=t.ppf(.95,k-1);two=t.ppf(.975,k-1);de=max(0,mv[0]-one*ms[0]);ds=max(0,mv[2]-two*ms[2]);mom_hi=mv[3]+two*ms[3]
    result['frozen_score_moments']={key:{'value':float(x),'se':float(y)} for key,x,y in zip(
        ('event_gap','event_jeffreys_plugin','score_gap','second_sum','cauchy_plugin'),mv,ms)}
    result['frozen_score_moments'].update(event_lower95_by_gap=float(4*de*np.arctanh(de)),
        cauchy_lower95_union=float(2*ds*ds/mom_hi if mom_hi>0 else 0.0))
    return result


def winding(w):
    x=np.sign(w[:,:,0])*np.sign(w[:,:,1]);assert np.min(abs(w))>0
    hits=(x>0).sum(axis=-1)
    tr=hits[TRAIN].ravel();q=np.array([1.,3,3,1])/8
    p=(np.bincount(tr,minlength=4)+.5)/(len(tr)+2)
    f=np.clip(np.log(p/q),-LIMIT,LIMIT)
    fs=f[hits[TEST]]
    pf=contributions(fs,True).mean(axis=1)
    qv=(q[:,None]*contributions(f,False)).sum(axis=0)
    bm=np.broadcast_to(qv,(len(TEST),len(TEST),len(qv)))
    signed=x[TEST].mean(axis=(1,2));c=signed.mean();err=signed.std(ddof=1)/np.sqrt(len(TEST))
    low,hi=c-t.ppf(.975,len(TEST)-1)*err,c+t.ppf(.975,len(TEST)-1)*err
    ca=0 if low<=0<=hi else min(abs(low),abs(hi))
    return {"axis_match_c":float(c),"se":float(err),"interval95":[float(low),float(hi)],
            "axis_jeffreys_from_c":float(c*np.arctanh(c)),"axis_lower_from_interval":float(ca*np.arctanh(ca)),
            "hamming_product_probabilities":q.tolist(),"H_train":p.tolist(),"H_score":f.tolist(),
            "H_validation":(np.bincount(hits[TEST].ravel(),minlength=4)/hits[TEST].size).tolist(),
            "hamming_validation":jackknife(pf,bm,np.arange(len(TEST)))}


def leading_modes(z,models):
    out=[]
    for model in models:
        x=(np.take(z[TEST],model['ix'],axis=3)[...,:4]-model['mean'][:4])@model['W'][:,-1]
        cross=(x[:,:,0].conj()*x[:,:,1]).real.mean(axis=(1,2))
        scale=(abs(x)**2).mean(axis=(1,2,3))
        def ratio(mask):return float(cross[mask].mean()/scale[mask].mean())
        ids=np.arange(len(TEST));reps=np.array([ratio(np.delete(ids,i)) for i in ids]);r=ratio(ids)
        out.append(dict(shape=list(model['shape']),degrees=len(model['ix']),value=r,
                        se=float(np.sqrt(len(ids)-1)*reps.std()),training=float(model['raw'][-1])))
    return out


def selfcheck():
    rho=.4;xy=np.array([-1,1]);q=np.array([.5,.5]);p=q*(1+rho*xy)
    f=np.log(p/q)
    res=(p[:,None]*contributions(f,True)+q[:,None]*contributions(f,False)).sum(axis=0)
    assert np.allclose(res[:3],[p@np.log(p/q),q@np.log(q/p),rho*np.arctanh(rho)],atol=1e-14)
    rng=np.random.default_rng(322994);n=24;k=5
    spatial=rng.normal(size=(k,n,2,6,6,6,6));spatial[:,:,1]+=.37*spatial[:,:,0]
    z=fftn(spatial,axes=(-3,-2,-1),norm='ortho').reshape(k,n,2,6,216)
    z=np.moveaxis(z[:,:,:,:,KEEP],3,-1).copy()
    models=fit_basis(z,np.arange(k));joint,prod=components(z,np.arange(k),models)
    assert np.array_equal(joint,prod[np.arange(k),np.arange(k),0]);largest=0.
    for i,j,u,phase in ((1,3,6,0),(4,0,5,1),(1,1,20,2),(0,2,22,3)):
        v=(u+phase*n//4)%n;target=np.zeros(4)
        for mo in models:
            ix=mo['ix'];shell=int(sum(mo['shape'])>0)
            a=z[i,u,0,ix];b=z[j,v,1,ix]
            for part,x,y,r in ((shell,(a[:,:4]-mo['mean'][:4])@mo['W'],(b[:,:4]-mo['mean'][:4])@mo['W'],mo['rho']),
                (2+shell,a[:,4:]/mo['tensor_sd'],b[:,4:]/mo['tensor_sd'],np.repeat(mo['tensor_rho'],2))):
                # Direct, independent sum of real-mode log density ratios.
                target[part]+=np.sum(-.5*np.log1p(-r*r)+(r*np.real(x.conj()*y)-.5*r*r*(abs(x)**2+abs(y)**2))/(1-r*r))
        largest=max(largest,np.max(abs(target-prod[i,j,phase,u])))
    assert largest<1e-4 and len(WAVE)==81
    print('exact_binary_Jeffreys',res[2],'Fourier_max_absolute_error',largest,'real_modes',len(WAVE))


def warm_checks(m):
    traces=[np.loadtxt(DIR/f'm{m}_chain{c:02d}_warm.csv',delimiter=',',skiprows=1)[:,1] for c in range(24)]
    def avg(a):return {'mean':float(np.mean(a)),'se':float(np.std(a,ddof=1)/np.sqrt(len(a)))}
    checks={}
    for start in [0,1]:
        cids=np.arange(start,24,2);data=[traces[c] for c in cids]
        checks['hot' if start else 'cold']={'sweep128':avg([r[0] for r in data]),'last_burn_sweep':avg([r[-1] for r in data])}
    return checks


def run(m):
    data=[transform_chain(m,c) for c in range(24)]
    z=np.stack([x[0] for x in data]);w=np.stack([x[1] for x in data]);levels=np.array([x[2] for x in data]);del data
    models=fit_basis(z,TRAIN)
    jp,jq=components(z,TRAIN,models);vp,vq=components(z,TEST,models)
    report={"m":m,"L":2*m,"beta":2.299188 if m==6 else 2.510363,"training":TRAIN.tolist(),"validation":TEST.tolist(),
            "threshold":.10828213848 if m==6 else .11272723639,"chain_average_fields":levels.tolist(),
            "warm_magnetic_halftrace":warm_checks(m),"basis":[{k:(v.tolist() if isinstance(v,np.ndarray) else v) for k,v in model.items() if k!="ix"}
                     for model in models],"methods":{},"winding":winding(w),"leading_modes":leading_modes(z,models)}
    for key,parts in DICS.items():
        wt,train_value=train(jp,jq,parts)
        f=apply(vp,parts,wt);g=apply(vq,parts,wt)
        result=summarize(f,g,TEST);result["weights"]=wt.tolist();result["training_value"]=train_value
        report["methods"][key]=result
        print(m,key,wt,result["main"]["sum"],"event",result["main"]["P_event"]["value"],result["main"]["Q_event"]["value"])
    print(m,"winding",report["winding"]["axis_match_c"],report["winding"]["hamming_validation"]["sum"])
    out=DIR/f"results_m{m}.json";out.write_text(json.dumps(report,indent=2)+"\n")
    return report


def figure():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,(left,right)=plt.subplots(1,2,figsize=(9.5,3.8),layout='constrained')
    colors=['#17486f','#bd512b'];keys=['main','scalars','zero','nonzero']
    for j,m in enumerate((6,12)):
        r=json.loads((DIR/f'results_m{m}.json').read_text());color=colors[j]
        entries=[r['methods'][key]['main']['sum'] for key in keys]
        pos=np.arange(4)+(.09 if j else -.09);values=np.array([x['value'] for x in entries])
        err=values-np.array([x['lower975'] for x in entries])
        label=f"{2*m}³ × {m}"
        left.errorbar(pos,values,err,fmt='o',color=color,label=label,capsize=3)
        left.axhline(r['threshold'],color=color,ls='--',lw=1)
        mods=r['leading_modes'];kk=[sum(i*i for i in row['shape']) for row in mods]
        right.errorbar(np.array(kk)+(.055 if j else -.055),[x['value'] for x in mods],
                       [t.ppf(.975,15)*x['se'] for x in mods],fmt='o-',color=color,capsize=2,lw=.9)
    left.axhline(0,color='0.55',lw=.65);right.axhline(0,color='0.55',lw=.65)
    left.set_xticks(np.arange(4),['Full','Scalars','Zero','Nonzero']);left.legend(frameon=False)
    left.set_ylabel('Validated Jeffreys lower functional (nats)');left.set_title('Two opposite Wilson slices',loc='left')
    right.set_xlabel('Squared integer momentum');right.set_ylabel('Leading scalar channel correlation')
    right.set_xticks(range(7));right.set_title('Held-out physical block modes',loc='left')
    for axis in (left,right):axis.spines[['right','top']].set_visible(False)
    fig.savefig(DIR/'physical_information.png',dpi=175);plt.close(fig)


if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("m",nargs='?',type=int,choices=[6,12]);a.add_argument('--check',action='store_true');a.add_argument('--figure',action='store_true');p=a.parse_args()
    if p.check:selfcheck()
    if p.m is not None:run(p.m)
    if p.figure:figure()
    if p.m is None and not p.check and not p.figure:a.error('select a geometry, --check or --figure')
