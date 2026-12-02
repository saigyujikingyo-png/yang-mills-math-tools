"""Fixed-reference, clipped-Hellinger inequalities on the 24 archived ordinary Wilson roots."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
import os
from pathlib import Path

if __name__=='__main__':
    for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[name]='1'

import numpy as np
from scipy import stats
from mixed_paired_last_plaquette import ANCHORS,BETA,HERE,single_z
from mixed_paired_spatial_affinity import rule
import mixed_paired_spatial_coupled_probe as archives

DATA=HERE/'mixed_paired_spatial_clipped_probe_data'
LAMBDA=np.array([.001,.01,.1,1.]);TARGET=(1-np.sqrt(.94636))/3457
MARK=('A1','A_positive','A_negative','one_bank_square','A_old','A_new','A_cross','kernel_product','kernel_signed')
TAIL=('T','T4','haar_tail','reference_tail','T_cell_upper','T4_cell_upper','reference_tail_cell_upper')


def product(a,b):
    return np.concatenate((np.sum(a*b*np.array([1,-1,-1,-1]),axis=-1,keepdims=True),
        a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])),axis=-1)


def inv(a):return a*np.array([1,-1,-1,-1])


def move(s,d,step):
    stride=12**d;x=s//stride%12;return s+(((x+step)%12)-x)*stride


def tree(s,d):
    x=s%12;y=s//12%12;z=s//144
    return (x<11 if d==0 else (x==0 and y<11 if d==1 else x==0 and y==0 and z<11))


def path_value(f,paths):
    h=np.zeros(4)
    for path in paths:
        a,b,c=[(inv(f[e]) if back else f[e]) for e,back in path]
        h+=product(product(a,b),c)
    return BETA*h


def magnetic(root,rank,observed):
    chord=[(s,d) for s in range(1728) for d in range(3) if not tree(s,d)]
    assert len(chord)==3457
    target=chord[rank];s,d=target;prefix=set(chord[:rank])|{(v,j) for v in range(1728) for j in range(3) if tree(v,j)}
    with gzip.open(archives.DATA/f'root{root:02d}.csv.gz','rt') as fh:
        next(fh);header=next(fh).split(',');assert (s,d)==(int(header[2]),int(header[3])-1)
    fields=np.fromfile(ANCHORS/f'root{root:02d}.f64',dtype='<f8').reshape(2,2,1728,3,4)[:,1]
    assert np.array_equal(observed,fields[:,s,d]);paths=[];plaquettes=[]
    for j in range(3):
        if j==d:continue
        y=move(s,j,-1)
        trials=[(s,[((s,j),False),((move(s,j,1),d),False),((move(s,d,1),j),True)]),
                (y,[((y,j),True),((y,d),False),((move(y,d,1),j),False)])]
        for v,path in trials:
            if all(e in prefix for e,_ in path):paths.append(path);plaquettes.append((v,d,j))
    b=np.stack([path_value(f,paths) for f in fields]);rng=np.random.default_rng(3031941+root)
    gauge=rng.normal(size=(1728,4));gauge/=np.linalg.norm(gauge,axis=1,keepdims=True)
    audit=[]
    for j,f in enumerate(fields):
        shift=np.array([[move(v,i,1) for i in range(3)] for v in range(1728)])
        gf=product(product(gauge[:,None,:],f),inv(gauge[shift]));want=product(product(gauge[s],b[j]),inv(gauge[move(s,d,1)]))
        audit.append(float(np.max(abs(path_value(gf,paths)-want))))
        a1=rng.normal(size=4);a1/=np.linalg.norm(a1);a2=rng.normal(size=4);a2/=np.linalg.norm(a2)
        def total(target_value):
            g=f.copy();g[s,d]=target_value;out=0.
            for v,i,k in plaquettes:
                out+=np.dot(product(g[v,i],g[move(v,i,1),k]),product(g[v,k],g[move(v,k,1),i]))
            return out*BETA
        audit.append(float(abs((total(a1)-total(a2))-np.dot(b[j],a1-a2))))
    assert max(audit)<1e-10 and max(np.linalg.norm(b,axis=1))<=len(paths)*BETA+1e-12
    return s,d,len(paths),b,max(audit)


def mesh_geometry(points,polar,az):
    # Haar is uniform in z=sin²(eta) and the two Hopf angles.
    sample=points.reshape(polar,az,az,4)[:,0,0];eta=np.arctan2(np.linalg.norm(sample[:,2:],axis=1),np.linalg.norm(sample[:,:2],axis=1))
    edges=np.r_[0.,.5*(eta[:-1]+eta[1:]),np.pi/2];rad=np.maximum(eta-edges[:-1],edges[1:]-eta)
    eps=np.sqrt(rad*rad+(np.pi/az)**2);cw=np.diff(np.sin(edges)**2)/az**2
    assert abs(cw.sum()*az**2-1)<2e-15
    return np.repeat(eps,az**2),np.repeat(cw,az**2)


def exact_products(field,b):
    # One actual source from each of two independent banks on both sides of the pin.
    h0=field[:,:,0,0];h1=field[:,:,4,511];out=np.empty((2,2))
    for y in range(2):
        vals=np.zeros((2,2))
        for x in range(2):
            for xx in range(2):
                u=h0[y,x];v=h1[y,xx];vals[x,xx]=single_z(np.linalg.norm(b[y]))*single_z(np.linalg.norm(u+v-b[y]))/(single_z(np.linalg.norm(u))*single_z(np.linalg.norm(v)))
        out[y]=[vals[0,0],vals[0,0]+vals[1,1]-vals[0,1]-vals[1,0]]
    return out.mean(axis=0)


def integrate(field,refs,cnt,polar,az):
    pts,w=rule(polar,az);eps,cw=mesh_geometry(pts,polar,az);src=field.reshape(-1,4);normal=np.log(single_z(np.linalg.norm(src,axis=-1)))
    marks=np.zeros((2,len(MARK)));tails=np.zeros((2,len(LAMBDA),len(TAIL)));min_ratio=np.full((2,2,2),np.inf);lower_ratio=min_ratio.copy()
    bounds=np.stack([np.linalg.norm(field-b[:,None,None,None,:],axis=-1).max(axis=(2,3))+1e-13 for b in refs]);assert bounds[0].max()<=(6-cnt)*BETA+2e-10 and bounds[1].max()<=6*BETA+2e-10
    ones=np.array([np.log(single_z(np.linalg.norm(b,axis=-1))) for b in refs]);bnorm=np.linalg.norm(refs,axis=-1);norm_error=np.zeros(2)
    for i in range(0,len(pts),128):
        u=pts[i:i+128];wg=w[i:i+128];wc=cw[i:i+128];dist=eps[i:i+128]
        kernel=src@u.T-normal[:,None];np.exp(kernel,out=kernel);kernel=kernel.reshape(2,2,8,1024,-1)
        m=kernel.mean(axis=3);d=m[:,0]-m[:,1];full_mean=m.mean(axis=2)
        def cross(a):
            n=a.shape[1];return (a.sum(axis=1)**2-(a*a).sum(axis=1))/(n*(n-1))
        total=cross(d);old=cross(d[:,:4]);new=cross(d[:,4:]);inter=d[:,:4].mean(axis=1)*d[:,4:].mean(axis=1)
        assert np.allclose(total,(6*old+6*new+16*inter)/28,rtol=1e-10,atol=5e-13)
        f0=kernel[:,:,0,0];f1=kernel[:,:,4,511];ks=(f0[:,0]-f0[:,1])*(f1[:,0]-f1[:,1]);prod=f0[:,0]*f1[:,0]
        for mode,b in enumerate(refs):
            R=np.exp(b@u.T-ones[mode,:,None]);norm_error[mode]+=R.mean(axis=0)@wg
            reads=[total,np.maximum(total,0),np.maximum(-total,0),(d*d).mean(axis=1),old,new,inter,prod,ks]
            marks[mode]+=np.stack([(v/R).mean(axis=0) for v in reads])@wg
            ratio=full_mean/R[:,None,:];conservative=ratio*np.exp(-bounds[mode,:,:,None]*dist)
            min_ratio[mode]=np.minimum(min_ratio[mode],np.min(ratio,axis=-1));lower_ratio[mode]=np.minimum(lower_ratio[mode],np.min(conservative,axis=-1))
            envelope=R[:,None,:]*np.exp(bnorm[mode,:,None,None]*dist)
            for j,lam in enumerate(LAMBDA):
                deficit=np.maximum(0.,np.sqrt(lam)-np.sqrt(ratio));wide=np.maximum(0.,np.sqrt(lam)-np.sqrt(conservative));
                # Sum the two sides and average the two prefixes within each root.
                regular=[R[:,None,:]*deficit**2,R[:,None,:]*deficit**4/lam,(ratio<lam)/2,R[:,None,:]*(ratio<lam)/2]
                major=[envelope*wide**2,envelope*wide**4/lam,envelope*(conservative<lam)/2]
                tails[mode,j,:4]+=np.stack([v.sum(axis=1).mean(axis=0) for v in regular])@wg
                tails[mode,j,4:]+=np.stack([v.sum(axis=1).mean(axis=0) for v in major])@wc
    for j,lam in enumerate(LAMBDA):
        tails[:,j,4:6]=np.minimum(tails[:,j,4:6],2*lam);tails[:,j,6]=np.minimum(tails[:,j,6],1.)
    assert np.max(abs(norm_error-1))<3e-9 and np.all(tails[:,:,1]<=tails[:,:,0]+1e-12)
    assert np.all(tails[:,:,4:6]>=tails[:,:,:2]-1e-12)
    exact=np.stack([exact_products(field,b) for b in refs]);check=abs(marks[:,-2:]-exact)
    return dict(mark=marks.tolist(),tail=tails.tolist(),minimum_at_nodes=min_ratio.tolist(),global_ratio_lower=lower_ratio.tolist(),
                sampled_log_lipschitz=bounds.tolist(),single_source_closed_form=exact.tolist(),single_source_mesh_residual=check.tolist())


def one(root):
    rank,new,old,obs=archives.read(root);field=np.concatenate((old,new),axis=2)
    s,d,cnt,b,err=magnetic(root,rank,obs);refs=np.stack((b,np.zeros_like(b)))
    return dict(root=root,rank=rank,site=s,direction=d+1,completed_faces=cnt,b=b.tolist(),gauge_and_action_residual=err,
                coarse=integrate(field,refs,cnt,16,24),fine=integrate(field,refs,cnt,24,32))


def stat(x):
    x=np.asarray(x);n=len(x);se=np.std(x,ddof=1)/np.sqrt(n);v=np.mean(x);q=stats.t.ppf(.975,n-1)
    return dict(mean=float(v),se=float(se),upper975=float(v+q*se),lower975=float(v-q*se))


def rare_bound(roots,lam):
    threshold=1e-6*lam;k=int(np.sum(roots>threshold));n=len(roots)
    upper=1. if k==n else stats.beta.ppf(.975,k+1,n-k)
    return dict(threshold=threshold,exceed=k,upper_probability=float(upper),mean_upper975=float(threshold+(2*lam-threshold)*upper))


def joint(a,t,quartic):
    aa=np.sqrt(max(0.,a));tt=np.sqrt(max(0.,t));return (.125*(aa+tt)**2 if quartic else .5*(.5*aa+tt)**2)


def analyze(workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:rows=list(pool.map(one,range(24)))
    result={'lambdas':LAMBDA.tolist(),'reference_order':['magnetic','haar'],'marks':list(MARK),'tail_fields':list(TAIL),'budget':TARGET,'rows':rows,'grids':{}}
    for grid in ['coarse','fine']:
        qm=np.array([r[grid]['mark'] for r in rows]);qt=np.array([r[grid]['tail'] for r in rows]);table={}
        for mode,label in enumerate(['magnetic','haar']):
            data={key:stat(qm[:,mode,k]) for k,key in enumerate(MARK)};data['settings']={}
            for j,lam in enumerate(LAMBDA):
                v={key:stat(qt[:,mode,j,k]) for k,key in enumerate(TAIL)};v['A']=stat(qm[:,mode,0]/lam)
                for power,idx in [('T',0),('T4',1)]:
                    a=v['A']['upper975'];t=v[power]['upper975'];v['upper95_'+power]=joint(a,t,idx==1)
                    v['upper95_cell_'+power]=joint(a,v[power+'_cell_upper']['upper975'],idx==1)
                    v['empirical_tail_roots_'+power]=int(np.sum(qt[:,mode,j,idx]>1e-6*lam))
                    rb=rare_bound(qt[:,mode,j,4+idx],lam);v['rare_'+power]=rb;v['upper95_rare_'+power]=joint(a,rb['mean_upper975'],idx==1)
                data['settings'][str(lam)]=v
            table[label]=data
        result['grids'][grid]=table
    DATA.mkdir(parents=True,exist_ok=True);(DATA/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    for label,v in result['grids']['fine'].items():
        for lam,z in v['settings'].items():print(label,lam,z['A'],z['T']['mean'],z['T4']['mean'],z['upper95_T'],z['upper95_T4'])


def tangent_integral(field,refs,polar,az):
    pts,w=rule(polar,az);src=field.reshape(-1,4);logs=np.log(single_z(np.linalg.norm(src,axis=-1)))
    v=np.zeros((2,2,2));lam=.1;sqrt_l=np.sqrt(lam)
    for i in range(0,len(pts),128):
        u=pts[i:i+128];weights=w[i:i+128];k=src@u.T-logs[:,None];np.exp(k,out=k)
        # Two independent banks of 4 clones each, with 1,024 sweeps per clone.
        banks=k.reshape(2,2,2,4096,-1).mean(axis=3)
        for mode,b in enumerate(refs):
            R=np.exp(b@u.T)/single_z(np.linalg.norm(b,axis=1))[:,None]
            a,z=banks[:,:,0]/R[:,None,:],banks[:,:,1]/R[:,None,:]
            for j,m in enumerate((2,4)):
                def linear_at(x,y):
                    root=np.sqrt(x);deficit=np.maximum(0.,sqrt_l-root);scale=1. if m==2 else 1./lam
                    return scale*(deficit**m-.5*m*deficit**(m-1)*(y-x)/root)
                for side,(x,y) in enumerate(((a,z),(z,a))):
                    v[mode,j,side]+=(R*linear_at(x,y).sum(axis=1)).mean(axis=0)@weights
    return v


def tangent_root(i):
    rank,new,old,obs=archives.read(i);_,_,_,b,_=magnetic(i,rank,obs);refs=np.stack((b,np.zeros_like(b)))
    field=np.concatenate((old,new),axis=2)
    return dict(root=i,coarse=tangent_integral(field,refs,16,24).tolist(),fine=tangent_integral(field,refs,24,32).tolist())


def tangent(workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:rows=list(pool.map(tangent_root,range(24)))
    c=np.array([x['coarse'] for x in rows]);f=np.array([x['fine'] for x in rows]);out={'rows':rows,'lambda':.1,'budget':TARGET,
        'two_grids_max_absolute_root_change':np.max(abs(f.mean(axis=3)-c.mean(axis=3)),axis=0).tolist(),'estimates':{}}
    for i,mode in enumerate(['magnetic','haar']):
        out['estimates'][mode]={}
        for j,label in enumerate(['T','T4']):
            vals=f[:,i,j];s=stat(vals.mean(axis=1));limit=TARGET*(2 if j==0 else 8)
            out['estimates'][mode][label]=dict(sym=s,old_tangent=stat(vals[:,0]),new_tangent=stat(vals[:,1]),
                                                required_for_clipped_criterion=limit,lower975_over_required=s['lower975']/limit)
    (DATA/'tangent.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out['estimates'],indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=8);p.add_argument('--tangent',action='store_true');args=p.parse_args()
    (tangent if args.tangent else analyze)(args.workers)
