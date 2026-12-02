"""Coupled conditional Wilson probes; compare the same fixed roots to independent archives."""
import argparse
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor,as_completed
import gzip
from itertools import combinations
import json
import os
from pathlib import Path
import subprocess
import time

if __name__=='__main__':
    for var in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[var]='1'

import numpy as np
from scipy import stats
from mixed_paired_last_plaquette import ANCHORS,BETA,HERE,summary,single_z
import mixed_paired_spatial_affinity as original

DATA=Path(os.environ.get('YM_SPATIAL_COUPLED_DIR',HERE/'mixed_paired_spatial_coupled_probe_data'))


def sample(binary,workers):
    DATA.mkdir(parents=True,exist_ok=True)
    def one(root):
        out=DATA/f'root{root:02d}.csv.gz'
        if out.exists():raise FileExistsError(out)
        raw=subprocess.run([binary,'run',str(root),str(ANCHORS/f'root{root:02d}.f64')],capture_output=True,check=True)
        if len(raw.stdout.splitlines())!=1+8192:raise RuntimeError('incomplete root')
        temp=out.with_suffix('.part');temp.write_bytes(gzip.compress(raw.stdout,compresslevel=4,mtime=0));temp.replace(out)
        return root
    t=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        entries=[pool.submit(one,i) for i in range(24)]
        for i,f in enumerate(as_completed(entries),1):print(i,f.result(),f'{time.monotonic()-t:.1f}s',flush=True)


def read(root):
    name=f'root{root:02d}.csv.gz'
    def load(path):
        with gzip.open(path,'rt') as fd:return np.loadtxt(fd,delimiter=',',skiprows=1)
    row=load(DATA/name);rank,site,d=map(int,row[0,1:4]);lab=np.indices((2,4,1024)).reshape(3,-1).T
    assert row.shape==(8192,15) and np.array_equal(row[:,4:7],lab)
    assert np.all(row[:,:4]==[root,rank,site,d]);new=row[:,7:].reshape(2,4,1024,2,4).transpose(0,3,1,2,4)
    copies=[]
    for ex,folder in enumerate([original.DATA,original.EXTRA]):
        hist=load(folder/name);lab=np.indices((2,2,2,1024)).reshape(4,-1).T;lab[:,2]+=2*ex
        assert hist.shape==(8192,12) and np.array_equal(hist[:,4:8],lab) and np.all(hist[:,:4]==row[0,:4]);copies.append(hist[:,8:].reshape(2,2,2,1024,4))
    old=np.concatenate(copies,axis=2);assert np.max(np.linalg.norm(new,axis=-1))<=6*BETA+2e-12
    raw=np.fromfile(ANCHORS/f'root{root:02d}.f64',dtype='<f8').reshape(2,2,1728,3,4)
    return rank,new,old,raw[:,1,site,d-1]


def field_stats(f,observed):
    a,b=f[:,0],f[:,1];d=a-b;bank=d.mean(axis=2)
    # Each vector variance is the trace of its 4 by 4 covariance matrix.
    point=d.var(axis=2,ddof=1).sum(axis=-1).mean()
    point_ind=(a.var(axis=2,ddof=1)+b.var(axis=2,ddof=1)).sum(axis=-1).mean()
    bankvar=bank.var(axis=1,ddof=1).sum(axis=-1).mean()
    bankind=(a.mean(axis=2).var(axis=1,ddof=1)+b.mean(axis=2).var(axis=1,ddof=1)).sum(axis=-1).mean()
    pair_h=1-(single_z(np.linalg.norm((a+b)/2,axis=-1))/np.sqrt(single_z(np.linalg.norm(a,axis=-1))*single_z(np.linalg.norm(b,axis=-1)))).mean()
    z0=single_z(np.linalg.norm(a,axis=-1));z1=single_z(np.linalg.norm(b,axis=-1))
    kernel_l2=(single_z(2*np.linalg.norm(a,axis=-1))/z0**2+single_z(2*np.linalg.norm(b,axis=-1))/z1**2-
        2*single_z(np.linalg.norm(a+b,axis=-1))/(z0*z1)).mean()
    norm2=np.sum(f*f,axis=-1);od=np.einsum('yxcti,yi->yxct',f,observed)
    return dict(field_time_var=float(point),field_time_ind=float(point_ind),field_bank_var=float(bankvar),field_bank_ind=float(bankind),
                single_kernel_H2=float(pair_h),single_kernel_L2=float(kernel_l2),marginal_norm_sq=float(norm2.mean()),marginal_dot_Y=float(od.mean()),
                marginal_normsq_hotminus_cold=float(norm2[:,:,1::2].mean()-norm2[:,:,0::2].mean()),
                marginal_dotY_hotminus_cold=float(od[:,:,1::2].mean()-od[:,:,0::2].mean()),
                marginal_normsq_lastminus_first=float(norm2[:,:,:,512:].mean()-norm2[:,:,:,:512].mean()),
                marginal_dotY_lastminus_first=float(od[:,:,:,512:].mean()-od[:,:,:,:512].mean()))


def density_banks(f,polar=10,az=16):
    sources=f.reshape(-1,4);z=np.log(single_z(np.linalg.norm(sources,axis=-1)))
    points,weights=original.rule(polar,az);stats_sum=np.zeros(3)
    for j in range(0,len(points),160):
        u,w=points[j:j+160],weights[j:j+160]
        kernel=sources@u.T-z[:,None];np.exp(kernel,out=kernel)
        means=kernel.reshape(2,2,4,1024,-1).mean(axis=3)
        a,b=means[:,0],means[:,1]
        # Independent-copy baseline uses the sum of marginal variances in the very same banks.
        stats_sum+=np.stack([(a-b).var(axis=1,ddof=1).mean(axis=0),
                            (a.var(axis=1,ddof=1)+b.var(axis=1,ddof=1)).mean(axis=0),
                            ((a-b)**2).mean(axis=(0,1))])@w
    return dict(zip(['density_bank_var','density_bank_ind','density_bank_sqdiff'],map(float,stats_sum)))


def analyze_root(root):
    rank,new,old,obs=read(root)
    snew=field_stats(new,obs);sold=field_stats(old,obs)
    snew.update(density_banks(new));sold.update(density_banks(old))
    mixture,cross=original.integrate(new,16,24,True)
    fine,fc=original.integrate(new,24,32,False)
    a,b=new[:,0,:2],new[:,1,:2]
    first2=1-(single_z(np.linalg.norm((a+b)/2,axis=-1))/np.sqrt(single_z(np.linalg.norm(a,axis=-1))*single_z(np.linalg.norm(b,axis=-1)))).mean()
    return dict(root=root,rank=rank,new=snew,old=sold,mixture=mixture.tolist(),cross=cross.tolist(),
                first2_single_exact=float(first2),fine_mixture=float(fine[0]),fine_cross=fc[0].tolist())


def ratio(a,b,func=np.mean):
    a=np.asarray(a);b=np.asarray(b);n=len(a);x=func(a)/func(b);ids=np.arange(n)
    rg=[np.log(func(a[ids!=k])/func(b[ids!=k])) for k in ids];se=np.sqrt(n-1)*np.std(rg)
    bound=stats.t.ppf(.975,n-1)*se
    return dict(ratio=float(x),log_jackknife_se=float(se),two_sided_95_working=[float(x*np.exp(-bound)),float(x*np.exp(bound))])


def analyze(workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:rows=list(pool.map(analyze_root,range(24)))
    hist=json.loads((original.DATA/'results.json').read_text());oldrows=hist['rows']
    assert [r['rank'] for r in rows]==[r['rank'] for r in oldrows]
    n=np.array([r['cross'] for r in rows]);o=np.array([r['cross'] for r in oldrows]);mix=np.array([r['mixture'] for r in rows]);ranks=np.array([r['rank'] for r in rows]);fine=np.array([r['fine_cross'] for r in rows]);
    result={'side':12,'period':6,'beta':BETA,'roots':24,'records_per_marginal':1024,'burn':256,'positive_mixture':{},'field':{},'primary':{},'ranks':ranks.tolist(),
            'budget':hist['hellinger_per_chord_target'],'rank_quartiles':[summary(n[ranks*4//3457==q,0,0]) for q in range(4)],
            'numeric_fine_max_abs':np.max(abs(n[:,0]-fine),axis=0).tolist(),
            'positive_mixture_fine_max_abs':float(np.max(abs(mix[:,-1]-np.array([r['fine_mixture'] for r in rows])))),
            'first_last':[[summary(n[:,h,m]) for m in (0,1)] for h in (1,2)],'rows':rows}
    for key in rows[0]['new']:
        x=np.array([r['new'][key] for r in rows]);y=np.array([r['old'][key] for r in rows]);res={'new':summary(x),'old':summary(y),'new_minus_old':summary(x-y)}
        if 'var' in key or 'ind' in key or key.startswith('single_kernel') or key=='density_bank_sqdiff':res['mean_ratio']=ratio(x,y)
        result['field'][key]=res
    for prefix in ('field_time_','field_bank_','density_bank_'):
        x=np.array([r['new'][prefix+'var'] for r in rows]);y=np.array([r['new'][prefix+'ind'] for r in rows]);result['field'][prefix+'within_new_ratio']=ratio(x,y)
    for j,method in enumerate(['H2','KL','H2_one_assignment','KL_one_assignment','H2_tangent','KL_tangent']):
        x=n[:,0,j];y=o[:,0,j];result['primary'][method]={'new':summary(x),'old':summary(y),'new_minus_old':summary(x-y),
                                                         'root_se_ratio':ratio(x,y,np.std)}
    for i,k in enumerate(original.SIZES):result['positive_mixture'][str(k)]=summary(mix[:,i])
    result['numerical_single_kernel_max_abs_root_check']=float(max(abs(r['mixture'][0]-r['first2_single_exact']) for r in rows))
    (DATA/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    for k in ['H2','KL']:print(k,result['primary'][k])
    print('source variance diagnostics',[(k,result['field'][k]['mean_ratio']['ratio']) for k in ['field_time_var','field_bank_var','density_bank_var','single_kernel_H2']])


def integrate_eight(field,polar,az):
    points,weights=original.rule(polar,az);src=field.reshape(-1,4);normal=np.log(single_z(np.linalg.norm(src,axis=-1)))
    result=np.zeros((2,2));pairs=list(combinations(range(8),2))
    for i in range(0,len(points),128):
        u,w=points[i:i+128],weights[i:i+128];values=src@u.T-normal[:,None];np.exp(values,out=values)
        means=values.reshape(2,2,8,1024,-1).mean(axis=3);p=means[[0,1],[0,1]];q=means[[0,1],[1,0]]
        d=p-q;ps=p.sum(axis=1);qs=q.sum(axis=1);node_scores=np.zeros((2,2,len(u)))
        for a,b in pairs:
            pp=(ps-p[:,a]-p[:,b])/6;qq=(qs-q[:,a]-q[:,b])/6;prod=d[:,a]*d[:,b]
            h=.5*prod/(np.sqrt(pp)+np.sqrt(qq))**2;k=prod*original.kl_weight(pp,qq)
            both=np.stack((h.mean(axis=0),k.mean(axis=0)))
            node_scores[0]+=both/28
            if a<4<=b:node_scores[1]+=both/16
        result+=node_scores@w
    return result


def eight_root(i):
    rank,new,old,_=read(i);field=np.concatenate((old,new),axis=2)
    scores=integrate_eight(field,16,24);fine=integrate_eight(field,24,32)
    db=np.zeros(2)
    if i in (0,12,23):
        for j,f in enumerate((old,new)):
            db[j]=abs(density_banks(f,16,24)['density_bank_var']-density_banks(f,10,16)['density_bank_var'])
    return dict(root=i,rank=rank,main=scores.tolist(),fine=fine.tolist(),three_root_density_var_grid_diff=db.tolist())


def eight(workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:rows=list(pool.map(eight_root,range(24)))
    vals=np.array([r['main'] for r in rows]);fv=np.array([r['fine'] for r in rows]);out={'rows':rows,'same_cost_experiment':False,
        'max_angular_mesh_change':np.max(abs(vals-fv),axis=0).tolist(),
        'three_root_density_var_grid_change_old_new':np.array([r['three_root_density_var_grid_diff'] for r in rows]).max(axis=0).tolist()}
    for i,scheme in enumerate(['all_28','old_new_16']):out[scheme]={key:summary(vals[:,i,j]) for j,key in enumerate(['H2','KL'])}
    (DATA/'eight.json').write_text(json.dumps(out,indent=2)+'\n');print({key:out[key]['H2'] for key in ['all_28','old_new_16']})


def figure():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    r=json.loads((DATA/'results.json').read_text());e=json.loads((DATA/'eight.json').read_text())
    fig,(a,b)=plt.subplots(1,2,figsize=(8.7,3.2),layout='constrained');c='#23576f'
    for j,x in enumerate([r['primary']['H2']['old'],r['primary']['H2']['new'],e['all_28']['H2']]):
        v=x['mean']*1e4;lo,hi=np.array(x['two_sided_95'])*1e4
        a.errorbar(v,j,xerr=np.array([[v-lo],[hi-v]]),fmt='o',color=c,capsize=3)
    a.axvline(0,color='.65',lw=.7);a.axvline(r['budget']*1e4,color='#be5a30',ls='--',label='Per-chord budget');a.legend(frameon=False,fontsize=9)
    a.set_yticks(range(3),['Independent (4)','Coupled (4)','Combined (8)']);a.invert_yaxis();a.set_xlabel('Signed squared Hellinger estimate × 10⁴');a.set_title('24 ordinary Wilson roots',loc='left')
    for j,k in enumerate(['field_time_var','field_bank_var','density_bank_var']):
        s=r['field'][k]['mean_ratio'];v=s['ratio'];lo,hi=s['two_sided_95_working'];b.errorbar(v,j,xerr=np.array([[v-lo],[hi-v]]),fmt='o',color=c,capsize=3)
    b.axvline(1,color='.5',ls='--',lw=.8);b.set_xlim(0,1.06);b.set_yticks(range(3),['One sweep, source','1,024 sweeps, source','1,024 sweeps, density']);b.invert_yaxis();b.set_xlabel('Variance with coupling / original variance');b.set_title('Difference of the two distant slices',loc='left')
    for ax in (a,b):ax.spines[['top','right']].set_visible(False);ax.margins(y=.2)
    fig.savefig(DATA/'comparison.png',dpi=170);plt.close(fig)


if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('action',choices=['sample','analyze','eight','figure']);a.add_argument('--binary',type=Path)
    a.add_argument('--workers',type=int,default=8);p=a.parse_args()
    if p.action=='sample':sample(p.binary.resolve(),p.workers)
    elif p.action=='eight':eight(p.workers)
    elif p.action=='figure':figure()
    else:analyze(p.workers)
