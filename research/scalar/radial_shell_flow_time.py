"""Slice Wilson-flow replay and independent-chain temporal spectrum analysis."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np
from scipy import stats


DATA=Path(os.environ.get('YM_RADIAL_FLOW_DIR',Path(__file__).with_name('radial_shell_flow_time_data')))


def validate_file(path,L):
    t=np.genfromtxt(path,delimiter=',',names=True)
    fields=('draw','t','denominator','both','B0','plaquette0','B1','plaquette1','B2','plaquette2')
    assert t.dtype.names==fields
    expected=[(b,k,den,int(b%8==2)) for b in range(2,128 if L==24 else 192,4)
              for k in range(L) for den in ((16,32) if b in (2,66) else (16,))]
    assert np.array_equal(np.array([t[k] for k in fields[:4]]).T,expected)
    for key in fields[4:]:
        active=t['both']==1 if key.endswith('2') else np.ones(len(t),dtype=bool)
        assert np.all((t[key][active]>0)&(t[key][active]<2)) and np.all(t[key][~active]==0)
    for i in (0,1,2):
        if L!=24:assert np.array_equal(t[f'B{i}'],t[f'plaquette{i}'])
    for key in ('B0','plaquette0'):
        ref=t[(t['denominator']==16)&np.isin(t['draw'],(2,66))];alt=t[t['denominator']==32]
        assert np.array_equal(ref[key],alt[key])
    return hashlib.sha256(path.read_bytes()).hexdigest()


def produce(binary,workers,resume=False):
    DATA.mkdir(exist_ok=True,parents=True)
    jobs=[(L,c) for c in range(12) for L in (24,16,12)]
    if resume:
        reused={};prefixes={};pending=[]
        for L,c in jobs:
            fn=DATA/f'L{L}_chain{c:02d}.csv';partial=fn.with_suffix('.tmp')
            if partial.exists():prefixes[partial.name]={'bytes':partial.stat().st_size,'sha256':hashlib.sha256(partial.read_bytes()).hexdigest()}
            if fn.exists():reused[fn.name]=validate_file(fn,L)
            else:pending.append((L,c))
        manifest=DATA/'resume_manifest.json'
        if not manifest.exists():
            with manifest.open('x') as f:json.dump({'reused':reused,'prior_partial':prefixes,'pending':pending},f,indent=2);f.write('\n')
        print('verified complete',len(reused),'untouched partial',len(prefixes),'to replay',len(pending),flush=True);jobs=pending
    def one(L,c):
        fn=DATA/f'L{L}_chain{c:02d}.csv';prior=fn.with_suffix('.tmp');partial=fn.with_suffix('.replay') if resume else prior
        if fn.exists() or partial.exists():raise FileExistsError(fn)
        with partial.open('xb') as stream:subprocess.run([str(binary),'run',str(L),str(c)],stdout=stream,check=True)
        validate_file(partial,L)
        if resume and prior.exists():assert partial.read_bytes().startswith(prior.read_bytes()),f'replay prefix differs for {fn.name}'
        os.link(partial,fn);partial.unlink();return L,c
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        runs=[pool.submit(one,*j) for j in jobs]
        for i,f in enumerate(as_completed(runs),1):print(i,'/',len(jobs),*f.result(),'elapsed',round(time.monotonic()-start,1),flush=True)


SOURCES=('B0','B1','B2','plaquette0','plaquette1','plaquette2')


def records(table,L,name,denom=16,part='all',audit=False):
    mask=table['denominator']==denom
    if name.endswith('2'):mask &= table['both']==1
    if audit:mask &= np.isin(table['draw'],[2,66])
    rows=table[mask];draws=np.unique(rows['draw']);f=rows[name].reshape(-1,L)
    assert np.array_equal(rows['t'].reshape(-1,L),np.broadcast_to(np.arange(L),f.shape))
    assert np.array_equal(rows['draw'].reshape(-1,L),np.broadcast_to(draws[:,None],f.shape))
    if part=='first':f=f[:len(f)//2]
    if part=='last':f=f[len(f)//2:]
    return f


def moments(f,center=.1):
    x=f-center;return x.mean(),np.array([(x*np.roll(x,-i,axis=1)).mean() for i in range(f.shape[1]//2+1)])


def root_stats(roots,L,ids):
    d=2 if L==24 else 1;volume=(L//d)**3;k=len(ids)
    mu=np.array([roots[i][0] for i in ids]);pair=(mu.sum()**2-mu@mu)/(k*(k-1));cc=volume*(np.mean([roots[i][1] for i in ids],axis=0)-pair)
    out={'mean':float(mu.mean()+.1)}
    for i,cn in enumerate(cc):
        out[f'C{i}']=cn;out[f'rho{i}']=cn/cc[0];
    for j in (1,2,3,4,5):
        if (j+1)*d>=len(cc):continue
        cm,z,cp=cc[(j-1)*d],cc[j*d],cc[(j+1)*d]
        out[f'difference{j}']=z-cp;out[f'curvature{j}']=cm+cp-2*z
        out[f'ratio{j}']=cp/z if z>0 else np.nan
        out[f'cosh{j}']=4*np.arccosh((cm+cp)/(2*z)) if z>0 and cm+cp>=2*z else np.nan
    return out


def jack(fn,ids):
    val=fn(ids);rep=[fn(np.delete(ids,j)) for j in range(len(ids))];q=stats.t.ppf(.975,len(ids)-1);result={}
    for key,y in val.items():
        z=np.array([r[key] for r in rep]);
        if not np.isfinite(y) or not np.all(np.isfinite(z)):result[key]=None;continue
        se=np.sqrt(len(ids)-1)*z.std();result[key]={'value':float(y),'se':float(se),'low':float(y-q*se),'high':float(y+q*se)}
    return result


def joint_time(roots,L):
    ids=np.arange(len(roots));d=2 if L==24 else 1
    def values(sub):
        r=root_stats(roots,L,sub)
        return np.array([r[f'C{i*d}'] for i in (2,3,4)])
    v=values(ids);z=np.stack([values(np.delete(ids,i)) for i in ids]);cov=(len(ids)-1)*np.cov(z.T,bias=True);q=stats.t.ppf(.975,len(ids)-1)
    def fieller(num,den):
        x=num@v;y=den@v;aa=y*y-q*q*(den@cov@den);bb=-2*(x*y-q*q*(num@cov@den));cc=x*x-q*q*(num@cov@num)
        disc=bb*bb-4*aa*cc;bounded=None if aa<=0 or disc<0 else [float((-bb-np.sqrt(disc))/(2*aa)),float((-bb+np.sqrt(disc))/(2*aa))]
        return {'poly_a_b_c':[float(aa),float(bb),float(cc)],'bounded_working_95':bounded}
    return {'C2_C3_C4':v.tolist(),'jackknife_covariance':cov.tolist(),'ratio_3_over_2':fieller(np.array([0,1,0]),np.array([1,0,0])),
            'cosh_argument_at_3':fieller(np.array([.5,0,.5]),np.array([0,1,0]))}


def forward_time_difference(fields,d):
    """Per-configuration centered-free Q at all common time separations, in circle order."""
    increments=np.roll(fields,-d,axis=1)-fields
    n=fields.shape[1]//d
    return -np.stack([(increments*np.roll(increments,-(j+1)*d,axis=1)).mean(axis=1)
                      for j in range(n)],axis=1)


def q_profile(tables,L,name,source):
    d=2 if L==24 else 1;n=L//d;amplitude=d**4 if name.startswith('plaquette') else 1
    factor=n**3*amplitude**2
    rows=[factor*forward_time_difference(records(t,L,name),d) for t in tables]
    means=np.stack([p.mean(axis=0) for p in rows]);profile=means.mean(axis=0);se=means.std(axis=0,ddof=1)/np.sqrt(len(rows))
    covariance=np.cov(means.T,ddof=1)/len(rows)
    q=stats.t.ppf(.975,len(rows)-1);q_family=stats.t.ppf(1-.05/(2*17),len(rows)-1)
    points={'value':profile.tolist(),'se':se.tolist(),'low':(profile-q*se).tolist(),'high':(profile+q*se).tolist(),
            'family_low':(profile-q_family*se).tolist(),'family_high':(profile+q_family*se).tolist()}
    def ck(j):
        pos=(j*d)%L;return source[f'C{min(pos,L-pos)}']['value']*amplitude**2
    second=np.array([ck(j)-2*ck(j+1)+ck(j+2) for j in range(n)])
    max_error=float(np.max(abs(second-profile)))
    sym=np.array([(-j-2)%n for j in range(n)])
    mirror=max(np.max(abs(x-x[:,sym])) for x in rows)
    zero=max(np.max(abs(x.sum(axis=1))) for x in rows)
    plain=records(tables[0],L,name);shift=np.linspace(-1.25,1.75,len(plain))[:,None]
    shift_error=float(factor*np.max(abs(forward_time_difference(plain+shift,d)-forward_time_difference(plain,d))))
    assert max((max_error,mirror,zero,shift_error))<3e-8
    return {'amplitude':amplitude,'quadratic_prefactor':factor,'period_in_ell':n,
            'common_forward_tau_by_ell':list(range(n//2-1)),'points':points,
            'chain_means':means.tolist(),'jackknife_covariance':covariance.tolist(),
            'audit':{'direct_vs_three_C':max_error,'reflection_on_each_frame':float(mirror),
                     'sum_over_circle_each_frame':float(zero),'arbitrary_per_frame_constant':shift_error}}


def stability(tables,L,name):
    ids=np.arange(12);d=2 if L==24 else 1;volume=(L//d)**3
    def prepare(part):
        f=[records(t,L,name,part=part) for t in tables]
        return [moments(x) for x in f],np.stack([volume*forward_time_difference(x,d).mean(axis=0) for x in f])
    def stats_for(inputs,sel):
        bases,qs=inputs;t=root_stats(bases,L,sel)
        return {k:t[k] for k in ['mean',f'C{2*d}',f'C{3*d}',f'C{4*d}']}|{'Q1':np.mean(qs[sel,1])}
    full=prepare('all');out={}
    for contrast,left,right in [('hot_minus_cold',ids[1::2],ids[::2]),('long_minus_short_burn',ids[ids%4>=2],ids[ids%4<2])]:
        a=jack(lambda s:stats_for(full,s),left);b=jack(lambda s:stats_for(full,s),right);out[contrast]={}
        for k in a:
            v=a[k]['value']-b[k]['value'];x=a[k]['se']**2;y=b[k]['se']**2
            se=np.sqrt(x+y);df=(x+y)**2/(x*x/(len(left)-1)+y*y/(len(right)-1));z=stats.t.ppf(.975,df)
            out[contrast][k]={'value':float(v),'se':float(se),'df':float(df),'low':float(v-z*se),'high':float(v+z*se)}
    early=prepare('first');late=prepare('last')
    def paired(sel):
        a=stats_for(late,sel);b=stats_for(early,sel);return {k:a[k]-b[k] for k in a}
    out['late_minus_early']=jack(paired,ids)
    return out


def analyze(L):
    paths=[DATA/f'L{L}_chain{c:02d}.csv' for c in range(12)]
    raw_hashes={p.name:validate_file(p,L) for p in paths}
    tabs=[np.genfromtxt(p,delimiter=',',names=True) for p in paths];ids=np.arange(12);d=2 if L==24 else 1
    groups={'cold':ids[::2],'hot':ids[1::2],'first_six':ids[:6],'last_six':ids[6:],'long_burn':ids[ids%4>=2],'short_burn':ids[ids%4<2]}
    result={'L':L,'beta':2.510363 if d==2 else 2.299188,'native_steps_per_ell':d,'raw_sha256':raw_hashes,
            'sources':{},'groups':{},'step_comparison':{},'joint_time':{},'Q':{},'stability':{}}
    for name in SOURCES:
        roots=[moments(records(t,L,name)) for t in tabs];out=jack(lambda subset:root_stats(roots,L,subset),ids);result['sources'][name]=out
        if name in ['B1','B2','plaquette1','plaquette2']:result['Q'][name]=q_profile(tabs,L,name,out)
        if name not in ['B1','B2','plaquette1','plaquette2']:continue
        result['joint_time'][name]=joint_time(roots,L);result['stability'][name]=stability(tabs,L,name)
        result['groups'][name]={};control=[f'C{i*d}' for i in (2,3,4)]+['ratio2','cosh3','mean']
        for k,subset in groups.items():
            local=jack(lambda sub:root_stats(roots,L,sub),subset);result['groups'][name][k]={key:local[key] for key in control}
        for part in ['first','last']:
            subroots=[moments(records(t,L,name,part=part)) for t in tabs];local=jack(lambda sub:root_stats(subroots,L,sub),ids)
            result['groups'][name][part+'_records']={key:local[key] for key in control}
        small=[records(t,L,name,16,audit=True) for t in tabs];large=[records(t,L,name,32,audit=True) for t in tabs]
        pairroots=[[moments(table) for table in run] for run in [small,large]]
        def difference(sub):
            x,y=[root_stats(a,L,sub) for a in pairroots];return {key:y[key]-x[key] for key in x}
        dx=jack(difference,ids);m1=np.stack(small);m2=np.stack(large);cross=jack(lambda sub:{'relative_mean':m2[sub].mean()/m1[sub].mean()-1},ids)
        result['step_comparison'][name]={'paired_32_minus_16':{key:dx[key] for key in ['mean']+[f'C{i*d}' for i in range(5)]},'relative_mean':cross['relative_mean'],
            'max_slice_relative':float(np.max(abs(m2/m1-1))),'max_slice_difference':float(np.max(abs(m2-m1)))}
    # Exact centering invariance of the original covariance estimator, G(τ)=G(L−τ), and direct/FFT equality.
    f=records(tabs[0],L,'B1');moms=[moments(records(t,L,'B1')) for t in tabs];shift=[moments(records(t,L,'B1'),center=1.5) for t in tabs];r=root_stats(moms,L,ids);s=root_stats(shift,L,ids)
    dev=max(abs(r[f'C{i}']-s[f'C{i}']) for i in range(L//2+1));x=f-.1;z=np.fft.ifft(abs(np.fft.fft(x,axis=1))**2,axis=1).real.mean(axis=0)/L
    err=float(np.max(np.abs(z[:L//2+1]-moments(f)[1])));assert dev<3e-10 and err<1e-13
    toy=np.array([[0,1,4,2,-1,3,0,5.]])
    assert np.array_equal(forward_time_difference(toy,1)[0,:4],[33/4,-15/8,-1/4,0])
    assert np.array_equal(forward_time_difference(toy,2)[0],[17/4,-1/2,17/4,-8])
    result['audit']={'centering_shift_max_C':float(dev),'fft_vs_direct_raw':err,'integer_circle':True}
    (DATA/f'results_L{L}.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for name in ['B1','B2']:
        t=result['sources'][name];print(L,name,[(key,None if t[key] is None else (round(t[key]['value'],7),round(t[key]['se'],7))) for key in ['mean']+[f'C{i*d}' for i in (0,1,2,3,4)]+['ratio2','cosh3']])
    return result


def figure():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(9,6.2),layout='constrained',sharey='row')
    for L,col,marker in [(12,'#244e73','o'),(24,'#ac5137','s'),(16,'#4f7350','^')]:
        inp=json.loads((DATA/f'results_L{L}.json').read_text());d=inp['native_steps_per_ell'];mx=L//(2*d);off={12:-.011,24:0,16:.011}[L]
        for colidx,name in enumerate(('B1','B2')):
            ax=axes[0,colidx]
            s=inp['sources'][name];pts=[s[f'rho{i*d}'] for i in range(mx+1)];x=np.arange(mx+1)/4+off
            ax.errorbar(x,[z['value'] for z in pts],yerr=[z['high']-z['value'] for z in pts],fmt=marker+'-',color=col,lw=1,markersize=3.5,capsize=2,label=f'{L}⁴, '+('fine' if L==24 else 'coarse'))
            q=inp['Q'][name];js=np.array(q['common_forward_tau_by_ell']);pts=q['points']
            vals=np.asarray(pts['value'])[js]*1000;err=(np.asarray(pts['high'])[js]-np.asarray(pts['value'])[js])*1000
            axes[1,colidx].errorbar(js/4+off,vals,yerr=err,fmt=marker+'-',color=col,lw=1,markersize=3.5,capsize=2)
    for ax,lab in zip(axes[0],('ℓ','2ℓ')):
        ax.set_title('Flow-time label $\\sqrt{8t}=$'+lab,loc='left');ax.set_yscale('symlog',linthresh=.012);ax.set_xlabel('Time separation × $T_c$')
    for ax in axes[1]:
        ax.set_yscale('symlog',linthresh=.75);ax.set_xlabel('First time separation × $T_c$')
    for ax in axes.flat:ax.axhline(0,lw=.65,color='.55');ax.spines[['top','right']].set_visible(False)
    axes[0,0].set_ylabel('Zero-momentum $C(k)/C(0)$');axes[0,0].legend(frameon=False,fontsize=8)
    axes[1,0].set_ylabel('Forward difference $10^3 Q$')
    fig.savefig(DATA/'temporal_profile.png',dpi=175);plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path);p.add_argument('--workers',type=int,default=8);p.add_argument('--resume',action='store_true');p.add_argument('L',nargs='?',type=int,choices=[12,16,24]);p.add_argument('--figure',action='store_true');a=p.parse_args()
    if a.resume and not a.run:p.error('--resume requires a replay binary')
    if a.run:produce(a.run.resolve(),a.workers,a.resume)
    if a.L:analyze(a.L)
    if a.figure:figure()
    if a.run is None and a.L is None and not a.figure:p.error('provide a replay binary or one completed geometry')
