"""Physical four-dimensional shell profiles, channel norms and the native zero-momentum mark."""
import argparse
from itertools import product
import json
import math
import os
from pathlib import Path
import subprocess

import numpy as np
from scipy import fft,stats
from numpy.polynomial.legendre import leggauss
from radial_shell_wilson_profile_run import CENTER,DATA,orbit_table,reduce_field

NAMES=('small','large','raw');PAIR=[(1,2),(2,3),(3,4),(4,5),(2,4),(4,6)]


def directions(p,a):
    z,w=leggauss(p);z=(z+1)/2;theta=2*np.pi*(np.arange(a)+.5)/a
    t,u,v=np.meshgrid(z,theta,theta,indexing='ij');c=np.sqrt(1-t);s=np.sqrt(t)
    return np.stack([c*np.cos(u),c*np.sin(u),s*np.cos(v),s*np.sin(v)],axis=-1).reshape(-1,4),np.repeat(w/(2*a*a),a*a)


def symbols_24(n,shapes,rmax):
    theta=2*np.pi*shapes/n;op={};pure_ax={};pure_diag={}
    for r in range(rmax+1):
        interp=np.cos(theta/2) if r%2 else np.ones_like(theta);cb=np.cos(r*theta/2)*interp;sb=np.sin(r*theta/2)*interp
        a=np.cos(r*theta).mean(axis=1);b=cb.prod(axis=1);coef=(a+2*b)/3
        vector=np.stack([(4*np.sin(r*theta[:,j])+16*sb[:,j]*cb[:,np.arange(4)!=j].prod(axis=1))/24 for j in range(4)],axis=-1)
        op[r]=(coef,vector);pure_ax[r]=a;pure_diag[r]=b
    return op,pure_ax,pure_diag


def interp_symbols(n,shapes,orbs,vec,rmax,p,a):
    points,weights=directions(p,a);nbin=len(shapes);modes=n**4;abs_v=abs(vec);sign=np.sign(vec)
    ib=np.arange(modes).reshape((n,)*4);reps=ib[tuple(shapes.T)];qval=(n//2+1)*orbs[:,None]+abs_v
    count=np.bincount(orbs);vc=np.bincount(qval.ravel(),minlength=nbin*(n//2+1));op={}
    for r in range(rmax+1):
        if r==0:op[r]=(np.ones(nbin),np.zeros((nbin,4)));continue
        pos=r*points;floor=np.floor(pos).astype(np.int32);fr=pos-floor;raw=np.zeros((5,modes))
        for bits in product((0,1),repeat=4):
            b=np.array(bits);idx=np.ravel_multi_index(((floor+b)%n).T,(n,)*4)
            w=weights*np.where(b,fr,1-fr).prod(axis=1);raw[0]+=np.bincount(idx,weights=w,minlength=modes)
            for j in range(4):raw[1+j]+=np.bincount(idx,weights=w*(2*points[:,j]),minlength=modes)
        scalar=np.bincount(orbs,weights=raw[0])/count
        sc=fft.fftn(scalar[orbs].reshape((n,)*4)).real.ravel()[reps]
        # Signed permutations act on the degree-one vector. At a Nyquist component reflection fixes the site.
        good=(abs_v>0)&(abs_v<n//2);weighted=raw[1:].T*sign*good
        table=np.bincount(qval.ravel(),weights=weighted.ravel(),minlength=len(vc))/np.maximum(1,vc)
        arr=(table[qval]*sign*good).T.reshape((4,)+(n,)*4)
        vc_sym=-fft.fftn(arr,axes=(-4,-3,-2,-1)).imag.reshape(4,-1)[:,reps].T
        assert abs(sc[0]-1)<5e-12 and np.max(abs(vc_sym[0]))<1e-14
        op[r]=(sc,vc_sym)
    return op


def kernels(n):
    shapes,orb,vec=orbit_table(n);rmax=6;d24,axis,diag=symbols_24(n,shapes,rmax)
    angular=interp_symbols(n,shapes,orb,vec,rmax,40,80);low=interp_symbols(n,shapes,orb,vec,4,24,48)
    obs={};centers={};
    for label,model in [('d24',d24),('sphere',angular),('coarse_sphere',low)]:
        for r in model:
            v0,v1=model[r];obs[f'{label}_point_{r}']=v0;obs[f'{label}_zvar_{r}']=v0*v0
            obs[f'{label}_vvar_{r}']=(v1*v1).sum(axis=1)/4
        for r,s in PAIR:
            if r not in model or s not in model:continue
            a,v=model[r];b,w=model[s];obs[f'{label}_zgram_{r}_{s}']=a*b
            obs[f'{label}_vgram_{r}_{s}']=(v*w).sum(axis=1)/4
    theta=2*np.pi*shapes/n
    for r in range(1,rmax+1):
        obs[f'axis_{r}']=axis[r];obs[f'diagonal_{r}']=diag[r];obs[f'axis_minus_diag_{r}']=axis[r]-diag[r]
        # Exact integer sphere, counting oriented displacements (including the two equal antipodes at n/2).
        lattice=np.array([x for x in product(range(-r,r+1),repeat=4) if sum(z*z for z in x)==r*r]);centers[r]=len(lattice)
        obs[f'integer_{r}']=np.cos(theta@lattice.T).mean(axis=1)
    keys=list(obs);coef=np.stack([obs[k] for k in keys],axis=1)
    return keys,coef,centers,(d24,angular,low)


def dev_check(n,shapes,orb,vec):
    # Compare analytic orbit-symbols to genuine sums over two shell fields in position space.
    rng=np.random.default_rng(267311+n);x=rng.normal(size=(n,)*4);P=(abs(fft.fftn(x))/x.size)**2
    spec=np.bincount(orb,weights=P.ravel());d24,_,_=symbols_24(n,shapes,4);axes=tuple(range(4));syms={}
    for r in (2,4):
        a=np.zeros_like(x);v=np.zeros((4,)+x.shape)
        for j in axes:
            for s in [-1,1]:
                shift=np.zeros(4,dtype=int);shift[j]=r*s;tmp=np.roll(x,-shift,axis=axes);a+=tmp/24;v[j]+=2*s*tmp/24
        for dt in product((-1,1),repeat=4):
            dir=np.array(dt);tmp=np.roll(x,-r*dir//2,axis=axes);a+=tmp/24
            for j in range(4):v[j]+=dir[j]*tmp/24
        syms[r]=(a,v)
    z=np.mean(syms[2][0]*syms[4][0]);v=np.mean(syms[2][1]*syms[4][1]);a0,x0=d24[2];a1,x1=d24[4]
    err=max(abs(z-spec@(a0*a1)),abs(v-spec@((x0*x1).sum(axis=1)/4)));assert err<1e-12
    return float(err)


def read_inputs(L,keys,coef,part):
    timed=[];means=[];spectra=[];warm=[]
    for c in range(12):
        with np.load(DATA/f'L{L}_chain{c:02d}.npz') as d:
            count=len(d['metadata']);ids=slice(None) if part=='all' else (slice(0,count//2) if part=='first' else slice(count//2,None))
            planes=d['planes'][ids];p=d['orbit_power'][ids].mean(axis=0);means.append(planes.mean(axis=(0,3)))
            spectra.append(p@coef);w=planes[:,0];v=planes[:,-1];n=w.shape[-1];timed.append(np.stack([.5*((w*np.roll(v,-j,axis=-1)).mean(axis=(0,2))+(v*np.roll(w,-j,axis=-1)).mean(axis=(0,2))) for j in range(n//2+1)],axis=-1))
        w=np.loadtxt(DATA/f'L{L}_chain{c:02d}_warm.csv',delimiter=',',skiprows=1);warm.append(w[:,-1].tolist())
    return np.array(means),np.array(spectra),np.array(timed),warm


def calculate(m,p,w,alpha,n,keys,ids):
    # means: root, subgrid, mark; one full chain deletion also removes every crossed product.
    k=len(ids);mu=m[ids];pair=(mu.sum(axis=0)**2-(mu*mu).sum(axis=0))/(k*(k-1));mu2=pair.mean(axis=0)
    a=mu[:,0];b=mu[:,-1];wallmu=(a.sum(axis=0)*b.sum(axis=0)-(a*b).sum(axis=0))/(k*(k-1))
    agg=p[ids].mean(axis=0)-mu2[:,None]*alpha;wall=n**3*(w[ids].mean(axis=0)-wallmu[:,None])
    vals={key:agg[:,j] for j,key in enumerate(keys)}
    with np.errstate(invalid='ignore',divide='ignore'):
        for name in ['d24','sphere','coarse_sphere']:
            for r,s in PAIR:
                for j,l in [(0,'z'),(1,'v')]:
                    prefix=f'{name}_{l}gram_{r}_{s}'
                    if prefix not in vals:continue
                    den=vals[f'{name}_{l}var_{r}']*vals[f'{name}_{l}var_{s}'];corr=vals[prefix]/np.sqrt(den)
                    vals[f'{name}_rho{j}_{r}_{s}']=corr;vals[f'{name}_slope{j}_{r}_{s}']=-4*np.log(corr)/(s-r)
            for r in range(1,7):
                if f'{name}_point_{r}' in vals:
                    vals[f'{name}_point_ratio_{r}']=vals[f'{name}_point_{r}']/vals[f'{name}_point_0']
        for j in range(n//2+1):vals[f'wall_{j}']=wall[:,j]
        for j in range(1,n//2):
            vals[f'wall_log_{j}']=4*np.log(wall[:,j]/wall[:,j+1])
            vals[f'wall_cosh_{j}']=4*np.arccosh((wall[:,j-1]+wall[:,j+1])/(2*wall[:,j]))
    vals['field_mean']=mu.mean(axis=(0,1))+CENTER
    return vals


def summarize(m,p,w,alpha,n,keys,ids):
    vals=calculate(m,p,w,alpha,n,keys,ids);reps=[calculate(m,p,w,alpha,n,keys,np.delete(ids,j)) for j in range(len(ids))];out={};t=stats.t.ppf(.975,len(ids)-1)
    for key,v in vals.items():
        z=np.stack([r[key] for r in reps]);entry={}
        for j,mark in enumerate(NAMES):
            if not np.isfinite(v[j]) or not np.isfinite(z[:,j]).all():entry[mark]=None;continue
            s=z[:,j].std()*np.sqrt(len(ids)-1);entry[mark]=dict(value=float(v[j]),se=float(s),lower=float(v[j]-t*s),upper=float(v[j]+t*s))
        out[key]=entry
    return out


def snapshot_check(L):
    n=12 if L==24 else L;shapes,orb,vec=orbit_table(n);max_power=0.;max_plane=0.;max_center=0.;d24,_,_=symbols_24(n,shapes,4)
    for c in range(12):
        with np.load(DATA/f'L{L}_chain{c:02d}_fields.npz') as f,np.load(DATA/f'L{L}_chain{c:02d}.npz') as s:
            for key in f.files:
                d=int(key[4:]);x=f[key].astype(float)-CENTER;P=(abs(fft.fftn(x,axes=(-4,-3,-2,-1)))/n**4)**2;bin=np.stack([np.bincount(orb,weights=z.ravel()) for z in P.mean(axis=0)])
                max_power=max(max_power,float(np.max(abs(bin-s['orbit_power'][d]))));max_plane=max(max_plane,float(np.max(abs(x.mean(axis=(-3,-2,-1))-s['planes'][d]))))
                if c==0:
                    avg=[]
                    for j in range(4):
                        for sg in (-1,1):avg.append((x*np.roll(x,2*sg,axis=2+j)).mean(axis=(0,2,3,4,5)))
                    for dr in product((-1,1),repeat=4):avg.append((x*np.roll(x,dr,axis=(2,3,4,5))).mean(axis=(0,2,3,4,5)))
                    max_center=max(max_center,float(np.max(abs(np.mean(avg,axis=0)-bin@d24[2][0]))))
    assert max(max_power,max_plane,max_center)<2e-12
    return dict(raw_power=max_power,plane=max_plane,real_space_center_shell=max_center)


def analyze(L):
    n=12 if L==24 else L;keys,coef,counts,models=kernels(n);shapes,orb,vec=orbit_table(n);audit=dev_check(n,shapes,orb,vec);ids=np.arange(12)
    m,p,w,warm=read_inputs(L,keys,coef,'all');primary=summarize(m,p,w,coef[0],n,keys,ids)
    keep=['d24_rho0_2_4','d24_rho1_2_4','sphere_rho0_2_4','sphere_rho1_2_4','d24_point_2','d24_point_4','wall_2','wall_3','wall_4','field_mean']
    out={'L':L,'common':n,'integer_shell_counts':counts,'beta':2.510363 if L==24 else 2.299188,'moments':primary,
         'position_space_test':audit,'snapshot_test':snapshot_check(L),'warm':warm,'groups':{},'chain_moments':{}}
    groups={'first_six':ids[:6],'last_six':ids[6:],'hot':ids[ids%2==1],'cold':ids[ids%2==0],'long_burn':ids[ids%4>=2],'short_burn':ids[ids%4<2]}
    for k,sel in groups.items():
        dic=summarize(m,p,w,coef[0],n,keys,sel);out['groups'][k]={j:dic[j] for j in keep}
    for part in ['first','last']:
        mm,pp,ww,_=read_inputs(L,keys,coef,part);dic=summarize(mm,pp,ww,coef[0],n,keys,ids)
        out['groups'][part+'_records']={j:dic[j] for j in keep}
    for j in ['d24_zgram_2_4','d24_zvar_2','d24_zvar_4','sphere_zgram_2_4']:
        out['chain_moments'][j]=p[:,:,keys.index(j)].tolist()
    out['chain_moments']['centered_field_means']=m.tolist()
    out['support']=support_audit(L,n,shapes,orb,vec,models)
    (DATA/f'results_L{L}.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for k in keep:print(L,k,primary[k]['small'])
    return out


def support_audit(L,n,shapes,orb,vec,models):
    # Decompose C(2,4) before taking any ratio. All weights for the constant mode are positive.
    counts=np.bincount(orb);reps=np.ravel_multi_index(shapes.T,(n,)*4);weights={};meta={};a=abs(vec)
    for modelname,model in zip(['d24','sphere'],models[:2]):
        kr,ks=model[2][0],model[4][0];raw=fft.ifftn((kr*ks)[orb].reshape((n,)*4)).real.ravel()
        assert min(raw)>-1e-13 and abs(raw.sum()-1)<1e-12
        white=float((counts*kr*ks).sum()/np.sqrt((counts*kr*kr).sum()*(counts*ks*ks).sum()))
        for s in (1,2):
            contact=(a.max(axis=1)<=s);shared=np.zeros(n**4,bool)
            for d in range(4):shared|=(a[:,d]<s)&np.all((a[:,np.arange(4)!=d]==0)|(a[:,np.arange(4)!=d]==s),axis=1)
            masks={'all':np.ones(n**4,bool),'shared_link':shared,'touch':contact,'separated':~contact}
            for name,mask in masks.items():
                key=f'{modelname}_{s}_{name}';coef=fft.fftn((raw*mask).reshape((n,)*4)).real.ravel()[reps];weights[key]=coef
                meta[key]={'weight':float(np.sum(raw[mask])),'white_rho0_2_4':white}
    keys=list(weights);coef=np.stack([weights[k] for k in keys],axis=1);mu,power,_,_=read_inputs(L,keys,coef,'all');ids=np.arange(12)
    def evaluate(sub):
        nsub=len(sub);m=mu[sub];sub_mean=((m.sum(axis=0)**2-(m*m).sum(axis=0))/(nsub*(nsub-1))).mean(axis=0);v=power[sub].mean(axis=0)-sub_mean[:,None]*coef[0];vals={}
        for i,key in enumerate(keys):
            mark=int(key.split('_')[1])-1;vals[key]=v[mark,i]
        for key in keys:
            if not key.endswith('_all'):vals[key+'_fraction']=vals[key]/vals['_'.join(key.split('_')[:2])+'_all']
        return vals
    v=evaluate(ids);reps=[evaluate(np.delete(ids,i)) for i in ids];err={k:float(np.sqrt(11)*np.std([x[k] for x in reps])) for k in v}
    return {'geometry':meta,'connected':{k:{'value':v[k],'se':err[k]} for k in v}}


def pilot(binary):
    from radial_shell_pilot import wilson_pilot
    folder=Path(__file__).with_name('mixed_paired_cover_probe_data');n=12;keys,coef,_,_=kernels(n);_,orb,_=orbit_table(n);mm=[];pp=[];ww=[]
    for c in range(8):
        bm=[];bp=[];bw=[]
        for d in (16,48):
            a=subprocess.run([str(binary),'archive',str(folder/f'chain{c}_draw{d}.f32')],capture_output=True,check=True)
            maps=np.frombuffer(a.stdout,dtype='<f4').reshape(1,3,12,12,12,12)
            assert np.array_equal(maps[:,:,:6],maps[:,:,6:]);v,sp,plane=reduce_field(maps,orb);bm.append(plane.mean(axis=-1));bp.append(sp@coef)
            w=plane[0];bw.append(np.stack([(w*np.roll(w,-j,axis=-1)).mean(axis=1) for j in range(7)],axis=-1))
        mm.append(np.mean(bm,axis=0));pp.append(np.mean(bp,axis=0));ww.append(np.mean(bw,axis=0))
    vals=summarize(np.array(mm),np.array(pp),np.array(ww),coef[0],n,keys,np.arange(8))
    out={'geometry':'12^3 x 6; time has been repeated in the analysis array only','chains':8,'draws_per_chain':2,
         'same_cube_mark':vals,'original_clover':wilson_pilot(folder)}
    (DATA/'original_pilot.json').write_text(json.dumps(out,indent=2)+'\n');print('original pilot',out['original_clover']['estimates']['all_24'],'same cube mark',vals['d24_point_2']['small'])


def figure():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,(a,b)=plt.subplots(1,2,figsize=(9.2,3.6),layout='constrained')
    for L,col,style,shift in [(12,'#225471','o-',-.025),(24,'#b55329','s-',0),(16,'#68834b','^-',.025)]:
        r=json.loads((DATA/f'results_L{L}.json').read_text());m=r['moments'];rs=np.arange(1,6)
        vals=[m[f'sphere_point_ratio_{s}']['small'] for s in rs];ax=np.array([x['value'] for x in vals]);err=[x['upper']-x['value'] for x in vals]
        lab=f'{L}⁴, '+('fine' if L==24 else 'coarse');a.errorbar(rs/4+shift/3,ax,yerr=err,fmt=style,color=col,ms=4,lw=1,label=lab,capsize=2)
        xy=np.arange(1,5);rv=[m[f'sphere_rho0_{j}_{j+1}']['small'] for j in xy];b.errorbar(xy/4+shift/3,[x['value'] for x in rv],yerr=[x['upper']-x['value'] for x in rv],fmt=style,color=col,ms=4,lw=1,capsize=2)
    a.set_yscale('symlog',linthresh=.0004);a.axhline(0,color='.55',lw=.65);a.set_xlabel('Radius × $T_c$');a.set_ylabel('Centre–sphere correlation / point variance');a.legend(frameon=False,fontsize=8);a.set_title('Compact scalar to the sphere',loc='left')
    b.set_xlabel('Inner radius × $T_c$');b.set_ylabel('Normalized sphere–sphere correlation');b.set_title('Fixed thickness $0.25/T_c$, degree zero',loc='left')
    for axis in (a,b):axis.spines[['top','right']].set_visible(False)
    fig.savefig(DATA/'shell_profile.png',dpi=175);plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('L',nargs='?',type=int,choices=[12,16,24]);p.add_argument('--pilot',type=Path);p.add_argument('--figure',action='store_true');a=p.parse_args()
    if a.L:analyze(a.L)
    if a.pilot:pilot(a.pilot.resolve())
    if a.figure:figure()
    if not (a.L or a.pilot or a.figure):p.error('select a positive Wilson geometry, --pilot or --figure')
