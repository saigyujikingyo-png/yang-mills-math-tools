"""Same-action endpoint budgets. No additional chains. Pair chain 2k with 2k+1."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import tempfile
from math import factorial
import subprocess as sp
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.special import betaincinv
from scipy.fft import fftn,ifftn
from scipy.stats import t

BASE=Path(__file__).resolve().parent
AX=BASE.parent/'axis-orbit'
sys.path.insert(0,str(AX))
from orbit import scores,features

CONFIG=json.loads((AX/'m6.json').read_text())['config']
RAW=[x.split()[0] for x in (AX/'raw.sha256').read_text().splitlines()]
FROZEN=np.loadtxt(AX/'chains.csv',delimiter=',').reshape(32,384,6)


def read(raw,j):
    if hashlib.sha256(raw).hexdigest()!=RAW[j]:
        raise ValueError(f'chain {j}: original bytes differ')
    a=np.frombuffer(raw,dtype='<f4').reshape(384,2,2169)
    assert np.all(a[:,:,0]==np.arange(384)[:,None]) and np.all(a[:,:,2]-a[:,:,1]==3)
    paired_obs=a[:,:,3:].reshape(-1,2,1083)
    return features(paired_obs),paired_obs[:,:,-3:].astype(float)


def spectral(h,hp,alpha,ref,n=128):
    """Rank-one dual on an orientation orbit, padded for the continuous root parameter."""
    v=np.sqrt(ref)
    r=hp/h
    lo,hi=np.sqrt(r.min()),np.sqrt(r.max())
    grid=np.linspace(lo,hi,n+1)[:,None]
    z=2*(1-v/grid)*(r[None,:]-v*grid)
    offset=alpha/h[None,:]-z
    for k in (1e-5,4e-5,.00016,.00064):
        test=k+offset
        if test.min()>1e-10 and alpha*np.max(np.mean(1/test,axis=1))<1-1e-10:
            return k+v*((hi-lo)/n)**2/(2*lo)+1e-12
    return np.inf


def paired(own,cross,alpha,ref=1.,adapt=False):
    """Average over simultaneous orbits BEFORE taking maxima. h and h' are pointwise normalized."""
    g=np.exp(own/2)
    h=g/g.mean(axis=1,keepdims=True)
    gp=np.exp(cross/2)
    hp=gp/gp.mean(axis=1,keepdims=True)
    r=hp/h
    dh=1-1/h[:,0]
    m=r.min(axis=1)
    den=np.sqrt(m)+np.sqrt(ref)
    rho=(h*hp).sum(axis=1)/(h*h).sum(axis=1)
    delta=hp-rho[:,None]*h
    s=np.sqrt((h*delta**2).mean(axis=1))
    k=np.maximum(1,np.sqrt(rho/ref))*np.abs(np.sqrt(hp)-np.sqrt(rho[:,None]*h)).max(axis=1)+s/den
    tau=np.abs(rho-ref)/den
    good=2*k*k<alpha
    upper=2*(np.sqrt(r[:,0])-np.sqrt(ref))**2
    cap=np.full(len(h),np.inf)
    cap[good]=2*tau[good]**2*alpha/(alpha-2*k[good]**2)
    # This flag is orbit measurable. Choosing min(cap,upper) on the observed orientation fails.
    good &= cap <= .001
    bound=np.where(good,cap,upper)
    result=dict(D=dh,ratio=r[:,0],good=good.astype(float),fallback=np.where(good,0.,upper),
                anchor=upper,root=bound,net=(1-alpha)*dh+bound)
    if adapt:
        mask=cap>1e-4
        for i in np.flatnonzero(mask):
            cap[i]=min(cap[i],spectral(h[i],hp[i],alpha,ref))
        ok=cap<=.001
        cost=np.where(ok,cap,upper)
        result.update(spectral_good=ok.astype(float),spectral_fallback=np.where(ok,0.,upper),
                      spectral_root=cost,spectral_net=(1-alpha)*dh+cost)
    return result


def extra_multiplier(shape):
    degree=6*2**sum(i>0 for i in shape)
    for v in set(shape):
        degree//=factorial(shape.count(v))
    return {1:0.,6:0.,8:.042,12:.098,24:.182,48:.254}[degree]


FREQ=np.array([0,1,2,3,2,1])
EXTRA=np.array([extra_multiplier(tuple(FREQ[list(p)])) for p in np.ndindex((6,6,6))]).reshape(1,6,6,6)


def charge(lines,score,f):
    # Even centre flips on the second slice preserve the product of the three signs.
    parity=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],dtype=float)
    prod=lines[:,0]*lines[:,1]
    h=np.exp(.5*prod@parity.T)
    d=1-h.mean(axis=1)/h[:,0]
    combined=score+(1-score)*d
    a=np.exp(f/2)
    a/=a.mean(axis=1,keepdims=True)
    e=ifftn(EXTRA*fftn(a.reshape(-1,6,6,6),axes=(1,2,3)),axes=(1,2,3))
    assert np.abs(e.imag).max()<1e-12
    e=e.real.reshape(-1,216)
    assert np.abs(e.mean(axis=1)).max()<1e-13
    maximum=np.maximum(e.max(axis=1),1e-12)
    def add(base):
        return np.minimum(1.,base/maximum)*e[:,0]/a[:,0]
    shell=.329*score+add(.329)
    refined=.329*score+.215*(combined-score)+add(.114)
    return dict(D_F=d,D_GxF=combined,overlap=score*d,increment=combined-score,
                weighted=.329*score+.215*(combined-score),raw_winding=prod.mean(axis=1),
                shell=shell,shell_and_centre=refined,joint_extra=refined-shell,
                clip_rate=(maximum>.114).astype(float),linear_cost=score-refined,
                paired_cost=score-(.329*score+.215*(combined-score)+add(.024)))


def rows(j,first,second):
    a,la=first
    b,lb=second
    x=scores(a,CONFIG)
    y=scores(b,CONFIG)
    cross1=scores(np.stack((b[:,0],a[:,1]),axis=1),CONFIG)
    cross2=scores(np.stack((a[:,0],b[:,1]),axis=1),CONFIG)
    aa=paired(x,cross1,.329)
    bb=paired(y,cross2,.329)
    def chain(k,f,v):
        row=np.column_stack((np.full(384,k),np.arange(384),v['D'].reshape(384,2),f[:,0].reshape(384,2)))
        np.testing.assert_allclose(row,FROZEN[k],atol=4e-15,rtol=6e-14)
        # Recreate the exact original score convention and format.
        pay=-np.expm1((f-f[:,:1])/2).mean(axis=1).reshape(384,2)
        return ''.join(','.join([str(k),str(i)]+[format(v,'.14g') for v in [*pay[i],*row[i,4:]]])+'\n'
                       for i in range(384))
    csv=chain(j,x,aa)+chain(j+1,y,bb)
    out={k:float(.5*(aa[k].mean()+bb[k].mean())) for k in aa}
    direct=.5*(np.sqrt(aa['ratio'])-np.sqrt(bb['ratio']))**2
    out['direct_root']=float(direct.mean())
    out['direct_net']=out['direct_root']+.671*out['D']
    ca,cb=charge(la,aa['D'],x),charge(lb,bb['D'],y)
    out.update({k:float(.5*(ca[k].mean()+cb[k].mean())) for k in ca})
    # An independent check of the orientation convention at the level of the predictor.
    for move in [(2,1,4),(3,0,5)]:
        mod=a[:5].copy()
        mod[:,1]=np.roll(mod[:,1],tuple(-i for i in move),axis=(1,2,3))
        np.testing.assert_allclose(scores(mod,CONFIG)[:,0],x[:5,np.ravel_multi_index(move,(6,6,6))],atol=2e-12,rtol=0)
    for ref,tag in [(1.,'ref1'),(.995,'ref995'),(.996,'ref996')]:
        for alpha,group in [(.329,'coarse'),(.17,'fine_rule_on_coarse'),(1.,'invariant')]:
            adapt=ref==.995 and group in ('coarse','invariant')
            l=paired(x,cross1,alpha,ref,adapt)
            r=paired(y,cross2,alpha,ref,adapt)
            for key in ('good','fallback','root','net'):
                out[group+'_'+tag+'_'+key]=float((l[key].mean()+r[key].mean())/2)
            if adapt:
                for key in ('spectral_good','spectral_fallback','spectral_root','spectral_net'):
                    out[group+'_'+tag+'_'+key]=float((l[key].mean()+r[key].mean())/2)
    l=paired(x,cross1,.09,.995,True)
    r=paired(y,cross2,.09,.995,True)
    out['joint_root090']=float((l['spectral_root'].mean()+r['spectral_root'].mean())/2)
    out['joint_with_root']=out['paired_cost']+out['joint_root090']
    return dict(chain_pair=[j,j+1],values=out),csv


def summary(each):
    assert [row['chain_pair'] for row in each]==[[i,i+1] for i in range(0,32,2)]
    fields=each[0]['values'].keys()
    def summarize(k):
        ar=np.array([row['values'][k] for row in each])
        return [float('%.10g'%x) for x in [ar.mean(),ar.std(ddof=1)/4]]
    raw=FROZEN[:,:,2:4].mean(axis=(1,2))
    b=betaincinv(31/2,.5,.1)
    check=raw.mean()-np.sqrt(31*(1-b)/b)*raw.std(ddof=1)/np.sqrt(32)
    low=raw.mean()-t.ppf(.95,31)*raw.std(ddof=1)/np.sqrt(32)
    assert abs(check-low)<4e-12 and min(check,low)>.0038
    assert abs(low-.0038094055329013546)<5e-16
    return dict(frozen_event_lower=float('%.13g'%low),beta_inversion_check=float('%.13g'%check),
                n=16,unit='disjoint pairs of chains',
                retrospective='no confidence or joint criterion with a prefix estimate',
                mean_se={k:summarize(k) for k in fields})


def replay(raw,workers):
    with tempfile.TemporaryDirectory() as td:
        worker=None
        if not raw:
            # Keep the upstream C++ calibration output separate from the JSON report.
            code="from run import build;from pathlib import Path;import sys;build(Path(sys.argv[1]))"
            sp.run([sys.executable,'-B','-c',code,td],cwd=AX,check=True,stdout=sys.stderr)
            worker=Path(td)/'worker'
        def get(j):
            payload=(raw/f'm6-{j:02d}.f32').read_bytes() if raw else sp.check_output(
                [worker,'run','6',str(j)],stderr=sp.DEVNULL)
            return read(payload,j)
        def process(j):
            return rows(j,get(j),get(j+1))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            res=list(pool.map(process,range(0,32,2)))
    assert ''.join(csv for _,csv in res).encode()==(AX/'chains.csv').read_bytes()
    return [v for v,_ in res]


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--replay',action='store_true')
    p.add_argument('--raw',type=Path)
    p.add_argument('--jobs',type=int,default=3)
    p.add_argument('--create',action='store_true')
    args=p.parse_args()
    path=BASE/'pairs.json'
    if args.replay or args.raw:
        val=replay(args.raw,args.jobs)
        if args.create:
            path.write_text(json.dumps(val,indent=2,sort_keys=True)+'\n')
        else:
            assert val==json.loads(path.read_text())
    elif args.create:
        p.error('--create requires --replay or --raw')
    else:
        val=json.loads(path.read_text())
    print(json.dumps(summary(val),indent=2,sort_keys=True))
