"""Statistics on original observations, with optional old orbits or fixed-seed reconstruction."""
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import math,json,gzip,sys,subprocess as sp
import numpy as np
from scipy.stats import t
from scipy.fft import fftn,ifftn
from sectors import COST,mult

here=Path(__file__).resolve().parent
root=here.parents[3]
up=here.parent/'axis-orbit'
sys.path.insert(0,str(up))
import orbit

def describe(a):
    x=np.array(a,dtype=float)
    se=x.std(ddof=1)/math.sqrt(len(x))
    return {k:round(float(v),13) for k,v in dict(mean=x.mean(),se=se,lo=x.mean()-t.ppf(.95,len(x)-1)*se).items()}

def table(m,scores):
    h=np.exp(scores/2)
    mean=h.mean(axis=1)
    a=COST[m][6]/1000
    e=np.array([0 if not any(k) else (COST[m][mult(k)]/1000-a) for k in np.ndindex(6,6,6)]).reshape(6,6,6)
    z=ifftn(fftn(h.reshape(-1,6,6,6),axes=(1,2,3))*e,axes=(1,2,3))
    assert np.max(np.abs(z.imag))<1e-13
    z=z.real.reshape(-1,216)
    assert np.max(np.abs(z.mean(axis=1)))<1e-14
    # One common cap on this full orbit, never per shift.
    tau=a*mean/np.maximum(a*mean,z.max(axis=1))
    raw=a*(1-mean[:,None]/h)
    inc=tau[:,None]*z/h
    assert np.max(raw+inc)<=a+1e-14
    assert np.max(abs(((raw+inc)*h).mean(axis=1)))<1e-14
    # First 3 actual pairs: direct spatial convolution with rational Fourier kernel.
    kernel=np.rint(ifftn(e).real.ravel()*432000).astype(int)
    point=h[:3]@kernel/432000
    assert np.max(abs(point-z[:3,0]))<2e-15
    assert len(kernel)==216
    return np.column_stack((raw[:,0],inc[:,0],raw[:,0]+inc[:,0],tau<1))

def summarize(detail):
    a=np.array([x['chain_mean'] for x in detail])
    return dict(chains=len(a),baseline=describe(a[:,0]),added=describe(a[:,1]),combined=describe(a[:,2]),
                capped=int(sum(x['capped'] for x in detail)),pairs=int(sum(x['pairs'] for x in detail)),
                correlation=round(float(np.corrcoef(a[:,0],a[:,1])[0,1]),8))

def fields(m,i,blob,cfg,pin):
    assert sha256(blob).hexdigest()==pin
    raw=np.frombuffer(blob,dtype='<f4').reshape(-1,2,2169)
    assert len(raw)==(384 if m==6 else 256)
    assert np.all(raw[:,:,2]-raw[:,:,1]==m//2)
    s=orbit.scores(orbit.features(raw[:,:,3:].reshape(-1,2,1083)),cfg)
    v=table(m,s)
    frozen=-np.expm1((s-s[:,:1])/2).mean(axis=1)
    assert np.max(np.abs(v[:,0]-COST[m][6]*frozen/1000))<1e-14
    row=dict(chain=i,pairs=len(s),capped=int(v[:,3].sum()),
             chain_mean=[round(float(x),15) for x in v[:,:3].mean(axis=0)])
    return row,frozen,s[:,0]

def old(m):
    cfg=json.loads((up/f'm{m}.json').read_text())
    data=[]
    for ref in cfg['results']:
        i=ref['chain']
        assert i in cfg['config']['validation'] and i not in cfg['config']['training']
        z=(orbit.src/f'm{m}_chain{i:02d}.f32.gz').read_bytes()
        assert sha256(z).hexdigest()==ref['sha256']
        blob=gzip.decompress(z)
        row,orig,_=fields(m,i,blob,cfg['config'],sha256(blob).hexdigest())
        assert abs(orig.mean()-ref['orbit'])<1e-14
        data.append(row)
    assert len(data)==16
    return data

def new(jobs):
    from concurrent.futures import ThreadPoolExecutor
    from types import SimpleNamespace
    from unittest.mock import patch
    import run
    cfg=json.loads((up/'m6.json').read_text())['config']
    data=np.loadtxt(up/'chains.csv',delimiter=',').reshape(32,384,6)
    hashes=[line.split()[0] for line in (up/'raw.sha256').read_text().splitlines()]
    with TemporaryDirectory() as d:
        quiet=SimpleNamespace(run=lambda *a,**kw:sp.run(*a,stdout=sp.DEVNULL,**kw))
        with patch.object(run,'sp',quiet):
            exe=run.build(Path(d))
        def one(i):
            raw=sp.check_output([exe,'run','6',str(i)],stderr=sp.PIPE)
            row,orig,first=fields(6,i,raw,cfg,hashes[i])
            assert np.allclose(orig,data[i,:,2:4].ravel(),atol=6e-14,rtol=1e-13)
            assert np.allclose(first,data[i,:,4:6].ravel(),atol=6e-14,rtol=1e-13)
            return row
        with ThreadPoolExecutor(jobs) as pool:return list(pool.map(one,range(32)))

def frozen():
    a=np.loadtxt(up/'chains.csv',delimiter=',').reshape(32,384,6)
    assert np.all(a[:,:,0]==np.arange(32)[:,None]) and np.all(a[:,:,1]==np.arange(384))
    vals=[math.fsum(row[:,2:4].ravel())/768 for row in a]
    stats=describe(vals)
    ref=json.loads((up/'report.json').read_text())['stats']
    assert abs(stats['lo']-ref['lower95'])<1e-13
    return dict(stats=stats,frames=12288,pairs=24576,cold=describe(vals[::2])['mean'],hot=describe(vals[1::2])['mean'])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    if '--old' in sys.argv:
        print(json.dumps({str(m):old(m) for m in (6,12)},indent=2))
    elif '--seeds' in sys.argv:
        print(json.dumps(new(int(sys.argv[sys.argv.index('--seeds')+1])),indent=2))
    else:
        old_rows=json.loads((here/'old.json').read_text())
        new_rows=json.loads((here/'seeds.json').read_text())
        assert [row['chain'] for row in new_rows]==list(range(32))
        out=dict(frozen=frozen(),reused_coarse=summarize(new_rows),
                 previous={k:summarize(v) for k,v in old_rows.items()})
        assert abs(out['reused_coarse']['baseline']['lo']-.329*out['frozen']['stats']['lo'])<1e-13
        print(json.dumps(out,indent=2))
