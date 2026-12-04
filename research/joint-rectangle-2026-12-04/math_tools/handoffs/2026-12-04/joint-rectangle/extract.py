"""Extract per-chain signed moments from the original 64 replayed trajectories."""
from hashlib import sha256
from pathlib import Path
import argparse
import json
import numpy as np

HERE=Path(__file__).resolve().parent
DAY=HERE.parent.parent/'2026-12-03'
PIN='fb092c32a7e22175c2cd03d5298ee9b695f0f4de095e577ec6a08c7f11575ced'
MODES=('raw','original','six','six17')
DIMS=(96,288,5,3)
LAM=17/16

def project(x):
    return x-x.mean(axis=-1,keepdims=True)

def pair(a,b,j):
    return np.mean((a*np.roll(b,-j,axis=1)+b*np.roll(a,-j,axis=1))/2)

def moments(raw):
    m,r,dm,rm,rr=raw.transpose(2,0,1,3)
    m,r,dm,rm,rr=[project(o) for o in (m,r,dm,rm,rr)]
    out={v:[] for v in MODES}
    probes={}
    for j in range(7):
        z=pair(m,m,j),pair(m,r,j),pair(r,r,j)
        out['raw'].append(z)
        mo=z[0] if j==0 else pair(dm,m,j) if j==1 else pair(dm,dm,j)
        h=z[1] if j==0 else pair(dm,r,j)
        out['original'].append((mo,h,z[2]))
        for key,b in [('six',rr),('six17',rr-LAM*(rm-dm))]:
            if j==0:w=z
            elif j==1:w=(mo,(h+pair(m,b,j))/2,pair(r,b,j))
            else:w=(mo,pair(dm,b,j),pair(b,b,j))
            out[key].append(w)
        if j in (3,5):
            # Both arms and the correlation between the two lags survive aggregation.
            probes[j]=[pair(dm,rr,j),pair(dm,rm,j),pair(dm,dm,j)]
    return {v:np.asarray(t) for v,t in out.items()},[probes[j] for j in (3,5)]

def extract(where,arms,rectangles):
    source=DAY/'corner-team/seed32-evidence-chains.json'
    assert sha256(source.read_bytes()).hexdigest()==PIN
    up=json.loads(source.read_text())['runs']
    digests=json.loads((DAY/'arm-plaquette/streams.json').read_text())
    result={'beta':'2.299188','training':'historical reread, no independent new chains',
            'columns':['MM',"MR'","R'R'"],'runs':[]}
    for v,entry in zip((4,6),up):
        assert entry['side']==v and entry['period']==288 and len(entry['rows'])==32
        run={'side':v,'rows':[],'max_old_differences':[0]*4}
        for i,old in enumerate(entry['rows']):
            path=where/f'joint-{v}-{i}.bin'
            data=path.read_bytes()
            x=np.frombuffer(data,dtype='<f8').reshape(DIMS)
            matches=[0.,0.,0.,0.]
            if arms is not None:
                nm=f'arm-{v}-{i}.bin'
                a=(arms/nm).read_bytes()
                assert sha256(a).hexdigest()==digests[nm]
                a=np.frombuffer(a,dtype='<f8').reshape(96,-1)[:,7*288:].reshape(96,288,3,6)
                matches[0]=np.max(abs(x[:,:,0]-a[...,3]))
                matches[1]=np.max(abs(x[:,:,2]-a[...,5]))
            if rectangles is not None:
                r=np.fromfile(rectangles/f'R-{v}-{i}.bin',dtype='<f8').reshape(96,288,2,3)
                matches[2]=np.max(abs(r-x[:,:,:2]))
            obs,checks=moments(x)
            for mode,key in [('raw','raw'),('original','conditional')]:
                vals=np.array(old[key])
                target=np.column_stack((vals[:,0],vals[:,1],vals[:,2]-vals[:,3]))
                matches[3]=max(matches[3],np.max(abs(obs[mode]-target)))
            assert max(matches)<2e-13,(v,i,matches)
            run['max_old_differences']=np.maximum(run['max_old_differences'],matches).tolist()
            run['rows'].append(dict(chain=i,sha256=sha256(data).hexdigest(),matrix={k:t.tolist() for k,t in obs.items()},components=checks))
        result['runs'].append(run)
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('streams',type=Path)
    p.add_argument('--arms',type=Path)
    p.add_argument('--rectangles',type=Path)
    p.add_argument('--compare',action='store_true')
    args=p.parse_args()
    obj=extract(args.streams,args.arms,args.rectangles)
    if args.compare:
        ref=json.loads((HERE/'chains.json').read_text())
        same=0
        for run,old in zip(obj['runs'],ref['runs']):
            for row,n in zip(run['rows'],old['rows']):
                same+=int(row['sha256']==n['sha256'])
                for key in MODES:
                    np.testing.assert_allclose(row['matrix'][key],n['matrix'][key],atol=5e-13,rtol=2e-10)
        print(same,'of 64 original stream hashes match; tested numeric portability separately')
        print('64 original chains and all four signed estimators reproduced')
    else:
        print(json.dumps(obj,separators=(',',':'),allow_nan=False))

if __name__=='__main__':main()
