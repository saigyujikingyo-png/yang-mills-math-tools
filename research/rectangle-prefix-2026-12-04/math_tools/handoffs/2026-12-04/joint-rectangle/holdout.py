"""Independent 4^3 x 224 outer-chain comparison, with all frozen raw anchors."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from extract import HERE, DAY, moments

def extract_224(folder):
    archive=DAY/'cyclic-transfer/trial.npz'
    assert sha256(archive.read_bytes()).hexdigest()=='7c940eff57d05d959474a7a85de5c2814e15087e4471ef45bb3123252593fe32'
    anchor=np.load(archive,allow_pickle=False)['frames'][:,:,0]
    rows=[]
    worst=0.
    for chain in range(72):
        buff=(folder/f'hold224-{chain}.bin').read_bytes()
        raw=np.frombuffer(buff,dtype='<f8').reshape(64,224,5,3)
        for j in range(4):
            for z,ia,ib in ((0,0,0),(1,0,1),(2,1,1),(3,1,1)):
                a,b=raw[:,:,ia,:],raw[:,:,ib,:]
                if z==3:a,b=a.mean(-1,keepdims=True),b.mean(-1,keepdims=True)
                y=.5*(a*np.roll(b,-j,axis=1)+b*np.roll(a,-j,axis=1)).mean((1,2))
                col=3*j+z if z!=3 else 19+j
                worst=max(worst,float(np.max(abs(y-anchor[chain,:,col]))))
        mat,components=moments(raw)
        rows.append(dict(chain=chain,sha256=sha256(buff).hexdigest(),matrix={k:t.tolist() for k,t in mat.items()},components=components))
    assert worst<2e-13
    return dict(period=224,side=4,chains=72,frames_per_chain=64,matched_raw_anchors=72*64*16,
                largest_absolute_anchor_error=worst,rows=rows)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path)
    p.add_argument('--compare',action='store_true')
    a=p.parse_args()
    obj=extract_224(a.folder)
    if a.compare:
        known=json.loads((HERE/'hold224.json').read_text())
        same=0
        for re,ra in zip(obj['rows'],known['rows']):
            same+=int(re['sha256']==ra['sha256'])
            for k in re['matrix']:np.testing.assert_allclose(re['matrix'][k],ra['matrix'][k],atol=5e-13,rtol=2e-10)
        print(same,'of 72 original stream hashes match; tested numeric portability separately')
        print('72 archived 224-slice chains and all fixed raw anchors compared')
    else:print(json.dumps(obj,separators=(',',':'),allow_nan=False))
