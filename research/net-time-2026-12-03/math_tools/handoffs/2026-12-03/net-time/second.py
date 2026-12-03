"""Apply the frozen 40-chain rule to the other 64-chain archive without refitting."""
from pathlib import Path
import subprocess,sys,tempfile
import json,numpy as np
import collect
from net import read, D, Q, stat, down, price

def analyze64(path):
    raw=read(path)
    assert len(raw)==64
    stats={k:stat([v[k][0] for v in raw],raw[0][k][1]) for k in raw[0]}
    bounds={k:(Q(v[0],D),Q(v[1],D)) for k,v in stats.items()}
    groups=[{k:down(sum(v[k][0] for v in raw[r::2])/32) for k in stats} for r in (0,1)]
    return dict(rows=64,frame_count=64*56,tails=2*len(stats),student='17/5',
                columns_1e14=['lower','upper','mean down','SE up','thermal and numerical pad up'],
                bounds=stats,cold_hot_means_1e14=groups,certificate=price(bounds),
                status='follow-up, old seeds, 63 df, no continuum claim')

if __name__=='__main__':
    if len(sys.argv)>1:
        dest=Path(sys.argv[1])
        with tempfile.TemporaryDirectory() as d:
            exe=collect.build(Path(d))
            x=collect.collect(exe,0,64,int(sys.argv[2]),'../casimir-plane/box4.npz')
            if dest.exists():
                assert np.array_equal(np.load(dest,allow_pickle=False)['x'],x)
            else:
                np.savez_compressed(dest,x=x)
    else:print(json.dumps(analyze64(collect.here/'box.npz'),indent=2,sort_keys=True))
