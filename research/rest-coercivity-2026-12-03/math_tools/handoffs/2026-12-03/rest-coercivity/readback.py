"""Independent read of the 224-layer raw time matrix and the stage-265 budget."""
from pathlib import Path
import json
from statistics import mean, stdev
import numpy as np
from scipy.stats import t

root = Path(__file__).resolve().parents[4]
day = Path(__file__).resolve().parent.parent
with np.load(day/'cyclic-transfer/trial.npz',allow_pickle=False) as f:
    data = f['frames']
    assert data.shape == (72,64,2,23)
    for averages, known in zip(data.mean(axis=(0,1)), (.0017673781199655,.0017740696555636)):
        gram = averages[:12].reshape(4,3)
        loss = gram[:2]-gram[2:]
        m0,m1 = loss[:,0]
        c0,c1 = loss[:,1]
        q = loss[0,2]-(averages[19]-averages[21])-c0*c0/m0
        b = c1-c0*m1/m0
        assert abs(b-known) < 1e-14 and .128 < q < .13
        print('224 layers: signed residual, cost, square gain', b, q, b*b/q)
a,b = [json.loads((root/'scalar'/('mixed_paired_spatial_resumed_'+k+'.json')).read_bytes())
       for k in ('discrimination','remainder')]
assert len(a['roots']) == len(b['roots']) == 24 and a['budget'] == b['budget']
values=[]
for i,(x,y) in enumerate(zip(a['roots'],b['roots'])):
    assert x['root'] == y['root'] == i and x['rank'] == y['rank']
    values.append(mean(x['fine']['full']['coupled_weight_2']['linear'])+
                  mean(y['fine']['full']['coupled_weight_2']['residual_upper']))
upper=mean(values)+stdev(values)/24**.5*t.ppf(.95,23)
assert abs(upper-.0001644728700850)<1e-15
print('stage 265: working upper and ratio',upper,upper/a['budget'])

