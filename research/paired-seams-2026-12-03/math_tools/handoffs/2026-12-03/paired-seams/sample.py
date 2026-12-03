"""Old complete fields. The observed work is not a population overlap bound."""
import json
import numpy as np
from pathlib import Path
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
def report():
    a=np.loadtxt(here/'seams.csv',delimiter=',')
    assert a.shape==(2304,8)
    assert np.array_equal(a[:,0],np.repeat(np.arange(24),96))
    assert np.max(np.abs(a[:,5]-a[:,1]-a[:,2]))<1.e-9
    assert np.all(a[:,6:]>=0) and a[:,6].max()<2.e-14 and a[:,7].max()<5.e-12
    out={}
    for k,b in [('four_eight',a[:1536]),('six_six',a[1536:])]:
        cols={}
        for name,z in [('half_raw',b[:,1]),('half_tree',b[:,3]),
                       ('whole_raw',b[:,5]),('whole_tree',b[:,3]+b[:,4])]:
            score=-np.logaddexp(0.,-z)
            l=logsumexp(score)
            frac=np.exp(score.max()-l)
            means=z.reshape(-1,96).mean(1)
            x=[z.mean(),means.std(ddof=1)/np.sqrt(len(means)),z.max(),
               (l-np.log(z.size))/np.log(10),frac]
            cols[name]=[round(float(t),7) for t in x]
        out[k]=cols
    return dict(columns=['mean_log_weight','paired_chain_se','max_log_weight',
           'log10_empirical_barker','fraction_from_largest_frame'],rows=out)
if __name__=='__main__':print(json.dumps(report(),indent=2))
