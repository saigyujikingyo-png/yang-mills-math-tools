"""A separate seed interval with the original frozen readout."""
import generate,sys,argparse,numpy as np,math,json
from scipy.stats import t
import measure,subprocess as sp
p=generate.p
def build(exe):
    s=(generate.prior/'circle.cpp').read_text()
    s=s[:s.index('using Row=')]+(p/'read.inc').read_text()+'\n'+s[s.index('void run('):]
    assert s.count('9038117660017ULL')==s.count('(i%2?768:512)')==1
    s=s.replace('9038117660017ULL','93805254426407ULL').replace('(i%2?768:512)','4096')
    sp.run(['g++','-std=c++17','-ffp-contract=off','-O3','-I',generate.prior,'-x','c++','-','-o',exe],
           input=s.encode(),check=True)
def report():
    a=np.load(p/'starts.npz',allow_pickle=False)['rows']
    assert a.shape==(64,64,2,17) and np.isfinite(a).all()
    assert np.array_equal(a[:,:,0,[12,15,16]],a[:,:,1,[12,15,16]])
    x=np.stack([measure.table(row) for row in a[:,:,1].mean(1)])
    crit=t.isf(.05/6,31)
    out={}
    for j in (3,6,7):
        c,h=x[::2,j],x[1::2,j]
        def row(y):
            v=y.std(ddof=1)/np.sqrt(32)
            return dict(mean=y.mean(),se=v,lower=y.mean()-crit*v)
        cold,hot=row(c),row(h)
        out[measure.names[j]]=dict(cold=cold,hot=hot,
            diff_se=(hot['mean']-cold['mean'])/math.hypot(hot['se'],cold['se']))
    return measure.pretty(dict(critical=crit,results=out,risk=.05,physical_bound=False))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=0)
    a=ap.parse_args()
    if a.jobs:
        generate.build=build
        sys.stdout.buffer.write(generate.make(a.jobs))
    else:print(json.dumps(report(),indent=2,sort_keys=True))
