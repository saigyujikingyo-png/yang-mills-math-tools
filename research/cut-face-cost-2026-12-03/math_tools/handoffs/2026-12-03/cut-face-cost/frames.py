"""Exact dyadic re-read of the archived single-star thermal rows. Ratios are ratios of expectations."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from math import sqrt
import json,numpy as np
from budget import scaledI
P=Path(__file__).resolve().parent
def exact(v):return sum(map(Q.from_float,v))/len(v)
def mean(v):return sum(v)/len(v)
def se(v):
    a=mean(v)
    return sqrt(float(sum((x-a)**2 for x in v)/(len(v)*(len(v)-1))))
def ratio(y,x):
    a=mean(y)/mean(x)
    return a,se([(u-a*v)/mean(x) for u,v in zip(y,x)])
def row(data,L,ref):
    def ch(i,j):return [exact(a[:,i,j]) for a in data]
    g=ch(0,0);D=ch(3,1);Y=ch(0,1);W=ch(6,1)
    zl,zh,_=scaledI(Q('2.299188'))
    assert min(g)>0 and zh**6*mean(g)<1
    z6=zl**6
    r,rse=ratio(Y,g)
    a,ase=ratio(Y,W)
    diff=[(y-r*t)/mean(g)-x for y,t,x in zip(Y,g,W)]
    assert r/mean(W)==a/mean(g)==(a*z6)/(mean(g)*z6)
    q,qse=ratio(D,W)
    v={'original':[mean(W),se(W)],'deleted':[r,rse],
       'deleted_minus_original':[r-mean(W),se(diff)],'degree12_over_original':[q,qse],
       'thermal_M_sector':[z6*a,float(z6)*ase],
       'thermal_constant_sector':[z6*mean(g),float(z6)*se(g)]}
    for k,row in v.items():
        old=ref[k] if k=='thermal_constant_sector' else ref['M'][k]
        if L==6 and k=='deleted':
            # The upstream table first rounds SE of the numerator, then divides by mean(g).
            assert float('%.10g'%row[0])==old[0]
            assert float('%.10g'%row[1])==0.0001354595855
            assert float('%.10g'%(float('%.10g'%(row[1]*float(mean(g))))/float(mean(g))))==old[1]
        else:assert all(float('%.10g'%x)==y for x,y in zip(row,old)),(k,row,old)
    return dict(L=L,checks={k:[float('%.12g'%y) for y in w] for k,w in v.items()},
                 raw_zero_over_W1=float('%.12g'%a),
                 normalized_over_W1=float('%.12g'%(a/mean(g))),
                 wrong_mean_of_chain_ratios=float('%.12g'%mean([y/t for y,t in zip(Y,g)])))
def report():
    path=P.parent/'cut-balance/star.npz'
    assert sha256(path.read_bytes()).hexdigest()=='e7e101888a85a717746f8666f6fbb23982420c6ac8637f3bbe006f355de33e9b'
    old=json.loads((P.parent/'star-deletion/read.json').read_text())
    frames=np.load(path,allow_pickle=False)['frames']
    assert frames.shape==(2,32,96,7,16)
    return [row(f,L,r) for f,L,r in zip(frames,[4,6],old)]
if __name__=='__main__':print(json.dumps(report(),indent=2))
