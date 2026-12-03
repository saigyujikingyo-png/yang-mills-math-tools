"""Two raw channels of the existing circle-pins chains. All reported figures are retrospective."""
import hashlib
import json
from pathlib import Path
import numpy as np

data=Path(__file__).with_name('circles.csv')
def table():
    assert hashlib.sha256(data.read_bytes()).hexdigest()=='e55fa193b6f6032d53232d7882a3afaa17a4e1b5390070e1a970a17aaf547b9e'
    rows=np.loadtxt(data,delimiter=',')
    assert rows.shape==(13824,19)
    result={}
    for n in range(4,9):
        for d in range(2,n//2+1):
            v=rows[(rows[:,1]==n)&(rows[:,2]==d)].reshape(16,96,19)
            assert np.all(v[:,:,0]==np.arange(16)[:,None])
            for ix,bins,ntrials in [(3,8,n),(11,4,n*648)]:
                t=v[:,:,ix:ix+bins]
                assert np.all(t.sum(axis=2)==ntrials) and np.min(t)>=0
                hist=t.mean(axis=1)/ntrials
                if bins==4:
                    hist[:,1:3]=hist[:,1:3].mean(axis=1)[:,None]
                result[n,d,bins]=(63*hist+1/bins)/64
    return result

def kl(u,v):
    return u@np.log(u/v)

def calc(p,q,r):
    pp,qq,rr=[t.mean(axis=0) for t in (p,q,r)]
    cp=np.sqrt(pp*qq)
    end=-2*np.log(cp.sum())
    middle=2*kl(rr,cp/cp.sum())
    val=kl(rr,pp)+kl(rr,qq)
    assert abs(end+middle-val)<1.e-14
    moments=np.zeros(3)
    for u in (pp,qq):
        m=(rr+u)/2
        d=(rr-u)/(rr+u)
        moments+=np.array([m@(d**k) for k in (2,3,4)])
    s2,s3,s4=moments
    low=2*s2+2*s3/3
    assert low<=val+1.e-14 and val<=low+(24*2.510363)*s4+1.e-13
    def choose(source):
        return np.clip(np.log(r[:8].mean(axis=0)/source[:8].mean(axis=0)),-2.,2.)
    fp,fq=choose(p),choose(q)
    def heldout(p,q,r):
        return r@(fp+fq)-p@np.expm1(fp)-q@np.expm1(fq)
    v=heldout(p[8:],q[8:],r[8:])
    return dict(empirical=val,end_only=end,middle_correction=middle,lower_23=low,
                moments=moments.tolist(),heldout_avg=v.mean(),heldout_chain_se=v.std(ddof=1)/np.sqrt(8),
                heldout_each=v.tolist(),cold_avg=v[::2].mean(),hot_avg=v[1::2].mean(),
                training_witness_p=fp.tolist(),training_witness_q=fq.tolist())
def run():
    h=table()
    report={}
    for x,y in ((4,6),(4,8),(6,8)):
        for cells in (4,8):
            p,q=h[x,x//2,cells],h[y,y//2,cells]
            report[f'{x}-{y}-{cells}']=calc(p,q,h[(x+y)//2,x//2,cells])
            if (x,y)==(4,8):
                report[f'wrong-middle-{cells}']=calc(p,q,h[6,3,cells])
    return report

if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
