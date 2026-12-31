"""Old frozen Wilson data, read only. No new confidence claim or equilibrium assumption."""
from pathlib import Path
import math
import json
import hashlib
import numpy as np
from scipy.stats import t
from fractions import Fraction as F


DATA=Path(__file__).resolve().parents[2]
LABEL=DATA/'2026-12-03/face-matching/labels.csv'
SOURCE=DATA/'2026-12-10/audit51/data.json'
sha=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
score=lambda q:round(q*10**12)


def disparity(h):
    n=int(h.sum())
    return sum(F(int(x-y)**2,2*n*int(x+y)) for x,y in zip(h.flat,h.swapaxes(0,1).flat) if x+y)


def rows(h):
    i,j,k=np.indices(h.shape)
    N=int(h.sum())
    a=1-F(2*int((h*i).sum()),3*N)
    b=1-F(2*int((h*j).sum()),3*N)
    c=1-F(2*int((h*k).sum()),3*N)
    one=(a-b)**2/(2*(1-c))
    three=disparity(h)
    assert a==c and one<=three
    return a,b,one,three


def parse(raw,n,d,aux):
    A=np.loadtxt(raw,delimiter=',',usecols=range(n),dtype=int).reshape(16,96,n)%8
    rank=np.array([j.bit_count() for j in range(8)])
    near=rank[A^np.roll(A,-d,axis=-1)]
    far=rank[A^np.roll(A,-n//2,axis=-1)]
    end=rank[np.roll(A,-d,axis=-1)^np.roll(A,-n//2,axis=-1)]
    assert n==4*d
    # The two spatial periods are equal in the archived comparison. The two times remain separate.
    assert np.all(np.stack([(far==j).sum((1,2)) for j in range(4)],axis=1)==aux['chains'][n//2-2])
    packed=16*near+4*far+end
    hist=np.stack([np.bincount(row.ravel(),minlength=64).reshape(4,4,4) for row in packed])
    hist=hist+hist.transpose(0,3,2,1)
    full=hist.sum(axis=0)
    a,b,w,v=rows(full)
    jk=np.array([[float(x) for x in rows(full-h)] for h in hist])
    # check the single-bit result without imposing sign balance on unsymmetrized data
    single=np.zeros((2,2,2),dtype=int)
    for digit in range(3):
        bit=(A>>digit)&1
        i=bit^np.roll(bit,-d,axis=-1)
        j=bit^np.roll(bit,-n//2,axis=-1)
        h=np.bincount((4*i+2*j+(i^j)).ravel(),minlength=8).reshape(2,2,2)
        single+=h+h.transpose(2,1,0)
    assert disparity(single)==w
    assert all((i+j+k)%2==0 for i,j,k in zip(*np.nonzero(full)))
    # Retrospective cross-evaluation. A predictor learnt in one half is scored in the other.
    def report(train,test):
        base=train+train.swapaxes(0,1)
        diff=train-train.swapaxes(0,1)
        return sum((F(2*int(z),int(b))-F(int(z)**2,int(b)**2))*int(r)
                    for z,b,r in zip(diff.flat,base.flat,test.flat) if b)/int(test.sum())
    def cross(c):
        A=c[::2].sum(axis=0)
        B=c[1::2].sum(axis=0)
        return (report(A,B)+report(B,A))/2
    x=cross(hist)
    jx=np.array([float(cross(np.delete(hist,[i,i+1],axis=0))) for i in range(0,16,2)])
    assert x<=v
    return dict(cross_score=score(x),pair_SE=int(score(np.sqrt(7)*jx.std())),
                n=n,step=d,cycles=A.shape[0]*A.shape[1],
                indices=['single_near','single_antipode','order_bit','order_three'],
                estimates=[score(x) for x in (a,b,w,v)],
                positivity_deficit=score(-math.log1p(-float(v))),
                jackknife_SE=[int(score(x)) for x in np.sqrt(15)*jk.std(axis=0)],
                histogram=[[int(i),int(j),int(k),int(full[i,j,k])] for i,j,k in zip(*np.nonzero(full))])


def check():
    aux=json.loads(SOURCE.read_text())
    assert sha(LABEL)==aux['sha'][-1]=='fcce8a1429e10d4e6bc9d639f23c3fb940da698181db4c4e444a25b8eedb1804'
    raw=LABEL.read_text().splitlines()
    assert len(raw)==3072
    r=np.array(aux['roots'])
    assert len(r)==24 and list(r[:,0])==list(range(24))
    y=(r[:,2:4]*.5+r[:,4:]).mean(axis=1)
    m=3457
    budget=(1-math.sqrt(.94636))/m
    up=y.mean()+t.ppf(.95,23)*y.std(ddof=1)/math.sqrt(24)
    assert abs(up-.00016447287008502)<1e-16 and up>20*budget
    return dict(prefix_265=dict(rows=len(y),chords=m,work_95=int(score(up)),required=score(budget),
                               whole_95=int(score(m*up)),input_sha256=sha(SOURCE)),
                scale='1e-12', input_sha256=sha(LABEL),
                old=[parse(raw[:1536],4,1,aux),parse(raw[1536:],8,2,aux)])


if __name__=='__main__':
    print(json.dumps(check(),sort_keys=True))
