"""Untrusted search for witnesses. The independent verifier only uses +,-,*,/,
integer square roots and a positive atanh series. The search is optional.
"""
from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np
from boundcore import enclosure,measure


def witness(weights,delta):
    p=np.array(weights,float)
    p/=p.sum()
    root=np.sqrt(p)
    delta=F(delta)
    def perron(a):
        u,_,vt=np.linalg.svd(a,full_matrices=False)
        return abs(u[:,0]),abs(vt[0,:])
    x,y=perron(root)
    def solve(x,y):
        w=np.outer(x,y)/root
        t=np.log(w)
        a=t.min()-1.-float(delta)
        b=t.max()+1.
        for _ in range(64):
            m=(a+b)/2
            c=2*np.sum(p*np.maximum(0.,t-m))
            if c>float(delta):
                a=m
            else:
                b=m
        return np.exp(b),np.minimum(1.,np.exp(b-t))
    for _ in range(180):
        l,r=solve(x,y)
        u,v=perron(root*r)
        if max(abs(u-x).max(),abs(v-y).max())<1.e-14:
            break
        x,y=.75*x+.25*u,.75*y+.25*v
        x/=np.linalg.norm(x)
        y/=np.linalg.norm(y)
    l,r=solve(x,y)
    scale=10**14
    ix=lambda v:[max(1,round(float(z)*scale)) for z in v]
    positive=lambda z:str(F(min(scale,int(np.ceil(float(z)*scale))+8),scale))
    return dict(weights=weights,delta=str(delta),x=ix(x),y=ix(y),
                threshold=str(F(round(l*scale),scale)),
                damping=[[positive(z) for z in row] for row in r])


def examples():
    for tab in ([[9,1],[1,9]],[[2,8,1],[7,2,5]],[[93,7,4],[7,31,1],[4,1,8]],
                [[2301,2,2],[2,122,2],[2,2,1]]):
        for d in ("1/500","3/20","4/5"):
            yield witness(tab,d)


def verify(search=False):
    rows=json.loads(Path(__file__).with_name("witnesses.json").read_text())
    assert len(rows)==12
    out=[]
    for row in rows:
        lo,hi=enclosure(row)
        assert 0<lo and hi-lo<10**6
        out.append([lo,hi])
    if search:
        for row,(lo,hi) in zip(examples(),out,strict=True):
            a,b=enclosure(row)
            assert a<=hi and b>=lo and b-a<10**6
    # A falsification that does not depend on the solver.
    for broken in ("cost","zero","wrong_width"):
        row=dict(rows[0])
        if broken=="cost":
            row["delta"]="0"
        elif broken=="zero":
            row["x"]=[0,1]
        else:
            row["weights"]=[[4],[1]]
        try:
            measure(row)
        except ValueError:
            continue
        raise AssertionError("corrupt input accepted")
    return out


if __name__=="__main__":
    import sys
    if sys.argv[1:]==["--generate"]:
        print(json.dumps(list(examples()),indent=1))
    else:
        print(verify(search=True))
