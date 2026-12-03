"""Project the time difference of the k=2 omission using the original 12 columns."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np


HERE=Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-03/common-k2"
J=(Q(1,64),Q(1,64))


def coefficients(t):
    """Coefficients for <Pt,(I-P)P(Pv-J)> - ||Pt||²/2 in frozen column order."""
    m,r=t
    a,b=J
    cross=(m*a,m*b+r*a,r*b)
    sq=(m*m,2*m*r,r*r)
    return (m,r,-m,-r,*(-c-g/2 for c,g in zip(cross,sq)),*cross,Q(0),Q(0))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def checks():
    n=0
    for p in ((Q(0),Q(1)),(Q(1,3),Q(4,5)),(Q(1,2),Q(1,2))):
        for R in ((Q(-1),Q(2)),(Q(0),Q(2))):
            M=(Q(0),Q(1))
            words=(M,R)
            v=(Q(2,3),Q(-1,5))
            def power(x,j):
                return tuple(s**j*w for s,w in zip(p,x))
            JW=tuple(J[0]*m+J[1]*r for m,r in zip(M,R))
            y=tuple(s*(s*b-j) for s,b,j in zip(p,v,JW))
            h=tuple((1-s)*w for s,w in zip(p,y))
            bcol=[dot(power(v,j),w) for j in (3,4) for w in words]
            gcol=[dot(power(words[i],j),words[k]) for j in (2,3) for i,k in ((0,0),(0,1),(1,1))]
            frame=bcol+gcol+[dot(v,power(v,j)) for j in (3,4)]
            for t in (J,(Q(0),Q(0)),(Q(1,5),Q(-2,7))):
                pt=power(tuple(t[0]*m+t[1]*r for m,r in zip(M,R)),1)
                row=dot(coefficients(t),frame)
                assert row==dot(pt,h)-dot(pt,pt)/2
                assert dot(h,h)/2-row==sum((x-y)**2 for x,y in zip(h,pt))/2
                for field_ratio in (Q(0),Q(1,2),Q(1)):
                    field=field_ratio*sum((1-s*s)*w*w for s,w in zip(p,y))
                    assert dot(y,h)>=field/2+row
                    n+=1
    return n


def report():
    with np.load(HERE/"fresh.npz",allow_pickle=False) as f:
        a=f["frames"][:,:,1,:]
    assert a.shape==(128,96,12)
    def chain_stats(vector):
        w=np.asarray(vector,float)
        chains=a.mean(axis=1)@w
        return {"mean":float(chains.mean()),"whole_chain_se":float(chains.std(ddof=1)/np.sqrt(len(chains)))}
    fixed=coefficients(J)
    cost=tuple([Q(0)]*4+[J[0]**2,2*J[0]*J[1],J[1]**2]+[Q(0)]*5)
    linear=tuple(x+y/2 for x,y in zip(fixed,cost))
    return {"exact_matrix_controls":checks(),"witness_coefficients":list(map(str,fixed)),
            "status":"Descriptive replay. The primary interval is in analysis.json.",
            "descriptive_same_J":{"cross":chain_stats(linear),"PJ_norm_sq":chain_stats(cost),
                                 "frozen_word_addback_only":chain_stats(fixed)}}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("weights",type=Q,nargs="*",help="optional two coefficients in the M,R basis")
    args=cli.parse_args()
    if args.weights and len(args.weights)!=2:
        cli.error("two rational weights required")
    result=({"coefficients":list(map(str,coefficients(args.weights)))} if args.weights else report())
    print(json.dumps(result,indent=2))
