"""Rational witness against a three-column inference from the old and new response rows."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
import sys

import numpy as np
import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'stratified-audit'))
import extended

def evaluate(side,frames,record,wave,star,history,archives,tables):
    extended.WAVE=wave
    forms=extended.build(side,history,archives,tables)
    point=list(map(F,record))
    oldmin,relative=extended.verify(forms,point[:18])
    # The first two response columns, in the published upstream order B,M,T,...,P,Q,G.
    two=[point[j:j+2] for j in range(0,len(point),2)]
    rows=[two[1],[a-3*b/8 for a,b in zip(two[0],two[1])],two[9],two[10]]
    rows=[r+[-sum(a*b for a,b in zip(r,wave))] for r in rows]
    assert all(sum(a*b for a,b in zip(r,wave))==0 for r in rows)
    assert rows[0][0]*rows[1][1]!=rows[0][1]*rows[1][0]
    # Exact chain means, including the original binary64 values as dyadic rationals.
    n=len(frames)
    values=sp.Matrix([[sp.Rational(sum((F(float(v)) for v in chain[:,j]),F(0))/len(chain))
                       for j in range(12)] for chain in frames])
    avg=sp.ones(1,n)*values/n
    residual=values-sp.ones(n,1)*avg
    cov=residual.T*residual/(n*(n-1))
    # Sample covariance is a Gram. A nonzero exact determinant makes it positive definite.
    covdet=cov.det(method='domain-ge')
    assert covdet>0
    delta=sp.Matrix([v for r in rows for v in r])-avg.T
    bordered=cov.row_join(delta).col_join(delta.T.row_join(sp.zeros(1,1)))
    maha=-bordered.det(method='domain-ge')/covdet
    assert maha<(35 if side==4 else 25)
    direction=sp.Matrix([0]*6+list(star)+[0]*3)
    se2=(direction.T*cov*direction)[0]
    primary_diff=(direction.T*delta)[0]
    assert primary_diff**2<sp.Rational(235,100)**2*se2
    c=float(sum(a*b for a,b in zip(rows[2],star)))
    return dict(old_count=len(forms)-32,old_min_fractional_slack=float(relative),
                new_twelve_mahalanobis_squared=float(maha),primary_response=c,
                primary_shift_in_chain_se=float(primary_diff/sp.sqrt(se2)))

def run():
    hold=json.loads((HERE/'rank-witness.json').read_text())
    star=tuple(map(F,('1/256','-11/64','1')))
    wave=tuple(map(F,hold['wave']))
    assert tuple(a-b for a,b in zip(wave,star))==(-F(1,4096),-F(1,1024),F(0))
    hist=extended.upstream()
    tables=[json.loads(f.read_text())['boxes'] for f in extended.joint.FILES]
    archives=hist.sources()
    x=F(49,49+31)
    sf=sum(comb(15,j)*x**j*(1-x)**(15-j) for j in range(6))
    assert sf>F(1,40) # 97.5% Hotelling cutoff for d=12, n=32 exceeds 49.
    with np.load(HERE/'frames.npz',allow_pickle=False) as dat:frames=dat['frames']
    return dict(wave=hold['wave'],boxes={str(l):evaluate(l,frames[i],hold['boxes'][str(l)],
                wave,star,hist,archives,tables) for i,l in enumerate((4,6))})
if __name__=='__main__':print(json.dumps(run(),indent=2))
