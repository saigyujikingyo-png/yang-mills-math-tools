"""Retrospective three-end witness for the ordinary 10 by 12^3 input."""
import csv,json,statistics,math
from pathlib import Path
base=Path(__file__).resolve().parent
avg=statistics.fmean
def run():
    def read(f,n):
        with f.open() as h:a=[list(map(float,l)) for l in csv.reader(h)]
        assert len(a)==1536 and all(len(r)==n for r in a)
        return a
    original=read(base.parent/'pressure-tail/frames.csv',12)
    add=read(base/'extra.csv',2)
    assert all(0<=m<=1 and 0<=g<=.5 and a[10]**2<=m+1e-13 for a,(m,g) in zip(original,add))
    # One row already averages all three axes and all six possible pairs.
    rows=[]
    for u,(m,g) in zip(original,add):
        f=u[10]; d=u[11]
        # The average over the nine phase rotations annihilates the linear term.
        # E_g F_g^2 = proj. Keep the exact old exponential weight as a check.
        lower=.01*f-.5*.01**2*(m+g)*math.exp(.02)
        upper=.01*f-.5*.01**2*(m+g)*math.exp(-.02)
        assert lower-2e-15<=d<=upper+2e-15
        rows.append([f,m,g,d]+[2*t*f-t*t*(m+.25) for t in [.0075,.01]])
    a=[[avg(c) for c in zip(*rows[i:i+96])] for i in range(0,len(rows),96)]
    tags=['dot','square','orbit_square','old_D12','witness_3_400','witness_1_100']
    def stats(col):
        return dict(mean=avg(col),chain_se=statistics.stdev(col)/4,
                    cold=avg(col[::2]),hot=avg(col[1::2]))
    out={tag:stats(list(c)) for tag,c in zip(tags,zip(*a))}
    assert abs(out['old_D12']['mean']-.000013562374181397255)<1e-16
    assert abs(out['dot']['mean']-.0038619094670822294)<1e-16
    for i,t in enumerate([.0075,.01]):
        for row in a:
            assert abs(row[i+4]-(2*t*row[0]-t*t*(row[1]+.25)))<1e-16
    return dict(chains=len(a),draws=96,columns=tags,summary=out,by_chain=a,
                positive_lower=None,observed_short_cost=None,
                scope='same public fields, retrospective. No combined confidence event.')
if __name__=='__main__':print(json.dumps(run(),indent=2))
