"""Sharpen a pair of opposite plaquettes. No independent-field approximation."""
from fractions import Fraction as Q
import json, sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'bent-pair'))
import cost as src


def opp(l,b,c,q,v,old):
    # It suffices to improve the low-beta cells. In other cells retain the pinned bound.
    if l>=Q(5,2) and l!=b:return old
    ans=Q(0)
    # p in [v,q]. Bound a concave envelope by the centered form on each cell.
    for j in range(int(100*v),int(100*q)+1):
        a=max(v,Q(j,100))
        t=min(q,Q(j+1,100))
        if a>t:continue
        I=b*(5*t/4+q)
        K=I/(c+I)
        U=min(Q(1),1-3*a*a/I)
        # (4u-1)^2 <= 3 I u(1-u). Use the upper root.
        y=8+3*I; z=16+3*I
        U=min(U,(y+src.root(y*y-4*z))/(2*z))
        m=a*a
        if min(K,U)<m:continue
        ans=max(ans,m+src.root((K-m)*(U-m)))
    assert ans>0
    return min(old,ans)


def row(l,b):
    ref,(q,mix,chair,prev,v,_,dp)=src.rect(l,b,True)
    c=3*(1+1/(src.root(144*b*b+25)-2))
    r=src.ratio(6*b)[1]
    fixed=opp(l,b,c,q,v,prev)
    out=[]
    for mode in (0,1):
        N,B=ref[mode*4:mode*4+2]
        B-=16*(prev-fixed)
        out.extend([N,B,N+B,2*B])
    lm,lp=src.lam(l,1),src.lam(b,1)
    G=2*b*(3-dp-4*lm*v+2*lp**2-v**2)
    assert G>0 and 0<fixed<=prev
    C=r*G+8*lp**2+16*chair+8*fixed+64*q/l+64/l**2
    return out+[C/2],fixed


def run():
    rows=[(a,row(a,b)[0]) for a,b in src.intervals()]
    maxima=[max(col) for col in zip(*(r[1] for r in rows))]
    assert len(rows)==2960
    assert all(x<Q(y) for x,y in zip(maxima,['164','123.5','288','247','164','123.5','287','247','30.292']))
    assert 103+Q(81,105)+Q(110,12)+Q(128,144)<115
    assert Q(191,4)+Q(81,420)+Q(119,24)+Q(64,144)<54
    report=dict(columns='N0 B0 sum0 twice0 N1 B1 sum1 twice1 chi_pi'.split(),
        intervals=len(rows),max_upper=[src.upper(y) for y in maxima],
        argmax=[str(next(a for a,r in rows if r[j]==y)) for j,y in enumerate(maxima)],
        points=[])
    costs=json.loads((Path(__file__).resolve().parent.parent/'bent-pair'/'cost.json').read_text())
    for j,b in enumerate(src.BETA):
        r,c=row(b,b)
        z=dict(b=str(b),opposite=src.upper(c),upper=[src.upper(x) for x in r])
        if j:
            L=Q(costs['strengthened']['points'][j]['L'])
            R=6*b
            s=(1-3/(2*R))/R
            h=1/(src.root(4*R*R+25)-2)
            assert L<=2*h*(2*s+3*h*s)<L+Q(1,10**12)
            J=Q(src.upper(r[5]))/(b*b)
            heat=src.six(b,Q(src.upper(r[5])),L)
            assert Q(heat)*(J+Q(heat))<=L*L
            assert Q(heat)>Q(costs['strengthened']['points'][j]['heat'])
            z.update(L=str(L),heat=heat)
        report['points'].append(z)
    return report

if __name__=='__main__':print(json.dumps(run(),indent=2))
