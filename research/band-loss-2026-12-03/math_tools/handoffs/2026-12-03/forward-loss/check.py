"""Retrospective contraction screen. Use integer principal minors, including all shifts."""
from pathlib import Path
from fractions import Fraction as Q
import itertools,sys,json
import numpy as np
here=Path(__file__).resolve().parent
src=here.parent/'forward-rank'
sys.path.insert(0,str(src))
from measure import interval,error,scale
from control import logbounds,seams
def cert():
    lo=lambda x:logbounds(x)[0]
    hi=lambda x:logbounds(x)[1]
    for a in (Q(6),Q(13,2)):
        b=Q(22)
        g=4*(b*lo(b)-b-a*hi(a)+a)-a*hi(2)-b*hi(3)-(b-a)*hi(3600)-1
        assert g>Q(46,10) and hi(46)/2<2 and b**4>10800
    assert 8*Q(1,2881)-8*(1+Q(1,2881))/3600>Q(1,2000)
    assert 1+Q(45,2)*(hi(45)-1)+(1+2*hi(46))/2<69 and hi(230)/2<3
    assert 19+5*69+3<370 and 72*319//8==2871
def pd(a):
    # Bareiss pivots are the leading principal minors.
    prev=1
    mins=[]
    while a:
        h=a[0][0]
        assert h>0
        mins.append(h)
        a=[[(h*x-r[0]*t)//prev for x,t in zip(r[1:],a[0][1:])] for r in a[1:]]
        prev=h
    return mins
def test(L,mode):
    f=src/f'box{L}.npz'
    a=np.load(f,allow_pickle=False)['x'][:,:,1,:4,:].mean(1)
    if L==4:
        a=a@np.array([[1,2,1],[1,0,-1],[1,-2,1]]).T
    # The moment screen uses the same rectangle for every q. The direct one is fixed at q=1/3.
    u,v=(1,2 if L==4 else 4) if mode=='moments' else (1,3)
    x=a if mode=='moments' else a[:,:3]-3*a[:,1:]
    stats,lo,hi=interval(x,.02/(48 if mode=='moments' else 36))
    e=error(L)*(4 if L==4 else 1)*(1 if mode=='moments' else 4)
    pad=-((-scale*e)//1)
    bounds=[(int(np.floor(b*scale))-pad,int(np.ceil(c*scale))+pad) for b,c in zip(lo.flat,hi.flat)]
    n=2 if L==4 else 6
    vals=[]
    floor=(24000000 if L==4 else 125000000) if mode=="direct" else 0
    # Coefficients of the three moments of qC-C_next. Keep common endpoint choices.
    for h in range(3 if L==4 else 1):
        for z in itertools.product(*(bounds[h::3] if L==4 else bounds)):
            w=len(z)//len(x[0])
            b=[u*z[i]-v*z[i+w] for i in range(3*w)] if mode=='moments' else list(z)
            r=n//2
            m=[[b[(i//r+j//r)*w+abs(i%r-j%r)] for j in range(n)] for i in range(n)]
            vals.append(pd(m))
            if floor:
                for i in range(n):m[i][i]-=v*floor
                pd(m)
    return dict(q=f'{u}/{v}',tails=48 if mode=='moments' else 36,critical=round(stats['critical'],9),
                bounds=bounds,error_pad=pad,vertices=len(vals),eigen_floor_1e14=floor,leading_min=list(map(min,zip(*vals))),
                unit='moment bounds 1e-14, order j principal minors in (1e-14 / denominator(q))^j')
def main():
    cert()
    result={'purity':seams()}
    for k in ('moments','direct'):
        result[k]={str(L):test(L,k) for L in (4,6)}
    if '--write' in sys.argv:
        (here/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert json.dumps(result,sort_keys=True)==json.dumps(json.loads((here/'result.json').read_bytes()),sort_keys=True)
    print('Both contraction screens passed. Vertex counts', [result[k][str(L)]['vertices'] for k in ('moments','direct') for L in (4,6)])
if __name__=='__main__':main()
