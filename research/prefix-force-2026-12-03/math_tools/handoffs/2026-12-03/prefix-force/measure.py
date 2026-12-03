"""Backtest of observable prefix bounds. Every row is a whole-chain contrast."""
import json, math
import numpy as np
from scipy.stats import t as student
from replay import IN,FILE,digest,read

beta=2.299188
B=2*(9+36*beta**2)
crit=float(student.isf(.03/(2*64),31))
def stat(x,bound=None,pad=1e-10):
    assert x.shape==(32,)
    m=float(np.mean(x));s=float(x.std(ddof=1)/math.sqrt(32))
    out=dict(mean=m,se=s,cold=float(x[::2].mean()),hot=float(x[1::2].mean()))
    if bound is not None:
        e=bound*(.43**33+.43**36)+pad
        out.update(lo=m-crit*s-e,hi=m+crit*s+e,pad=e)
    return out
def away(x):
    return max(0,x['lo'],-x['hi'])
def box(l,previous,now):
    # Original upper triangles, raw force identity, conditional spatial link integral.
    old=previous.mean(1); a=now.mean(1)
    G=old[:,:6];R=old[:,6:27].reshape(-1,7,3)
    diff=a[:,:21].reshape(-1,7,3);rb=a[:,21:42].reshape(-1,7,3)
    w=a[:,42:59]
    V=l**3;A=math.sqrt(B/2)
    ref=json.loads((IN/'reference.json').read_text())['boxes'][str(l)]
    u=ref['u'][1]
    costs=[stat(x,V*A*A) for x in G.T]
    ws=[stat(x,36*V) for x in w.T]
    rows=[]
    for i,name in enumerate(['PM','PR','PS','P2M','Pv','P5v','P9v']):
        tests=[]
        for j in range(3):
            x=rb[:,i,j]
            est=stat(x,V*(2 if i<4 else 6)*2*beta)
            base=stat(R[:,i,j]);delta=stat(diff[:,i,j])
            check=stat(R[:,i,j]-x)
            tests.append(dict(original=base,force=delta,integrated=est,se_ratio=base['se']/est['se'],
                              same_mean_check=check))
        rows.append(dict(name=name,scores=tests))
    # Cumulative work family includes 21+6+17 primitive rows and two additional contrasts.
    primary=stat(2*rb[:,4,0]/50000-B/50000**2-w[:,0]/10**6,
            V*(24*beta/50000+36/10**6),1e-10*(1+2/50000+1/10**6))
    energy=stat(4*(2*rb[:,4,0]/1000-G[:,0]/10**6)-w[:,0]/5000,
            V*(96*beta/1000+4*A*A/10**6+36/5000),1e-10*(1+8/1000+4/10**6+1/5000))
    def floors(r):
        x=[away(t) for t in r]
        basic=max(x[0],x[2])**2
        compact=basic/B
        m=l//2
        prefix=(basic+(m-1)*max(x)**2)/(m*B)
        # Odd heights can be used as single-column fields without revealing more of the wall.
        p7=max(x[j]**2/(B**(1/7)*(costs[k]['hi']/2)**(6/7)) for j,k in [(0,0),(2,5)])
        direct=max(4*x[j]**2/costs[k]['hi'] for j,k in [(0,0),(1,3),(2,5)])
        return dict(odd_J1=compact,ordered_J1=prefix,odd_J7over4=p7,direct_4B=direct)
    for i,row in enumerate(rows):
        vals=floors([r['integrated'] for r in row['scores']])
        row.update(bounds=vals)
        if i>=4:
            den=ws[(i-4)*8]['hi']
            assert den>0
            row.update(N_upper=den,relative={k:v/den for k,v in vals.items()})
    ranges=[]; detail=[]
    for j in range(3):
        s=[r['scores'][j]['integrated'] for r in rows[4:]]
        # z2=P^8 v-u(v-P^4v), u in a single interval, no sign change in u.
        lo=s[2]['lo']+u*min(0.,s[1]['lo']-s[0]['hi'])
        hi=s[2]['hi']+u*max(0.,s[1]['hi']-s[0]['lo'])
        ranges.append(dict(lo=lo,hi=hi))
        detail.append([stat(rb[:,6,j]+v*(rb[:,5,j]-rb[:,4,j])) for v in (0,u)])
    def proj(y):
        return w[:,16]-2*y*(w[:,8]-w[:,12])+y*y*(w[:,0]-2*w[:,4]+w[:,8])
    envelope=max(ws[16]['hi']-2*y*(ws[8]['lo']-ws[12]['hi'])+
                 y*y*(ws[0]['hi']-2*ws[4]['lo']+ws[8]['hi']) for y in (0,u))
    assert envelope>0
    cap=max(abs(t['same_mean_check']['mean'])/t['same_mean_check']['se'] for r in rows for t in r['scores'])
    return dict(side=l,score_gram=costs,W=ws,rows=rows,max_pair_z=cap,
        fixed_J1_minus_1ppm=primary,fixed_direct_minus_200ppm=energy,
        projected=dict(u_max=u,transfer_intervals=ranges,bounds=floors(ranges),
            signed_at_u_ends=detail,N_rect_upper=envelope,N_at_u_ends=[stat(proj(y)) for y in (0,u)],
            old_N=ref['z2_norm_sq']))
def main():
    raw=read()
    with np.load(IN/'confirm.npz',allow_pickle=False) as arc:
        prev=arc['frames']
    assert prev.shape==(2,32,96,61)
    return dict(raw=digest(FILE),previous=digest(IN/'confirm.npz'),frames=6144,old_cells=prev.size,
        new_cells=raw.size,B=B,critical=crit,rows_used=46,allowance=64,
        scope='retrospective; conditional on equilibrium, fitted error law and the respective heat event',
        boxes=[box(l,x,y) for l,x,y in zip([4,6],prev,raw)])
if __name__=='__main__':print(json.dumps(main(),indent=2,allow_nan=False))
