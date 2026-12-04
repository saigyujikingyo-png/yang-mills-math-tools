"""Recompute all 15 responses, both five-word costs and the three-source Gram."""
from pathlib import Path
import numpy as np
from scipy.stats import t as student

HERE=Path(__file__).resolve().parent
PRICE=32.
SHARE=1e-6
def unpack(rows):
    shape=rows.shape[:-1]
    def sym(start,size):
        m=np.empty(shape+(size,size))
        k=start
        for i in range(size):
            for j in range(i,size):
                m[...,i,j]=m[...,j,i]=rows[...,k]
                k+=1
        return m
    return rows[..., :15].reshape(shape+(5,3)),sym(15,5),sym(30,5),sym(45,3)

def estimate(a):
    return [a.mean(axis=0).tolist(),(a.std(axis=0,ddof=1)/np.sqrt(len(a))).tolist()]

def gate(L,raw,groups):
    R,W,H,D=raw
    ix=np.asarray(groups)
    R=R[:,ix]
    W=W[:,ix,:][:,:,ix]
    H=H[:,ix,:][:,:,ix]
    # Fit in diagonally scaled coordinates. Ridge only chooses a fixed witness.
    scale=np.sqrt(np.diag(W[:8].mean(axis=0)))
    F=(W[:8]+PRICE*H[:8]).mean(axis=0)/np.outer(scale,scale)
    ev,vec=np.linalg.eigh(F)
    coef=vec@((vec.T@(R[:8].mean(axis=0)/scale[:,None]))/np.maximum(ev,.10)[:,None])/scale[:,None]
    R=R[8:]; W=W[8:]; H=H[8:]; D=D[8:]
    cross=coef.T@R
    tested=(1+PRICE)*(cross+cross.swapaxes(-1,-2)-coef.T@(W+PRICE*H)@coef)-(1+PRICE*SHARE)*D
    mean,se=estimate(tested)
    # 3 groups times 6 entries times 2 cubes, reported jointly inside this replay only.
    t=student.ppf(1-.05/(2*36),len(tested)-1)
    size=np.abs(coef).sum(axis=0)
    pad=1e-9*((1+PRICE)*(size[:,None]+size[None,:]+(1+PRICE)*np.outer(size,size))+1+PRICE*SHARE)
    radius=t*np.array(se)+pad
    lower=np.linalg.eigvalsh(mean)[0]-np.linalg.norm(radius,2)
    return dict(held_matrix=mean,held_se=se,coef=coef.tolist(),
                raw_min=float(np.linalg.eigvalsh(mean)[0]),lower=float(lower),critical=float(t))

def run(smooth=False):
    filename='smooth.npz' if smooth else 'frames.npz'
    with np.load(HERE/filename,allow_pickle=False) as z:
        frames=z['frames']
    assert frames.shape==(2,16,12,56 if smooth else 55)
    out={}
    for i,L in enumerate((4,6)):
        chains=frames[i].mean(axis=1)
        rr,ww,hh,dd=raw=unpack(chains)
        p=np.array([13 if L==4 else 17,-842 if L==4 else -659,4096])/4096.
        q=np.array([0.,-.05,1.])
        d={}
        for name,c in [('published_blind',p),('short_difference',q)]:
            resp=rr@c
            # Orthogonal subtraction here only uses the two measured bare readers.
            # It cannot stand in for the old sigma-field.
            cost=ww[:8].mean(axis=0)
            reg=np.linalg.solve(cost[:2,:2],cost[:2,2:]).T
            new=resp[8:,2:]-resp[8:,:2]@reg.T
            held=resp[8:]
            d[name]=dict(response_all=estimate(resp),response_held=estimate(held),
                         bare_partial_held=estimate(new),fit=reg.tolist(),
                         denominator_held=estimate(dd[8:]@c@c))
        gen=rr[8:,2,:]@p
        qcrit=student.ppf(.9875,7)
        lo,hi=gen.mean()+np.array([-1.,1.])*(qcrit*gen.std(ddof=1)/np.sqrt(8)+1e-9*np.abs(p).sum())
        out[L]=dict(R=estimate(rr),W=estimate(ww),H=estimate(hh),D=estimate(dd),
                    Smean=float(chains[:,51].mean()),S2=float(chains[:,52].mean()),
                    primary_interval=[float(lo),float(hi)],directions=d,trial_rows={
                        k:gate(L,raw,rows) for k,rows in [('old',(0,1)),('stratum',(0,1,2)),('all',tuple(range(5)))]})
    return out
if __name__=='__main__':
    import sys
    for box,q in run('--smooth' in sys.argv).items():
        print(box,'S',q['Smean'], 'primary',q['primary_interval'])
        print('held means/SE',q['directions']['published_blind']['response_held'])
        print('net', {k:(x['raw_min'],x['lower']) for k,x in q['trial_rows'].items()})
