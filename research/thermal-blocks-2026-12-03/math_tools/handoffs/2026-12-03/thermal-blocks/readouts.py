"""Cyclic and transverse two-line probes. No confidence statements or cross-run pooling."""
import json,math
from pathlib import Path
import numpy as np
from replay import D,cols
here=Path(__file__).resolve().parent

def stat(x):
    return dict(mean=float(np.mean(x)),chain_se=float(np.std(x,ddof=1)/4),
                cold=float(np.mean(x[0::2])),hot=float(np.mean(x[1::2])))
def matrix(row):
    out=np.zeros((D+1,D+1))
    for (i,j),v in zip(cols,row):
        out[i,j]=out[j,i]=v
    assert abs(out[0,0]-1)<1e-10
    out[0,0]=1
    return out
def hpair(a,b):
    # Insert the sample means, use Gauss-Chebyshev II only as a numerical check.
    def approx(n):
        theta=math.pi*np.arange(1,n+1)/(n+1)
        w=2*np.sin(theta)**2/(n+1)
        v=np.sin(theta[:,None]*np.arange(1,D+2))/np.sin(theta)[:,None]
        P=v@a@v.T;Q=v@b@v.T
        assert P.min()>0 and Q.min()>0
        return float(w@((np.sqrt(P)-np.sqrt(Q))**2)@w/2)
    def lk(x):
        y=x.copy();y[0,0]=0
        w=np.arange(1,D+2)
        return float(w@np.abs(y)@w)
    h=approx(96);z=approx(160)
    assert abs(h-z)<1e-15
    u=max(lk(a),lk(b));r=float(np.sum((a-b)**2))
    if u<1: assert r/(8*(1+u))<=h<=r/(8*(1-u))
    return dict(h=h,D=h*(2-h),max_deviation_triangle=u,l2sq=r,c11_share=float((a[1,1]-b[1,1])**2/r),
                c11_change=float(a[1,1]-b[1,1]))
def labels(sums,p):
    # Equal sign labels have weights (1+c)/4 by the spatial centre symmetry.
    z=np.zeros(D+1)
    for j in range(1,D+1,2):
        z[j]=(2/math.pi)*(-1)**((j-1)//2)*(1/j+1/(j+2))
    c=np.array([z@matrix(v)@z for v in sums])
    assert abs(c.mean()-z@p@z)<2e-14
    trial=round(64*c[:8].mean())/64
    assert abs(trial)<1
    def score(w):
        second=(w.sum()**2-w@w)/(len(w)*(len(w)-1))
        return 1+(trial**2*(1+second)-2*trial*w.mean())/(2*(1-trial**2))
    hold=c[8:]
    deletions=np.array([score(np.delete(hold,i)) for i in range(8)])
    s=score(hold)
    def integral(n):
        t=math.pi*np.arange(1,n+1)/(n+1)
        weight=2*np.sin(t)**2/(n+1)
        v=np.sin(t[:,None]*np.arange(1,D+2))/np.sin(t)[:,None]
        joint=v@p@v.T
        assert joint.min()>0
        C=np.sqrt(weight[:,None]*joint*weight[None,:])
        return np.sum((C@C.T)**2)
    v=integral(96);assert abs(v-integral(160))<3e-14
    return dict(binary_sign=stat(c),exact_table_plugin=float(1-(c.mean()**2)/2),
                frozen_after_first_eight=trial,last_eight_ordered_pairs=56,
                holdout_reciprocal=float(s),
                delete_one_se=math.sqrt(7/8*sum((deletions-deletions.mean())**2)),
                continuous_single_line_plugin=float(v))
def run():
    data=np.loadtxt(here/'blocks.csv',delimiter=',').reshape(3,16,-1)
    raw=np.loadtxt(here.parent/'circle-pins'/'frames.csv',delimiter=',').reshape(5,16,96,9)[::2]
    assert data.shape==(3,16,2+2*len(cols)+96*4)
    acc={};mats={}
    for k,n in enumerate((4,6,8)):
        a=data[k];assert (a[:,0]==n).all() and (a[:,1]==np.arange(16)).all()
        sums=a[:,2:2+2*len(cols)].reshape(16,2,-1)
        xs=a[:,2+2*len(cols):].reshape(16,96,4)
        assert np.max(abs(xs[:,:,2]-2*raw[k,:,:,8]/3))<2e-14
        assert np.all(xs[:,:,3]>=xs[:,:,2]**2-1e-15)
        x=xs.mean(1);old=raw[k].mean(1)
        i=cols.index((1,1))
        assert np.max(abs(sums[:,0,i]-4*x[:,0]))<5e-14
        assert np.max(abs(sums[:,0,i]-sums[:,1,i]-4*x[:,1]))<5e-14
        p,q=map(matrix,sums.mean(0));mats[n]=p
        assert np.max(abs(p[0]-q[0]))<1e-12
        m=float(x[:,3].mean());d=float(x[:,1].mean()*2/3)
        d0=float(x[:,2].mean())
        def odds(y):return 1-math.sqrt(1-y*y/m)
        a0=stat(old[:,8]);a1=stat(x[:,1])
        acc[n]=dict(G_raw=stat(old[:,4]),G_integrated=stat(x[:,0]),
                    J_raw=a0,J_integrated=a1,J_control=stat(old[:,8]-x[:,1]),
                    J_noise_gain=a0['chain_se']/a1['chain_se'],
                    O=stat(x[:,2]),O2=stat(x[:,3]),O_integrated=stat(x[:,1]*2/3),
                    odd_shift_plugin=odds(d),odd_shift_raw_plugin=odds(d0),
                    shift_pair=hpair(p,q),purity_probe=labels(sums[:,0,:],p))
    return dict(geometry="6^3, beta=2.510363, times 4,6,8, transverse shift 2",
                chains=48,frames=4608,raw_columns_checked_during_replay=41472,
                new_per_frame=18432,new_chain_coefficients=4704,
                schedules=acc,pairs={str(i)+'-'+str(j):hpair(mats[i],mats[j])
                                for i,j in ((4,6),(6,8),(4,8))},
                full_D_upper=None,shift_upper=None,scope='retrospective chain diagnostics')
if __name__=='__main__':print(json.dumps(run(),indent=2))
