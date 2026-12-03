"""Retrospective signed contrasts on the same 64 archived Markov chains."""
from pathlib import Path
from hashlib import sha256
import sys,json
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[3]))
from scalar.shear_cut_read import directional,rational_poly,F,fisher,np,sqrt

def summary(x):
    c=x.mean(axis=1)
    return [[float('%.10g'%q),float('%.10g'%r)] for q,r in zip(c.mean(0),c.std(0,ddof=1)/sqrt(len(c)))]
def joint_cone(lags,u,L):
    # The three Bernstein coefficients of the quadratic on [0,u].
    parts=[]
    for a in lags:
        z=np.stack([a[...,0],a[...,0]+u*a[...,1]/2,
                    a[...,0]+u*a[...,1]+u*u*a[...,2]],axis=2)
        w=z[:,[0,1,2,3,4,6],:].copy()
        w[:,1:]=np.diff(w,axis=1)
        parts.extend([w.reshape(32,18),z[:,5,:]])
    X=np.concatenate(parts,axis=1)
    m=-X.sum(axis=0)
    assert min(m)>0
    # Covariance of chain sums scaled to the same units as m.
    # Witness supports chosen after inspecting the archive, then checked exactly.
    J=[21] if L==4 else [6,33]
    assert all(j%3==0 for j in J)
    C=(32*(X.T@X[:,J])-np.outer(m,m[J]))/31
    if len(J)==1:
        y=np.array([m[J[0]]/C[J[0],0]],dtype=object)
    else:
        (a,b),(c,d)=C[J,:]
        assert b==c and a*d>b*c and a>0
        y=np.array([[d,-b],[-c,a]],dtype=object)@m[J]/(a*d-b*c)
    slack=C@y-m
    assert min(y)>0 and min(slack)>=0 and max(slack[J])==0
    t2=y@m[J]
    k=int(1e9*sqrt(float(t2)))
    assert F(k,10**9)**2<t2<F(k+1,10**9)**2
    return dict(all_42_means_negative=True,active=J,weights_over_first=[str(v/y[0]) for v in y],
                t_squared=str(t2),t_interval=[k/1e9,(k+1)/1e9])
def report(x,L):
    u=F(str(json.loads((HERE.parent/'z2-color-paths/reference.json').read_text())['boxes'][str(L)]['u'][1]))
    assert x.shape==(32,96,7,16) and np.isfinite(x).all()
    assert (x[:,:,:5,0]>0).all() and (np.diff(x[:,:,:5,0],axis=2)>0).all()
    assert x[:,:,3,0].min()>=.5 and x[:,:,4,0].min()>=.9
    assert np.max(abs(x[:,:,6,0]-1))<1e-12
    A,B,E=[x[:,:,:,i:i+5] for i in (1,6,11)]
    a,b,e=map(rational_poly,[A[...,2:],B[...,2:],E[...,2:]])
    table={}
    for lag,row,r in [(1,3.75*A-4*B,F(15,4)*a-4*b),(4,7*A/9-E,F(7,9)*a-e)]:
        strata=r[:,[0,1,2,3,4,6],:].copy()
        strata[:,1:,:]=np.diff(strata,axis=1)
        table[lag]=dict(t_bound_cone7=directional(r,u,True),t_bound_cone_strata=directional(strata,u,True),t_bound_integrated6=directional(r[:,[0,1,2,3,4,6],:],u),t_bound_all7=directional(r,u),t_bound_main4=directional(r[:,[3,4,5,6],:],u),
             M=summary(row[...,0]),Pv=summary(row[...,1]),Pz2_at_zero=summary(row[...,2]),
             Pz2_at_max=summary(row[...,2:]@np.array([1,float(u),float(u)**2])),
             raw_minus_integrated_D12=summary(row[:,:,5]-row[:,:,3]))
    return dict(L=L,chains=32,frames_per_chain=96,u_max=str(u),directions=['D0','D4','D8','D12','D18','raw12','full'],
           joint=joint_cone([F(15,4)*a-4*b,F(7,9)*a-e],u,L),weights=summary(x[...,0]),hotelling95={k:round(sqrt(31*k/(32-k)*fisher.isf(.05,k,32-k)),8) for k in [4,7]},
           rows=table)
if __name__=='__main__':
    data=HERE/'star.npz'
    assert sha256(data.read_bytes()).hexdigest()=='e7e101888a85a717746f8666f6fbb23982420c6ac8637f3bbe006f355de33e9b'
    arr=np.load(data,allow_pickle=False)['frames']
    assert arr.shape==(2,32,96,7,16)
    print(json.dumps([report(x,L) for x,L in zip(arr,[4,6])],indent=2))
