"""Four-arm tangent scores on the 16 public 12^3 x 6 ordinary Wilson fields.
Run with --raw for a complete diagnostic. All numbers describe the finite thermal circle."""
import itertools as it
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
DATA=ROOT/'scalar'/'mixed_paired_cover_probe_data'
BETA=2.299188
AX=(0,3,2,1)
STAR=np.array([1.,-1.,-1.,-1.])
SHAPE=(6,12,12,12,4,4)
ARMS=(3,-3,-2,1)
PINS=(2,-1)
PAIRS=[(i,j) for i,j in it.combinations(ARMS+PINS,2) if i!=-j and i in ARMS]
WALKS=((3,3,2,-3,-3,-2),(3,1,2,-3,-1,-2))
PATHS=[(i,j,-i,-j) for i,j in PAIRS]+list(WALKS)
LABELS=['C2','C3','C4','b11','b12','b22','k11','k12','k22','g11','g12','g22',
        'E11','E12','E21','E22','raw11','raw12','raw21','raw22',
        'mean_v2','mean_z2','max_v2','same11','same22','old_product_derivative']
assert len(PAIRS)==11
def mul(a,b):
    return np.concatenate([a[...,:1]*b[...,:1]-np.sum(a[...,1:]*b[...,1:],axis=-1,keepdims=True),
       a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])],axis=-1)
def shifts(shape,path):
    # Signed directions 1,2,3 are x,y,z. 4 and -4 are +/-time.
    state=[0]*4
    for s in path:
        m=abs(s)%4; axis=AX[m]
        if s<0:state[axis]-=1
        yield m,tuple(-n for n in state),s<0
        if s>0:state[axis]+=1
    assert not any(state)
def loop(U,path):
    val=None
    for col,shift,rev in shifts(U.shape,path):
        edge=np.roll(U[...,col,:],shift,axis=(0,1,2,3))
        if rev:edge=edge*STAR
        val=edge if val is None else mul(val,edge)
    return val
def coeff(i,j):
    return [int(m==j)-int(m==i) for m in ARMS]
C=np.array([coeff(w[0],-w[-1]) for w in PATHS])
L=np.abs(C)
def rows(z):
    return (C[None,:,:,None]*z[:,:,None,1:]).reshape(len(z),len(PATHS),12)
def cof(A):
    return np.column_stack([(-1)**(11+i)*np.linalg.det(np.delete(A,i,axis=2))
                                for i in range(12)])
def detdiff(a,da):
    r=np.zeros(len(a))
    for k in range(12):
        b=a.copy();b[:,k,:]=da[:,k,:]
        r+=np.linalg.det(b)
    return r
def values(loops):
    n=len(loops)
    D=rows(loops)
    v=cof(D[:,:11])
    assert np.max(np.abs(D[:,:11]@v[:,:,None]))<5e-13
    vel=v.reshape(n,4,3)
    diff=-np.einsum('rq,nqc->nrc',C,vel)
    sums=np.einsum('rq,nqc->nrc',L,vel)
    dz=np.zeros_like(loops)
    dz[:,:,1:]=diff*loops[:,:,:1]+np.cross(sums,loops[:,:,1:])
    dD=rows(dz)
    first=2*(D[:,11:]@v[:,:,None])[:,:,0]
    second=[]
    for i in (11,12):
        k=list(range(11))+[i]
        second.append(2*detdiff(D[:,k,:],dD[:,k,:]))
    return vel,first,np.column_stack(second)
def rotation(w,t):
    a=np.linalg.norm(w,axis=-1,keepdims=True)
    return np.concatenate((np.cos(a*t),t*np.sinc(a*t/np.pi)*w),axis=-1)
def moved(z,vel,t):
    a=np.einsum('rq,nqc->nrc',(L-C)/2,vel)
    b=np.einsum('rq,nqc->nrc',(L+C)/2,vel)
    return mul(mul(rotation(a,t),z),rotation(b,-t))
def check(z,vel,d,dd):
    z=z[:128];vel=vel[:128];d=d[:128];dd=dd[:128]
    vscale=max(1e-5,np.abs(vel).max())
    t=1e-5/vscale
    p,m=moved(z,vel,t),moved(z,vel,-t)
    np.testing.assert_allclose((p[:,:11,0]-m[:,:11,0])/(2*t),0,rtol=0,atol=1e-9*vscale)
    np.testing.assert_allclose((p[:,11:,0]-m[:,11:,0])/t,d,rtol=0,atol=1e-9*vscale)
    np.testing.assert_allclose((values(p)[1]-values(m)[1])/(2*t),dd,rtol=0,atol=5e-8*vscale**2)
    # Under a simultaneous change of frame at the central vertex the basis has determinant one.
    angles=np.linspace(-2,1,len(z))
    a=np.column_stack([np.cos(angles),np.zeros(len(z)),np.sin(angles),np.zeros(len(z))])[:,None,:]
    v1,d1,d2=values(mul(mul(a,z),a*STAR))
    np.testing.assert_allclose(d1,d,atol=1e-12,rtol=0)
    np.testing.assert_allclose(d2,dd,atol=1e-12,rtol=0)
    assert np.max(np.abs(np.linalg.norm(v1,axis=2)-np.linalg.norm(vel,axis=2)))<1e-12
def symmetric(a):return [a[0,0],(a[0,1]+a[1,0])/2,a[1,1]]
def frame(U):
    ts=U.shape[:4];n=int(np.prod(ts))
    z=np.stack([loop(U,w).reshape(n,4) for w in PATHS],axis=1)
    v,d,dd=values(z)
    check(z,v,d,dd)
    b=loop(U,(2,3,-2,-3))[...,0]
    source=b-np.roll(b,2,axis=3)
    arm={}
    for s in (1,-1):
        # derivative of the sum of four distinct time plaquette half traces
        hs=np.stack([loop(U,(a,4*s,-a,-4*s)).reshape(n,4)[:,1:] for a in ARMS],axis=1)
        arm[s]=-np.sum(hs*v,axis=(1,2))
    fac={s:-dd-2*BETA*d*arm[s][:,None] for s in (1,-1)}
    g=(fac[1]+fac[-1])/2
    k=fac[-1].T@fac[1]/n
    a=d.T@d/n
    c=g.T@g/n
    opposite=[];same=[]
    for s in (1,-1):
        target=np.column_stack([np.roll(source,-s*j,axis=0).ravel() for j in (1,2)])
        opposite.append(fac[-s].T@target/n)
        same.append(fac[s].T@target/n)
    cross=(sum(opposite)-sum(same))/4
    rhs=(BETA*d*(arm[1]-arm[-1])[:,None]).T@np.column_stack([
        (np.roll(source,-j,axis=0)-np.roll(source,j,axis=0)).ravel() for j in (1,2)])/(2*n)
    np.testing.assert_allclose(cross,rhs,atol=3e-16,rtol=3e-11)
    measures=[np.mean(source*np.roll(source,j,axis=0)) for j in (2,3,4)]
    vz=np.sum(v**2,axis=(1,2))
    # X_p X_q uses p through the origin and q one more step along z.
    grad_p=rows(z)[:,PAIRS.index((3,2)),:]
    product_derivative=(4*np.roll(b,-1,axis=1).ravel()*np.einsum('nd,nd->n',grad_p,v.reshape(n,12)))
    result=measures+symmetric(a)+symmetric(k)+symmetric(c)+list(cross.ravel())+list((sum(opposite)/2).ravel())+[
        vz.mean(),np.mean(np.sum(v[:,0]**2,axis=1)),vz.max(),
        np.mean(fac[1][:,0]**2),np.mean(fac[1][:,1]**2),np.max(np.abs(product_derivative))]
    assert len(result)==len(LABELS)
    return result
def collect():
    h=hashlib.sha256();ans=[]
    for i in range(8):
        for slot in (16,48):
            raw=(DATA/f'chain{i}_draw{slot}.f32').read_bytes()
            h.update(raw)
            U=np.frombuffer(raw,dtype='<f4').reshape(SHAPE).astype(float)
            U/=np.linalg.norm(U,axis=-1,keepdims=True)
            ans.append(frame(U))
    assert h.hexdigest()=='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'
    return np.array(ans),h.hexdigest()
def summary(a,digest):
    assert a.shape==(16,len(LABELS)) and np.max(a[:,-1])<2e-13
    obs=a.reshape(8,2,-1).mean(axis=1)
    def fmt(x):return float(format(float(x),'.11g'))
    rows={k:dict(mean=fmt(x),chain_se=fmt(y)) for k,x,y in zip(LABELS,obs.mean(axis=0),obs.std(axis=0,ddof=1)/np.sqrt(8))}
    mat=lambda x:np.array([[x[0],x[1]],[x[1],x[2]]])
    mn=a.mean(axis=0)
    eig={k:list(map(fmt,np.linalg.eigvalsh(mat(mn[i:i+3])))) for k,i in [('circle',0),('derivative',3),('two_arms',6),('same_centre',9)]}
    assert eig['derivative'][0]>0
    return dict(archive_sha256=digest,frames=16,cut_sites=16*6*12**3,labels=LABELS,
        extremal_old_gradient=fmt(a[:,-1].max()),mean_eigensystems=eig,rows=rows,measurements=a.tolist())
if __name__=='__main__':
    if not __debug__:raise ValueError('Assertions are required')
    if '--raw' in sys.argv:
        raw=summary(*collect())
        if '--compare' in sys.argv:
            ref=json.loads((HERE/'frames.json').read_text())
            assert raw['archive_sha256']==ref['archive_sha256']
            np.testing.assert_allclose(raw['measurements'],ref['measurements'],atol=2e-14,rtol=1e-8)
            print('16 archival configurations checked against frozen values')
        else:print(json.dumps(raw,indent=2))
    else:
        raw=json.loads((HERE/'frames.json').read_text())
        assert summary(np.array(raw['measurements']),raw['archive_sha256'])==raw
        print('8 chain summaries match')
