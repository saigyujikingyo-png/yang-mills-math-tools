"""Independent complex SU(2) staples, Bessel moments, signs and cuts."""
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,json
import numpy as np
from scipy.special import iv
from replay import build,inputs

def adj(x):return x.conj().swapaxes(-1,-2)
def mat(x):
    a,b,c,d=np.moveaxis(x,-1,0)
    y=np.empty((*a.shape,2,2),complex)
    y[...,0,0]=a+1j*b;y[...,1,1]=a-1j*b
    y[...,0,1]=c+1j*d;y[...,1,0]=-c+1j*d
    return y
def vec(y):
    return np.stack([y[...,0,0].real,y[...,0,0].imag,y[...,0,1].real,y[...,0,1].imag],axis=-1)
def dot(a,b):return np.sum(a*b,axis=-1)
def check(l,line):
    b=2.299188
    v=l**3
    flat=np.fromstring(line.replace(',',' '),sep=' ')
    assert len(flat)==48*v+15+280+1+90
    t=flat[:48*v].reshape(3,l,l,l,4,4)
    expected=flat[48*v:48*v+15].reshape(5,3)
    levels=flat[48*v+15:-91].reshape(28,10)
    extra=flat[-90:]
    # Layout [time,z,y,x,axis].
    m=mat(t)
    def shift(x,mu,n=1):return np.roll(x,-n,axis=(0,3,2,1)[mu])
    def strand(m,mu,h,sgn):
        y=np.broadcast_to(np.eye(2),m.shape[:-3]+(2,2))
        for k in range(h):
            z=shift(m[...,mu,:,:],mu,k if sgn==1 else -1-k)
            y=y@(z if sgn==1 else adj(z))
        return vec(y@shift(m[...,1,:,:],mu,sgn*h)@adj(shift(y,1)))
    staple={(mu,j):strand(m,mu,1,j)[1] for mu in (0,2,3) for j in (-1,1)}
    ha=staple[0,1];hb=staple[0,-1]
    hs=sum(staple[k] for k in staple if k[0])
    h=ha+hb+hs
    y=np.linalg.norm(h,axis=-1)
    u=t[1,...,1,:]
    z=b*y
    a=iv(2,z)/(z*iv(1,z))
    active=(np.indices((l,l,l))[:2].sum(axis=0)%2==0)
    avg=t.copy()
    avg[1,...,1,:][active]=(b*a[...,None]*h)[active]
    s0,sm,sp,rb=(np.zeros(3) for _ in range(4))
    for k in range(3):
        g,bar=[sum(strand(q,3,k+1,i)[1] for i in (-1,1)) for q in (m,mat(avg))]
        g/=np.sqrt(v);bar/=np.sqrt(v)
        def part(x):return -b*dot(x,g-dot(u,g)[...,None]*u)
        s0[k]=(3*dot(g,u)+part(hs))[active].sum()
        sm[k]=part(hb)[active].sum()
        sp[k]=part(ha)[active].sum()
        rb[k]=(b*((1-a)*dot(bar,ha-hb)-(1-4*a)*dot(h,bar)*dot(h,ha-hb)/y**2))[active].sum()
    pred=np.stack([s0,sm,sp,rb,-rb])
    err=np.max(abs(pred-expected),axis=1)
    w=levels[:,:3]
    def future(x,k):return np.roll(x,-k,axis=0)
    source=levels[:,3]-future(levels[:,3],1)+(w[:,0]-future(w[:,0],2))/2
    rev=-future(source,-2)
    def panel(sign):
        return np.column_stack([future(w,sign),future(w[:,0],2*sign),
            *[future(source if sign==1 else rev,sign*k) for k in [1,5,9]]])
    dr=(panel(1)-panel(-1)).T@(levels[:,4:7]-levels[:,7:10])/(6*28)
    ww=np.array([rev@future(source,j)/(3*28) for j in range(17)])
    cross=[]
    for j in range(4):
        mtx=w.T@future(w,j)/(3*28)
        cross.extend([mtx[0,0],(mtx[0,1]+mtx[1,0])/2,mtx[1,1]])
    def av(j):
        return (w.T@future(source,j)+future(w,j).T@rev)[:2]/(6*28)
    u=w[:,1]/3
    cc=np.r_[cross,av(2),av(3),av(4),ww[4],[u@future(u,k)/28 for k in range(4)],
             av(1),ww[2:4],av(0),ww[:2]]
    err2=max(abs(extra[:21]-dr.ravel()).max(),abs(extra[42:59]-ww).max(),abs(extra[59:]-cc).max())
    assert max(max(err),err2)<2e-12,(err,err2)
    return dict(side=l,links=int(active.sum()),spatial_past_future_RB_reflect=list(err),signed_cuts=err2)
def main():
    inputs()
    with TemporaryDirectory() as t:
        out=subprocess.check_output([build(Path(t),True)],text=True).splitlines()
    assert len(out)==2
    B=Q('2.299188')
    err=prod((6*B/j)**2 for j in range(4,68,2))/68
    assert err<Q(1,10**19)
    return dict(controls=[check(l,line) for l,line in zip([4,6],out)],continued_fraction_bound=float(err))
if __name__=='__main__':print(json.dumps(main(),indent=2))
