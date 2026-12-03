"""Independent oriented-loop derivatives using two by two complex matrices."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import numpy as np
from scipy.special import ive
from sample import build

BETA=2.299188
TRI=np.triu_indices(3)
adj=lambda a:np.swapaxes(a.conj(),-1,-2)
inner=lambda a,b:(a.conj()*b).sum(axis=(-2,-1)).real/2
vec=lambda a:a[...,None,None]
axis=(0,3,2,1)


def at(a,mu,j=1):return np.roll(a,-j,axis=axis[mu])


def shift(a,d):return np.roll(a,tuple(-int(v) for v in d),axis=axis)


def gram(a,b):
    p=np.einsum("...i,...j->...ij",a,b)
    p=.5*(p+np.swapaxes(p,-1,-2))
    return p[...,TRI[0],TRI[1]]


def ordered(U,word,k,weight=None,level=None):
    # Letters use one-based signed directions. Weighted differentiation
    # acts on this one factor of the product; the other factor is fixed.
    path=[];d=np.zeros(4,int)
    for letter in word:
        e=abs(letter)-1
        if letter<0:d[e]-=1
        u=shift(U[...,e,:,:],d)
        path.append((letter,d.copy(),u if letter>0 else adj(u)))
        if letter>0:d[e]+=1
    assert not d.any()
    val=np.eye(2)
    for _,_,u in path:val=val@u
    grad=np.zeros_like(val)
    for pos,(letter,l,_) in enumerate(path):
        if abs(letter)!=k+1 or (level is not None and l[k]!=level):continue
        tail=np.eye(2)
        for _,_,u in path[pos+1:]+path[:pos]:tail=tail@u
        c=adj(tail) if letter>0 else tail
        if weight is not None:c=vec(weight)*c
        grad+=shift(c,-l)
    return np.trace(val,axis1=-2,axis2=-1).real/2,grad


def gradients(U,k,i,j):
    pieces=[]
    for d in (i,j):
        p=[d+1,k+1,-d-1,-k-1]
        rect=[d+1,k+1,k+1,-d-1,-k-1,-k-1]
        a,b=ordered(U,p,k)
        q,c=ordered(U,rect,k)
        c0=ordered(U,rect,k,level=0)[1]
        c1=ordered(U,rect,k,level=1)[1]
        r0=ordered(U,p,k,weight=at(a,k,1))[1]
        r1=ordered(U,p,k,weight=at(a,k,-1))[1]
        pieces.append((a,q,b,c,c0,c1,r0,r1))
    return [x-y for x,y in zip(*pieces)],pieces[0][2]+pieces[1][2]


def direct(raw):
    a,b,c,d=np.moveaxis(raw,-1,0)
    U=np.empty(a.shape+(2,2),complex)
    U[...,0,0]=a+1j*b;U[...,0,1]=c+1j*d
    U[...,1,0]=-c+1j*d;U[...,1,1]=a-1j*b
    coords=np.indices((4,4,4))
    nt=len(raw)
    out=[]
    time=lambda x,n:at(x,0,n)
    mean=lambda x:x.mean(axis=(1,2,3))
    for i,j,k in ((1,2,3),(2,3,1),(3,1,2)):
        (m,r,gm,gr,gr0,gr1,gq0,gq1),spatial=gradients(U,k,i,j)
        assert abs(gr-gr0-gr1).max()<1.e-12
        E=mean(ordered(U,[1,i+1,-1,-i-1],k)[0]-
               ordered(U,[1,j+1,-1,-j-1],k)[0])
        F=E-time(E,1)+.5*(mean(m)-time(mean(m),2))
        J=(mean(m)+mean(r))/64
        yp=time(F,2)-time(J,1)
        ym=-time(F,-4)-time(J,-1)
        u=U[...,k,:,:]
        g=U[...,0,:,:]
        def next_arm(x):return g@time(x,1)@adj(at(g,k))
        def prev_arm(x):return time(adj(g),-1)@time(x,-1)@time(at(g,k),-1)
        hp,hm=next_arm(u),prev_arm(u)
        h=spatial+hp+hm
        length=np.sqrt(inner(h,h))
        direction=h/vec(length)
        z=BETA*length
        ratio=ive(2,z)/(z*ive(1,z))
        avg=vec(z*ratio)*direction
        extra=1-4*ratio-z*z*ratio**2
        rate=.2402907280+.019*np.maximum(0.,inner(spatial,spatial)-1/64-1e-9)
        def values(g):
            p=inner(u,g)
            tang=(vec(p)*u-g)*(BETA/8)
            center=3*p/8+inner(tang,spatial)
            return center,inner(tang,hm),inner(tang,hp),tang
        parts=[values(q) for q in (gm,gr,gq0+gq1)]
        middle,left,right=[np.stack([p[t] for p in parts],-1) for t in (0,1,2)]
        score=middle+left+right
        projgrad=[p[3] for p in parts]
        delta=np.zeros(m.shape+(6,))
        neigh=np.zeros_like(delta)
        for sg,arm in ((-1,prev_arm),(1,next_arm)):
            ax=arm(direction)
            for c0,(l,r0) in enumerate(zip(*TRI)):
                x,y=projgrad[l],projgrad[r0]
                delta[...,c0]+=time(ratio,sg)*inner(x,y)+time(extra,sg)*inner(x,ax)*inner(y,ax)
                if sg==1:
                    neigh[...,c0]=-(inner(x,arm(y))+inner(y,arm(x)))/(2*BETA)
        for parity in (0,1):
            chosen=(coords[3-i]+coords[3-j])%2==parity
            altered=U.copy()
            # Subtract the mean at every selected vertical link. Differentiation
            # removes the active link; only the partner carries that subtraction.
            altered[...,k,:,:][:,chosen]-=avg[:,chosen]
            (_,_,_,_,cr0,cr1,cq0,cq1),_=gradients(altered,k,i,j)
            def both(x,y):
                return np.stack([np.zeros_like(m),sum(values(x)[:3]),sum(values(y)[:3])],axis=-1)
            low,high=both(cr0,cq0),both(cr1,cq1)
            pair=low+at(high,k)
            sing=score-low-high
            idx=lambda x:x[:,chosen]
            A=idx(score);total=A.sum(axis=1)
            D=idx(delta)
            one=idx(gram(sing,sing));two=idx(gram(pair,pair))
            plus=idx(middle+2*left).sum(axis=1)
            minus=idx(middle+2*right).sum(axis=1)
            response=4*(yp[:,None]*plus+ym[:,None]*minus)
            rp,rm=time(idx(rate),1),time(idx(rate),-1)
            rho=(rp+rm)/2
            union=1-.5*sum(idx((1-time(rate,t))*(1-at(time(rate,t),k))) for t in (-1,1))
            mixed=np.zeros((nt,6));diag=gram(A,A)
            for p in (rp,rm):
                val=(p[...,None]*A/rho[...,None]).sum(axis=1)
                mixed+=.5*(gram(val,val)+(diag*(p*(1-p)/rho**2)[...,None]).sum(axis=1))
            def red(A):return A.sum(axis=1).mean(axis=0)
            G=gram(total,total).mean(axis=0)
            out.append(np.r_[response.mean(axis=0),response[::2].mean(axis=0),G,
              gram(total,time(total,1)).mean(axis=0),mixed.mean(axis=0)-G,
              red(diag*(.5/rp+.5/rm-1)[...,None]),red(diag)*(1/.2402907280-1),red(diag),
              red(one),red(two),red(one*(1/rho-1)[...,None]+two*(1/union-1)[...,None]),
              red(D),red(D/rho[...,None]),red(idx(neigh))])
    return np.array(out).mean(axis=0)


def run():
    with TemporaryDirectory() as t:
        exe=build(Path(t))
        for seed in ('9187931','77120909','144193819'):
            data=subprocess.check_output([str(exe),"-1","1","2","1","1",seed,"3527011"]).decode().splitlines()
            field=np.loadtxt(data[:-1],delimiter=",").reshape(32,4,4,4,4,4)
            obs=np.fromstring(data[-1],sep=",")[2:]
            ref=direct(field)
            err=abs(obs-ref)
            print("complex loop fixture",seed,"max",err.max(),"j",err[:6].max(),"per block",err.reshape(13,6).max(axis=1))
            assert obs.shape==(78,) and err.max()<1e-10


if __name__=="__main__":run()
