"""Independent ordered-loop and matrix differentiation check of every original observation."""
import subprocess

import numpy as np


def adj(x):
    return np.swapaxes(x.conj(),-1,-2)


def inner(u,v):
    return np.real((u.conj()*v).sum(axis=(-1,-2)))/2


def shifted(a,delta):
    return np.roll(a,tuple(-i for i in delta),axis=(0,3,2,1))


def loop(field,word,target):
    # Form the actual oriented product. Differentiate every occurrence of target
    # by cycling that factor to the front, and send the result back to its site.
    delta=np.zeros(4,dtype=int)
    edges=[]
    for part in word:
        d=abs(part)-1
        if part<0:delta[d]-=1
        u=shifted(field[...,d,:,:],delta)
        edges.append((part,delta.copy(),u if part>0 else adj(u)))
        if part>0:delta[d]+=1
    assert not np.any(delta)
    product=np.eye(2)
    for _,_,u in edges:product=product@u
    traced=np.trace(product,axis1=-2,axis2=-1).real/2
    gradient=np.zeros_like(product)
    for n,(part,pos,_) in enumerate(edges):
        if abs(part)!=target:continue
        tail=np.eye(2)
        for _,_,u in edges[n+1:]+edges[:n]:tail=tail@u
        gradient+=shifted(adj(tail) if part>0 else tail,-pos)
    return traced,gradient


def direct(all_links):
    w,x,y,z=np.moveaxis(all_links,-1,0)
    field=np.empty(w.shape+(2,2),dtype=complex)
    field[...,0,0]=w+1j*x;field[...,0,1]=y+1j*z
    field[...,1,0]=-y+1j*z;field[...,1,1]=w-1j*x
    times=len(field)
    coords=np.indices((4,4,4))
    def at(x,t):return np.roll(x,-t,axis=0)
    def gram(b,c):
        q=np.einsum("...i,...j->...ij",b,c)
        return np.stack([q[...,0,0],(q[...,0,1]+q[...,1,0])/2,q[...,1,1]],axis=-1)
    def avg(x):return x.mean(axis=(1,2,3))
    records=[]
    for i,j,k in ((2,3,4),(3,4,2),(4,2,3)):
        m,gm=loop(field,[i,k,-i,-k],k)
        n,gn=loop(field,[j,k,-j,-k],k)
        r,gr=loop(field,[i,k,k,-i,-k,-k],k)
        s,gs=loop(field,[j,k,k,-j,-k,-k],k)
        ei,_=loop(field,[1,i,-1,-i],k)
        ej,_=loop(field,[1,j,-1,-j],k)
        spatial=gm+gn
        u=field[...,k-1,:,:]
        # The negative k edge of this oriented temporal plaquette is at its origin.
        past=shifted(field[...,0,:,:],[ -1,0,0,0])
        shift=np.zeros(4,dtype=int);shift[k-1]=1
        future=field[...,0,:,:]
        hp=future@at(u,1)@adj(shifted(future,shift))
        hm=adj(past)@at(u,-1)@shifted(past,shift)
        arms=[]
        for g in (gm-gn,gr-gs):
            p=inner(u,g)
            tangent=(p[...,None,None]*u-g)*(2.299188/8)
            center=3*p/8+inner(tangent,spatial)
            arms.append((center,inner(tangent,hm),inner(tangent,hp)))
        middle,left,right=(np.stack(values,axis=-1) for values in zip(*arms))
        score=middle+left+right
        rate=.2402907280+.019*np.maximum(0.,inner(spatial,spatial)-1/64-1e-9)
        mag=avg(m-n);trial=(mag+avg(r-s))/64;el=avg(ei-ej)
        source=el-at(el,1)+(mag-at(mag,2))/2
        plus=at(source,2)-at(trial,1);minus=-at(source,-4)-at(trial,-1)
        for parity in range(2):
            chosen=(coords[4-i]+coords[4-j])%2==parity
            a=score[:,chosen]
            A=a.sum(axis=1)
            prev=(middle+2*left)[:,chosen].sum(axis=1)
            nxt=(middle+2*right)[:,chosen].sum(axis=1)
            J=4*(plus[:,None]*prev+minus[:,None]*nxt)
            rp=at(rate,1)[:,chosen];rm=at(rate,-1)[:,chosen]
            rho=(rp+rm)/2
            cost=gram(a,a)
            # Take each orientation separately including its actual conditional
            # Bernoulli noise. This bypasses the closed-form coin covariance.
            mixed=np.zeros((times,3))
            for p in (rp,rm):
                b=((p/rho)[...,None]*a).sum(axis=1)
                mixed+=.5*(gram(b,b)+(cost*(p*(1-p)/rho**2)[...,None]).sum(axis=1))
            records.append(np.r_[J.mean(axis=0),J[::2].mean(axis=0),
                gram(A,A).mean(axis=0),gram(A,at(A,1)).mean(axis=0),
                (mixed-gram(A,A)).mean(axis=0),
                (cost*(.5/rp+.5/rm-1)[...,None]).sum(axis=1).mean(axis=0),
                cost.sum(axis=1).mean(axis=0)*(1/.2402907280-1),cost.sum(axis=1).mean(axis=0)])
    return np.mean(records,axis=0)


def check(exe):
    data=subprocess.check_output([str(exe),"-1","1","2","1","1","9187931","3527011"]).decode().splitlines()
    links=np.loadtxt(data[:-1],delimiter=",").reshape(32,4,4,4,4,4)
    observed=np.fromstring(data[-1],sep=",")[2:]
    reference=direct(links)
    assert observed.shape==(22,) and np.allclose(observed,reference,rtol=2e-12,atol=1e-11)
    return dict(checked=22,max_abs_error=float(np.abs(observed-reference).max()),
                response_error=float(np.abs(observed[:4]-reference[:4]).max()))
