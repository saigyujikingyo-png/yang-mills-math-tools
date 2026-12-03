"""Independent matrix implementation of the new 42 measurement columns."""
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy.special import ive
from replay import build,run

BETA=2.299188


def matrices(f):
    a,b,c,d=np.moveaxis(f,-1,0)
    u=np.empty(a.shape+(2,2),complex)
    u[...,0,0],u[...,0,1]=a+1j*b,c+1j*d
    u[...,1,0],u[...,1,1]=-c+1j*d,a-1j*b
    return u


def adj(u):
    return np.swapaxes(u.conj(),-1,-2)


def dot(x,y):
    return (x.conj()*y).sum(axis=(-2,-1)).real*.5


def vec(x):
    return x[...,None,None]


def check(f,off):
    nt,L=f.shape[:2]
    V=L**3
    g=matrices(f).reshape(nt*V,4,2,2)
    indices=np.arange(len(g))
    parity=sum((indices//s)%L for s in (1,L,L*L))%2
    def shift(mu,sg):
        k=(V,1,L,L*L)[mu]
        n=nt if mu==0 else L
        return indices+k*(((indices//k+sg)%n)-(indices//k)%n)
    plus,minus=[[shift(mu,sg) for mu in range(4)] for sg in (1,-1)]
    def staple(u,s,d,j,fw):
        if fw:
            return u[s,j]@u[plus[j][s],d]@adj(u[plus[d][s],j])
        m=minus[j][s]
        return adj(u[m,j])@u[m,d]@u[plus[d][m],j]
    def both(u,s,d,j):
        return staple(u,s,d,j,True)+staple(u,s,d,j,False)
    def grad(c,d,i,j):
        A=both(g,c,d,i)
        B=both(g,c,d,j)
        x=g[c,d]
        st=A-B
        pt=(A+B)*.25
        p=dot(x,st)
        z=dot(x,pt)
        a=st-vec(p)*x
        b=pt-vec(z)*x
        return -BETA/np.sqrt(V)*np.stack([a,vec(z)*a+vec(p)*b,
                                 vec(2*z*z-1)*a+vec(4*p*z)*b])
    out=np.zeros((7,3,3))
    wide=[]
    for sg in (1,-1):
        u=g.copy()
        mat=np.zeros((36,36))
        for t in range(off,nt,4):
            c=t*V+np.arange(V)
            b=c if sg>0 else minus[0][c]
            grad0=[grad(c,d,i,j) for d,i,j in ((3,1,2),(1,2,3),(2,3,1))]
            obs=np.empty((4,3,3,3))
            for k in range(4):
                if k:
                    for dt in (1,2,3):
                        start=((t+sg*dt)%nt)*V
                        for s in range(start,start+V):
                            for d in (1,2,3):
                                L0=staple(u,s,d,0,sg<0)
                                R0=staple(u,s,d,0,sg>0)
                                H=L0+R0+sum(both(u,s,d,j) for j in (1,2,3) if j!=d)
                                diff=L0-R0
                                if dot(H,H)>0:
                                    diff-=H*dot(H,diff)/dot(H,H)
                                    A,B=H+diff,H-diff
                                else:
                                    A,B=L0,R0
                                u[s,d]=(B@adj(u[s,d])@A)/np.sqrt(dot(B,B)*dot(A,A))
                H=sum(both(u,b,0,j) for j in (1,2,3))
                r=BETA*np.sqrt(dot(H,H))
                factor=BETA*ive(2,r)/(r*ive(1,r))
                mean=vec(factor)*H
                for a,d in enumerate((3,1,2)):
                    v=plus[d][b]
                    y=u[(c+sg*V)%(V*nt),d]
                    for idx in range(3):
                        l,r0=u[b,0],u[v,0]
                        if idx:
                            l=np.where(vec(parity[b]==idx-1),mean,l)
                            r0=np.where(vec(parity[v]==idx-1),mean[v-b[0]],r0)
                        term=l@y@adj(r0) if sg>0 else adj(l)@y@r0
                        obs[k,a,idx]=dot(grad0[a],term).sum(axis=1)
            for a in range(3):
                mat+=np.outer(obs[:,a].ravel(),obs[:,a].ravel())
                raw,even,odd=obs[:,a].transpose((1,0,2))
                mixed=(even+odd)*.5
                sq=lambda z:np.outer(z,z)
                u0=raw-raw.mean(axis=0)
                v0=mixed-mixed.mean(axis=0)
                out[0]+=sq((even[0]-odd[0])/2)
                out[1]+=u0.T@u0/4
                out[2]+=v0.T@v0/4
                out[3]+=(u0.T@v0+v0.T@u0)/8
                out[4]+=sq((mixed[0]-mixed[1])/2)
                out[5]+=sq(raw[0]-mixed[0])
                out[6]+=sq((raw-mixed).mean(axis=0))
        wide.append(mat[np.triu_indices(36)])
    return np.concatenate((out[:,*np.triu_indices(3)].ravel(),*wide))/(3*nt/4)


def run_fixture():
    with TemporaryDirectory() as tmp:
        for L in (4,6):
            exe=build(Path(tmp)/str(L),L)
            for seed in (0,1):
                a=run(exe,seed,1,24)[0]
                field=a[:-(87+1332)].reshape(24,L,L,L,4,4)
                err=abs(check(field,seed)-a[-(45+1332):-3])
                print("matrix fixture",L,seed,"42 and 1332 maxima",err[:42].max(),err[42:].max(),"action/norm/reverse",*a[-3:],flush=True)
                assert err.max() < 5e-10 and np.all(a[-3:]<5e-10)


if __name__=="__main__":
    run_fixture()
