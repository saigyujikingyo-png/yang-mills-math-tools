"""Finite diagnostics for GLR27–33. No production samples."""
import numpy as np
from itertools import product

rng=np.random.default_rng(266)
worst = dict()
def leq(a, b, key):
    diff = float(np.max(np.asarray(a)-np.asarray(b)))
    worst[key]=max(worst.get(key,-np.inf),diff)
    if diff > 3e-9: raise AssertionError((key,diff,a,b))
def eq(a,b,key):
    leq(abs(np.asarray(a)-np.asarray(b)),0,key)

def onegrid(a,b,pi,cs):
    # index order W,Y collapsed to c. Use arbitrary reference pi.
    L=a[:,:,:,None]*b[:,:,None,:]
    K=np.einsum('cz,czab->cab',pi,L)
    L/=np.linalg.norm(K)
    K/=np.linalg.norm(K)
    P=K**2
    M=np.einsum('cz,czab->cab',pi,np.sqrt(L))**2
    B=np.sqrt(P.sum(2)[:,:,None]*P.sum(1)[:,None,:]/P.sum((1,2))[:,None,None])
    R=L/K[:,None]
    eq(np.sum(B**2),1,'B0norm')
    eq(np.einsum('cz,czab->cab',pi,R),1,'Rnorm')
    leq(M,K,'Msmall')
    sv=np.linalg.svd(K,compute_uv=False)
    captured=np.cumsum(np.sum(sv**2,0))
    for C,H in cs:
        G=np.einsum('cz,czab->cab',pi,R*(R<=C))
        leq(G**2,C*M/K,'Gbound')
        bad=K>H*B
        op=np.linalg.svd(K*bad,compute_uv=False)[:,0]
        leq(op,np.sqrt(P.sum((1,2)))/H,'op')
        leq(np.sum(G**2*P*bad), C/H,'bad')
        lam=C*H
        D=np.einsum('cz,czab->cab',pi,np.minimum(L,(lam*B[:,None])**2/L))
        leq(D,K,'Dsmall')
        leq(np.maximum(0,K*G-D),K*G*bad,'Dcapture')
        leq(np.linalg.norm(np.maximum(0,K*G-D))**2,C/H,'Dweighted')
        leq((K*D).sum(),captured+lam**2/np.arange(1,len(captured)+1),'finiteCV')
        leq((P*G).sum(),captured+2*(C**4/np.arange(1,len(captured)+1))**.2,'finiteG')
for trial in range(240):
    c,z,na,nb=rng.integers(2,13,size=4)
    pi=rng.dirichlet(np.ones(z),c)
    a,b=[rng.lognormal(0,2,(c,z,n)) for n in [na,nb]]
    choices=list(product([.07,.45,1.,1.8,5.,27.],[.35,1.,1.5,5.,10.,20.]))
    onegrid(a,b,pi,choices)
    if trial < 15:
        d=rng.uniform(.01,.03)
        h=np.repeat(np.eye(35)[None],2,axis=0)+d
        onegrid(h,h,np.ones((2,35))/35.,choices)

def twobox():
    # columns H (mirror separator), two (W,U,Q,Z) tuples
    base=np.asarray(list(product(range(2),repeat=9)),dtype=np.int32)
    def marginal(idx):
        key=base[:,idx] @ (2**np.arange(len(idx)))
        return np.bincount(key,weights=joint)[key]
    for _ in range(120):
        edge=rng.lognormal(0,1.25,(2,2,2,2))
        vert=rng.lognormal(0,1.25,(2,2,2))
        joint=rng.uniform(.01,1,2)[base[:,0]]
        for start in [1,5]:
            w,u,q,z=base[:,start:start+4].T
            joint*=edge[base[:,0],w,u,q]*vert[w,q,z]
        joint/=joint.sum()
        t=[1,2,5,6]
        ref=1
        js=[]
        for start in [1,5]:
            w,u,q,z=range(start,start+4)
            ref*=marginal([w,z])/marginal([w])
            js.append(np.log(marginal([w,q,z])*marginal([w])/marginal([w,q])/marginal([w,z])))
        logR=np.log(marginal(t+[4,8])/marginal(t)/ref)
        diff=np.log(marginal(t+[3,4,7,8])*marginal(t)/marginal(t+[3,7])/marginal(t+[4,8]))
        eq(js[0]+js[1],logR+diff,'two-box identity')
        for m,v in product([-1,-.1,.1,.2,.4,.6],[.4,1.,2.]):
            p=np.sum(joint*(js[0]<=m))
            ab=np.sum(joint*((js[0]<=m)&(js[1]<=m)))
            leq(p*p,ab,'RP2')
            leq(ab,np.sum(joint*(logR<=2*m+v))+np.exp(-v),'two-box estimate')
twobox()
print('Two-box tests 120, RP2 and posterior comparison at 2160 thresholds')
print('Max violation',max(worst.values()))
