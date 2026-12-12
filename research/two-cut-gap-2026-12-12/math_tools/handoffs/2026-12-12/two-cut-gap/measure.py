"""Descriptive replay of the old 12^3 x 6 SU(2) fields.

For each of the three orientations form the zero-momentum sum of the
plaquettes of w/2 on each of two opposed seams. Return Gram estimates
and exact pointwise gradient sums. No statistical certification is made.
"""
from pathlib import Path
import hashlib
import json
import numpy as np

SHAPE=(6,12,12,12,4,4)
DIR=(0,3,2,1)
INV=np.array([1.,-1.,-1.,-1.])
BETA=2.299188
V=12**3
ORIENT=((1,2),(1,3),(2,3))
ROOT=Path(__file__).resolve().parents[4]
DATA=ROOT/"scalar/mixed_paired_cover_probe_data"


def mul(u,v):
    a,b,c,d=np.moveaxis(u,-1,0)
    e,f,g,h=np.moveaxis(v,-1,0)
    return np.stack((a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                     a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f),axis=-1)


def step(u,mu,n=1):
    return np.roll(u,-n,axis=DIR[mu])


def sums(u):
    t=u[...,0,:]
    return {d:(u[...,d,:]+mul(mul(t,step(u[...,d,:],0)),step(t,d)*INV))/2
            for d in range(1,4)}


def stats(p):
    # q=w/2. Return per-time sums, their 3x3 metric and all higher orders.
    F=[]; G=[]; K=[]
    for mu,nu in ORIENT:
        links=[p[mu],step(p[nu],mu),step(p[mu],nu)*INV,p[nu]*INV]
        raw=mul(mul(links[0],links[1]),mul(links[2],links[3]))[...,0]
        F.append(raw.reshape(6,V).sum(axis=1)/np.sqrt(V))
        grad=np.zeros((6,12,12,12,3,4))
        diag=np.zeros_like(raw)
        for k,(d,j) in enumerate(((mu,0),(nu,mu),(mu,nu),(nu,0))):
            a,b,c=links[(k+1)%4],links[(k+2)%4],links[(k+3)%4]
            derivative=mul(mul(a,b),c)
            if k<2:
                derivative=derivative*INV
            diag+=(derivative**2).sum(axis=-1)
            if j:
                derivative=step(derivative,j,-1)
            grad[...,d-1,:]+=derivative/2
        G.append(grad.reshape(6,-1)/np.sqrt(V))
        z=[(u*u).sum(axis=-1) for u in links]
        cost=(np.prod([r+1/BETA for r in z],axis=0)-np.prod(z,axis=0)-diag/BETA)/4
        K.append(cost.reshape(6,V).mean(axis=1))
    G=np.array(G)
    B=np.einsum('itv,jtv->tij',G,G)/BETA
    diag=np.stack(K,axis=-1)
    assert np.min(diag)>0
    return np.array(F).T,B,diag,G


def self_test(u):
    # Compare analytic gradients against an independent symmetric evaluation.
    p=sums(u)
    F,B,K,G=stats(p)
    rng=np.random.default_rng(510253)
    h=rng.normal(size=(6,12,12,12,3,4))
    eps=1e-4
    def perturb(scale):
        q={i:p[i]+scale*h[...,i-1,:]/2 for i in p}
        return stats(q)[0]
    def diff(e):
        return (perturb(e)-perturb(-e))/(2*e)
    deriv=(4*diff(eps/2)-diff(eps))/3
    est=np.einsum('itv,tv->ti',G,h.reshape(6,-1))
    assert np.max(abs(deriv-est))<3e-8
    # Gauge transform all original links independently at every vertex.
    g=rng.normal(size=u.shape[:-2]+(4,))
    g/=np.linalg.norm(g,axis=-1,keepdims=True)
    transformed=np.stack([mul(mul(g,u[...,d,:]),step(g,d)*INV) for d in range(4)],axis=-2)
    Ft,Bt,Kt,_=stats(sums(transformed))
    errors=[np.max(abs(a-b)) for a,b in ((F,Ft),(B,Bt),(K,Kt))]
    assert max(errors)<5e-13
    # The transported sum in the opposite frame must give identical loops.
    x=u[...,0,:]*INV
    rev={d:(step(u[...,d,:],0)+mul(mul(x,u[...,d,:]),step(x,d)*INV))/2 for d in (1,2,3)}
    Fr,Br,Kr,_=stats(rev)
    assert max(np.max(abs(a-b)) for a,b in ((F,Fr),(B,Br),(K,Kr)))<5e-13


def read():
    digest=hashlib.sha256()
    obs=[]; costs=[]; higher=[]; plaquettes=[]
    for c in range(8):
        for draw in (16,48):
            raw=(DATA/f"chain{c}_draw{draw}.f32").read_bytes()
            digest.update(raw)
            u=np.frombuffer(raw,dtype="<f4").reshape(SHAPE).astype(float)
            sq=(u*u).sum(axis=-1,keepdims=True)
            assert abs(sq-1).max()<2e-6
            u/=np.sqrt(sq)
            if not c and draw==16:
                self_test(u)
            p=sums(u)
            f,g,k,_=stats(p)
            obs.append(f); costs.append(g); higher.append(k)
            plaquettes.append(np.mean([2*(q*q).sum(axis=-1).mean()-1 for q in p.values()]))
    return (digest.hexdigest(),np.array(obs).reshape(8,2,6,3),
            np.array(costs).reshape(8,2,6,3,3),
            np.array(higher).reshape(8,2,6,3),np.array(plaquettes))


def report():
    digest,F,G,K,P=read()
    vals={}
    for name,u in (("scalar",np.array([1,1,1.])/np.sqrt(3)),
                   ("shear",np.array([0,1.,-1])/np.sqrt(2))):
        f=F@u
        cost=np.einsum('...ij,i,j->...',G,u,u)
        extra=K@(u*u)
        for label,sign in (("even",1),("odd",-1)):
            # A j=1 expansion has cuts between times (-2,-1) and (1,2).
            v=(f+sign*np.roll(f,3,axis=2))/np.sqrt(2)
            def record(ix):
                z=v[ix]
                means=z.mean(axis=(1,2))
                # Independent chain pairs for the unknown singlet mean.
                n=len(ix)
                center=((means.sum()**2-means@means)/(n*(n-1))
                        if name=="scalar" and sign==1 else 0.)
                variance=(z*z).mean()-center
                return np.array([variance,cost[ix].mean(),extra[ix].mean(),
                                  cost[ix].mean()/variance,(cost[ix]+extra[ix]).mean()/variance])
            val=record(np.arange(8))
            leave=np.array([record(np.delete(np.arange(8),c)) for c in range(8)])
            se=np.sqrt(7*np.mean((leave-leave.mean(axis=0))**2,axis=0))
            vals[name+"_"+label]=dict(values=val.tolist(),chain_jackknife_se=se.tolist())
    return dict(input_sha256_concatenated=digest,shape=list(SHAPE),
                electric_face=float(P.mean()), beta=BETA,
                columns=["variance","first_gradient","higher_gradients","first_over_var","mixed_over_var"],
                caution="Exploratory 8-chain ratios only. No lower bound on a Poincare gap.",
                tests=vals)


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
