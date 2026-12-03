"""Independent panel contractions, finite-circle weights, and the old orbit discrepancy."""
from fractions import Fraction as Q
from itertools import product
import json
import numpy as np
from cyclic import HERE,TRAIN,HOLD,read,weights,describe
from replay import read as augmented

def direct(x,b):
    # Positions: V, PV, Pv, P²v. Include both signed response and the off-diagonal cost.
    g=np.zeros((4,2,2))
    for k in range(4):
        mm,mr,rr=x[3*k:3*k+3]
        g[k]=[[mm,mr],[mr,rr-x[19+k]]]
    h=-np.diff(g,axis=0)
    a=np.r_[x[23:25],x[12:18]].reshape(4,2)
    m=-np.diff(a,axis=0)
    cost=np.block([[h[0],h[1]],[h[1],h[2]]])
    c=np.array([-.0004,.0001,.033225,.008625])
    return (2*(c@m[1:].ravel())-(c@cost@c)-x[18]/16
            +2*b*(x[26]-x[18]-c@m[:2].ravel())-b*b*(x[25]-x[26]))
def trial():
    arrays=np.concatenate([read(TRAIN),read(HOLD)]).reshape(-1,27)
    diff=0.
    for j in [0,100]:
        r=np.array([direct(x,j/1000) for x in arrays])
        diff=max(diff,float(abs(r-arrays@np.array(weights(j),float)).max()))
    assert diff<1e-15
    retrospective=[]
    for side,data in zip([4,6],augmented()):
        x=data[:,:,59:86].mean(axis=1)
        f=[]
        for j in range(-100,101):
            v=x@np.array(weights(j),float)
            a=describe(v[:8])
            f.append((a['mean']-.5*a['se'],-abs(j),-j))
        j=-max(f)[2]
        retrospective.append(dict(side=side,early=x[:,23:].mean(0).tolist(),j=j,
            four=describe(x[8:]@np.array(weights(0),float)),five=describe(x[8:]@np.array(weights(j),float))))
    return dict(contractions=2*len(arrays),err=diff,diagnostic_288=retrospective)
def orbit():
    path=HERE.parent/'transported-slab-control'
    data=np.load(path/'transport.npz',allow_pickle=False)['frames']
    other=np.load(HERE.parent/'gradient-probe/pilot-parity.npz',allow_pickle=False)['frames']
    ref=json.loads((path/'report.json').read_text())['scalar']
    out={}
    for l,new,old in zip((4,6),data,other):
        delta=old[:,:,30:36]
        v=new[:,:,30:36]-delta+new[:,:,:6]
        w=new[:,:,36:42]-new[:,:,30:36]+new[:,:,6:12]+new[:,:,12:18]-2*new[:,:,18:24]
        z=np.concatenate([v,w],axis=2).mean(axis=1)
        def t(y):
            n=len(y)
            return y.sum(axis=0)*np.sqrt(n-1)/np.sqrt(n*(y*y).sum(axis=0)-y.sum(axis=0)**2)
        q=t(z)
        a=ref[str(l)]
        assert abs(q-np.array(a['direct_control_difference_SE']+a['orbit_start_difference_SE'])).max()<1e-10
        idx=int(abs(q).argmax());drop=[t(np.delete(z,i,axis=0))[idx] for i in range(12)]
        out[l]=dict(signed=q.tolist(),max_at=idx,largest=q[idx],
                    delete_one=[min(drop),max(drop)],direct_diag=float(max(abs(q[[0,3,5]]))))
    return out
def long_arc():
    # Enumerate the two arcs on one and the same circle, not on two different circumferences.
    cases=[]
    for q,n,s in product((Q(1,2),Q(4,5)),(4,6),(1,)):
        def kernel(i,x,y):return 1+q**i*x*y
        a=list(product((-1,1),repeat=2))
        Z=1+q**(2*n)
        pairs={(u,v,x,y):kernel(n,x,y)*kernel(s,u,x)*kernel(s,y,v)*kernel(n-2*s,v,u)/(16*Z)
               for u,v in a for x,y in a}
        assert sum(pairs.values())==1
        for flat in (0,1):
            def F(x,y):return (1 if flat else q**(n//2)*(x+y))/kernel(n,x,y)
            H=sum(p*F(x,y)**2 for (u,v,x,y),p in pairs.items())
            sq=plain=wrong=Q(0)
            for u,v in a:
                J=kernel(n+2*s,u,v); L=kernel(n-2*s,v,u)
                weights=[pairs[u,v,x,y] for x,y in a]
                assert sum(weights)==J*L/(4*Z)
                G=sum(p*F(x,y) for p,(x,y) in zip(weights,a))/sum(weights)
                phi=G*J
                assert phi==(1 if flat else q**(n//2+s)*(u+v))
                sq+=J*L*G*G/(4*Z)
                plain+=phi*phi/(4*Z)
                wrong+=J*J*G*G/(4*(1+q**(2*n+4*s)))
            assert H>=sq and sq!=wrong
            if flat:assert H==plain and sq<plain
            cases.append(dict(q=str(q),n=n,s=s,flat=flat,H=str(H),G2=str(sq),t=str(plain),wrong=str(wrong)))
    return cases
if __name__=='__main__':print(json.dumps(dict(cyclic=trial(),transport=orbit(),circle=long_arc()),indent=2))
