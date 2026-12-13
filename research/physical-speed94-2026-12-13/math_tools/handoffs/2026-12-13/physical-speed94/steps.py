"""Independent endpoint and reverse-arm computations on finite positive transfers."""
import json
import numpy as np
from functools import lru_cache
from circle import matrix


def relative(x,y):
    return np.sum(x*np.log(x/y),axis=-1)


def check_case(T,R,tag):
    n=T.shape[0]
    lam=np.linalg.eigvalsh(T)
    assert lam.min()>0 and np.min(T)>0 and R%2==0
    T=T/lam[-1]
    lam/=lam[-1]
    @lru_cache(None)
    def K(s):
        return np.linalg.matrix_power(T,s)
    @lru_cache(None)
    def nu(s):
        v=lam**s
        return v/v.sum()
    @lru_cache(None)
    def pair(b,S=R):
        V=K(b)*K(S-b)
        assert abs(V.sum()/np.trace(K(S))-1)<1e-11
        return V/V.sum()
    @lru_cache(None)
    def contact(b,S):
        assert 2*b<=min(R,S)
        val=relative(nu(R),nu(S))-relative(pair(b),pair(b,S)).sum()
        assert val>=-1.e-11
        return val
    @lru_cache(None)
    def G(b):
        if 2*b==R:
            return 0.
        return contact(b,2*b)
    def bridge(h,v):
        # Arrays ordered as (z,y,x).
        T=K(v)[:,None,:]*K(h)[None,:,:]/K(v+h)[:,:,None]
        assert np.max(np.abs(T.sum(axis=-1)-1))<1.e-11
        return T
    best=0.
    worst=0.
    tol=1.e-10
    total=0
    examples=[]
    marked=0
    bands=0
    assigned=0
    for h in range(1,R//2):
        for b in range(1,R//2+1-h):
            c=b+h
            U=bridge(h,b)
            M=bridge(h,R-b-2*h)
            V=bridge(h,R-b)
            w=pair(c)
            assert np.max(np.abs(np.sum(w[:,:,None]*U,axis=1)-pair(b)))<1.e-11
            assert np.max(np.abs(np.sum(w[:,:,None]*M,axis=1)-pair(b+2*h)))<1.e-11
            lo=(w*relative(U,M)).sum()
            hi=(w*relative(U,V)).sum()
            mid=G(b)-G(c)
            assert -tol<=lo<mid+tol and mid<hi+tol
            worst=max(worst,abs(lo+contact(b,R-2*h)-mid),abs(hi-contact(c,R+2*h)-mid))
            A=K(b)[:,:,None]*K(2*h)[None,:,:]*K(R-b-2*h)[:,None,:]
            A=np.sqrt(A/A.sum())
            H=np.sum((A-A.transpose(0,2,1))**2)
            enlarged=2*(w*(1-np.sum(np.sqrt(U*M),axis=-1)**2)).sum()
            assert H<=enlarged+tol and enlarged<=2*lo+tol
            if c==R//2:
                assert abs(lo)<tol and abs(enlarged)<tol
            elif lo>1.e-9:
                best=max(best,H/lo)
            if h==1 and b in (1,2,R//2-1):
                examples.append([b,*[round(1.e12*z) for z in (lo,mid,hi,H,enlarged)]])
            assert abs(H-enlarged)<tol
            for width in range(0,R//2-c+1):
                d=R-b-width
                left=(pair(b)*np.log(K(b)/K(b+2*h))).sum()
                right=(pair(d)*np.log(K(d)/K(d-2*h))).sum()
                cost=left+right
                assert -tol<cost<mid+tol
                audit1=G(b)-contact(b,2*c)-contact(R-d,R-2*h)
                audit2=relative(pair(b),pair(b+2*h)).sum()+contact(b,R-2*h)-contact(b+width,R-2*h)
                assert max(abs(cost-audit1),abs(cost-audit2))<tol
                bands+=1
                if R==24 and n<8:
                    # Actual four-band-endpoint law, zero-width bands allowed.
                    u=width//2
                    p=K(u)[:,:,None,None]*K(width-u)[None,None,:,:]
                    q=p*K(b)[None,:,:,None]*K(d)[:,None,None,:]
                    qp=p*K(b+2*h)[None,:,:,None]*K(d-2*h)[:,None,None,:]
                    good=q>0
                    full=relative(q[good]/q.sum(),qp[good]/qp.sum())
                    assert abs(cost-full)<tol
                    assigned+=1
            total+=1
    for S in range(2,2*R+1,2):
        if S==R:
            continue
        prev=relative(nu(R),nu(S))
        for b in range(1,min(R,S)//2+1):
            v=contact(b,S)
            assert v<prev+tol
            prev=v
            marked+=1
    assert worst<tol
    return dict(tag=tag,n=T.shape[0],R=R,count=total,bands=bands,joint=assigned,gaps=marked,rows=examples,
                max_H2_over_lower=float(f'{best:.5f}'))


def check():
    rng=np.random.default_rng(124700)
    series=[]
    for base in [2,3]:
        T,_=matrix(base)
        for r in [8,12]:
            series.append(check_case(T.astype(float),r,'Z2-b'+str(base)))
    for n in (3,5,7,13):
        A=np.exp(rng.uniform(-2,2,(n,n)))
        T=A@A.T+.4*np.eye(n)
        series.append(check_case(T,24,'Gram-'+str(n)))
    return dict(atol='1e-10',sum_cases=sum(s['count'] for s in series),
                band_checks=sum(s['bands'] for s in series),
                band_joint=sum(s['joint'] for s in series),
                short_and_long_contact=sum(s['gaps'] for s in series),
                row_scale='1e-12',cases=series)


if __name__=='__main__':
    print(json.dumps(check(),sort_keys=True))
