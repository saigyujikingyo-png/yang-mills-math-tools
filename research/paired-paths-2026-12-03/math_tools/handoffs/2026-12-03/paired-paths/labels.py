"""True short posterior prefixes, independent long labels and removed block tests."""
import json
import numpy as np
from itertools import product

def main():
    rng=np.random.default_rng(7642234)
    checks=trim=prefix=0
    for t in range(56):
        n=8
        # PSD, entrywise positive. Retain all multiplicities in both circles.
        V=rng.uniform(.1,1,(n,n));T=V@V.T+np.diag(rng.uniform(.3,7,n))
        T/=np.linalg.norm(T,2)
        m,N=[(2,4),(2,6),(4,6),(4,8)][t%4]
        theta=m/N
        lam=np.linalg.eigvalsh(T)[::-1]
        p=lam**N/sum(lam**N);q=lam**m/sum(lam**m)
        S=sum(p**theta);X=S*sum(p**(2-theta))
        u=p@p
        def frame(k):
            a=np.linalg.matrix_power(T,k//2)
            return a/np.linalg.norm(a)
        F=frame(m)
        rho=(F*F).sum(1)
        R=F/np.sqrt(rho[:,None])
        K=R@R.T
        def labels(k):
            Z=rng.uniform(.01,1,(n,k));return Z/Z.sum(1,keepdims=True)
        alpha=labels(3)
        pi=rho@alpha
        joint=alpha*rho[:,None]
        pair=(joint/pi)@joint.T
        d=np.diag(joint.T@K@joint)/pi
        assert abs(d.sum()-(pair*K).sum())<1e-12
        assert np.allclose(pair.sum(1),rho)
        loss=np.zeros((n,n))
        for k in (1,2,4):
            z=(R*R).reshape(n,k,2,-1).sum(-1)
            prob=z.sum(2);root=np.sqrt(z/prob[:,:,None])
            local=1-np.einsum('ikb,jkb->ijk',root,root)
            assert np.min(local)>-1e-12
            loss+=np.sum(np.sqrt(prob[:,None,:]*prob[None,:,:])*local,axis=2)
            prefix+=n*n*k
        assert np.allclose(1-loss,K)
        c=d.sum();z=np.linalg.norm(d,1/theta)
        assert 1/S+1e-12>=z>=c*3**(theta-1)-1e-12
        assert X<=u**(1-theta)/z+1e-12
        if theta<=.5:assert X<=(u/(q@q))**(1-theta)+1e-12
        L=rng.normal(size=(n,3))@rng.normal(size=(3,n))
        assert S*(F*L).sum()**2<=np.linalg.norm(np.linalg.svd(L,compute_uv=False),2/(2-theta))**2+1e-10
        A,B=labels(4),labels(3);a=frame(N)
        C=np.sqrt(A.T@(a*a)@B)
        assert u<=np.trace(np.linalg.matrix_power(C@C.T,2))+1e-12
        assert abs(X-sum(lam**m)*sum(lam**(2*N-m))/sum(lam**N)**2)<1e-11
        checks+=1
        for mask in (np.ones_like(C),np.eye(4,3),rng.integers(0,2,C.shape)):
            G=C*mask
            bad=1.-np.sum(G*G)
            for order in (2,3,4):
                U=np.trace(np.linalg.matrix_power(G@G.T,order))
                for M,E in product((2,3,4,7),(.02,1,3)):
                    jj=np.arange(1,n//M+1)
                    I=p[jj-1]<=np.exp(N*E)*p[M*jj-1]
                    eps=p[jj[I]-1].sum()
                    rhs=np.sqrt(max(0,bad))+(U**((1-theta)/(order-1))*S*np.exp(m*E)/M)**((order-1)/(2*(order-theta)))
                    assert np.sqrt(eps)<=rhs+1e-12
                    trim+=1
    # Exact group masses 3/4 and 1/4, respective retained fractions 1/2, 1.
    good=.75*.5+.25; wrong=(9*.5+1)/10
    assert good==.625 and wrong==.55
    # Independent slices falsely share a coin. Actual purity 1, label reading 1/2.
    collision=2*(1/2)**2;assert collision==.5
    print(json.dumps(dict(positive_matrices=checks,prefix_terms=prefix,masked_rank_tests=trim,
              posterior_retained=good,equality_rejection=wrong,wrong_shared_coin=collision),indent=2))
if __name__=='__main__':main()
