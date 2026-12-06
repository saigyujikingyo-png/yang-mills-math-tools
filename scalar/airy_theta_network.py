"""Complete theta spin-network walk and diagnostic floating spectrum.
The physical Euclidean Wilson transfer, not a Hamiltonian truncation.
"""
from fractions import Fraction
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply,eigsh,LinearOperator
from scipy.special import ive

def labels(N):
    return [(n,m,p) for n in range(N+1) for m in range(N+1-n) for p in range(min(N-n,N-m)+1)]
def dim(a):
    n,m,p=a
    return (n+m+1)*(n+p+1)*(m+p+1)
def moves(a,face):
    n,m,p=a if face==0 else (a[1],a[0],a[2])
    den=2*(n+m+1)*(n+p+1)
    cand=[((n+1,m,p),(n+1)*(n+m+p+2)),((n-1,m,p),n*(n+m+p+1)),((n,m+1,p-1),p*(m+1)),((n,m-1,p+1),m*(p+1))]
    return [(b if face==0 else (b[1],b[0],b[2]),Fraction(v,den)) for b,v in cand if v]
def exact_regression():
    from collections import defaultdict
    n=0
    for a in labels(16):
        for f in (0,1):
            assert sum(p for b,p in moves(a,f))==1
            for b,p in moves(a,f):
                assert p>0 and min(b)>=0
                assert dim(a)*p==dim(b)*dict(moves(b,f))[a]
                n+=1
        def twice(f,g):
            t=defaultdict(Fraction)
            for b,p in moves(a,f):
                for c,q in moves(b,g):t[c]+=p*q
            return dict(t)
        assert twice(0,1)==twice(1,0)
    # Shared spin 0 and 1 decomposition of w1*w2
    assert dict(moves((1,0,0),1))=={(1,1,0):Fraction(3,4),(0,0,1):Fraction(1,4)}
    print(len(labels(16)),n,'exact detailed-balance moves and commutation passed')
def build(N):
    lab=labels(N);idx={a:i for i,a in enumerate(lab)};ii=[];jj=[];v=[]
    for i,a in enumerate(lab):
        for f in (0,1):
            for b,p in moves(a,f):
                if b in idx:
                    ii.append(i);jj.append(idx[b]);v.append(float(p)*np.sqrt(dim(a)/dim(b)))
    W=csr_matrix((v,(ii,jj)),shape=(len(lab),len(lab)))
    assert np.max(abs((W-W.T).data),initial=0)<1e-12
    return lab,W
if __name__=='__main__':
    exact_regression()
    from scipy.sparse import eye
    for beta in (1.,2.299188,4.,8.,16.):
        N={1.:8,2.299188:9,4.:12,8.:17,16.:24}[beta]
        lab,W=build(N);a=np.array(lab);ks=ive(np.arange(N+1)+1,beta)/ive(1,beta)
        K=ks[a[:,0]+a[:,1]]*ks[a[:,0]+a[:,2]]**3*ks[a[:,1]+a[:,2]]**3
        G=beta*(W-2*eye(len(lab)));rt=np.sqrt(K)
        B=LinearOperator(G.shape,matvec=lambda x:rt*expm_multiply(G,rt*x),dtype=float)
        vals,vec=eigsh(B,k=3,which='LA',tol=1e-11,v0=np.ones(len(lab)))
        print(beta,N,len(lab),vals,vals[-2]/vals[-1],flush=True)
