"""Three true slices, the minimum of the two orientations and two unequal arms."""
import numpy as np
from scipy.special import xlogy
from fractions import Fraction as F

def divergence(p,q):
    return np.sum(xlogy(p,p/q))

def verify():
    T=np.array([[8.,2.,1.],[2.,5.,3.],[1.,3.,7.]])
    T/=np.linalg.eigvalsh(T)[-1]
    K=lambda n:np.linalg.matrix_power(T,n)
    n=15
    Z=np.trace(K(n))
    h=np.diag(K(n))/Z
    M=np.array([[1.,-.7,-.2],[-.4,.3,-.8],[.6,.2,.9]])
    old,gate=7,3
    def insert(a,b,word):
        # One-step observable with an orientation, inside an arm of length a.
        return K(b)@(T*word)@K(a-b-1)
    B=np.array([M, M.T, np.ones_like(M), .5*(M+M.T)])
    def moments(a,b):
        A=K(a)
        U=np.stack([insert(a,b,m)/A for m in B],axis=2)
        UU=np.stack([np.stack([insert(a,b,k*l)/A for k in B],axis=2) for l in B],axis=3)
        return U,UU
    def quad(w,x,A):
        return np.einsum('ij,ija,ijab,ijb',w,x,A,x)
    def H(prob,m,Q,V):
        return np.einsum('i,iab,iab',prob,Q-m[:,:,None]*m[:,None,:],V)
    records=0
    lhs=rhs=0.
    max_hd=0.
    comp=[0.,0.]
    for old in range(5,9):
        for gate in (1,2,3):
            gap=n-1-old
            hm=K(old)
            hp=K(gap)
            p,Qm=moments(old,1)
            f,Qp=moments(gap,gate)
            m=len(B)
            p=p.reshape(9,m);f=f.reshape(9,m)
            Qm=Qm.reshape(9,m,m);Qp=Qp.reshape(9,m,m)
            twins=[]
            for d in (0,1):
                transfer=(np.kron(T,np.eye(3)) if d==0 else np.kron(np.eye(3),T))
                law=hm.ravel()[:,None]*transfer*hp.ravel()[None,:]/Z
                assert abs(law.sum()-1)<1e-13
                lam=np.minimum(law,law.T)
                pi0,pi1=law.sum(1),law.sum(0)
                hatF=law@f/pi0[:,None]
                hatP=law.T@p/pi1[:,None]
                hatQp=np.einsum('ij,jab->iab',law,Qp)/pi0[:,None,None]
                hatQm=np.einsum('ij,iab->jab',law,Qm)/pi1[:,None,None]
                uf=f[None,:,:]-hatF[:,None,:]
                wp=hatP[None,:,:]-p[:,None,:]
                jplus=quad(law,uf,Qm[:,None,:,:]+np.zeros((1,9,1,1)))
                jminus=quad(law,wp,Qp[None,:,:,:]+np.zeros((9,1,1,1)))
                assert min(jplus,jminus)>-1e-12
                assert abs(H(pi0,hatF,hatQp,Qm)-H(pi1,f,Qp,hatQm)-jplus)<1e-12
                assert abs(H(pi1,hatP,hatQm,Qp)-H(pi0,p,Qm,hatQp)-jminus)<1e-12
                # Exact orientation split, no use of a smooth small-step approximation.
                df=f[None,:,:]-f[:,None,:]
                dp=p[None,:,:]-p[:,None,:]
                full=np.einsum('ij,ia,ija',law,p,df)
                even=-.5*np.einsum('ij,ija,ija',lam,dp,df)
                rem=np.einsum('ij,ia,ija',law-lam,p,df)
                assert abs(full-even-rem)<1e-12
                h2=np.sum((np.sqrt(law)-np.sqrt(law.T))**2)
                max_hd=max(max_hd,h2)
                assert rem**2<=4*h2*np.einsum('ij,ij->',law,np.einsum('ia,ija->ij',p,df)**2)+1e-13
                # (11) Slope from the true products of the two insertions.
                signal=np.einsum('ij,ia,ja',law,p,f)
                l=gate+1+(1 if d==0 else 0)
                test=sum(np.trace((T*M0).T@K(l)@(T*M0)@K(n-l-2))/Z for M0 in B)
                assert abs(signal-test)<1e-12
                twins.append((pi0,pi1,signal))
                records+=1
            assert all(np.max(abs(twins[0][i]-twins[1][i]))<1e-13 for i in (0,1))
    # Conditional KL drift along the actual circle, one step at each opening.
    for j in range(1,n-1):
        w=K(j)[:,:,None]*T[None,:,:]*K(n-1-j)[:,None,:]/Z
        q=w.sum(0)
        assert np.allclose(w.sum((1,2)),h)
        f=w.sum(2);g=w.sum(1)
        a=divergence(w,f[:,:,None]*q[None,:,:]/h[None,:,None])
        b=divergence(w,g[:,None,:]*q[None,:,:]/h[None,None,:])
        he=np.sum((np.sqrt(w)-np.sqrt(np.swapaxes(w,1,2)))**2)
        assert he<=12*(a+b)+1e-12
        lhs+=he;rhs+=12*(a+b)
        comp[0]+=a;comp[1]+=b
    # Rectangular collision cancellation with a true fourth-order translation.
    # Explicit positive spectrum on Z/4. The test concerns only the character identity.
    tests=0
    for i in range(1,12):
        for j in range(1,i+1):
            for k in range(1,j+1):
                C0=i+2*j+k; C1=i-k; C2=i-2*j+k
                p2=F(k,C0)
                assert 2*C1==C0*(1-4*p2)+C2
                tests+=1
    return dict(arm_rows=records,largest_H2=round(max_hd,12),
                drift_H2=round(float(lhs),12),drift_bound=round(float(rhs),12),
                char_identities=tests)
