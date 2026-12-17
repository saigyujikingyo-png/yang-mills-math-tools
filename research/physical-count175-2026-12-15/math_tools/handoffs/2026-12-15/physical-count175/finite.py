"""Exact geometric power checks, and strict finite comparisons with two tags."""
import numpy as np
from fractions import Fraction as F
from itertools import product


def near(x,y,t=2e-10):
    np.testing.assert_allclose(x,y,rtol=t,atol=t)


def exact():
    tests=0
    # Actual diametric geometries. Sign and time arguments in PC7-8, PC12,
    # PC38, PC44-47. Fraction powers use a common substep.
    for L in range(2048,8193,8):
        b=L//256
        s=16*b
        assert 0<=L-16*s<256 and L//2-s>6*s
        assert s//2 < (L+30)//31 < L//29
        assert 2*(L//29)<L//14
        assert 3*L//14+L//29<L//4
        tests+=1
    for x in (F(j,12) for j in range(28)):
        for q in range(2,25):
            assert x**q-1-q*(x-1)==(x-1)**2*sum(
                (q-1-r)*x**r for r in range(q-1))
            for k in (2,5,11):
                assert x**(k-2)*(x-1)**2==x**k-2*x**(k-1)+x**(k-2)
                tests+=1
    for a,b,c in product(range(-9,10),range(1,8), range(15)):
        x,y=F(a,7),F(b,5)
        assert (x+c*y)*(x+(14-c)*y)-x*(x+14*y)==c*(14-c)*y*y
        tests+=1
    print('PC1–47  integer layouts, polynomial powers and time changes',tests)


def finite_tables():
    # EC2 normalization is not required for the following finite identities.
    rng=np.random.default_rng(1751217)
    count=0
    for m in range(2,9):
        for it in range(9):
            U=rng.uniform(0,.04,(m,m))
            U=U+U.T
            U+=np.diag(rng.uniform(.5,.9,m))
            U/=np.linalg.norm(U,2)
            V=U@U
            W=V@V
            A=rng.integers(0,m,size=(m,m))
            A=np.tril(A)+np.tril(A,-1).T
            H=np.array([U@(V*(A==j))@U for j in range(m)])
            near(sum(H),W)
            M=np.linalg.matrix_power(H,4)
            S=np.linalg.matrix_power(W,4)
            gap=np.linalg.matrix_power(S,7)
            D=S-M
            assert D.min()>-1e-12
            Ctilde=np.array([(V*(A==j)) for j in range(m)])
            red=Ctilde@V@Ctilde@V@Ctilde@V@Ctilde
            near(U@red@U,M)
            raw=np.linalg.matrix_power(U,14)-red
            assert np.min(raw)>-1e-12
            vals,vec=np.linalg.eigh(H)
            f=abs(vec[:,:,-1])
            f=f.T
            theta=vals[:,-1]**4
            h2=H@H
            Y=np.column_stack([D[j]@f[:,j] for j in range(m)])
            Ybar=np.column_stack([raw[j]@U@f[:,j] for j in range(m)])
            near(U@Ybar,Y)
            near(Y,S@f-f*theta)
            z=rng.uniform(0,1,m)
            assert np.linalg.norm(Ybar@z)**2<=(Ybar@z)@np.linalg.matrix_power(U,15)@(f@z)+1e-12
            L=np.linalg.matrix_power(U,112)
            G=np.block([[h2[i]@L@h2[j] for j in range(m)] for i in range(m)])
            assert np.linalg.eigvalsh(G).min()>-2e-10
            assert np.linalg.norm(G,2)<=1+1e-10
            qr=np.zeros((m*m,m))
            for j in range(m):
                qr[j*m:(j+1)*m,j]=f[:,j]
            G0=qr.T@G@qr
            B=(G.reshape(m,m,m,m)**2).sum(axis=(1,3))
            near(B,np.einsum('iab,jba->ij',M@gap,M@gap))
            assert (B-G0**2).min()>=-1e-10
            assert G0.sum()<=m+1e-10
            d=np.einsum('ij,ij->j',f,S@f)
            Y0=S@f-f*d
            near(((S@Y0-Y0)**2).sum(),np.trace(Y0.T@(S@S-2*S+np.eye(m))@Y0))
            for j in range(m):
                for r in (1,2,4,9,13):
                    total=np.linalg.matrix_power(D[j],r)
                    mono=sum(np.linalg.matrix_power(M[i],r) for i in range(m) if i!=j)
                    err=total-mono
                    bad=np.linalg.matrix_power(S,r)-sum(np.linalg.matrix_power(M,r))
                    assert np.min(err)>=-1e-10 and np.min(bad-err)>=-1e-10
                    outside=D[j]@np.linalg.matrix_power(M[j],14-r)@D[j]
                    near(np.trace(outside@total),np.trace(
                        np.linalg.matrix_power(M[j],14-r)@np.linalg.matrix_power(D[j],r+2)))
                    assert np.trace(err@outside)<=np.trace(bad@outside)+1e-12
                    count+=1
    print('PC7–47   original laws, interior colours, norms and margins',count)


def exact_blocks():
    # Z_q x Z_h, q-1 in-block alternative labels on each connected component, h components.
    # W_t = I + A(t) P_components + B(t) P_uniform is strictly positive
    # at positive time. q and h are independently variable. C,H commute.
    # Three invariant coordinates: j, peers, outsiders. Compute all labels
    # at once from the diagonal label and one representative of each pair.
    from math import sqrt, expm1, exp, log
    def diagnostic(q,h):
        n=q*h
        kappa=sqrt(q/n)
        eps=n**-4
        # Raw exponents kappa(1-1/q), -kappa/q, plus an eps shift at uniform.
        def coefficients(t):
            a=exp(-kappa*t/q)
            return a,a*expm1(kappa*t)/q,a*exp(kappa*t)*expm1(t*eps)/n
        def vals(t):
            a,b,c=coefficients(t)
            return n*(a+b+c)
        tilt=log(vals(1)/vals(2))
        def W(t,mults,groups):
            a,b,c=coefficients(t)
            r=np.asarray(mults,dtype=float)**.5
            return exp(t*tilt)*(np.eye(len(r))*a+
                np.outer(r,r)*(b*np.equal.outer(groups,groups)+c))
        def kernel(targ,mults,groups):
            # Same endpoint reports the vertex, different endpoints give
            # a fair coin between them. The text also gives an implementation
            # by a deterministic rule using independent endpoint marks.
            P=W(1/256,mults,groups)
            K=W(1/128,mults,groups)
            ix=(np.arange(len(P))==targ).astype(float)
            return P@(K*(ix[:,None]+ix[None,:])/2)@P
        m_v=[1,q-1,n-q] if h>1 else [1,q-1]
        g_v=[0,0,1] if h>1 else [0,0]
        H=kernel(0,m_v,g_v)
        M=np.linalg.matrix_power(H,4)
        S=W(1/16,m_v,g_v)
        D=S-M
        p=[n*np.trace(np.linalg.matrix_power(M,16-k)@np.linalg.matrix_power(D,k))
           for k in range(1,16)]
        assert min(p)>-1e-10
        curv=p[3]-2*p[2]+p[1]
        out=0.
        F=0.
        t2=0.
        gap=np.zeros(15)
        errtime=0.
        allruns=np.zeros(13)
        root=0.
        cross=[0.,0.]
        for peer in (True,False):
            if not peer and h==1: continue
            if peer:
                mult=[1,1,q-2,n-q]
                groups=[0,0,0,1]
                reps=n*(q-1)
            else:
                mult=[1,1,q-1,q-1,n-2*q]
                groups=[0,1,0,1,2]
                reps=n*(n-q)
            ixs=[i for i in range(len(mult)) if mult[i]]
            mult=[mult[i] for i in ixs]
            groups=[groups[i] for i in ixs]
            A=kernel(0,mult,groups)
            B=kernel(1,mult,groups)
            a=np.linalg.matrix_power(A,4)
            b=np.linalg.matrix_power(B,4)
            f=abs(np.linalg.eigh(A)[1][:,-1])
            v=abs(np.linalg.eigh(B)[1][:,-1])
            Q=W(1/16,mult,groups)
            d=Q-a
            F+=reps*(f@v)**2
            t2+=reps*(v@(Q@f-f))**2
            pair=np.array([reps*np.trace(a@W(i/16,mult,groups)@b@W((14-i)/16,mult,groups))
                         for i in range(15)])
            gap+=pair
            if peer: out=pair[7]
            root+=sqrt(max(0.,reps*pair[7]))
            runs=np.array([reps*np.trace(np.linalg.matrix_power(a,14-r)@d@
                            np.linalg.matrix_power(b,r)@d) for r in range(1,14)])
            allruns+=runs
            # In this symmetric table the two PC50 directions are equal.
            cross[0 if peer else 1]=16*sqrt(max(0.,n*runs[0]/(reps*vals(1)*exp(tilt))))
            errtime+=max(abs(pair[i]-pair[0]-i*(14-i)*runs[0]) for i in range(15))
        diag=16*expm1(log(n*np.trace(np.linalg.matrix_power(M,16))/(vals(1)*exp(tilt)))/16)
        a0=diag-cross[0]
        a1=diag+(q-1)*cross[0]-q*cross[1]
        a2=a1+n*cross[1]
        original=np.array([-kappa/q, kappa*(1-1/q), kappa*(1-1/q)+eps])+tilt
        fitted=np.array([a0,a1,a2])
        ranks=np.array([n-h,h-1,1])
        cut=2/sqrt(n)
        loss=np.sum(ranks*(np.clip(original,-cut,cut)-np.clip(fitted,-cut,cut))**2)**.5
        if n>=2**16: assert loss<.012
        if n==2**18: assert loss<.006
        assert (allruns-p[2:]).max()<1.e-8
        assert gap[7]>0 and 0<=out<=gap[7]+1.e-10
        near(gap,gap[::-1])
        return np.array([curv, p[1], root/n, out/gap[7],errtime,
                         max(abs(allruns-p[2:])),max(abs(allruns-t2)),F,t2,tilt+kappa*(1-1/q)+eps,loss])
    print('PC controls   q,h   D_run  P2  root/X  within  parabola  interior  T_sq_error  F2  T2  top  PC51_clipped')
    for j in (4,6,8,10,12,14,16,18):
        for q,h in ((2**j,1),(2,2**(j-1)),(2**(j//2),2**(j//2))):
            row=diagnostic(q,h)
            if j>=4:
                print(q,h,*['%.8g'%x for x in row])
            if j>=12:
                assert row[1]>.001
                if h==1:
                    assert row[0]>9e-6 and row[2]>.5
                else:
                    assert row[0]<.00001 and row[2]<.2
                    assert row[4]<.08*row[9] and row[5]<.0033*row[9] and row[6]<.0001
    print('PC multiscale comparisons',24)
