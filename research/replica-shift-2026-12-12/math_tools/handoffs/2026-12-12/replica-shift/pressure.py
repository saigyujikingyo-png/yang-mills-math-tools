"""Ordinary and shifted rectangles, information defects and the positive-kernel relaxation."""
import numpy as np
import mpmath as mp


def kernel(n,c):
    v=2*((np.arange(1<<n)[:,None] >> np.arange(n))&1)-1
    a=np.sum(v*np.roll(v,1,axis=1),axis=1)
    return v,np.exp(c*(v@v.T+.5*(a[:,None]+a)))


def law(J):
    x=J.sum(axis=1)
    y=J.sum(axis=0)
    return float(np.sum(J*np.log(J/np.outer(x,y))))


def exact(c,h):
    R=2*h
    s,T=kernel(h,c)
    z,S=kernel(R,c)
    trace=lambda K,n:float(np.trace(np.linalg.matrix_power(K,n)))
    Z=trace(S,R)
    C0=trace(T,2*R)
    C2=np.linalg.matrix_power(S,R)
    u=C2[np.arange(len(z)),np.arange(len(z)).reshape(1<<h,1<<h).T.ravel()].sum()/Z
    assert 0<u<=1+1e-12
    A=np.log(trace(S,h)**2/Z)
    B=np.log(trace(T,R)**2/C0)
    D=np.log(C0/Z)
    assert abs(A-B-D)<1e-12 and D>0
    H=np.log(trace(S,h)/Z)+h*np.log(np.linalg.eigvalsh(S)[-1])
    Y=np.linalg.matrix_power(T,R)
    Y=Y**2/C0
    # P at x=0, y=0 and Q at x=h/2, y=R
    J=(s[:,0,None]==np.array([-1,1])).T@Y@(s[:,h//2,None]==np.array([-1,1]))
    IY=law(Y)
    IP=law(J)
    assert -1e-11<=IP<=IY+1e-12 and IY<=B+1e-11
    out=dict(c=c,shape=[h,2*R],H=H,D=D,half_shift=u,IY=IY,IP=IP)
    if h!=2:return {k:round(float(v),12) if k!='shape' else v for k,v in out.items()}
    v,E=kernel(2*R,c)
    L=h*(2*np.log(np.linalg.eigvalsh(S)[-1])-np.log(np.linalg.eigvalsh(E)[-1]))
    assert L>=-1e-12 and abs(np.log(trace(E,h)/C0))<1e-12
    x=np.linalg.matrix_power(E,h)
    inds=np.arange(len(v))
    t=np.array([int(1<<j) for j in range(2*R)])
    C=np.array([float(x[inds,((np.roll(v,k*h,axis=1)+1)//2)@t].sum()) for k in range(4)])
    assert abs(C[2]/Z-u)<1e-12 and abs(C[1]/C[3]-1)<1e-12
    p2=(C[0]-C[1]+C[2]-C[3])/(4*C[0])
    assert 0<=p2<=1 and abs(2*C[1]/Z-(np.exp(D)*(1-4*p2)+u))<1e-12
    assert C[1]>=Z-1e-10 and np.log(C[1]/Z)<=D
    X=np.linalg.matrix_power(E,h//2)**2/C0
    i=(v[:,0]+1)//2
    j=(v[:,R]+1)//2
    a=np.eye(2)[i]
    b=np.eye(2)[j]
    assert np.max(abs(a.T@X@b-J))<1e-12
    IX=law(X)
    assert 2*D+L<=2*H+IX-IY+1e-11
    r=np.outer(X.sum(axis=1),X.sum(axis=0))
    r0=J/np.outer(J.sum(axis=1),J.sum(axis=0))
    rec=r*(a@r0@b.T)
    assert abs(rec.sum()-1)<1e-12
    KL=np.sum(X*np.log(X/rec))
    chi2=np.sum((X-rec)**2/rec)
    assert abs(KL-(IX-IP))<1e-12 and KL<=np.log1p(chi2)+1e-13
    out.update(IX=IX,KL=KL,log1p_chi2=np.log1p(chi2),Gamma=np.log(C[1]/Z),L=L)
    return {k:round(float(v),12) if k!='shape' else v for k,v in out.items()}


def relaxed(m):
    with mp.workdps(300):
        h=m//2
        z=1-mp.mpf(1)/m**3
        def K(d,l): return 1+(d-1)*z**l
        d=4**m
        dk=2**m
        kr=K(d,h)/K(dk,m)
        Z=K(d,m)
        C0=kr**2*K(dk,2*m)
        D=mp.log(C0/Z)
        H=mp.log(K(d,m//4)/Z)
        x=mp.tanh(D/(4*m))
        q=((1+x*x)/(1+x)**2)**(2*m)
        b=K(d,2*m)/(C0*C0*q)
        n=int(mp.floor(1/b))+1
        w=(1+mp.sqrt((n-1)*(n*b-1)))/n
        assert 0<b<1 and 1<n*w<=2 and C0*w/(1+x)**(2*m)<1 and kr>1
        assert mp.almosteq((w*w+(1-w)**2/(n-1))*q*C0*C0,K(d,2*m),rel_eps=mp.mpf('1e-185'))
        C1=C0*((1-x)/(1+x))**m
        C2=C0*((1-x)/(1+x))**(2*m)
        assert mp.almosteq(C1*C1,Z*C0,rel_eps=mp.mpf('1e-190'))
        assert mp.almosteq(C2,Z,rel_eps=mp.mpf('1e-190'))
        assert H<=1/mp.mpf(m)**2 and D>mp.mpf('.65')*m
        return dict(m=m,observed_H=mp.nstr(H,13),Gamma_over_R=mp.nstr(mp.log(C1/Z)/m,13),
            magnitude_extra=int(mp.floor(mp.log10(n))))



def dyadic():
    from fractions import Fraction as F
    count=0
    T=np.array([1.,.85,.71,.29])
    C=np.array([[.4,-.3,.61,.55],[.43,.3,-.12,.16],[.3,-.23,.76,.2],[.53,.04,.1,-.73]])
    def K(b):return np.diag(T**float(b))
    for p in [2,4,8,16,32,64]:
        for n in range(4*p,8*p+1):
            g0=F(n,p)
            g=g0
            q=p
            words=[]
            while q>1:
                d=round(2*g-g0)
                assert abs(d-g0)<=F(3,2)
                g=2*g-d
                assert abs(g-g0)<=F(1,2)
                words=words+[d]+words
                q//=2
            assert g.denominator==1
            words.append(int(g))
            assert len(words)==p and min(words)>0 and sum(words)==n
            a=K(g0/2)@C@K(g0/2)
            val=np.sum(np.linalg.svd(a,compute_uv=False)**p)
            test=[]
            for rev in (0,1):
                B=np.eye(4)
                for i,t in enumerate(words):
                    B=B@(C.T if (i+rev)%2 else C)@K(t)
                test.append(np.trace(B))
            assert min(test)>=-1e-13 and val<=max(test)*(1+1.e-11)+1.e-21
            count+=1
    return count

def verify():
    return dict(dyadic=dyadic(),rectangles=[exact(c,h) for h in (2,4) for c in (.12,.25,.45,.8,1.12)],
                relaxations=[relaxed(m) for m in (8,12,16,32,64,128)])
