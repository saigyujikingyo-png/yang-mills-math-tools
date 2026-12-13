"""Fixed-spacing order tests on true transfer matrices, with a separate integer audit."""
from fractions import Fraction as F
from functools import lru_cache
import json
from itertools import product
import numpy as np
from circle import matrix


def table(label,T,R,step,real=True):
    vals=np.linalg.eigvalsh(T)
    assert vals.min()>0 and T.min()>0 and T.shape[0]>1
    T=T/vals[-1]
    n=T.shape[0]
    @lru_cache(None)
    def K(t):
        return np.linalg.matrix_power(T,t)
    Z=np.trace(K(R))
    def tri(P,Q):
        return .5*np.sum((P-Q)**2/(P+Q))
    rows=[]
    checks=0
    turn=0
    active=0
    def top(t):
        return np.trace(K(t))
    J=np.log(top(R+step)*top(R-step)/Z**2)
    shift=.5*np.log(top(R-step)/top(R+step))
    for l in range(1,(R-3*step)//2+1):
        c=R-l-step
        A=K(l)
        C=K(c)
        B=K(l+step)
        D=K(c+step)
        bridge=K(step)
        p=A*D/Z
        q=B*C/Z
        P=A[:,:,None]*bridge[None,:,:]*C[:,None,:]/Z
        Q=P.transpose(0,2,1)
        G=2*P*Q/(P+Q)
        T3=tri(P,Q)
        T2=tri(p,q)
        assert -1.e-12<=T2<=T3+1.e-12
        if real:
            assert np.linalg.eigvalsh(G).min()>-1.e-13
        assert abs(1-G.sum()-T3)<1.e-11
        # V_j and V_{j+step} checked at several tilts. All arrays use the untilted Z.
        best=0.
        for v in (-3.,-1.,-.25,0.,.25,1.,3.):
            s=np.exp(shift+v)
            def row(j):
                k=R-j-step
                a,b=K(j),s*K(j+step)
                c,d=K(k),s*K(k+step)
                f=(b-a)/(a+b)
                val=(b*c-a*d)/(Z*s)
                marked=(f*val).sum()
                Ak=((c+d)*(a+b)*f**2).sum()/(Z*s)
                Xk=((b-a)*(d-c)).sum()/(Z*s)
                assert abs(Ak-Xk-2*marked)<1.e-10
                return marked,f
            V,f=row(l)
            W,g=row(l+step)
            assert -1.e-12<W<V+2.e-12
            assert V<=(4+2*np.sqrt(5))*T3+1.e-12
            X=(A+s*B)[:,:,None]*bridge[None,:,:]*(K(c-step)+s*C)[:,None,:]/(s*Z)
            assert np.min(X-P)>-1.e-12
            cost=np.sum(X*(f[:,:,None]-g[:,None,:])**2)
            assert abs(cost-2*(V-W))<1.e-10
            delta=f[:,None,:]-f[:,:,None]
            assert abs(V-(P*delta).sum())<1.e-11
            assert np.sum(G*delta**2)<=2*np.sum(G*(f[:,:,None]-g[:,None,:])**2)+1.e-11
            assert V**2<=T3*(8*(V-W)+4*T3)+1.e-11
            best=max(best,V)
            if real:
                # One common endpoint and one integrated band, both tested by summing all endpoints.
                width=(R-step)//2-l
                d=c-width
                neg,h=row(d)
                assert neg<1.e-12
                for w in (width,):
                    common=K(w)[None,:,:]/Z
                    U=common*A[:,:,None]*K(d+step)[:,None,:]
                    V0=common*B[:,:,None]*K(d)[:,None,:]
                    dense=(f[:,:,None]-h[:,None,:])*(V0-U)
                    assert abs(V+neg-dense.sum())<1.e-10
                    tf=tri(U,V0)
                    rep=(1-f[:,:,None]*h[:,None,:])*(U-V0)**2/(U+V0)
                    assert abs(V+neg-rep.sum())<1.e-10
                    if abs(v)<1.e-10:
                        turn+=1
                        for k in (2.,6.,10.,18.):
                            bound=(4+2*np.sqrt(5))*(2+J/2+k)*T3+2*np.exp(-k)
                            assert tf<=bound+1.e-11
                            active+=int(bound<1)
            checks+=1
        rows.append([l,round(1.e12*T3),round(1.e12*T2),round(1.e12*best)])
    return dict(name=label,size=n,R=R,step=step,tilts=checks,band_rows=turn,
                active_bounds=active,rows=rows)


def exact_order():
    # Direct integer eigenvalue-free check. Full Z2 Wilson orbit transfer, not a spin surrogate.
    T,_=matrix(2)
    n=T.shape[0]
    @lru_cache(None)
    def K(t):
        return np.linalg.matrix_power(T,t)
    def interval(a,b,k=20):
        v=10**k
        h=0
        count=0
        for x,y in zip(a.flat,b.flat):
            h+=int(x-y)**2*v//(2*int(x+y))
            count+=int(x!=y)
        return [h,h+count]
    out=[]
    for R,l,h in ((8,1,1),(12,2,2),(20,6,2),(28,7,4)):
        Z=K(R).trace()
        omega=K(l)[:,:,None]*K(h)[None,:,:]*K(R-l-h)[:,None,:]
        assert omega.sum()==Z
        a,b=interval(omega,omega.transpose(0,2,1))
        scale=10**20
        assert a>0 and b<scale*Z
        lo=a//Z
        hi=(b+Z-1)//Z
        assert hi-lo<=2
        P=K(l)*K(R-l)
        Q=K(l+h)*K(R-l-h)
        sums=[]
        for j in (-6,-3,0,3,6):
            s=F(int(K(l).trace()),int(K(l+h).trace()))*F(2)**j
            val=F(0)
            # Exact a posteriori rational inequality, no square roots or tolerances.
            for A,B,x,y in zip(K(l).flat,K(l+h).flat,P.flat,Q.flat):
                a1=int(A)*s.denominator
                b1=int(B)*s.numerator
                val+=F((b1-a1)*int(y-x),b1+a1)
            v=val/Z
            t=F(lo,scale)
            assert v>=0 and v*v<=t*(8*v+4*t)
            sums.append(int(v*scale))
        out.append([R,l,h,int(lo),int(hi),sums])
    return out


def symmetric_three():
    # S3 as x -> a*x+b on F3. 4D Wilson with one spatial site, period R in time.
    E=tuple(product([1,-1],range(3)))
    def mul(x,y):
        return (x[0]*y[0],(x[0]*y[1]+x[1])%3)
    def inv(x):
        return (x[0],(-x[0]*x[1])%3)
    def rotate(g,x):
        return mul(mul(g,x),inv(g))
    def ch(x):
        return (2 if x[1]==0 else -1) if x[0]==1 else 0
    orbit=lambda X:{tuple(rotate(g,x) for x in X) for g in E}
    reps=[x for x in product(E,repeat=3) if x==min(orbit(x))]
    n=len(reps)
    assert n==49 and sum(len(orbit(x)) for x in reps)==216
    def magnetic(X):
        return sum(ch(mul(rotate(X[i],X[j]),inv(X[j]))) for i in range(3) for j in range(i))
    def electric(X,Y):
        return sum(ch(mul(x,inv(y))) for x,y in zip(X,Y))
    mat=[]
    for X in reps:
        w=magnetic(X)
        line=[]
        for Y in reps:
            # beta=4log(2), normalized real trace ch/2. Offset 12 keeps integer powers.
            m=w+magnetic(Y)+12
            line.append(sum(2**(m+2*electric(X,y)) for y in orbit(Y))*len(orbit(X)))
        mat.append(line)
    K=np.array(mat,dtype=object)
    assert np.all(K==K.T)
    u=np.sqrt([len(orbit(x)) for x in reps])
    return np.array(K,dtype=float)/np.outer(u,u)


def check():
    controls=[]
    for v in (2,3):
        T,_=matrix(v)
        for r,h in ((12,1),(16,2),(20,3)):
            controls.append(table('Z2-b'+str(v),np.array(T,dtype=float),r,h))
    S=symmetric_three()
    controls.append(table('S3',S,12,2))
    rng=np.random.default_rng(487004)
    for i in range(33):
        g=np.exp(rng.uniform(-4,4,(i%11+2,i%11+2)))
        M=g@g.T+np.eye(len(g))*.125
        controls.append(table('test',M,16,i%3+1,False))
    return dict(sample=controls[:7],float_scale='1e-12',atol='1e-10',cases=len(controls),
                tilts=sum(x['tilts'] for x in controls),verified_full=exact_order(),
                verified_scale='1e-20')


if __name__=='__main__':
    print(json.dumps(check(),sort_keys=True))
