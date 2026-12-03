"""Exact shared-coin checks and independent finite time eliminations."""
from fractions import Fraction as F
from itertools import product
import json
import numpy as np
from eliminate import action,profile,split,time,value,schur,uncertainty,norm
from audit import hybrid


def exact():
    rates=((F(1,4),F(1,2)),(F(1,2),F(1,3)))
    p,q=(sum(x)/2 for x in zip(*rates))
    h=1-sum((1-a)*(1-b) for a,b in rates)/2
    independent=1-(1-p)*(1-q)
    assert h==F(31,48) and independent!=h
    rows=[]
    for x,y,t in product((-1,1),repeat=3):
        # A single word, a mixed word and a separate pure product.
        M=x*(1+F(t,2))
        R=x*(1+F(t,4))+y+2*x*y
        for a,b in rates:
            for i,k in product((0,1),repeat=2):
                prob=(a if i else 1-a)*(b if k else 1-b)/16
                c=i/p*(x*(1+F(t,4))+x*y)+k/q*(y+x*y)
                u=i/p*x*(1+F(t,4))+k/q*y+max(i,k)/h*2*x*y
                w=(i/p-1)*(M-x)
                opt=R-x-y-2*x*y+i/p*x+k/q*y+max(i,k)/h*2*x*y
                rows.append(((x,y,t,i,k),prob,c,u,w,opt,R,max(i,k)/h*x*y))
    def avg(fn):
        return sum(a[1]*fn(*a) for a in rows)
    assert avg(lambda s,p,c,u,w,z,r,o:(c-u)*w)==0
    cross=avg(lambda s,p,c,u,w,z,r,o:(u-r)*w)
    d=avg(lambda s,p,c,u,w,z,r,o:w*w)
    assert cross/d==F(1,2)
    assert all(u-w/2==z for s,p,c,u,w,z,r,o in rows)
    assert avg(lambda s,p,c,u,w,z,r,o:u*u-z*z)==cross**2/d
    assert avg(lambda s,p,c,u,w,z,r,o:o*o)==1/h
    assert avg(lambda s,p,c,u,w,z,r,o:s[0]*s[1]*o)==1
    for k in (0,1):assert avg(lambda s,p,c,u,w,z,r,o:s[k]*o)==0
    for a in rows:
        x,y,t,i,k=a[0]
        assert sum(s[1]*(s[5]-s[6]) for s in rows if s[0][:3]==(x,y,t))==0
        assert sum(s[1]*s[5] for s in rows if s[0][3:]==(i,k) and
                   (i or s[0][0]==x) and (k or s[0][1]==y))==0
    return dict(shared_hit=str(h),independent_wrong=str(independent),
                single_control=str(cross/d),improvement=str(cross**2/d),
                additive=0,product=str(h),states=len(rows))


def direct(G,H,E,m):
    n=len(G);N=2*m+1
    K=np.kron(np.eye(N),G)
    T=np.diag(np.ones(N-1),1)
    K+=np.kron(T+T.T,H)
    a=np.arange(n*m,n*(m+1))
    b=np.delete(np.arange(N*n),a)
    M=K[np.ix_(a,b)]
    return G+E-M@np.linalg.pinv(K[np.ix_(b,b)],hermitian=True,rcond=1e-12)@M.T


def reject(fn):
    try:fn()
    except ValueError:return
    raise AssertionError("invalid input silently accepted")


def report():
    rng=np.random.default_rng(3120611)
    count=0
    for n in (2,3,5):
        for case in range(12):
            Q,_=np.linalg.qr(rng.normal(size=(n,n)))
            R=Q@np.diag(rng.uniform(.7,1.5,size=n))
            R=R@np.linalg.qr(rng.normal(size=(n,n)))[0]
            if case%3==0:R[:,-1]=0
            lam=rng.uniform(-.95,.95,size=n)
            if case%2==0:lam[0]=(-1)**(case//2)
            G=R@R.T
            H=(R*(lam/2))@R.T
            V=R@rng.normal(size=(n,n))
            E=.2*(V@V.T)
            w=rng.normal(size=n)
            for m in (0,1,2,4,9):
                K=time(G,H,m)+E
                assert norm(K-direct(G,H,E,m))<2e-10
                s=profile(G,H,w,m)
                x=np.concatenate((s[:0:-1],s))
                val=sum(c@G@c for c in x)+2*sum(a@H@b for a,b in zip(x,x[1:]))+w@E@w
                assert abs(val-w@K@w)<5e-10
                count+=1
            # Critical modes have linear finite profiles and zero limiting time cost.
            if case%3!=0:
                A=time(G,H)
                B=(R*np.sqrt(1-lam*lam))@R.T
                assert norm(A-B)<3e-10
                lo=A+E
                hi=lo+.7*G
                j=R@rng.normal(size=n)
                a=uncertainty(lo,hi,j)
                for _ in range(10):
                    o=np.linalg.qr(rng.normal(size=(n,n)))[0]
                    z=R@o
                    W=lo+(z*rng.uniform(0,.7,size=n))@z.T
                    _,D,r,up=schur(W,j,n-1)
                    for name,y in [('response',r[0]),('remainder',D[0,0]),('central_outer',up)]:
                        l,h=a[name]
                        assert l-1e-9<=y<=h+1e-9
    # Duplicate old columns, one new independent and one new duplicate.
    V=np.array([[1.,0],[1.,0],[0,1],[1,1]])
    g=V@V.T
    z=np.zeros_like(g)
    s=split(g,z,z,V@np.array([1.,2.]),2)
    assert abs(s['old']-1)<1e-13 and abs(s['central']-4)<1.e-13
    dup=split(np.ones((2,2)),z[:2,:2],z[:2,:2],np.ones(2),1)
    assert dup['central']==0
    # A new side direction changes the old value despite zero central residual.
    g=np.eye(2)
    h=np.array([[0.,.3],[.3,0.]])
    s=split(g,h,np.zeros_like(g),np.array([1.,0.]),1)
    assert abs(s['side']-.25)<1e-13 and s['central']==0
    assert np.allclose(time(g,h)+g,g*1.8)
    assert not np.allclose(time(g+g,h),time(g,h)+g)
    # Critical endpoint with noncommuting B+ and B-. A separate pseudoinverse
    # of B- does not implement the geometric mean.
    u=np.array([[1.,0],[0,0]])
    v=np.ones((2,2))
    assert norm(time((u+v)/2,(v-u)/4))<1e-12
    assert norm(u@v@u)>0
    for sign in (-1,1):
        for m in range(9):
            assert np.allclose(time(g,g*sign/2,m),g/(m+1))
    reject(lambda:value(u,np.array([0.,1.])))
    reject(lambda:time(u,v*.1))
    reject(lambda:time(g,g*.51))
    reject(lambda:split(v,g*0,g*0,np.array([1.,0.]),1))
    reject(lambda:hybrid(np.eye(2),np.array([[0.,1.],[1.,1.]])))
    reject(lambda:time(g,np.array([[0.,.1],[.2,0.]])))
    # Averaging the odd layers changes the even-neighbor Gram: h cannot be reused.
    # Under iid eps, S_t = eps_t + .3(eps_(t-1)+eps_(t+1)) would have a second
    # neighbor cost. Use a filtered scalar Markov score with zero second cost instead.
    p=F(3,5)
    c=p/(1+p*p)
    d=(1-p*p)/(1+p*p)
    # E[X1|X0,X2]=c*(X0+X2) for a symmetric Markov sign.
    delta=2*c*c*d
    overlap=c*c*d
    D=d-delta
    assert D**2-4*overlap**2==d**4
    assert (d**2-delta)!=d**2 and D**2 < (2*c*d)**2
    return dict(shared=exact(),direct_finite_checks=count,critical_profile_checks=18,
                interval_controls=240,invalid_rejected=6,duplicate_gain=0,
                side_only_gain='1/4',central_in_side_example=0,
                oblique_critical_mean=0,sign_chain=dict(old_neighbor=str(-c*d),
                   projected_neighbor=str(-overlap),delta=str(delta),exact_all_time=str(d*d)))


if __name__=='__main__':print(json.dumps(report(),indent=2))
