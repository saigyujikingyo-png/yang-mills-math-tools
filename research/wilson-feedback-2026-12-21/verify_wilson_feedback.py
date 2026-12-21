"""Checks for WS509–524. Numpy only. These are NOT Wilson ensemble samples."""
import numpy as np
from score_profile import profile

rng = np.random.default_rng(20261221)
maxdiff = 0.0
minratio = np.inf
def check(a,b,tol=1.e-8):
    global maxdiff
    err=np.max(np.abs(np.asarray(a)-np.asarray(b)))/max(1.,np.max(np.abs(a)),np.max(np.abs(b)))
    maxdiff=max(maxdiff,err)
    assert err<tol, (err,a,b)
def ge(a,b):
    global minratio
    assert a>0 and b>=-1.e-13 and a>=b*(1-1.e-7)-1.e-12*max(a,b), (a,b)
    if b>0:
        minratio=min(minratio,a/b)
def tri(H,d):
    # H is indexed starting at the base slice, pressure is d=c0 beta s.
    a=np.diff(H)
    assert min(a)>0
    P=np.inf
    for x in a[::-1]:
        P=x+1/(1/P+1/(x*d))
    return H[0]+P

def bridge(m):
    # Two coupled arms, n time bands. Two spatial variables at each interior
    # time and two independent auxiliary coordinates per band. Each band
    # mimics one four-slot electric face with matrix-valued coefficients.
    n=3*m
    D=2*(2*n-1)
    beta=np.exp(rng.uniform(-2,3))
    tau=(m-1)**2/(64*beta)
    s=tau*10**rng.uniform(-1.5,3.5)
    c0=1.5
    cut=np.zeros((m+1,D))
    eye=np.eye(D)
    X=lambda i: slice(2*(i-1),2*i)
    def spatial(j):
        return np.r_[2*j-2:2*j,2*(n-j)-2:2*(n-j)]
    prec=np.diag(np.r_[rng.uniform(.0001,.004,2*(n-1)),rng.uniform(.2,1,2*n)])
    def rot(t):
        return np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
    for i in range(1,n):
        cut[:min(i,n-i,m)+1,X(i)]=1
    for i in range(n):
        B=np.zeros((2,D))
        if i>0: B[:,X(i)]=-np.eye(2)
        if i+1<n: B[:,X(i+1)]=rot(rng.normal()*.35)@np.diag(rng.uniform(.93,1,2))
        aux=X(n+i)
        B[:,aux]=rot(rng.normal())@np.diag(rng.uniform(.05,.5,2))
        prec+=B.T@B
        cut[:,aux]=.5*((cut[:,X(i)] if i>0 else 0)+(cut[:,X(i+1)] if i+1<n else 0))
    prec*=beta
    cov=np.linalg.inv(prec)
    G=np.zeros(D)
    G[spatial(1)]=rng.normal(size=4)
    h=np.linalg.solve(prec+eye/s,G)
    r=h/s
    Q=G@cov@r
    check(Q,r@cov@r+h@h/s)
    Z=cut[3:]*h
    Cm=Z@(prec+eye/s)@Z.T
    C=np.diag(Cm)
    check(Cm,np.diag(C))
    # Evaluate the original mixed-block sum including temporal half slots.
    for p,c in zip(cut[3:],C):
        check(-.5*h@(((p[:,None]-p[None,:])**2)*prec)@h,c)
    ge(c0*beta*(h@h),sum(C))
    def whiten(j):
        ix=spatial(j)
        return np.linalg.solve(np.linalg.cholesky(cov[np.ix_(ix,ix)]),eye[ix])
    E=[whiten(j) for j in range(2,m+1)]
    S=np.array([A@cov@G for A in E])
    d=np.sum(S*S,axis=1)
    H=d[-1]/d
    # Correlation matrix of normalized scores.
    F=np.array([a@A for a,A in zip(S,E)])*H[:,None]
    check(F@cov@F.T/d[-1],np.minimum.outer(H,H))
    # Unequal blocks, T=conditional expectation in orthonormal bases.
    k=m-2
    endpoints=[0]+[j for j in range(1,k) if rng.random()<.55]+[k]
    lens=np.diff(endpoints)
    t=lens/m
    weights=[t/t.sum(),rng.dirichlet(np.ones(len(t)))]
    a=c0*beta*s/m**2
    bounds=np.zeros((2,2))
    total=np.zeros(D)
    gram=0
    for i,(u,v) in enumerate(zip(endpoints,endpoints[1:])):
        T=E[v]@cov@E[u].T
        check(T@S[u],S[v])
        loss=np.eye(4)-T@T.T
        g=E[v]@cov@(G-r)
        ge(1/np.sum(1/C[u:v]),g@np.linalg.solve(loss,g))
        w=rng.normal(size=4)
        total+=w@E[v]
        gram+=w@loss@w/(v-u)**2
        for j,p in enumerate(weights):
            x=a*p[i]/t[i]**2
            bounds[j,0]+=p[i]*S[v]@np.linalg.solve(np.eye(4)+x*loss,S[v])
            bounds[j,1]+=p[i]*d[v]/(1+x*(1-d[v]/d[u]))
    for full,reduced in bounds:
        ge(Q,full)
        ge(full,reduced)
    ge(Q*(total@cov@total+c0*beta*s*gram),(G@cov@total)**2)
    # Backward prediction and optimal choice of disjoint intervals.
    opt=np.zeros(k+1)
    for v in range(1,k+1):
        for u in range(v):
            T=E[v]@cov@E[u].T
            J=H[v]**2*S[v]@(np.eye(4)-T@T.T)@S[v]/d[-1]
            err=T.T@S[v]-(d[v]/d[u])*S[u]
            check(J,H[v]-H[u]-H[v]**2*(err@err)/d[-1])
            assert J>0
            opt[v]=max(opt[v],opt[u]+((v-u)/m)**2/J)
    ge(Q/d[-1],1/(1+a/opt[-1]))
    # Optimal near-end representative in WS521, with all exterior
    # coordinates through the first source band used for the constraint.
    near=eye[cut[2]==0]
    M=cov+eye*s
    bvec=near@cov@total
    minenergy=bvec@np.linalg.solve(near@cov@np.linalg.solve(M,cov@near.T),bvec)
    ge(total@cov@total+c0*beta*s*gram,minenergy)
    # Optimize WS513 on all single jumps, independently via the scalar dual.
    DH=np.diff(H)
    lo,hi=0.,max(1/H[1:])
    for _ in range(90):
        w=(lo+hi)/2
        prob=np.maximum(0,np.sqrt(H[1:]/w)-H[1:])/(c0*beta*s*DH)
        if sum(prob)>1: lo=w
        else: hi=w
    check(sum(prob),1)
    primal=sum(prob/(H[1:]+c0*beta*s*DH*prob))
    dual=w+sum(np.maximum(0,1-np.sqrt(w*H[1:]))**2/(c0*beta*s*DH))
    check(primal,dual)
    R=sum(1/DH)/m**2
    ge(opt[-1],R)
    tri_est=tri(H,c0*beta*s)
    A=np.minimum.outer(H[1:],H[1:])+np.diag(c0*beta*s*DH)
    check(1/tri_est,np.sum(np.linalg.solve(A,np.ones(k))))
    ge(Q/d[-1],1/tri_est)
    if m>=8:
        rows=[(i+2,d[i],None if i==1 else S[i]@(np.eye(4)-(E[i]@cov@E[i-1].T)@(E[i-1]@cov@E[i].T))@S[i]) for i in range(1,k+1)]
        stats=profile(rows,beta,s,1)
        check(stats["WS522"],1/tri(H[1:],c0*beta*s))
        ge(Q/d[-1],stats["WS522_prediction"])
        ge(stats["WS522_prediction"],stats["WS522"])
    ge(1/tri_est,primal)
    ge(primal,1/(1+a/R))

def dilation():
    # Graph-space composition inequality (524), general strict contractions.
    n=rng.integers(2,11)
    d=5
    T=np.eye(d)
    z=rng.normal(size=d)
    beg=z@z
    cost=0.
    for _ in range(n):
        M=np.linalg.qr(rng.normal(size=(d,d)))[0]@np.diag(rng.uniform(.4,.999,d))
        z=M@z
        T=M@T
        cost+=1/(z@np.linalg.solve(np.eye(d)-M@M.T,z))
    block=z@np.linalg.solve(np.eye(d)-T@T.T,z)
    ge(1/cost,block)
    ge(block,1/(1/(z@z)-1/beg))

for _ in range(128):
    bridge(rng.integers(6,19))
for _ in range(512):
    dilation()
print("128 two-arm Gaussian bridges, 512 graph contraction products")
print("max scaled equality error",maxdiff,"minimum LHS/RHS",minratio)
xi=1.5/64
target=np.tanh(1/np.sqrt(xi))/np.sqrt(xi)
print("linear H, continuum bound",target)
for m in [64,256,1024,4096,16384,65536]:
    lb=1/tri(np.arange(3,m+1)/m,xi*(m-1)**2)
    print("m",m,"discrete bound",lb)
assert abs(lb-target)<.005
