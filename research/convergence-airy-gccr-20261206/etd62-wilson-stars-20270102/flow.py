"""FL checks. Information matrices, Brownian paths and selection entropy. No Wilson samples."""
import numpy as np
from math import log, pi

def thermal(rng,d,l):
    D0=.2+rng.random((6,6))
    idx=np.roll(np.arange(6),3)
    D0=.5*(D0+D0[idx,:][:,idx])
    D0/=np.linalg.norm(D0,2)
    D=(D0+D0[idx,:])/2
    P=D@D.T
    W=D0@D0.T
    T=lambda n:np.linalg.matrix_power(P,n)
    f=np.diag(T(l))
    k=np.sqrt(np.diag(T(2*d)))
    X=(np.outer(k,k)*W).ravel()
    V=np.outer(f,f).ravel()
    Z=np.trace(T(2*d+1+l))
    law=np.einsum('ax,xy,yb,ab->xyab',T(d),W,T(d),T(l)).reshape(36,36)/Z
    assert abs(law.sum()-1)<1e-12
    R=np.outer(X/X.sum(),V/V.sum())
    cap=(X.sum()*f.sum()/Z)**2
    assert (law**2/R).sum()<=cap+1.e-10
    channel=rng.random((36,10))
    channel/=channel.sum(1,keepdims=True)
    q=channel.T@law
    ratio=q/np.outer(q.sum(1),q.sum(0))
    assert (q*ratio**(1/3)).sum()<=cap**(1/3)+1.e-11
    assert abs((q/ratio).sum()-1)<1.e-11

def brownian(rng):
    # Two-dimensional two-symbol observation. V reveals the symbol.
    n=512
    time=1.3
    dt=time/n
    symbol=rng.choice([-1.,1.],size=(256,1))
    y0=np.array([.72,-.39])
    Y=symbol*y0
    noise=rng.normal(scale=np.sqrt(dt),size=(len(Y),n,2))
    dz=dt*Y[:,None,:]+noise
    z=dz.cumsum(1)
    score=z@y0
    # log p(z|V) / p(z), transform by Ito at each grid scale.
    target=symbol[:,0]*score[:,-1]-np.log(np.cosh(score[:,-1]))
    errors=[]
    for stride in (64,16,4,1):
        steps=n//stride
        past=np.zeros((len(Y),steps))
        past[:,1:]=score[:,stride-1:-1:stride]
        pred=np.tanh(past)
        diff=Y[:,None,:]-pred[...,None]*y0
        db=noise.reshape(len(Y),steps,stride,2).sum(2)
        J=(diff**2).sum((1,2))*stride*dt
        est=(diff*db).sum((1,2))+.5*J
        errors.append(np.mean((target-est)**2))
        Le=((1-pred**2).sum(1)*stride*dt)[:,None]*y0**2
        assert np.max(Le.sum(1))<=time*(y0@y0)+1.e-12
    assert errors[-1]<errors[0]/20 and errors[-1]<.002
    return errors

def spatial(rng):
    for m in (4,8,16,32):
        for _ in range(24):
            L=rng.exponential(size=m)
            L/=L.sum()
            # A uniform cyclic shift gives identical one-site marginals.
            weight=rng.random()*3.
            U=rng.random(size=m)*8
            KL=L@np.log(m*L)
            lam=.02
            assert lam*(U@L)<=KL+log(np.exp(lam*U).mean())+1.e-12
            Le=weight*np.array([np.roll(L,j) for j in range(m)])[:,0]
            a=m*np.mean(Le*np.log(m*Le))-weight*log(weight)
            assert abs(a-weight*KL)<1.e-12
            assert KL<=log(m) and KL>=-1.e-12
        # Identical total cost, radically different time-aggregated support.
        for field,entropy in ((np.eye(m),0.),(np.tile(np.eye(m)[0],(m,1)),log(m))):
            p=field.mean(0)
            assert abs(p@np.log((m*p).clip(min=1.e-30))-entropy)<1.e-12

def clock():
    b=11/(3*pi*pi)
    assert abs(1/(4*b)-3*pi*pi/44)<1.e-13
    j=np.repeat(np.arange(1,41),np.arange(1,41)**2)
    steps=np.log(2*j+1)
    rel=np.minimum(b/4,1/j**2)
    for i in (10,100,500,5000):
        assert steps@rel/steps.sum()<=b/4*steps[:i].sum()/steps.sum()+rel[i]+1.e-14
    assert steps@rel/steps.sum()<.003

if __name__=="__main__":
    rng=np.random.default_rng(6207)
    for d in (1,2,3):
        for l in (1,3,5,7):
            for _ in range(3): thermal(rng,d,l)
    brownian(rng)
    spatial(rng)
    clock()
    print("FL: 36 transfer controls, 256 innovation paths at 4 grids, 96 selection tests, 8 occupation examples, 4 schedule checks.")
