"""All weights below live on a single unaltered circle or a specified open segment."""
import numpy as np
from math import sqrt, log, exp, pi
from scipy.special import i1
from count import z2

def coloured(E,T):
    rng=np.random.default_rng(1045)
    gains=[]
    bads=[]
    # Keep odd time links at sites 1 and 2. Integrate sites 0 and 3.
    group=(np.arange(16)//2)%4
    for _ in range(144):
        x,x1,y,y1=map(int,rng.choice(32,size=4,replace=False))
        odds=[np.outer(E[x,:,a],E[x1,:,b]) for a,b in ((y,y1),(y1,y))]
        w=np.array(odds)
        n=w.sum()
        signs=np.array([1.,-1.])[:,None,None]
        chi=(w*signs).sum()/n
        a,b=T[x,y]*T[x1,y1],T[x,y1]*T[x1,y]
        assert abs(chi-(a-b)/(a+b))<1e-14
        def estimate(weights):
            return float(np.sum((weights[0]-weights[1])**2/(weights[0]+weights[1]))/n)
        raw=estimate(w)
        z=np.zeros((2,4,4))
        for sign in (0,1):
            np.add.at(z[sign],(group[:,None],group[None,:]),w[sign])
        col=estimate(z)
        assert chi**2<=col+1e-13 and col<=raw+1e-13 and raw<=1+1e-13
        gains.append([raw-col,col-chi**2])
        # Simultaneous, adaptive functions. Flips include a real Z2 gauge action.
        corrections=[]
        one_sided=[]
        def flip(u,a,b):return u[::-1,np.arange(16)^a,:][:,:,np.arange(16)^b]
        for a,b in ((0,0),(1,2),(3,4)):
            partner=flip(w,a,b)
            rate=partner/(partner+w)
            # Chosen after looking at the root. Must also read the other end.
            control=(rate>.5)*.375
            corrections.append(signs*rate*(control+flip(control,a,b)))
            one_sided.append(signs*2*rate*control)
        Y=signs-sum(corrections)
        assert abs((w*Y).sum()/n-chi)<5e-14
        assert (w*Y**2).sum()/n>=chi**2-5e-14
        bads.append(abs((w*(signs-sum(one_sided))).sum()/n-chi))
    assert max(bads)>.025
    return dict(cases=len(gains),colour_savings=float(np.mean(gains,axis=0)[0]),
                unresolved_after_colour=float(np.mean(gains,axis=0)[1]),
                missing_partner_bias=float(max(bads)))

def double(T):
    # Two time steps, summing all 32 intermediate orbits independently.
    T=T/np.linalg.eigvalsh(T)[-1]
    G=T@T
    rng=np.random.default_rng(2334)
    cases=[]
    mistakes=[]
    for _ in range(72):
        x,x1,y,y1=map(int,rng.choice(32,size=4,replace=False))
        w=np.array([np.outer(T[x]*T[:,i],T[x1]*T[:,j]) for i,j in ((y,y1),(y1,y))])
        w/=w.sum()
        s=np.broadcast_to(np.array([1.,-1.])[:,None,None],w.shape)
        chi=(w*s).sum()
        a,b=G[x,y]*G[x1,y1],G[x,y1]*G[x1,y]
        assert abs(chi-(a-b)/(a+b))<1e-13
        def flip(z):return z[::-1].transpose(0,2,1)
        def orbit(z):return (w*z+flip(w*z))/(w+flip(w))
        def orbit2(z):return (w*z+(w*z)[::-1])/(w+w[::-1])
        def mid(z):return (w*z).sum(axis=(1,2),keepdims=True)/w.sum(axis=(1,2),keepdims=True)
        C=(w*orbit(s)**2).sum()
        # Relative defect of the augmented proposal, computed both ways.
        alpha=w[0].sum()
        p=w[0]/alpha
        q=w[1].T/w[1].sum()
        overlap=np.sum(p*q/(alpha*p+(1-alpha)*q))
        assert overlap+1e-13>=np.sum(np.sqrt(p*q))**2
        assert abs(1-C-(1-chi**2)*overlap)<3e-13
        fac=1-overlap
        z=s
        for k in (1,2,3,4):
            z=mid(orbit(z))
            assert np.max(abs(z-chi-fac**k*(s-chi)))<6e-12
            assert abs((w*z**2).sum()-chi**2-fac**(2*k)*(1-chi**2))<3e-12
        y0=s-orbit(s)
        y1=s-orbit2(s)
        mat=np.array([y0,y1,y0+y1]).reshape(3,-1)
        A=(mat*w.ravel())@mat.T
        B=mat@(w*s).ravel()
        coeff=np.linalg.pinv(A,hermitian=True,rcond=1e-12)@B
        value=1-B@coeff
        assert value+1e-12>=chi**2 and value<=C+1e-12
        assert abs(value-(w.ravel()*(s.ravel()-coeff@mat)**2).sum())<4e-12
        cases.append([chi**2,C,value,(w*z**2).sum()])
        mistakes.append(float(abs((w*s*s).sum()-(w*z**2).sum())))
    return dict(cases=len(cases),mean_costs=np.mean(cases,axis=0).tolist(),
                max_self_square_error=max(mistakes))

def su2():
    # Verify the entire even-colour integral of six temporal staples on the
    # spatial 2^3 graph. These fixed backgrounds are not thermal measurements.
    rng=np.random.default_rng(6223)
    def unit(shape):
        x=rng.normal(size=tuple(shape)+(4,))
        return x/np.linalg.norm(x,axis=-1,keepdims=True)
    def matrix(x):
        a,b,c,d=np.moveaxis(x,-1,0)
        return np.stack([a+1j*b,c+1j*d,-c+1j*d,a-1j*b],axis=-1).reshape(x.shape[:-1]+(2,2))
    def mul(x,y):
        a=x[...,0:1]*y[...,0:1]-(x[...,1:]*y[...,1:]).sum(-1,keepdims=True)
        b=x[...,0:1]*y[...,1:]+x[...,1:]*y[...,0:1]+np.cross(x[...,1:],y[...,1:])
        return np.concatenate([a,b],axis=-1)
    def conj(x):return x*np.array([1,-1,-1,-1])
    def adj(x):return x.conj().swapaxes(-2,-1)
    theta=np.arange(1,129)*pi/129
    xi=np.cos(theta)
    wt=2*np.sin(theta)**2/129
    start=np.repeat(np.arange(8),3)
    end=start^np.tile([1,2,4],8)
    evens=[0,3,5,6]
    maxerr=[0.,0.,0.]
    values=[]
    for beta in (2.299188,2.510363):
        for _ in range(10):
            low=unit([2,24]);high=unit([2,24]);g=unit([2,8])
            def seam(h,flip):
                endlinks=high[::-1] if flip else high
                return mul(mul(mul(low,h[:,end]),conj(endlinks)),conj(h[:,start]))[...,0]
            logweights=[]
            for flip in (False,True):
                ans=seam(g,flip)
                C=matrix(low)@matrix(g[:,end])@adj(matrix(high[::-1] if flip else high))@adj(matrix(g[:,start]))
                err=np.max(abs(ans-.5*np.trace(C,axis1=-1,axis2=-2).real))
                maxerr[0]=max(maxerr[0],float(err))
                b=[]
                for e in np.eye(4):
                    h=g.copy()
                    h[:,evens]=e
                    allfaces=seam(h,flip)
                    b.append(np.stack([allfaces[:,(start==v)|(end==v)].sum(1) for v in evens],axis=1))
                b=beta*np.stack(b,axis=-1)
                rec=np.sum(g[:,evens]*b)
                maxerr[1]=max(maxerr[1],float(abs(rec-beta*ans.sum())))
                radius=np.linalg.norm(b,axis=-1)
                integral=2*i1(radius)/radius
                independent=np.exp(radius[...,None]*xi)@wt
                maxerr[2]=max(maxerr[2],float(np.max(abs(independent/integral-1))))
                logweights.append(float(np.log(integral).sum()))
            values.append(float(np.tanh((logweights[0]-logweights[1])/2)**2))
    assert max(maxerr)<2e-12
    return dict(fixed_pairs=len(values),integrals=16*len(values),max_errors=maxerr,
                examples=values[:3])

def verify():
    T,_,E=z2()
    return dict(orbit=coloured(E,T),segment=double(T),checkerboard=su2())
