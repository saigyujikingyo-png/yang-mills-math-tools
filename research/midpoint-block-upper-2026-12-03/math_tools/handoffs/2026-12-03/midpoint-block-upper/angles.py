"""Local signed-loop affinity diagnostic, using exact conditional SU(2) Fourier factors."""
from pathlib import Path
import sys,json,hashlib,math
from fractions import Fraction as Q
import numpy as np
from scipy.special import iv
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT))
from scalar.shear_inverse_frames import staple,SHAPE,dot,beta
V=12**3
D=80
def kernel(r,d):
    # Normalised U_j(d) via the recurrence. k_j=I_{j+1}(r)/I_1(r).
    r=r.ravel();d=d.ravel();out=np.empty((len(r),D+1));out[:,0]=1.
    k=iv(1,r)
    assert min(k)>0
    a,b=np.ones(len(r)),2*d
    for j in range(1,D+1):
        out[:,j]=b*(iv(j+1,r)/k)
        a,b=b,2*d*b-a
    return out
def bins(n):
    e=np.linspace(0,np.pi,n+1)
    def c(k):return e if k==0 else np.sin(k*e)/k
    return np.array([np.diff(c(j)-c(j+2))/np.pi for j in range(D+1)])
def affinity(x):
    # x has axes draw, time, angle. Positive by construction.
    d=x.reshape(-1,x.shape[-1]);e=np.roll(x,3,axis=1).reshape(d.shape)
    J=d.T@e/len(d)
    # Axis interchange sends the two signed angle labels jointly to pi-theta.
    J=(J+J[::-1,::-1])/2
    assert abs(J.sum()-1)<1e-11 and J.min()>=0
    M=np.sqrt(J)
    p=np.sum((M@M.T)**2)
    return float(p)
def run():
    h=hashlib.sha256();coeff=[];raw=[];normcheck=0.;test=0.
    for chain in range(8):
        for draw in [16,48]:
            b=(ROOT/'scalar/mixed_paired_cover_probe_data'/f'chain{chain}_draw{draw}.f32').read_bytes();h.update(b)
            u=np.frombuffer(b,dtype='<f4').reshape(SHAPE).astype(float)
            u/=np.linalg.norm(u,axis=-1,keepdims=True)
            fields=[staple(u,i,3) for i in [0,1,2]]
            H=beta*sum(a+c for a,c in fields)
            r=np.sqrt(dot(H,H))
            assert r.min()>0 and r.max()<=6*beta+1e-12
            prob=[]
            for sign,st in [(1,fields[1][0]),(-1,fields[2][0])]:
                d=sign*dot(H,st)/r
                assert np.max(abs(d))<1+1e-12
                co=kernel(r,d)
                prob.append(co.reshape(6,V,D+1).mean(1))
                # Independent azimuthal density at 11 angles on 7 deterministic rows per arm.
                idx=np.arange(7)*1447;z=r.ravel()[idx,None];v=d.ravel()[idx,None]
                a=np.linspace(.11,3.03,11)[None,:]
                t=z*np.sqrt(1-v*v)*np.sin(a)
                exact=np.exp(z*v*np.cos(a))*np.sinh(t)/t*z/(2*iv(1,z))
                poly=co[idx]@(np.sin(np.arange(1,D+2)[:,None]*a)/np.sin(a))
                test=max(test,float(np.max(abs(exact-poly))))
            coeff.append((prob[0]+prob[1])/2)
            raw.append(dot(u[...,3,:],fields[1][0]-fields[2][0]).reshape(6,V).sum(1)/math.sqrt(V))
    assert h.hexdigest()=='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'
    assert test<5e-11
    coeff=np.array(coeff)
    # Uniform absolute density tail by the positive Bessel series and |U_j|<=j+1.
    z=Q('2.299188')*3;k=D+1
    rho=z*Q(k+2,(k+1)**2)
    tail=Q(k+1,math.factorial(k))*z**k/(1-rho)
    assert tail*3**28<Q(1,10**30)
    z1=coeff[:,:,1]/2;z2=(coeff[:,:,2]+1)/4
    def cc(m):return (m*np.roll(m,3,axis=1)).reshape(8,-1).mean(1)
    def desc(m):
        x=cc(m)
        return [round(float(x.mean()),12),round(float(x.std(ddof=1)/math.sqrt(8)),12)]
    raw=np.array(raw)
    results=[]
    for n in [64,243,485,970,1940]:
        y=coeff@bins(n)
        assert y.min()>0 and np.max(abs(y.sum(2)-1))<1e-12
        p=affinity(y)
        lower=p*math.exp(-18*beta**2*(np.pi/n)**2)
        # A scale diagnostic only. An empirical p is not a lower confidence bound.
        m=cc(z2).mean()+z2.mean()**2
        bound=4*V*math.sqrt(.5*(lower**(-2)-1)*m)
        results.append(dict(bins=n,plugin=round(p,14),after_width=round(lower,14),illustrative_bound=round(bound,9)))
    quadrature=[]
    for n in [96,192,384,512]:
        theta=np.pi*np.arange(1,n)/n
        nodes=2*np.sin(theta)[None,:]*np.sin(np.arange(1,D+2)[:,None]*theta)/n
        z=coeff@nodes
        assert z.min()>0 and np.max(np.abs(z.sum(2)-1))<1e-12
        p=affinity(z)
        # Descriptive empirical measure. The true population error of estimating the law is not bounded.
        bound=4*V*math.sqrt(.5*(p**(-2)-1)*(cc(z2).mean()+z2.mean()**2))
        quadrature.append(dict(order=n,plugin=round(p,13),illustrative=round(bound,5)))
    assert abs(quadrature[-1]['plugin']-quadrature[-2]['plugin'])<2e-12
    return dict(quadrature=quadrature,h=h.hexdigest(),draws=16,argument_checks=2*16*7*11,degree=D,relative_fourier_tail_lt=1e-30,
            raw_M=desc(raw),integrated_M=desc(2*math.sqrt(V)*z1),second_moment=round(float(z2.mean()),12),
            scale=4*V,rows=results,scope='same thermal circle, plug-in only, no testing or vacuum inference')
if __name__=='__main__':print(json.dumps(run(),indent=2))
