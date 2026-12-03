"""Independent numerical checks of the conditional-integration identities.
Fixed deterministic test fields, not Wilson samples."""
import math
import json
import numpy as np

def sphere():
    i=np.arange(1,97)
    t=np.cos(np.pi*i/97)[:,None]
    w=(1-t*t)
    u,s=np.polynomial.legendre.leggauss(10)
    y=np.sqrt(1-t*t)*u[None,:]
    count=0
    for beta in (2.,2.299188,2.510363,3.,7.):
        for length in (0.,.5,1.,3.,4.,5.,6.):
            for c in (-1.,-.25,0.,.5,1.):
                if length**2+1-2*length*c>25+1e-12:continue
                h=c*t+math.sqrt(1-c*c)*y
                H=length*t
                d=H-2*h
                norm=length**2+4-4*length*c
                Da2=norm-d*d
                Dh2=1-h*h
                L=-3*d+beta*(length**2-2*length*c-H*d)
                f5=beta*(length**2+1-2*length*c-(H-h)**2)-3*(H-h)
                f1=beta*Dh2-3*h
                weight=w*np.exp(beta*length*(t-1))*s[None,:]
                weight=weight/np.sum(weight)
                def E(v):return np.sum(v*weight)
                assert np.max(abs(f5-f1-L))<2e-12
                assert abs(E(L))<2e-12
                assert abs(E(L*L)-E(3*d*d+(2+beta*H)*Da2))<2e-9
                assert abs(beta*E(Da2)-(3*E(H)-12*E(h)+4*beta*E(Dh2)))<2e-10
                count+=1
    return count
def checker():
    # edge incidence gives two sharp models for the 2D checkerboard factor
    count=0
    for L in (4,6,8):
        T=np.roll(np.eye(L),1,axis=0)
        I=np.eye(L)
        U,V=np.kron(T,I),np.kron(I,T)
        Xi=np.diag([(-1)**(i+j) for i in range(L) for j in range(L)])
        for t in (0,.25,.5,.75,1):
            A=t*(U+U.T)/2+(1-t)*(V+V.T)/2
            D=np.eye(L*L)+A
            assert np.array_equal(D+Xi@D@Xi,2*np.eye(L*L))
            eig=np.linalg.eigvalsh(D)
            assert abs(eig[0])<1e-12 and abs(eig[-1]-2)<1e-12
            count+=1
    return count
def arcs():
    # Fourier coefficients of {abs(sin t)>=1/sqrt(2)}.
    for d in range(19):
        n=np.arange(d+1)
        k=(n[:,None]-n[None,:])
        M=np.zeros_like(k,dtype=float)
        for j in range(1,d+1):
            if j%2==0:M[abs(k)==j]=-2*math.sin(j*math.pi/4)/(j*math.pi)
        np.fill_diagonal(M,.5)
        assert np.linalg.eigvalsh(M)[0]>=1/(4*4**d)-1e-14
    return 19
if __name__=='__main__':print(json.dumps(dict(sphere_cases=sphere(),checker=checker(),
    half_bands=arcs(),numerical_only=True),indent=2))
