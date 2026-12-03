"""Optional numerical check. Free Gaussian half-line factor in a massive transverse fibre."""
from math import comb,erf,sqrt,pi,exp,prod,sin,cos
import numpy as np

def model(r,T,m,s,N,dp):
    w=dp*(np.arange(N)-N//2)
    p=w*sqrt(m/T)
    E=np.sqrt(m*m+p*p)
    L=s*sqrt(T)
    # Remove the common exponential e^(-Tm/2). Combine opposite locations first.
    wave=np.zeros_like(w)
    for j in range((r+1)//2):
        th=(r-2*j)*2/T
        z=T/2*sin(th)
        expo=T*m*sin(th/2)**2-(T/2)*p**2/(E+m)*cos(th)
        wave+=2*(-1)**j*comb(r,j)*np.exp(expo)*np.sin(z*p)
    wave*=(sqrt(T)/2)**r
    g=wave*np.exp(-1j*L*p)/np.sqrt(m+1j*p)
    # A finite trigonometric approximation of the one-sided optimum. The boundary
    # bin is trapezoidal. In the continuum the boundary has zero Lebesgue mass.
    z=np.fft.fftshift(np.fft.fft(np.fft.ifftshift(g),norm='ortho'))
    energy=np.abs(z)**2
    density=np.abs(g)**2
    assert abs(energy.sum()/density.sum()-1)<2.e-12
    half=(energy[:N//2].sum()+0.5*energy[N//2])/density.sum()
    raw=np.exp(-T*p**2/(E+m))/E
    return float(half),float(density.sum()/raw.sum())

def limit(r,m,s):
    z=2*s*sqrt(m)
    q=0.5*(1+erf(z/sqrt(2)))
    for k in range(1,r+1):q-=exp(-z*z/2)/sqrt(2*pi)*z**(2*k-1)/prod(range(1,2*k,2))
    return q,prod(range(1,2*r,2))*m**r

def main():
    for r in [1,3]:
        for m,s in [(1.0,1.0),(0.5,1.25)]:
            expected,cost=limit(r,m,s)
            for T in [256,4096,65536,1048576]:
                q,ratio=model(r,T,m,s,16384,1/8)
                fine,_=model(r,T,m,s,65536,1/16)
                assert abs(q-fine)<3e-6
                if T==1048576:
                    assert abs(fine-expected)<.001
                    assert abs(ratio/cost-1)<.001
                print(f'r={r} M={m} s={s} T={T}  half={fine:.8f}  limit={expected:.8f}  cost={ratio:.7f}  limit={cost:.7f}')

if __name__=='__main__':main()
