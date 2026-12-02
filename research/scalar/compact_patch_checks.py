"""Reproduce SO(3) and SU(3) kinetic-character checks in the open-cube analysis."""

import numpy as np
from scipy.integrate import quad
from scipy.special import iv


def so3_weights(beta):
    def density(theta):
        return 2/np.pi*np.sin(theta/2)**2*np.exp(beta*(1+2*np.cos(theta))/3)
    norm=quad(density,0,np.pi)[0]
    values=[]
    for spin in range(1,6):
        dim=2*spin+1
        def integrand(theta):
            return density(theta)*np.sin(dim*theta/2)/np.sin(theta/2)
        numeric=quad(integrand,0,np.pi,epsabs=2e-13,epsrel=2e-13)[0]/(dim*norm)
        x=2*beta/3
        exact=(iv(spin,x)-iv(spin+1,x))/(dim*(iv(0,x)-iv(1,x)))
        np.testing.assert_allclose(numeric,exact,atol=1e-13,rtol=0)
        values.append(numeric)
    return np.array(values)


def su3_weights(beta,order):
    angle=2*np.pi*np.arange(order)/order
    x,y=np.meshgrid(angle,angle,indexing="ij")
    z=np.stack([np.exp(1j*x),np.exp(1j*y),np.exp(-1j*(x+y))])
    trace=z.sum(axis=0)
    square=(z*z).sum(axis=0)
    cube=(z**3).sum(axis=0)
    weight=abs((z[0]-z[1])*(z[0]-z[2])*(z[1]-z[2]))**2*np.exp(beta*trace.real/3)
    characters=[trace,(trace**2+square)/2,abs(trace)**2-1,(trace**3+3*trace*square+2*cube)/6]
    coefficients=np.array([(weight*char.conj()).sum()/(weight.sum()*dim)
                           for char,dim in zip(characters,(3,6,8,10))])
    assert np.max(abs(coefficients.imag))<2e-14
    return coefficients.real


if __name__=="__main__":
    print("SO(3), spins 1 through 5:",so3_weights(3))
    su3=su3_weights(3,128)
    np.testing.assert_allclose(su3,su3_weights(3,96),atol=2e-14,rtol=0)
    np.testing.assert_allclose(su3,[.20307505,.03071789,.04008544,.00369033],atol=1e-8)
    np.testing.assert_allclose(su3_weights(.0001,64)[0]/.0001,1/18,rtol=2e-5)
    print("SU(3), dimensions 3, 6, 8, 10:",su3)
