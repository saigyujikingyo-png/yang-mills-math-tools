"""Product-chain coarse costs, collapsed exactly by the Hamming distance."""
from math import exp, atanh,log,ceil
import numpy as np
from scipy.stats import binom

def table(V,q):
    # Return one-state transition S and its multiplication by chi^2.
    a=(1-q*q)/2
    gamma=np.zeros(V+1)
    for m in range(1,V+1):
        z=np.arange(m+1)
        prob=binom.pmf(z,m,(1+q)**2/(2*(1+q*q)))
        gamma[m]=prob@(np.tanh(2*atanh(q)*(2*z-m))**2)
    S=np.zeros((V+1,V+1));L=S.copy()
    for d in range(V+1):
        same=binom.pmf(np.arange(V+1-d),V-d,a)
        diff=binom.pmf(np.arange(d+1),d,1-a)
        S[d]=np.convolve(same,diff)
        L[d]=np.convolve(same,diff*gamma[:d+1])
    assert abs(S.sum(1)-1).max()<1e-11
    assert np.min(S-L)>-3e-12
    B=atanh(q)**2*(2*V+4*V*V*q*q)
    assert L.sum(1).max()<=min(B,1.)+1e-11
    return S,L

def small():
    count=0
    for V in (1,2,3,4):
        for q in (.1,.4,.7):
            S,L=table(V,q)
            j=np.arange(2**V)
            x=1-2*((j[:,None]>>np.arange(V))%2)
            A=np.prod(1+q*x[:,None,:]*x[None,:,:],axis=-1)/(2**V)
            dist=(x[:,None,:]!=x[None,:,:]).sum(axis=-1).flatten()
            for i in j:
                for k in j:
                    d=(x[i]!=x[k]).sum()
                    P=np.outer(A[i],A[k])
                    C=.5*(P-P.T)**2/(P+P.T)
                    assert abs(np.bincount(dist,weights=P.ravel())-S[d]).max()<1e-13
                    assert abs(np.bincount(dist,weights=C.ravel())-L[d]).max()<1e-13
                    count+=1
    return count

def value(V,m,t,k,w=1.,d=1.):
    b=t*k
    R=2*(b+d+w)
    S,L=table(V,exp(-m*t))
    j=np.arange(V+1)
    start=binom.pmf(j,V,(1-exp(-2*m*w))/2)
    q=exp(-2*m*d)
    end=(1+q)**(V-j)*(1-q)**j
    Z=(1+exp(-m*R))**V
    assert abs(start@np.linalg.matrix_power(S,k)@end/Z-1)<1e-11
    ans=float(start@np.linalg.matrix_power(L,k)@end/Z)
    assert -1e-12<=ans<=1+1e-11
    return ans

def verify():
    cases=[]
    for V in [8,64,216,512]:
        out=[value(V,.7,12/k,k) for k in (1,2,4,8,16,32)]
        assert min(np.diff(out))>-1e-11
        cases.append([V,out])
    assert cases[-1][1][0]<.005 and cases[-1][1][-1]>.999
    return dict(row_checks=small(),columns=[1,2,4,8,16,32],R=28,rate=.7,examples=cases)
