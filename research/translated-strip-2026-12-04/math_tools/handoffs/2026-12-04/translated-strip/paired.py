"""Same-parent audit for the full two-source contact matrix."""
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.stats import f as fisher


def signed_matrix(cost, source, normal_risk=.01):
    from check import HERE, BLEND, HEAT
    with np.load(HERE.parent/'signed47'/'legacy-h.npz', allow_pickle=False) as a:
        h=a['frames']
    with np.load(HERE.parent/'signed47'/'source-inputs.npz', allow_pickle=False) as a:
        g=a['confirm']
    np.testing.assert_array_equal(h[:,:,:2],g[:,:,:2])
    coeffs=np.array([[1,0,0],32*BLEND])
    fits=np.stack([x[:,:,2:5].mean(1)@coeffs.T for x in (h,g)],axis=1)
    n=len(fits)
    estimate=fits.mean(0)
    cov=np.cov(fits.reshape(n,4).T)/n
    rad=sqrt(4*(n-1)/(n-4)*fisher.ppf(1-normal_risk,4,n-4))
    delta=np.empty((2,2))
    for i,lim in enumerate([8,12]):
        for j,c in enumerate(coeffs):
            finite=sum(abs(k)*(1.5e-9+16*lim*(HEAT(288-a)+HEAT(288))) for a,k in enumerate(c,1))
            delta[i,j]=finite+min(16*lim*(16*np.abs(c).sum())*HEAT(192),
                                 4*lim*sqrt(HEAT(192)*source[j,j]))
    a,b,c,d=estimate.flat
    cof=np.array([[d,-c],[-b,a]])
    e=rad*sqrt(np.linalg.eigvalsh(cov)[-1])+np.linalg.norm(delta)
    first_order=rad*sqrt(cof.ravel()@cov@cof.ravel())+np.sum(np.abs(cof)*delta)
    det_low=abs(np.linalg.det(estimate))-first_order-e*e/2
    adj=cof.T
    cost_norm=np.linalg.eigvalsh(cost)[-1]
    source_norm=np.linalg.eigvalsh(source)[-1]
    inverse_numerator=sqrt(np.trace(source@adj@cost@adj.T))+sqrt(cost_norm*source_norm)*e
    assert det_low>0 and inverse_numerator>0
    eta=(det_low/inverse_numerator)**2
    print('paired contacts:',estimate,'joint radius:',rad)
    print('absolute determinant lower:',det_low,'inverse numerator upper:',inverse_numerator,
          'fraction:',eta,'spatial innovation via three-plane angle:',eta*2*8.28e-64/3)
    return eta
