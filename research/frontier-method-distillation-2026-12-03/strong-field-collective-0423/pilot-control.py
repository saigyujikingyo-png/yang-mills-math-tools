#!/usr/bin/env python3
import numpy as np
from wilson_good_pair_pilot import unit,staples,plaquette
rng=np.random.default_rng(20423); shape=(4,4,4,8); N=np.prod(shape);grid=np.arange(N).reshape(shape)
p=np.array([np.roll(grid,-1,axis=i).ravel() for i in range(4)]);m=np.array([np.roll(grid,1,axis=i).ravel() for i in range(4)])
U=unit(rng,(4,N,4)); act=lambda V:sum(plaquette(V,i,j,p).sum() for i in range(4) for j in range(i+1,4))
maxerr=0
for _ in range(24):
 i=rng.integers(4);j=rng.integers(N);H=sum(staples(U,i,k,p,m) for k in range(4) if k!=i);u=unit(rng,(1,4))[0];V=U.copy();V[i,j]=u
 maxerr=max(maxerr,abs((act(V)-act(U))-np.dot(H[j],u-U[i,j])))
print('24 staple action differences max absolute error',maxerr);assert maxerr<1e-10
for R in [16,64,256,1024,4096]:
 a=1/R;mu2=4*np.sinh(a/2)**2;w=4*np.sin(np.pi*np.arange(1,2*R,2)/(4*R))**2;u=mu2+w;q=1-u/(2*(6+u));weights=2*np.sinh(a)/(R*u)
 T=lambda m: float(np.dot(weights,-np.expm1(m*np.log(q))))
 print(R,'bridge',float(weights.sum()),'T_R',T(R),'T_R2',T(R*R),'T1/a',T(1)/a)
 assert abs(weights.sum()-np.tanh(1))<1e-10
 assert T(R)<=2/np.sqrt(3)*np.sinh(a)*np.sqrt(R)
