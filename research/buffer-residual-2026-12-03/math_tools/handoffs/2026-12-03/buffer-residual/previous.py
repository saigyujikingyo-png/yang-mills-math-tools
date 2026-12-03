"""Rebuild both line measurements by a periodic DFT and verify the two-cell predictor."""
from fractions import Fraction as Q
from itertools import product
from scipy.special import stdtrit
from pathlib import Path
import numpy as np,json,math
root=Path(__file__).resolve().parent.parent
src=root/'casimir-plane'
def dft(a,L):
    v=np.minimum(np.arange(L),L-np.arange(L))
    y=np.fft.fft(a[...,v],axis=-1)
    assert abs(y.imag).max()<1e-13
    return y.real[...,:L//2+1]
def ext(x,crit):
    m=x.mean(0)
    e=crit*((x-m)**2).sum(0)**.5/np.sqrt(len(x)*(len(x)-1))
    return m-e,m+e
def read(L):
    a=np.load(src/f'box{L}.npz',allow_pickle=False)['x']
    z=np.load(src/f'new{L}.npz',allow_pickle=False)['x']
    assert a.shape==(64,56,5,5,4) and z.shape==(16,56,5,5,4)
    assert np.array_equal(z[:,:,3,0,0],z[:,:,4,0,0])
    diff=np.max(abs(z[:,:,3,0]-z[:,:,4,0]))
    assert diff<2e-15
    s,k,N=((Q('.43'),8,224) if L==4 else (Q('.27'),6,132))
    fee=8*L*s**((N-3)//k)
    pad=-((-fee*10**14)//1)
    ref=json.loads((src/'sample.json').read_text())[str(L)]['arms']['endpoints']
    g=dft(a[:,:,1],L)
    lo,hi=ext((g[:,:,:3]-3*g[:,:,1:4]).mean(1),-stdtrit(63,.02/28))
    for j,h in enumerate(ref):
        ds=(np.floor(lo[:,j]*1e14).astype('int64')-pad).tolist()
        up=math.ceil(hi[1,j]*1e14)+pad
        assert ds==h['lower'] and up==h['upper_cross']
        t=3*h['floor_Aover3_minus_H']
        assert min(ds[0],ds[2])>t and (ds[0]-t)*(ds[2]-t)>=max(ds[1]**2,up**2)
    gg,pp,u,v=dft(z[:,:,1:],L).mean(1).transpose(1,0,2,3)
    c=(u+v)/2
    ref2=json.loads((src/'innovation.json').read_text())[str(L)]['report']
    base=json.loads((root/'face-tower/report.json').read_text())['prediction'][str(L)]
    bs,rr,ee=([-1225,-1227,-1229],[374,295,241],[0,0,0]) if L==4 else (
        [-1219,-1220,-1222,-1223],[402,351,277,248],[0,125,-125,100])
    direct=[]; orth=[]
    for j,h in enumerate(ref2):
        b=bs[j]/1000;r=rr[j]/10000
        p=pp[:,:,j];w=c[:,:,j]
        xx=w[:,0]-b*p[:,0]
        yy=p[:,1]-r*p[:,0]
        data=np.stack([w[:,1]-b*p[:,1]-r*xx,xx,yy,p[:,0],gg[:,0,j]-b*(xx+w[:,0]),p[:,2]-r*(p[:,1]+yy)],axis=1)
        low,high=ext(data,-stdtrit(15,.02/56))
        d=2*float(fee)+1e-13
        left=[math.floor((low[i]-d)*1e13) for i in [0,1,2,3]]
        right=[math.ceil((high[i]+d)*1e13) for i in [1,2,4,5]]
        assert left==h['low'] and right==h['high']
        A,x0,y0,n0=[Q(i,10**13) for i in left]
        x1,y1,U,V=[Q(i,10**13) for i in right]
        gain=(A-max(abs(x0),abs(x1))*max(abs(y0),abs(y1))/n0)**2/(U*V)
        assert gain==Q(h['gain_floor'])
        orth.append(int(gain*10**12))
        e=Q(ee[j],10**6)
        ck=Q(1,80)+Q(839*round(2*math.cos(2*math.pi*j/L)),400000)
        # Compare errors directly after subtracting r*p, then pay the best old error.
        vtx=[]
        for x,y,n in product((x0,x1),(y0,y1),(n0,Q(L))):
            base_cost=V-y*y/n
            new_cost=V+ck**2*U+e*e*n+2*ck*e*x-2*ck*A-2*e*y
            vtx.append((base_cost-new_cost)/V)
        value=int(min(vtx)*10**12)
        assert value==base[j]['direct12']
        direct.append(value)
    if L==6:
        for key in ('p','g'):
            assert sum(a*Q(v[key]) for a,v in zip((1,-2,2,-1),base))==0
    return dict(L=L,first=4*len(ref),second=8*len(ref),DFT_gain_e12=orth,
                local_gain_e12=direct,x0_cross_exact=True,maximum_reorder=float('%.7g'%diff))
if __name__=='__main__':
    print(json.dumps([read(4),read(6)],indent=2))
