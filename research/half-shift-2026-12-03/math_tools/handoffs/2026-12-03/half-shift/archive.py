"""Re-read the original 8 by 2 Wilson archive, no resampling or fitted coefficients."""
from pathlib import Path
from hashlib import sha256
import json
from math import atan
import numpy as np

ROOT=Path(__file__).resolve().parents[4]
SHAPE=(6,12,12,12,4,4)
K=atan(2)/atan(0.5)
STAR=np.array([1,-1,-1,-1])
NAMES=['outer_cross','inner_cross','mixed_cross','D','near','far','joint','g2','score','score_minus_D55','one_arm_square']

def mul(a,b):
    return np.concatenate((a[...,:1]*b[...,:1]-np.sum(a[...,1:]*b[...,1:],-1,keepdims=True),
                           a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])),axis=-1)

def face(u):
    # t,z,y,x storage and t,x,y,z link directions
    y,z=u[...,2,:],u[...,3,:]
    a=mul(y,np.roll(z,-1,axis=2))
    b=mul(z,np.roll(y,-1,axis=1))
    p=np.sum(a*b,axis=-1)
    assert np.max(np.abs(p-mul(a,STAR*b)[...,0]))<6e-15
    return p

def row(B):
    def p(t,x):return np.roll(B,(-t,-x),axis=(0,3))
    a,b=p(1,2)-p(1,-2),p(-1,2)-p(-1,-2)
    c,d=p(2,1)-p(2,-1),p(-2,1)-p(-2,-1)
    O=a-K*c
    R=b-K*d
    near=(p(0,0)-p(0,-2))/64
    far=K*(p(3,-1)-p(3,1))/64
    g=near+far
    arms=(O+R)/2
    D=O*R
    v=[a*b,K*K*c*d,-K*(a*d+b*c),D,near*arms,far*arms,g*arms,
       g*g,2*g*arms-g*g,2*g*arms-g*g-.55*D,(O*O+R*R)/2]
    v=np.array([np.mean(x) for x in v])
    assert abs(v[0]+v[1]+v[2]-v[3])<1e-14
    assert abs(v[4]+v[5]-v[6])<1e-14
    assert abs(v[8]-2*v[6]+v[7])<1e-14
    return v

def main():
    h=sha256()
    chains=[]
    for i in range(8):
        data=[]
        for j in [16,48]:
            raw=(ROOT/'scalar'/'mixed_paired_cover_probe_data'/f'chain{i}_draw{j}.f32').read_bytes()
            h.update(raw)
            u=np.frombuffer(raw,dtype='<f4').reshape(SHAPE).astype(float)
            u/=np.linalg.norm(u,axis=-1,keepdims=True)
            B=face(u)
            result=row(B)
            np.testing.assert_allclose(result,row(np.roll(np.flip(B,axis=0),1,axis=0)),rtol=0,atol=2.e-14)
            # Independent Fourier assembly, keeping all 16 cross terms.
            fft=np.fft.fftn(B,axes=(0,3))
            phase_t=2*np.pi*np.fft.fftfreq(6)[:,None,None,None]
            phase_x=2*np.pi*np.fft.fftfreq(12)[None,None,None,:]
            plus=2j*(np.exp(1j*phase_t)*np.sin(2*phase_x)-K*np.exp(2j*phase_t)*np.sin(phase_x))
            minus=2j*(np.exp(-1j*phase_t)*np.sin(2*phase_x)-K*np.exp(-2j*phase_t)*np.sin(phase_x))
            g=(1-np.exp(-2j*phase_x)+K*np.exp(3j*phase_t)*(np.exp(-1j*phase_x)-np.exp(1j*phase_x)))/64
            pair=lambda x,y:np.mean((np.conj(x)*y*abs(fft)**2).real)/(6*12)
            np.testing.assert_allclose(result[[3,6,7]], [pair(plus,minus),pair(g,(plus+minus)/2),pair(g,g)],atol=4e-14,rtol=0)
            data.append(result)
        chains.append(np.mean(data,axis=0))
    assert h.hexdigest()=='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'
    y=np.array(chains)
    cast=lambda t:np.round(t,13).tolist()
    print(json.dumps(dict(columns=NAMES,chains=cast(y),mean=cast(y.mean(axis=0)),chain_se=cast(y.std(axis=0,ddof=1)/np.sqrt(8)),
                          sha256=h.hexdigest(),kind='retrospective bare yz plaquette only'),sort_keys=True))

if __name__=='__main__':main()
