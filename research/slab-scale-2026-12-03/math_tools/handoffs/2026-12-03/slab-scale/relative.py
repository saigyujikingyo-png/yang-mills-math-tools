"""Reflected lower rows on the original periodic Wilson fields. Old data only."""
import hashlib, json, sys
from fractions import Fraction as Q
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'parabolic-slab'))
from fields import mag,obs,root,SHAPE,AXIS


def observe(x):
    o=obs(x)
    g=mag(x)
    a,b=[np.roll(o,i,axis=AXIS[0]) for i in (-1,1)]
    def calc(u,w):
        return np.array([np.mean(u*np.roll(w,2*k,axis=AXIS[3])) for k in range(6)])
    def weights(c):
        return [c[0]-26/27*(c[1]+c[5])+.5*(c[2]+c[4]),sum((-1)**k*c[k] for k in range(6))]
    y=(a+b)/2
    cc=calc(a,b)
    ag=calc(y,g)
    gg=calc(g,g)
    A,G=weights(cc)
    T,R=weights(ag)
    B,V=weights(gg)
    K=-calc(o,o)[1]
    L=-(ag[1]+ag[5])/2
    J=-gg[1]
    # Verify both signed residual expansions, including contact-free nearest shifts.
    for z in [-.5,89/4096,.25]:
        r,s=a-z*g,b-z*g
        dr=calc(r,s)
        dk=-(calc(r,r)[1]+calc(s,s)[1])/2
        assert abs(dk-(K-2*z*L+z*z*J))<2e-13
        assert np.max(abs(np.array(weights(dr))-[A-2*z*T+z*z*B,G-2*z*R+z*z*V]))<2e-13
    return [cc[0],A,G,K,T,L,B,J,R,V,ag[0],gg[0]]


def frames():
    h=hashlib.sha256()
    chains=[]
    for i in range(8):
        v=[]
        for draw in [16,48]:
            r=(root/'mixed_paired_cover_probe_data'/f'chain{i}_draw{draw}.f32').read_bytes()
            h.update(r)
            x=np.frombuffer(r,dtype='<f4').reshape(SHAPE).astype(float)
            x/=np.linalg.norm(x,axis=-1,keepdims=True)
            v.append(observe(x))
        chains.append(np.mean(v,axis=0))
    slab=json.loads((HERE.parent/'parabolic-slab'/'fields.json').read_text())
    curl=json.loads((HERE.parent/'odd-curl'/'frames.json').read_text())
    assert h.hexdigest()==curl['sha256']==slab['sha256']
    data=np.array(chains)
    np.testing.assert_allclose(data[:,[0,10,11,7]],np.array(slab['chains'])[:,[0,3,4,7]]*[1,1,1,-1],rtol=0,atol=1e-12)
    np.testing.assert_allclose(data[:,[3,2]],np.array(curl['chains'])[:,[1,3]],rtol=0,atol=1e-12)
    def stat(v):
        return [round(float(v.mean()),12),round(float(v.std(ddof=1)/np.sqrt(len(v))),12)]
    H,A,G,K,T,L,B,J,R,V,b,D=data.T
    e=2/27
    def score(u,v,k):
        z=round(4096*u[:4].mean()/v[:4].mean())/4096
        vscore=2*z*u-z*z*v-k
        return dict(lambda_4096=round(z*4096),test_score=stat(vscore[4:]),
                    test_minus_H_over_16=stat((vscore-H/16)[4:]),all_score=stat(vscore))
    def full(w):return [stat(v) for v in w]
    return dict(sha256=h.hexdigest(),columns='H A G K T L B J R V b D'.split(),
                mean_and_chain_se=full(data.T),chains=data.round(12).tolist(),
                corrected_A=score(T+e*L,B+e*J,e*K),exact_G=score(R,V,0),
                direct_A_minus_H_over_16=stat((A-H/16)[4:]),
                direct_G_minus_H_over_16=stat((G-H/16)[4:]))


def controls():
    # The finite 2M=6 cover, including both spectral orientations.
    total=0
    for k in range(101):
        x=Q(k,100)
        for s in [-1,1]:
            w=[0]+[x**(j-1)+x**(5-j) for j in range(1,6)]
            c=[-s*t for t in w]
            G=sum((-1)**j*v for j,v in enumerate(c))
            A=c[0]-Q(26,27)*(c[1]+c[5])+(c[2]+c[4])/2
            assert abs(G-A)<=Q(2,27)*w[1]
            total+=1
    # Tensor-product positive covariances with an odd reflection in space.
    grams=0
    for i in range(1,33):
        x=Q(i,33)
        w=[1]+[-(1-x)*(x**(j-1)+x**(5-j))/(2*(1-x**6)) for j in range(1,6)]
        # Put the unused wraparound weight on the diagonal.
        assert sum(w)>0
        G=sum((-1)**j*v for j,v in enumerate(w))
        A=1-Q(26,27)*(w[1]+w[5])+(w[2]+w[4])/2
        for j in range(1,13):
            u=Q(j,13)
            K=-w[1]
            b00=u**4*A+Q(2,27)*K
            b01=u**3*A+Q(2,27)*K*u
            b11=u**2*A+Q(2,27)*K
            assert min(b00,b11,G)>0 and b00*b11>=b01*b01
            grams+=1
    return dict(periodic_signs=total,gram=grams)


if __name__=='__main__':print(json.dumps(dict(controls=controls(),fields=frames()),indent=2))
