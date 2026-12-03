"""Second calculation: unfold displacements, use FFT, then exact costs and one common coefficient."""
from pathlib import Path
from fractions import Fraction as Q
import json,sys,math
import numpy as np
from scipy.special import stdtrit
here=Path(__file__).resolve().parent
S=10**14
def gram(L,H,Z,s,N,b):
    v=np.array(H,dtype=np.int64)/1e5
    # Every row reads p,g at t=0,1, with t+s in the Gram.
    U=v.reshape(4,2,2)
    Y=sum(U[:,i]@Z[:,i+j]@U[:,j].T for i in range(2) for j in range(2))
    m=Y.mean(0)
    e=np.sqrt(np.sum((Y-m)**2,axis=0)/(39*40))
    t=-stdtrit(39,.02/105)
    sizes=[sum(map(abs,row)) for row in H]
    def bound(i,j,sign=1):
        heat=Q(sizes[i]*sizes[j],10**10)*2*L*s**((N-2)//b)
        return (sign*m[i,j]-t*e[i,j])*S-math.ceil(heat*S)-100
    def cap(i,j):
        return max(-bound(i,j),-bound(i,j,-1))
    return [bound(0,0),bound(1,1),cap(0,1),cap(0,2),cap(1,2),cap(0,3),cap(1,3),
            -bound(2,2,-1),-bound(3,3,-1),bound(2,3)]
def check():
    data=json.loads((here/'gain-results.json').read_text())
    fit=json.loads((here/'gain-fit.json').read_text())
    allm=[]
    floors={}
    for L,s,N,b in [(4,Q(43,100),224,8),(6,Q(27,100),132,6)]:
        raw=np.load(here/f'hold{L}.npz',allow_pickle=False)['x']
        assert raw.shape==(40,56,5,5,4)
        assert np.array_equal(raw[:,:,0,0],raw[:,:,1,0])
        assert np.max(abs(raw[:,:,3,0]-raw[:,:,4,0]))<2e-15
        if L==4:assert np.array_equal(raw[...,1],raw[...,3])
        if L==6:raw=np.concatenate((raw,raw[...,2:0:-1]),axis=-1)
        G,P,C,D=np.fft.rfft(raw[:,:,1:,:3],axis=-1).real.mean(1).transpose(1,0,2,3)
        X=(C+D)/2
        B=np.array([[P,X],[X,G]]).transpose(2,3,4,0,1)
        floors[str(L)]=[]
        for k,rec in enumerate(data[str(L)]):
            H=fit[str(L)][k]
            ends=gram(L,H,B[:,:,k],s,N,b)
            E=rec['ends']
            for i,(x,z) in enumerate(zip(ends,E)):
                assert abs(x-z+(.5 if i in (2,3,4,5,6,7,8) else -.5))<.503,(L,k,i,x,z)
            a,r,c,d,e,f,g,u,v,h=map(Q,E)
            D=a*r-c*c
            assert min(a,r,D,u,v)>0
            fee=(r*d*f+c*(d*g+e*f)+a*e*g)/D
            m=h-math.ceil(fee)
            assert math.ceil(fee)==rec['cost']
            assert max(0,m)**2*10**10//(u*v)==rec['gain10']
            floors[str(L)].append(rec['gain10'])
            allm.append((L,k,m/S,u/S,v/S,(r*f*f+2*c*f*g+a*g*g)/(D*S)))
    C=(Q(2299188,10**6)+2+Q(10**6,2299188))/8
    out={'floors10':floors}
    for name,subset in [('full',allm),('without_pi',[z for z in allm if 2*z[1]!=z[0]])]:
        a=min(m/u for L,k,m,u,v,t in subset)
        if a<=0:
            out[name]=None
            continue
        a=Q((a*10**8)//1,10**8)
        out[name]=dict(alpha=str(a),uniform12=min((2*a*m-a*a*u)*10**12//v for L,k,m,u,v,t in subset),
                       frozen12=min((2*a*Q(data[str(L)][k]['ends'][-1],S)-a*a*u-t)*10**12//v for L,k,m,u,v,t in subset))
    sites=[]
    filt=[]
    for L in (4,6):
        def mean(j):
            return sum(z[j]*(1 if z[1] in (0,L//2) else 2) for z in allm if z[0]==L)/L
        sites.append((mean(2),mean(4)))
        filt.append((mean(2),mean(3),mean(4)))
    a=Q(min(m/u for m,u,v in filt)*10**8//1,10**8)
    out['site_filtered']=dict(alpha=str(a),floor12=min((2*a*m-a*a*u)*10**12//v for m,u,v in filt)) if a>0 else None
    a=Q((min(m for m,v in sites)/C**2*10**10)//1,10**10)
    out['site']=dict(alpha=str(a),floor12=min((2*a*m-a*a*C*C)*10**12//v for m,v in sites)) if a>0 else None
    return out
if __name__=='__main__':
    out=check()
    path=here/'gain-direct.json'
    if '--write' in sys.argv:path.write_text(json.dumps(out,indent=2)+'\n')
    assert out==json.loads(path.read_text())
    print(out)
