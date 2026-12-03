"""Fixed scalar controls and retrospective full-frame tests on the original 8^4 torus."""
from pathlib import Path
from fractions import Fraction as Q
from math import comb
import json
import numpy as np
from scipy.special import stdtr
from scipy.stats import t as student

here=Path(__file__).resolve().parent
up=here.parent/'mirror-prefix'


def angle(a, h):
    return max(0,a*np.sqrt(1-h*h)-h*np.sqrt(1-a*a))**2


def angular_controls():
    tests=0
    for ai in range(1,33):
        for hi in range(33):
            a,h=ai/32,hi/32
            v=angle(a,h)
            if h<a:
                assert abs(a-np.sqrt(v*(1-h*h))-h*np.sqrt(1-v))<2e-12
            for den in (2,4,8,16,64,512,4096):
                t=1/den
                assert (a**2/(1+(1/t-1)*h*h)-t)/(1-t)<=v+1e-13
                tests+=1
            if 0<h<a<1:
                t=(h/np.sqrt(1-h*h))*np.sqrt(v/(1-v))
                assert 0<t<1 and abs((a*a/(1+(1/t-1)*h*h)-t)/(1-t)-v)<1e-11
    return tests


def exact_contrast(T,d,alpha):
    h=1
    w=[(-1)**i*comb(d,i) for i in range(d+1)]
    def f(a,absolute=False):
        return sum(Q(abs(x*y) if absolute else x*y)*Q(T,T+(i+j)*h)**a
                   for i,x in enumerate(w) for j,y in enumerate(w))
    D=f(alpha)
    assert D>0
    G=f(alpha,True)/D
    I=f(alpha+1)/D
    t2=Q(alpha,T)*f(alpha+2)/D
    m=Q(alpha+2*d,alpha)
    assert I>0 and abs(I-m)<=m*Q(20*d*d,T)
    # R(u,x)=(u^2+x^2)^(-alpha/2), momentum variance times T.
    assert t2>0
    return dict(T=T,d=d,alpha=alpha,gamma='%.11g'%float(G),
                I='%.11g'%float(I),I_lim=str(m),T_p2='%.11g'%float(t2))


def rotation_test():
    # A finite q orbit of a radial 4D scalar with two off-centre insertions.
    # At z=0 the deficit in (9) is the residual quadrature anisotropy.
    import mpmath as mp
    results=[]
    with mp.workdps(90):
        u=mp.mpf(4)
        for q in (5,8,12,16,24,32):
            pos=[(mp.cos(2*mp.pi*i/q),mp.sin(2*mp.pi*i/q)) for i in range(q)]
            f=mp.mpf(0);val=mp.mpf(0)
            for i,j in pos:
                for k,l in pos:
                    y=u+i-k;x=j-l
                    A=x*x+y*y
                    val+=1/A
                    f+=u*u*(-2/A**2+8*x*x/A**3)+2*u*y/A**2
            f=abs(f/val)
            assert f<100*mp.mpf('.5')**q
            results.append([q,mp.nstr(f,9)])
    return results


def table():
    # Coefficients act directly on c0..c4, in the original order.
    rows=[]; names=[]
    for x,tau,eta,a,b,eta1 in [(1,Q(1,100),Q(1,24),Q(27,1000),Q(14,10000),Q(11,20)),
                               (2,Q(1,500),Q(1,18),Q(312,10000),Q(16,10000),Q(3,5))]:
        def coefficient(i,j,e):
            v=[Q(0)]*5
            p,r=[a,b][i],[a,b][j]
            v[i+1]+=r
            v[j+1]+=p
            v[0]-=p*r
            v[2*x]-=(1/tau-1)*p*r
            v[i+j+2]-=tau+(1-tau)*e
            return v
        rows.extend([coefficient(0,0,eta),coefficient(0,1,eta),
                     coefficient(1,1,eta),coefficient(0,0,eta1)])
        names.extend([str(x)+'_'+s for s in ('11','12','22','early')])
    rows.append([-(Q(27,1000)**2),Q(54,1000),
                 -19*Q(27,1000)**2-Q(1,20)-Q(19,20)*Q(11,20),Q(0),Q(0)])
    names.append('1_early_tau_1_20')
    return names,rows


def check_chain():
    names,rows=table()
    b=np.array(rows,float)
    result={}
    for file in ('train','confirm'):
        x=np.load(up/(file+'.npz'),allow_pickle=False)['x']
        assert x.shape==((8,32,2,5,3) if file=='train' else (128,64,2,5,3))
        c=x[...,0]
        direct=c@b.T
        for at,(p,tau,eta,a,r,qu) in enumerate([(1,.01,1/24,.027,.0014,.55),
                                                  (2,.002,1/18,.0312,.0016,.60)]):
            X=np.array([a,r])
            L=c[...,1:3]
            A=L[...,None]*X
            D=c[...,[2,3,3,4]].reshape(A.shape)
            K=c[...,0]+(1/tau-1)*c[...,2*p]
            Z=A+A.swapaxes(-1,-2)-K[...,None,None]*np.outer(X,X)
            m=Z-(tau+(1-tau)*eta)*D
            off=at*4
            assert np.max(abs(m[...,[0,0,1],[0,1,1]]-direct[...,off:off+3]))<1e-15
            assert np.max(abs(Z[...,0,0]-(tau+(1-tau)*qu)*D[...,0,0]-direct[...,off+3]))<1e-15
        alternate=2*.027*c[...,1]-.027**2*(c[...,0]+19*c[...,2])-(.05+.95*.55)*c[...,2]
        assert np.max(abs(alternate-direct[...,8]))<1e-15
        # Capture all three transverse displacements to verify the original raw contract.
        assert np.array_equal(x[:,:,0,0],x[:,:,1,0]) and np.isfinite(x).all()
        if file=='train':continue
        q=student.isf(.05/12,127)
        assert 2.68<q<2.681 and stdtr(127,-2.681)<.05/12
        result['student_12_one_sided']=round(float(q),9)
        for j,label in enumerate(('unlayered','arms')):
            z=direct[:,:,j].mean(1)
            avg=z.mean(0); se=z.std(0,ddof=1)/np.sqrt(len(z))
            lo=np.floor((avg-2.681*se)*1e14).astype('int64')
            hi=np.ceil((avg+2.681*se)*1e14).astype('int64')
            if j:
                assert min(np.delete(lo,3))>0 and lo[3]<0
                for off in (0,4):
                    assert lo[off]>20*hi[off+1]
                    assert 50000*lo[off+2]>2*hi[off+1]
            else:assert lo[2]<0 and lo[6]<0
            result[label]={name:dict(mean='%.10g'%avg[k],se='%.10g'%se[k],
                  cold='%.10g'%z[::2,k].mean(),hot='%.10g'%z[1::2,k].mean(),
                  lower_1e14=int(lo[k]),
                  **({'upper_1e14':int(hi[k])} if k in (1,5) else {}))
                  for k,name in enumerate(names)}
    result['coefficients']={n:list(map(str,r)) for n,r in zip(names,rows)}
    return result


def signed_controls():
    # Two positive modes, one trial direction. A fitted signed combination annihilates it.
    m=np.array([[3,1],[1,0]],dtype=int)
    u=np.array([1,-3])
    assert np.array_equal(m@u,[0,1]) and (u@(m.T@m)@u)==1
    assert ((np.array([3,1])@u)**2)==0
    # The weighted Lorentz-compatible example D_alpha is exact for alpha=2.
    return [exact_contrast(T,j,a) for j in (1,2,4,8) for T in (128,8192,1048576) for a in (2,4)]


if __name__=='__main__':
    print(json.dumps(dict(controls=angular_controls(),zero_examples=signed_controls(),
        quadrature=rotation_test(),original=check_chain()),ensure_ascii=False,indent=2))
