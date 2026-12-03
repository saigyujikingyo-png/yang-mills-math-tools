"""Post hoc evaluation. One localized p, full old and new x lines, same P^(s/2)."""
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path
import json
import numpy as np
from scipy.stats import t
from scipy.special import stdtrit

HERE=Path(__file__).resolve().parent
DATA=HERE.parent/'casimir-plane'
T=10**14
Q=1024
TAILS=86

def up(x):
    return F(-((-x*T)//1),T)

def sq(x):
    assert x>=0
    return F(1+isqrt((x*T*T)//1),T)

def lo(x):
    return float((x*10**10//1)/10**10)

def hi(x):
    return -lo(-x)

def ceiling_root(x,q=Q):
    assert x>=1
    # Compare large integer powers without relying on libm rounding.
    k=int(float(x)**(1/q)*10**8)+2
    a=10**8
    while F(k-1,a)**q>=x:k-=1
    assert F(k,a)**q>=x
    return F(k,a)

def obs(L):
    arr=[np.load(DATA/f'{k}{L}.npz',allow_pickle=False)['x'] for k in ('box','new')]
    assert [a.shape for a in arr]==[(64,56,5,5,4),(16,56,5,5,4)]
    a=np.concatenate(arr)
    assert np.isfinite(a).all() and np.array_equal(a[:,:,0,0],a[:,:,1,0])
    diff=float(abs(a[:,:,3,0]-a[:,:,4,0]).max())
    assert diff<2e-15
    modes=L//2+1
    z=np.cos((2*np.pi/L)*np.outer(np.arange(modes),np.arange(4)))
    z[:,1:modes-1]*=2
    z[:,modes:]=0
    W=np.rint(z)
    assert np.max(abs(z-W))<1e-13
    g,p,pg,gp=(a[:,:,1:].astype(np.longdouble).mean(1)@W.T).transpose(1,0,2,3)
    B=(pg+gp)/2
    wt=[F(k,L) for k in [1]+[2]*(modes-2)+[1]]
    weights=np.array([float(x) for x in wt],dtype=np.longdouble)
    assert sum(wt)==1
    # Inverse DFT gives the unscaled same-site target.
    for j,h in enumerate((g,p,pg,gp)):
        assert abs(h@weights-a[:,:,j+1,:,0].mean(1)).max()<1e-14
    r=np.array({4:[59,40,28],6:[70,55.5,35.5,30]}[L],dtype=np.longdouble)/1000
    b=F(-6,5) if L==4 else F(-239,200)
    beta=float(b)
    c=F(1,10)
    def gram(s):
        X=p[:,s]
        x=B[:,s]-beta*X
        y=p[:,s+1]-r*X
        A=B[:,s+1]-beta*p[:,s+1]-r*x
        V=g[:,s]-2*beta*B[:,s]+beta**2*X
        U=p[:,s+2]-2*r*p[:,s+1]+r*r*X
        return X,x,y,A,V,U
    X,x,y,A,V,U=gram(1)
    X0,x0,y0,A0,V0,U0=gram(0)
    saved=(2*float(c)*A-float(c)**2*V)@weights
    unew=(U0-2*float(c)*A0+float(c)**2*V0)@weights
    dlt={4:(F(43,100),224,8),6:(F(27,100),132,6)}
    u,N,j=dlt[L]
    # All tested random linear forms have absolute coefficients below five.
    pad=up(5*2*L*u**((N-3)//j)+F(1,10**13))
    critical=float(t.isf(.02/TAILS,79))
    assert abs(stdtrit(79,.02/TAILS)+critical)<1e-10
    lines={}
    def ends(name,h,sign):
        assert h.shape==(80,)
        av,se=h.mean(),h.std(ddof=1)/np.sqrt(np.longdouble(80))
        values={}
        if '-' in sign:values['-']=F(floor((av-critical*se)*T),T)-pad
        if '+' in sign:values['+']=F(ceil((av+critical*se)*T),T)+pad
        lines[name]=dict(avg=float('%.12g'%av),se=float('%.12g'%se),
                         hot_cold_SE=float('%.7g'%((h[1::2].mean()-h[::2].mean())/(2*se))),
                         endpoints={k:int(v*T) for k,v in values.items()})
        return list(values.values())
    cost=F(0)
    gain_max=F(0)
    J=F(0)
    K=F(0)
    for k,w in enumerate(wt):
        one=lambda name,h,sign: ends(str(k)+'.'+name,h[:,k],sign)
        n,=one('X',X,'-')
        d,=one('V',V,'-')
        Amax,xmax,ymax=[max(map(abs,one(name,h,'-+'))) for name,h in [('A',A),('x',x),('y',y)]]
        m,=one('X0',X0,'+')
        d0,=one('V0',V0,'+')
        assert n>0 and d>0 and xmax*xmax<n*d/4
        cost+=w*ymax**2/n
        gain_max+=w*(Amax+xmax*ymax/n)**2/(d-xmax**2/n)
        J=max(J,m/n)
        K=max(K,4*m/n,4*d0/d)
    low,high=ends('U',U@weights,'-+')
    saving,=ends('saving',saved,'-')
    pre,=ends('U0',U0@weights,'+')
    pre_new,=ends('new0',unew,'+')
    raw,top=ends('total',p[:,3]@weights,'-+')
    prior,=ends('total0',p[:,2]@weights,'+')
    assert sum(len(z['endpoints']) for z in lines.values())==10*modes+8
    D=low-cost
    Dnew=D-gain_max
    assert Dnew>0 and saving>cost and top>=raw>0
    eta=(saving-cost)/high
    KR=up((sq(pre)+sq(J*cost))**2/D+J)
    KA=up((sq(pre/Dnew)+sq(K)*(1+sq(high/Dnew)))**2)
    lower=1-max((1-eta)*ceiling_root(KR),
                (1-eta)*ceiling_root(pre_new/((1-eta)*D)))
    leakage=Dnew/(top*max(ceiling_root(KA),ceiling_root(prior/top)))
    assert lower>0 and leakage>0
    thin={}
    for s in [0,1,2]:
        n,a1,a2,a3,d,e=[h.mean(0) for h in gram(s)]
        v=e-a2*a2/n
        det=(d-a1*a1/n)*v-(a3-a1*a2/n)**2
        thin[s]=dict(min_minor=float('%.10g'%det.min()),
                     non_PSD_modes=np.where(det<0)[0].tolist(),
                     value_sans_sign_test=float('%.10g'%(v@weights)))
    groups=[]
    for h in (saved[:64],saved[64:]):
        groups.append([len(h),float('%.10g'%h.mean()),float('%.10g'%(h.std(ddof=1)/len(h)**.5))])
    return dict(samples=[80,56],distinct_tails=10*modes+8,t=float('%.10g'%critical),
                thermal_pad=int(pad*T),scale=T,per_mode_lines=lines,
                original_batch_and_extra_saving_SE=groups,empirical_Gram_diagnostic=thin,
                old_projection_charge_upper=hi(cost*10**6),gain_upper=hi(gain_max*10**6),
                old_lower=lo(D*10**6),new_lower=lo(Dnew*10**6),
                saving_lower=lo((saving-cost)*10**6),
                residuals_over_same_target=dict(old_lower=lo(D/top),old_upper=hi(high/raw),
                 new_lower=lo(Dnew/top),new_upper=hi((high-saving)/raw)),
                fraction_of_old_saved_lower=lo(eta),fraction_of_old_saved_upper=hi(gain_max/D),
                K_old=hi(KR),K_two=hi(KA),radius='1/1024',
                gain_band_floor=lo(lower),new_residual_over_target_band_floor=lo(leakage))

if __name__=='__main__':
    ans={L:obs(L) for L in (4,6)}
    assert sum(v['distinct_tails'] for v in ans.values())==TAILS
    print(json.dumps(ans,ensure_ascii=False,indent=2))
