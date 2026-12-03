"""Read the four frozen archives. S, S2 and S3 are separate working events."""
import json,math
from itertools import product
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from scipy.special import stdtrit
here=Path(__file__).resolve().parent
src=here.parent/'forward-rank'
root=here.parents[3]
scale=10**14

def arms(side):
    x=np.load(src/f'box{side}.npz',allow_pickle=False)['x']
    assert x.shape==(48,48,2,5,3) and np.array_equal(x[:,:,0,0],x[:,:,1,0])
    return x[:,:,1]
def purity(side):
    if side==4:
        inp='math_tools/frontier_2026/midpoint-purity-seam.json'
        key,j,s,b,p,n='log_estimate',8,Q('.43'),Q('.9'),Q('.58'),224
    else:
        inp='scalar/mixed_paired_expansion_data/sewn.json'
        key,j,s,b,p,n='log_ratio',6,Q('.27'),Q('.81'),Q('.67'),132
    u=json.loads((root/inp).read_text())
    if side==6:assert not u['projected'] and u['L']==u['T']==6
    lo=math.exp(u[key]+stdtrit(15,.015)*u['se_working'])
    assert lo>float(p) and (1+s*s)<p*(1+s)**2 and b**j>=s
    return b,2*s**((n-3)//j),round(lo,10)
def interval(x,risk):
    n=len(x)
    t=-stdtrit(n-1,risk)
    z=x.mean(0)
    err=t*np.sqrt(np.sum((x-z)**2,axis=0)/(n*(n-1)))
    return [math.floor(u*scale) for u in (z-err).flat],[math.ceil(u*scale) for u in (z+err).flat]
def rt(x,upper=False):
    v=math.isqrt((x*scale**2)//1)
    return Q(v+int(upper),scale)
def show(x,up=False,places=12):
    u=10**places
    z=-((-u*x)//1) if up else u*x//1
    return f'{z//u}.{z%u:0{places}d}'
def pair(x,y):
    assert 0<=x<=y
    return [show(x),show(y,True)]
def vacuum(side,mode):
    b,e,purity_low=purity(side)
    raw=arms(side)[:,:,:4]
    if mode=='f':x=(raw[...,0]-raw[...,1]).mean(1)
    else:x=raw[...,0].mean(1)
    low,high=interval(x,.02/(14 if mode=='f' else 16))
    l=[Q(t,scale)-e for t in low]
    u=[Q(t,scale)+e for t in high]
    if mode=='f':
        saved=json.loads((src/'sample.json').read_text())[str(side)]['arms']['full_values']
        assert l==[Q(z['exact']) for z in saved['lower']]
        assert u[:3]==[Q(z['exact']) for z in saved['upper']]
        u=u[:3]
    r,R=l[1]/u[0],u[1]/l[0]
    m,M=l[2]/u[0],u[2]/l[0]
    v,V=m-R**2,M-r**2
    assert 0<r<R<b and 0<v<V and M<1
    lowgain=v/(1-r*r)
    highgain=V/(1-R*R)
    cap=highgain*(1+R)/(1-R)*(1+R*b)/((1-R*b)*(1-b*b))
    loarms=math.ceil((1-M)/(3*V))
    hiarms=math.ceil((1-m)/(3*v))
    out=dict(source=mode,side=side,S=pair(r,R),var=pair(v,V),purity_low=purity_low,
        near_over_norm=pair(lowgain,highgain),reset_for_quarter_norm=[loarms,hiarms],
        same_letter_all_past_min_over_D=pair(lowgain,cap/(1-b)),thermal_error_upper=show(e,True))
    if mode=='F':
        j=(l[3]/u[0]-2*R*M+r**3)/V
        J=(u[3]/l[0]-2*r*m+R**3)/v
        assert R<j<J<b
        q=(r+j+rt((r-j)**2+4*v))/2
        Qh=(R+J+rt((R-J)**2+4*V,True))/2
        a=(1-(J-r)/rt((J-r)**2+4*v))/2
        A=(1-(j-R)/rt((j-R)**2+4*V,True))/2
        assert 0<a<A<1 and 0<q<Qh<1
        # Respect the same variance in the old projection and its increment.
        y=R*(1-lowgain)
        ucap=min(b,(y+rt(y*y+4*highgain,True))/2)
        stretch=(1+R)**2*(J+highgain*R)**2*(1+ucap*b)/((1-ucap**2)*(1-ucap*b)*(1-b*b))
        cap=min(highgain*(1+stretch),cap)
        assert cap<1
        out.update(rayleigh_residual=pair(j,J),largest_quotient=pair(q,Qh),
           central_fraction=pair(a,A),residual_cap=show(cap,True),
           same_letter_all_past_min_over_D=pair(lowgain,cap/(1-J)),
           slowest_all_past_over_D=pair((a+(1-a)*lowgain)/(1-q),(A+(1-A)*cap)/(1-Qh)),
           stretch_upper=show(stretch,True),near_over_all_any_direction_lower=show(1/(1+stretch)),
           near_over_all_on_slowest_lower=show(1/(1+(1-a)*highgain*stretch/(a+(1-a)*highgain))),
           central_over_all_on_slowest_lower=show(a/(a+(1-a)*cap)))
    return out
def heat(side,mode):
    raw=arms(side)
    x=raw[...,0]-(raw[...,1] if mode=='f' else 0)
    l,u=interval(x.mean(1),.05/80)
    def good(k):
        for z in product(*zip(l,u)):
            a,c,b=[k*(z[i]+z[i+2])-2000*z[i+1] for i in range(3)]
            if a<=0 or a*b<=c*c:return False
        return True
    assert good(1000)
    k=next(i for i in range(1,1001) if good(i))
    return dict(side=side,source=mode,q_milli=k,lower=l,upper=u,vertices=32)
if __name__=='__main__':
    print(json.dumps(dict(S=[vacuum(j,'f') for j in (4,6)],
         S2=[vacuum(j,'F') for j in (4,6)],
         S3=[heat(j,m) for j in (4,6,8,12) for m in ('F','f')]),indent=2))
