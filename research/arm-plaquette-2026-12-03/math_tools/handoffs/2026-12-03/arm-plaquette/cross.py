"""Independent vectorized comparison on finite fields, plus rational truncation bounds."""
import tempfile,sys,subprocess,json
from itertools import combinations
from pathlib import Path
from fractions import Fraction as R
from math import factorial
import numpy as np
from scipy.special import ive
from engine import build,HERE
sys.path.insert(0,str(HERE.parents[3]))
from scalar.shear_inverse_frames import ahead,staple,dot,beta,star,mul
def vector(f):
    # Restore the central exponential by Taylor multiplication in the character basis.
    def x(a):
        b=np.zeros_like(a);b[1:]+=a[:-1]/2;b[:-1]+=a[1:]/2
        return b
    power=np.zeros(38);power[0]=1.;c=np.zeros_like(power)
    for n in range(36):
        c+=power
        power=x(power)*beta/(n+1)
    num=x(c)
    total=[sum(sum(staple(f,i,k)) for i in range(4) if i!=k) for k in range(4)]
    out=[]
    for i,j in combinations(range(4),2):
        e=(f[...,i,:],ahead(f[...,j,:],i),f[...,j,:],ahead(f[...,i,:],j))
        a,b,d,z=e;ab=mul(a,b);dz=mul(d,z)
        # Get the excluded staple independently as the forward/backward term of a transverse pair.
        ha,hz=staple(f,j,i);hd,hb=staple(f,i,j)
        g=(ha,ahead(hb,i),hd,ahead(hz,j))
        t=(total[i],ahead(total[j],i),total[j],ahead(total[i],j))
        p=dot(ab,dz)
        assert max(np.max(abs(dot(q,w)-p)) for q,w in zip(g,e))<5e-13
        fields=[];one=0
        for h,q in zip(t,g):
            k=np.sqrt(dot(h,h))
            one+=dot(h,q)*np.divide(ive(2,beta*k),ive(1,beta*k)*k,out=np.full_like(k,beta/4),where=k>0)/4
            fields.append(h-q)
        r=np.linalg.norm(fields,axis=-1)
        v=np.divide(fields,r[...,None],out=np.zeros_like(fields),where=r[...,None]>0)
        w=dot(mul(v[0],v[1]),mul(v[2],v[3]))
        bottom=ive(1,r*beta)
        norm=np.full_like(p,c[0]);top=np.full_like(p,num[0])
        prev=np.ones_like(p);q=2*w
        for k in range(1,38):
            scale=np.divide(ive(k+1,r*beta),bottom,out=np.zeros_like(r),where=r>0).prod(axis=0)
            norm+=c[k]*q*scale;top+=num[k]*q*scale
            prev,q=q,2*w*q-prev
        out.append(np.stack([p,one,top/norm],axis=-1).reshape(-1,3))
    return np.array(out)
def cross():
    rng=np.random.default_rng(702568)
    unit=lambda x:x/np.linalg.norm(x,axis=-1,keepdims=True)
    f=unit(rng.standard_normal((8,4,4,4,4,4)))
    h=unit(rng.standard_normal(f.shape[:-2]+(4,)))
    gauged=np.stack([mul(mul(h,f[...,i,:]),ahead(h,i)*star) for i in range(4)],axis=-2)
    p=f.copy()
    p[0,0,0,0,0]=p[0,0,0,0,1]=p[1,0,0,0,1]=p[0,0,0,1,0]=np.array([1.,0.,0.,0.])
    flat=np.zeros_like(f);flat[...,0]=1
    fields=np.stack([f,gauged,flat,p])
    with tempfile.TemporaryDirectory() as td:
        exe=build(Path(td),'cross.cpp')
        b=subprocess.check_output([str(exe)],input=fields.tobytes())
    a=np.frombuffer(b,dtype='<f8').reshape(4,6,-1,3)
    ref=np.stack([vector(x) for x in fields])
    assert abs(ref-a).max()<5e-13
    assert abs(a[0]-a[1]).max()<5e-13
    assert abs(a[0,0,0,2]-a[3,0,0,2])<5e-13
    return dict(fields=4,orientations=6,sites=512,checked=a.size,comparison_absolute_below=5e-13,
                gauge_checked=6*512*3,changed_four_interiors=True)
def rational():
    # I_(j+1)/I_j with omitted index 33 set to 0. Product error bounded by telescoping.
    def telescope(r,n):
        d=R(1);err=[]
        for k in range(32,0,-1):
            d*= (r/(2*k+2))**2
            if k<=n:err.append(d)
        return sum(err)*(1+max(err))**n
    b=R(23,10);r=5*b
    def C(n):return (b/2)**n/factorial(n)
    def L(n):return (r/2)**n/factorial(n+1)
    def char(n):
        if n<0:return R(0)
        return (n+1)*telescope(b,n) if n else R(0)
    def coeff(n):
        if n<0:return R(0)
        return C(n)
    loss=R(0)
    for n in range(17):
        v=coeff(n)+(coeff(n-1)+coeff(n+1))/2
        e=char(n)+(char(n-1)+char(n+1))/2
        a=telescope(r,n) if n else R(0)
        loss+=(n+1)*(e+(v+e)*4*a*(1+a)**3)
    n=17
    # The central numerator and denominator contributions decrease with ratio <1/2.
    tail=2*(n+1)*(C(n)+(C(n-1)+C(n+1))/2)*L(n)**4
    assert R(19,18)*b/(2*17)*(r/(2*19))**4<R(1,2)
    # z(b) <= exp(b²/8) < 2, exp(b)<11.
    def exp_bound(y,n=16):
        return sum(y**k/factorial(k) for k in range(n))+y**n/factorial(n)/(1-y/(n+1))
    assert exp_bound(b*b/8)<2 and exp_bound(b)<11
    upper=(loss+tail)/(R(1,22)-loss-tail)
    one=telescope(6*b,1)
    assert upper<R(1,10**16) and one<R(1,10**18)
    return dict(degree=16,depth=32,four_tail=float(tail),cf_loss=float(loss),
                ideal_one_error=float(one),ideal_four_error=float(upper))
if __name__=='__main__':print(json.dumps(dict(integrals=cross(),analytic=rational()),indent=2))
