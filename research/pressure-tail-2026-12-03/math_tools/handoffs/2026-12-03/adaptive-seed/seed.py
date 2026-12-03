"""Exact marked-graph bound and outward-rounded integer-box transport."""
import json, math, sys
from fractions import Fraction as Q
from pathlib import Path
from decimal import Decimal
root=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(root))
from scalar.mixed_paired_electric_seed import cubic, reduce_spins, series, decimal_bounds
from scalar.mixed_paired_fractional_scale import Interval as I, odds

def hi(x):
    return decimal_bounds(x,12)[1]

def flat(b):
    n,e=cubic(4,b)
    assert n==64 and len(e)==192
    return reduce_spins(n,e)/series(b*b)[0]**192-1

def strong():
    b=Q(3,5)
    u=Q(25,24)
    R=Q(1102,1000)
    r0,r1=flat(b),flat(u*b)
    C=series(b*b)[0]
    tilt=(series((u*b)**2)[1]/C)**192
    k=25
    assert r0<R and tilt*r1<R*u**k and k*(1-1/u)>=1
    # Strength of the spatial field, second moment of the conditional mean and trace.
    A=Q(189,100)
    o=A/(16+8*A/7)
    q=Q(1,4)+3*A/(4*(24+A))
    assert 4*b*b+12*b*b*o<A and 12*b*b<16 and 6+(4*b)**2/8<=7
    assert 0<o<q<1
    corr=o**2+(q**2-o**2)*k/192+(q*o-o**2)*12/192
    # No singleton.  Exponential tail from order two by a geometric series.
    v=series(4*b*b)[1]-4*b*b*series(b*b,True)[0]+b*b/4-C*C
    a=b*b/2/(1-b/3)
    def poly(x):
        return sum(math.comb(6,j)*x**(j-2) for j in range(2,7))
    h=v*poly(a)
    var=v*v*poly(v)/4
    sixth=1+var*poly(h)
    eps=Q(16,10000)
    assert sixth**16<(1+eps)**3
    hs=Q(17,100)
    assert R**2*corr<(hs-eps)**2
    p=1/(1+hs*hs)**2
    assert p>Q(9444,10000)
    return dict(beta=str(b),flat_excess=hi(r0),tilted_flat_excess=hi(r1),tilt_ratio=hi(tilt*r1/(R*u**k)),degree=k,
                field2=hi(A),mean2=hi(o),trace2=hi(q),pair2=hi(corr),centered_variance=hi(v),
                no_singleton_bound=str(eps),no_singleton_check=hi((sixth**16-1)/((1+eps)**3-1)),
                marked_hs2=hi(R*R*corr),hs_bound=str(hs),purity_lower=decimal_bounds(p,12)[0])

def n(L):
    return (25*L+22)//44

def g(s,x):
    return s*(1+(-x).exp()).ln()-(1+(-s*x).exp()).ln()

def axis(L,x):
    # Binary64 is only used to propose a strict lower endpoint.
    def gf(s,z):
        return s*math.log1p(math.exp(-z))-math.log1p(math.exp(-s*z))
    lo,up=0.,float(x.low)
    target=gf((L+1)/n(L),up)
    for _ in range(54):
        mid=(lo+up)/2
        if gf(L/n(L),mid)>=target:
            lo=mid
        else:
            up=mid
    out=I(Decimal(math.floor(lo*10**10)-2)/Decimal(10**10))
    assert out.low>0 and g(I(L)/n(L),out).low>g(I(L+1)/n(L),x).high
    return out

def tail(N,Y):
    sl=1/(I(25)/44+I(1)/(2*N))
    sh=1/(I(25)/44-I(1)/(2*N))
    z=Y/sh-I(8)/N
    assert sl.low>Decimal('1.7') and sh.high<Decimal('1.8') and z.low>3
    r=(-z).exp()
    a=r.power(sl-1)
    K=(1+r)*((1+r*a)*(1+r).ln()/r+a*z)/(1-a)
    c=3*sh*K
    margin=Y-c*(1+I(1)/N)
    assert 3*K.high<8 and margin.low>0,(N,Y.low,c.high,margin.low)
    return c,margin

def show(x):
    return str(x.quantize(Decimal('1e-10'),rounding='ROUND_FLOOR'))

def propagate(start,N,p=None,C=None):
    assert (p is None)!=(C is None) and start%2==0
    if p:
        R=odds(I(p))
    else:
        R=I(C)/(1-I(C))
        b=I(2*n(start))/start
        if start>=1000000:
            b=I('1.13636','1.13637')
        assert b.low>1 and ((b-1)*R.power(b-2)).low>(1+R).high
    Y=-2*R.ln()
    initial=show(Y.low)
    for L in range(start,N):
        assert n(L)<=n(L+1)<=L
        x=I((Y*n(L)/L).low)
        for _ in range(3):x=axis(L,x)
        Y=I((x*(L+1)/n(L)).low)
    c,margin=tail(N,Y)
    return dict(L=start,N=N,p=p,C=C,initial_y_lower=initial,y_lower=show(Y.low),
                tail_cost_upper=show(c.high+Decimal('1e-10')),lattice_rate_lower=show((margin/N).low),
                seed_length_times_rate_lower=show((margin*start/N).low),verified_axes=3*(N-start))

def budget():
    import numpy as np
    from scipy.stats import t
    def read(name):
        return json.loads((root/'scalar'/('mixed_paired_spatial_resumed_'+name+'.json')).read_text())
    x,y=read('discrimination'),read('remainder')
    assert x['raw_hash_by_old_extra_coupled_folder']==y['original_input_sha256']
    assert len(x['roots'])==len(y['roots'])==24
    def val(z,k):
        return np.array([np.mean(r['fine']['full']['coupled_weight_2'][k]) for r in z['roots']])
    h=val(x,'linear')+val(y,'residual_upper')
    u=h.mean()+t.ppf(.95,23)*h.std(ddof=1)/np.sqrt(24)
    assert abs(u-.0001644728700850)<1e-15
    new=.03191/3457
    return dict(roots=24,working_upper=round(float(u),16),old_per_chord=y['budget'],new_per_chord=new,
                old_factor=round(float(u/y['budget']),7),new_factor=round(float(u/new),7))

def main():
    if not __debug__:raise RuntimeError('assertions required')
    print(json.dumps(dict(strong=strong(),budget=budget(),growth=[
        propagate(4,256,p='.9444'),propagate(12,512,p='.9382'),propagate(12,512,C='.03191'),
        propagate(10**6,10**6,p='.93764'),propagate(10**6,10**6,C='.032217')]),indent=2))
if __name__=='__main__':main()
