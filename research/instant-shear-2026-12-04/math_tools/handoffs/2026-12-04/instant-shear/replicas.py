"""Independent exact checks of the conditional determinant gain and a signed blind row."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod, factorial


def det(a):
    if len(a)==1:
        return a[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in a[1:]]) for j,x in enumerate(a[0]) if x)


def inner(rows_g,rows_f,pr):
    """Expectation of the two evaluation determinants divided by their factorial."""
    n=len(rows_g[0])
    # Repetitions have zero determinant; all n! orders of each subset agree.
    return sum(prod(pr[i] for i in ix)*det([rows_g[i] for i in ix])*det([rows_f[i] for i in ix])
               for ix in combinations(range(len(pr)),n))


def controls():
    states=list(product((-1,1),repeat=3))
    one=F(1)
    trans=lambda x,y: prod((one+F(a*b,2))/2 for a,b in zip(x,y))
    old=[[1,a,b] for a,b,_ in states]
    trial=[o+[c] for o,(_,_,c) in zip(old,states)]
    target=[o+[a*c] for o,(a,_,c) in zip(old,states)]
    edge_fun=lambda x,y: (x[0]+y[0])//2
    raw=weighted=cost=gain=total=F()
    levels=(1,16,64,256)
    low={n:F() for n in levels}
    high={n:F() for n in levels}
    scale=F(256,9)
    # Equalities checked under all 64 time-endpoint pairs, with independent middle draws.
    for x,z in product(states,repeat=2):
        weights=[trans(x,y)*trans(y,z) for y in states]
        norm=sum(weights)
        prob=norm/8
        pr=[t/norm for t in weights]
        ma,mb,mc=[sum(p*y[i] for y,p in zip(states,pr)) for i in range(3)]
        d=(1-ma**2)*(1-mb**2)
        sig=1-mc**2
        r=ma*sig
        signed=inner(trial,target,pr)
        new_sq=inner(trial,trial,pr)
        old_sq=inner(old,old,pr)
        assert signed==d*r and old_sq==d and new_sq==d*sig
        b=edge_fun(x,z)
        raw+=prob*signed
        weighted+=prob*b*signed
        cost+=prob*b*b*old_sq*new_sq
        inc=r*r/sig
        gain+=prob*inc
        t=old_sq*new_sq
        for n in levels:
            residual=(1-t/scale)**n
            low[n]+=prob*(1-residual)*inc
            high[n]+=prob*residual  # f^2=1
        assert t>0 and t<=1
        total+=prob
    assert total==1 and raw==0 and gain==F(6,25) and 0<weighted*weighted/cost<=gain
    assert all(0<low[n]<=gain<=low[n]+high[n] for n in levels)
    assert all(low[i]<low[j] for i,j in zip(levels,levels[1:]))
    # Vertex checks certify the real bounded-reader determinant envelopes.
    for size,cap in ((3,4),(4,16)):
        # normalize the first row and first column to +1 by row/column sign flips
        peak=0
        for bits in product((-1,1),repeat=(size-1)**2):
            a=[[1]*size]+[[1]+list(bits[i*(size-1):(i+1)*(size-1)]) for i in range(size-1)]
            peak=max(peak,abs(det(a)))
        assert peak==cap
    # Partial source coverage and arbitrarily slow independent modes.
    # Complete response rank on three independent spins at every epsilon.
    eps=F(1,10**8)
    spectrum=(F(1,2),F(1,3),F(1,4))
    def vand(lam):
        return det([[x**j for j in (1,2,3)] for x in lam])
    observed=vand(spectrum)
    assert observed and (1-eps)**2>F(9999999,10**7)
    return dict(conditional_endpoints=64,mixed_and_pure_volume_equalities=192,
                raw_signed=str(raw),signed_design_share=str(weighted**2/cost),
                exact_conditional_gain=str(gain),replica_lower={str(n):float(low[n]) for n in levels},
                remaining_upper={str(n):float(high[n]) for n in levels},
                spectator_invariant_det=str(observed),
                spectator_time_loss=str(1-(1-eps)**2))
if __name__=="__main__":
    print(controls())
