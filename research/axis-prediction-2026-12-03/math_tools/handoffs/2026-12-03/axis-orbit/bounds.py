"""Single-event consequences and deterministic Renyi inequalities."""
from fractions import Fraction as Q
from pathlib import Path
import json,sys,itertools
import numpy as np
from scipy.stats import t
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'adaptive-seed'))
import seed
from seed import I,show
def mass():
    data=np.loadtxt(base/'chains.csv',delimiter=',').reshape(32,384,6)
    assert np.all(data[:,:,0]==np.arange(32)[:,None]) and np.all(data[:,:,1]==np.arange(384))
    chains=data[:,:,2:4].mean(axis=(1,2))
    mean=chains.mean()
    se=chains.std(ddof=1)/np.sqrt(32)
    low=mean-t.ppf(.95,31)*se
    assert .0038<low<mean
    return dict(chains=32,frames=12288,mean=float(mean),se=float(se),lower95=float(low),
                cold=float(chains[::2].mean()),hot=float(chains[1::2].mean()),
                min=float(chains.min()),max=float(chains.max()))
def loss(r,q,b):
    x=(r-q)/(1-r)
    y=q/(6*(1-r))
    def powb(z):
        return z.power(b) if z.low>0 else I(0)
    return (1+powb(x)+6*powb(y)).ln()*2/b-(1+x*x+6*y*y).ln()
def check_case(c,alpha,b):
    # The maximal odds on the simplex are attained at its charged vertex.
    r=c/(1-alpha)
    R=r/(1-r)
    Z=R.power(b)
    hess=(b-1-Z)*R.power(b-2)/((1+Z)*(1+Z))
    assert hess.low>1
    gain=loss(c,I(0),b)-loss(r,r,b)
    assert gain.low>0
    return dict(charged_cap=show(r.low),curvature=show(hess.low),log_slack=show(gain.low))
def screening():
    b=I(4)/3
    c=I('.03158')
    vals=check_case(c,I('.329'),b)
    fine=check_case(I('.032217'),I('.17'),I('1.13636','1.13637'))
    r,q=I('.0344'),I('.0038')
    loss0=loss(c,I(0),b)
    spare=[loss0-loss(u,v,b) for u,v in [(q,q),(r,r),(r,q)]]
    assert all(z.low>0 for z in spare)
    # W0 >= 1-r also follows from a sufficiently large purity.
    p=I('.9336')
    assert p.low>((1-r)*(1-r)+r*r).high
    from unittest.mock import patch
    n=seed.n
    with patch.object(seed,'n',lambda L:max(8,n(L))):
        g=seed.propagate(12,512,C='.03158')
    return dict(finite=vals,fine=fine,growth=g,
                uniform=seed.propagate(10**6,10**6,C='.032217'),
                data_vertex_log_slack=[show(z.low) for z in spare],
                conditional_C='.0344',per_chord=show((r/3457).low),
                conditional_pure='.9336',necessary_per_chord=show((q/3457).low),
                purity_cap=show(((1-q)*(1-q)+q*q/6).high+seed.Decimal('1e-10')),
                old_exploration_factor=round(seed.budget()['working_upper']*3457/.0344,6))
def controls():
    # Verify cutoff multiplicity under all cubic sign flips and permutations.
    sizes={}
    for L,h in ((12,2),(24,4)):
        seen=set()
        for k in itertools.product(range(L),repeat=3):
            if not any(a*h%L for a in k) or k in seen:continue
            orbit={tuple(a*s%L for a,s in zip(p,sgn)) for p in itertools.permutations(k)
                   for sgn in itertools.product([-1,1],repeat=3)}
            assert len(orbit)>=6
            seen.update(orbit)
            sizes.setdefault(L,set()).add(len(orbit))
        assert len(seen)==L**3-h**3
    # On finite positive orbits the exact twist weight is the optimum over trial functions.
    count=0
    for i in range(1,13):
        for j in range(1,13):
            w=list(map(Q,(i,j,i+j,1)))
            for f in (w,list(reversed(w)),[Q(1)]*4):
                opt=sum(w)**2
                est=sum(f)*sum(x*x/y for x,y in zip(w,f))
                err=sum((w[k]*f[l]-w[l]*f[k])**2/(f[k]*f[l]) for k,l in itertools.combinations(range(4),2))
                assert est-opt==err>=0
                if f==w:assert not err
                count+=1
    u=Q(1,3)
    eps=1-(1+2*u**6)**(-3)
    p0=((1+2*u**12)/(1+2*u**6)**2)**3
    p1=p0*(1+Q(9,10)**12)/(1+Q(9,10)**6)**2
    # A nonzero *one-dimensional* corner mode violates naive sixfold counting.
    a=Q(1,13)
    assert (1-a)**2+a*a>(1-a)**2+a*a/6
    assert eps>Q(38,10000) and p0>Q(95,100) and p1<Q(6,10)
    return dict(sizes={str(k):sorted(v) for k,v in sizes.items()},variational_checks=count,
                common_weight=float(eps),good_p=float(p0),bad_p=float(p1))
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    print(json.dumps(dict(stats=mass(),criteria=screening(),controls=controls()),indent=2))
