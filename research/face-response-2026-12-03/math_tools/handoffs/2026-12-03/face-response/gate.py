"""Independent same-frame upper test. No seed generation or fit."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from math import sqrt,ceil,floor
import numpy as np
from scipy.stats import t
import json

HERE=Path(__file__).resolve().parent
beta=F('2.299188')
def checked(p,expected):
    assert sha256(p.read_bytes()).hexdigest()==expected
    return p
def rows(x,side,cap,slots):
    a=x.mean(1)
    mu=a.mean()
    se=a.std(ddof=1)/sqrt(len(a))
    tail=cap*side**3*(.43**33+.43**36)
    pad=t.isf(.02/(2*slots),len(a)-1)*se+tail+(2e-10 if slots==400 else 1e-8)
    return dict(mean=float(mu),SE=float(se),lo=float(mu-pad),hi=float(mu+pad))
def up(x):return F(ceil(x*10**10),10**10)
def down(x):return F(floor(x*10**10),10**10)
def necessary(a,b,h):
    # If delta<=h, then a<b*(1-h) and sqrt(a(1-h))+sqrt((b-a)h)<1/2.
    assert 0<a<b*(1-h) and 0<h<1
    l=F(1,4)-a*(1-h)-(b-a)*h
    assert l>0 and l*l>4*a*(1-h)*(b-a)*h
    return float((sqrt((b-a)/4)-sqrt(a*(b-F(1,4))))**2/b**2)
def measure():
    z=HERE.parent/'z2-color-paths'
    orig=checked(z/'confirm.npz','8e742267693728248afff24fed86afd823ff981e5a0cfa44578570654a278476')
    ref=json.loads(checked(z/'confirmation.json','a88a955bbf2f7e88af4337c77cbaea039c7e777bd2f24daa46dc5de75098e847').read_text())['boxes']
    extra=checked(HERE.parent/'prefix-force/extra.npz','1e773299477bbdcf232f1fe53048cd8630adb5b09354c3b77147a2b4cf43a546')
    with np.load(orig,allow_pickle=False) as q: old=q['frames']
    with np.load(extra,allow_pickle=False) as q: new=q['frames']
    assert old.shape==(2,32,96,61) and new.shape==(2,32,96,90)
    out=[]
    for side,x,y in zip((4,6),old,new):
        c2=x[:,:,27]
        h2=2*(x[:,:,55]-c2)
        j=y[:,:,82]-y[:,:,73]
        norm=y[:,:,88]
        assert abs(c2-y[:,:,65]).max()<2e-17
        assert abs(h2+c2-y[:,:,59]).max()<1e-15
        u=rows(c2,side,4,400)
        check=ref[str(side)]['words']['PM']['true_norm']['hi']
        assert abs(u['hi']-check)<2e-17
        rmax=4*beta**2*up(u['hi'])
        assert rmax<(F('.02028515') if side==4 else F('.01820387'))
        assert rmax/24<(F('.000845215') if side==4 else F('.000758495'))
        v={label:rows(a,side,k,4) for label,a,k in [('C2',c2,4),('H2',h2,16),('J',j,24),('N',norm,36)]}
        assert min(v[w]['lo'] for w in ['H2','J','N'])>0
        g0=4*beta**2*down(v['J']['lo'])**2/up(v['N']['hi'])
        g1=4*beta**2*up(v['J']['hi'])**2/down(v['N']['lo'])
        delta=4*up(v['C2']['hi'])/down(v['H2']['lo'])
        first=necessary(delta,F(1),F('.1448' if side==4 else '.1538'))
        rest=necessary(delta*F(8,27),F('1.472'),F('.1275' if side==4 else '.1312'))
        out.append(dict(L=side,old=dict(PM_norm=u,cap_R=float(rmax),cap_Q=float(rmax/24),cap_explicit=float(rmax/48)),
              retrospective=dict(rows=v,R_plain0=[float(g0),float(g1)],additive_cap=float(delta),
                      new_fraction_first=first,new_fraction_later=rest)))
    return out
def terms(d,n,projected):
    """Return formal raw moment lags; the coefficient u is supplied symbolically."""
    assert d>0 and n>=0
    b=[(4*d*n,1,0)]
    if projected:b+=[(0,0,-1),(4*d,0,1)]
    def collect(a,k):
        g={}
        for i,v in a:
            g[i]=[s+t for s,t in zip(g.get(i,[0]*k),v)]
        return [[j]+x for j,x in sorted(g.items()) if any(x)]
    c=collect([(i+d+t,[sg*x,sg*y]) for i,x,y in b for t,sg in [(0,1),(2,-1)]],2)
    w=collect([(i+j,[x*s,x*t+y*s,y*t]) for i,x,y in b for j,s,t in b],3)
    return dict(mixed_c=c,norm_W=w)
def validate():
    xs=[F(1,9),F(2,5),F(3,4)]
    v=[F(1,3),F(-2,3),F(2,3)]
    m=[F(1,3),F(1,2),F(-1,2)]
    def W(j):return sum(a*a*x**j for x,a in zip(xs,v))
    def C(j):return sum(a*b*x**j for x,a,b in zip(xs,v,m))
    cases=0
    for d in range(1,5):
        for n in range(7):
            for proj in (False,True):
                u=(W(4*d*n)-W(4*d*(n+1)))/(W(0)-2*W(4*d)+W(8*d)) if proj else F(0)
                z=[a*(x**(4*d*n)-u*(1-x**(4*d))) for x,a in zip(xs,v)]
                rows=terms(d,n,proj)
                assert sum(C(i)*(a+u*b) for i,a,b in rows['mixed_c'])==sum(a*b*(x**d-x**(d+2)) for x,a,b in zip(xs,z,m))
                assert sum(W(i)*(a+u*b+u*u*c) for i,a,b,c in rows['norm_W'])==sum(a*a for a in z)
                cases+=1
    return cases
if __name__=='__main__':
    import argparse
    a=argparse.ArgumentParser()
    a.add_argument('--lags',nargs=2,type=int,metavar=('d','n'))
    a.add_argument('--projected',action='store_true')
    z=a.parse_args()
    print(json.dumps(terms(*z.lags,z.projected) if z.lags else dict(checks=validate(),boxes=measure()),indent=2))
