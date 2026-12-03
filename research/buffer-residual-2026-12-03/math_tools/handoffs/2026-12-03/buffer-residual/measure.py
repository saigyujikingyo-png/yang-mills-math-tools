"""Pre-fixed simultaneous endpoints. All signed rows are compiled over the rationals."""
from pathlib import Path
from fractions import Fraction as Q
import math,json
from scipy.stats import t
import numpy as np
here=Path(__file__).resolve().parent
unit=10**17
def up(z):return -((-z)//1)
def rt(z):
    assert z>=0
    k=math.isqrt((z*10**54)//1)
    return Q(k+(k*k<z*10**54),10**27)
def fm(v):return float('%.11g'%float(v))
def terms():
    rows={}
    def prod(name,x,y,tail='both',line=True):
        a={}
        for (i,s),u in x.items():
            for (j,r),v in y.items():
                Z=[1] if i==j=='g' else [2] if i==j=='p' else [3,4]
                for who in Z:
                    for d,w in enumerate((1,2,2,1) if line else (1,)):
                        k=(who,r+s,d)
                        a[k]=a.get(k,0)+Q(u)*v*w/len(Z)
        rows[name]=(a,tail)
    def vec(a=0,b=0,c=0,d=0,e=0):
        return {i:Q(v) for i,v in zip((('p',0),('p',1),('p',2),('g',0),('g',1)),[a,b,c,d,e]) if v}
    A,B=vec(1),vec('-1.28',32)
    Z=vec('.00356','-.15857',1)
    W=vec('1.25546','-.89447',0,1)
    V=vec('.000626','1.17721',0,0,1)
    prod('aa',A,A,'low');prod('ab',A,B);prod('bb',B,B,'low')
    for label,o in [('a',A),('b',B)]:
        for key,v in [('z',Z),('w',W),('v',V)]:prod(label+key,o,v)
    prod('zz',Z,Z,'high')
    prod('wz',W,Z,'high');prod('vz',V,Z)
    prod('ww',W,W,'high');prod('wv',W,V);prod('vv',V,V,'high')
    for j,c,r in [(1,'-1.18877','.07748'),(0,'-1.22104','.001601')]:
        k=str(j)
        old={('p',j):Q(1)}
        w={('p',j):-Q(c),('g',j):Q(1)}
        z={('p',2):Q(1),('p',j):-Q(r)}
        for key,U,T,side in [('n',old,old,'low'),('x',old,w,'both'),('y',old,z,'both'),
                            ('a',w,z,'both'),('u',w,w,'high'),('v',z,z,'high')]:
            prod(k+key,U,T,side,False)
    for n in [1,2]:
        rows['gap'+str(n)]=({(6,2*n,1):Q(1),(6,2*n,0):Q(-2,5)},'both')
        rows['norm'+str(n)]=({(6,2*n,0):Q(1)},'high')
    assert sum(1+(v=='both') for a,v in rows.values())==48
    return rows

def endpoints(x):
    assert x.shape==(32,56,7,5,4)
    crit=Q(math.ceil(t.isf(.035/48,31)*10**10)+1,10**10)
    raw={}
    for k,(a,side) in terms().items():
        def chain(i):
            return sum(w*sum(Q.from_float(u) for u in x[(i,slice(None))+j]) for j,w in a.items())/56
        for j in a:
            if j not in raw:raw[j]=[sum(map(Q.from_float,y))/56 for y in x[(slice(None),slice(None))+j]]
        y=[sum(w*raw[j][i] for j,w in a.items()) for i in range(32)]
        assert chain(0)==y[0]
        m=sum(y)/32
        se=rt(sum((v-m)**2 for v in y)/(32*31))
        fee=2*Q(27,100)**21*sum(map(abs,a.values()))
        err=se*crit+fee
        row=dict(mean=fm(m),se=fm(se),cold=fm(sum(y[::2])/16),hot=fm(sum(y[1::2])/16),
                 split=fm((sum(y[::2])-sum(y[1::2]))/(32*se)),fee=fm(fee))
        if side!='high':row['lo']=int(((m-err)*unit)//1)
        if side!='low':row['hi']=int(up((m+err)*unit))
        yield k,row

def results(est):
    L=lambda k:Q(est[k]['lo'],unit)
    H=lambda k:Q(est[k]['hi'],unit)
    A=lambda k:max(abs(L(k)),abs(H(k)))
    output={}
    def certify(k,lo,hi,u,v,loss):
        assert loss>=0 and u>0 and v>0
        resp=max(Q(),lo if lo is not None else Q(),-hi)-loss
        gain=max(Q(),resp)**2/(u*v)
        output[k]=dict(before_projection=[None if lo is None else fm(lo),fm(hi)],cost_upper=fm(u),
                    residual_upper=fm(v),projection_penalty=fm(loss),signed_clearance=fm(resp),
                    gain_floor_e12=int((10**12*gain)//1))
    floor=min(L('aa'),L('bb'))-A('ab')
    assert floor>0
    for name,c,d in [('g',1,0),('Pg',0,1),('g+16Pg',1,16)]:
        e=sum(A(i+'z')*(c*A(i+'w')+d*A(i+'v')) for i in 'ab')
        # Use norm product, not the dot product of coordinate magnitudes.
        penalty=rt(sum(A(i+'z')**2 for i in 'ab')*sum((c*A(i+'w')+d*A(i+'v'))**2 for i in 'ab'))/floor
        assert e<=penalty*floor
        hi=c*H('wz')+d*H('vz')
        lo=d*L('vz') if not c else None
        u=c*c*H('ww')+2*c*d*H('wv')+d*d*H('vv')
        certify(name,lo,hi,u,H('zz'),penalty)
    for k in ('0','1'):
        assert L(k+'n')>0
        certify('site_b'+k,L(k+'a'),H(k+'a'),H(k+'u'),H(k+'v'),A(k+'x')*A(k+'y')/L(k+'n'))
    y={}
    for i in ('1','2'):
        v=H('norm'+i)
        assert v>0
        d=L('gap'+i)
        y[i]=dict(shift_lower=fm(d),shift_upper=fm(H('gap'+i)),D_upper=fm(v),
                  miss_floor_e12=int(10**12*(max(d,Q())/(2*v))**2))
    return dict(old_eigen_floor=fm(floor),gains=output,shift=y)
if __name__=='__main__':
    z=np.load(here/'fresh6.npz',allow_pickle=False)['x']
    est=dict(endpoints(z))
    print(json.dumps(dict(critical_upper=str(Q(math.ceil(t.isf(.035/48,31)*10**10)+1,10**10)),
                     scale=unit,rows=est,readout=results(est)),indent=2))
