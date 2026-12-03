"""Compile a physical-time band test or propagate simultaneous rational intervals."""
from fractions import Fraction as Q
from math import comb
import argparse,json

def g(x):return Q(9,2)*x*(1-x)
def compile_row(d,p=1,n=2,layers=None):
    if d<1 or p<1 or n<1:raise ValueError('positive order, stride and reference required')
    if layers is not None and (layers%4 or 2*(n+8*d*p)>=layers):
        raise ValueError('keep n+8*d*p strictly inside the half-period')
    # Each half is shifted by dp..2dp. Its signed sum has zero total coefficient.
    single={p*(d+i):Q(9,2)**d*(-1)**i*comb(d,i) for i in range(d+1)}
    weights={n+p*(2*d+i):Q(9,2)**(2*d)*(-1)**i*comb(2*d,i) for i in range(2*d+1)}
    assert sum(weights.values())==sum(single.values())==0
    assert sum(map(abs,weights.values()))==81**d
    return dict(order=d,stride=p,reference=n,reverse_reference=n+8*d*p,
                original_half_arm_shifts={i:str(v) for i,v in single.items()},
                physical_pairings={i:str(v) for i,v in weights.items()},
                input_abs_sum=str(81**d),reverse_coefficient=str(Q(4,9)**d))

def interval(q):
    if type(q) not in [tuple,list]:q=[q,q]
    if len(q)!=2 or any(type(x) not in [str,int,Q] for x in q):
        raise ValueError('use integers or exact rational/decimal strings, not floating-point values')
    l,u=map(Q,q)
    if u<l or u<0:raise ValueError('inconsistent positive moment interval')
    return max(l,Q(0)),u

def assess(row,data,left=Q(2,5),right=Q(3,5)):
    if not Q(1,3)<left<=right<Q(2,3):raise ValueError('choose a closed interior sub-band')
    def get(i):return interval(data[str(i)])
    lo=hi=Q(0);d=row['order']
    for n,t in row['physical_pairings'].items():
        a,b=get(n);w=Q(t)
        lo+=min(w*a,w*b);hi+=max(w*a,w*b)
    m=get(row['reference'])[1];r=get(row['reverse_reference'])[1]*Q(row['reverse_coefficient'])
    if hi<0 or lo>Q(9,8)**(2*d)*m+r:raise ValueError('data incompatible with the certified bounds')
    G=min(g(left),g(right))
    low=max(Q(0),lo-m-r)/(Q(9,8)**(2*d)-1)
    return dict(band_norm_sq=[str(max(Q(0),lo)),str(hi)],reverse_upper=str(r),
                inner_closed=[str(left),str(right)],inner_mass_upper=str(min(m,hi/G**(2*d))),
                open_third_to_two_thirds_mass_lower=str(low))
def selftest():
    t=0
    for d in range(1,13):
        row=compile_row(d,2,4,416)
        for x in [Q(1,7),Q(1,3),Q(2,5),Q(1,2),Q(3,5),Q(2,3),Q(1),Q(3,2),Q(2)]:
            data={str(i):x**((i-4)//2) for i in [4,4+16*d,*row['physical_pairings']]}
            actual=g(x)**(2*d)
            out=assess(row,data)
            assert out['band_norm_sq']==[str(actual)]*2
            assert Q(out['open_third_to_two_thirds_mass_lower'])<=int(Q(1,3)<x<Q(2,3))
            assert Q(out['inner_mass_upper'])>=int(Q(2,5)<=x<=Q(3,5))
            eps=Q(1,10**7)
            summary=assess(row,{k:[v-eps,v+eps] for k,v in data.items()})
            a,b=map(Q,summary['band_norm_sq'])
            assert a<=actual<=b
            t+=2
    try:compile_row(2,2,4,72)
    except ValueError:pass
    else:raise AssertionError
    model={'2':1,'4':'1/4','5':'1/8','6':'1/16','10':'1/256'}
    return dict(tests=t,example=compile_row(1),data=model,answer=assess(compile_row(1),model))
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('order',type=int,nargs='?')
    cli.add_argument('--stride',type=int,default=1)
    cli.add_argument('--reference',type=int,default=2)
    cli.add_argument('--layers',type=int)
    cli.add_argument('--data',help='JSON keyed by integer times. Values are exact numbers or simultaneous intervals.')
    cli.add_argument('--left',type=Q,default=Q(2,5))
    cli.add_argument('--right',type=Q,default=Q(3,5))
    a=cli.parse_args()
    if a.order is None:z=selftest()
    else:
        z=compile_row(a.order,a.stride,a.reference,a.layers)
        if a.data:
            with open(a.data) as f:z['certified']=assess(z,json.load(f),a.left,a.right)
    print(json.dumps(z,indent=2))
