"""Independent integer lower enclosure of exp for all COOL nodes, no imports from cool."""
from pathlib import Path
from fractions import Fraction as F
import json


def require(b,s):
    if not b:
        raise ArithmeticError(s)


def exp_low(x):
    # Sum first 73 positive terms, monotonically rounding *down* at each multiplication.
    scale=10**32
    num,den=x.numerator,x.denominator
    require(num>=0 and den>0,'argument')
    add=scale
    total=add
    for j in range(1,73):
        add=add*num//(den*j)
        total+=add
    return F(total,scale)


def independent():
    proof=json.loads(Path(__file__).with_name('cool-results.json').read_text())
    schedule={w['i']: F(w['q']) for w in proof['witness']}
    require(0 in schedule and 512 in schedule,'endpoint ratios')
    # log 2 = sum_{n>=1} 1/(n 2^n) from below.
    y=F('8.31775')
    require(y<12*sum(F(1,j*2**j) for j in range(1,28)), 'starting log')
    base=F(101,100)
    q=F(169,100)
    for i in range(513):
        nxt=schedule.get(i,q)
        require(1<nxt<=q and q-nxt<=F(1,100),'ordered powers')
        q=nxt
        x=y/q
        require(x>=4,'first branch')
        r=1/exp_low(x)
        b=1/exp_low(y-x)
        require(0<b<1 and 0<r<1,'first branch exponential')
        # Integrating 1/(1+t)<=1 on [0,r] would lose the initial merge constant.
        # Use the upper bound log(1+r)/r <= 1-r/2+r^2/3 in increasing product form.
        ycost=3*q*(1+r)*((1-r/2+r*r/3)*(1+r*b)+x*b)/(1-b)
        require(y>ycost,'monotone growth')
        final=(y-ycost)/base**i
        y=F(((base*y-(base-1)*ycost)*10**11).__floor__(),10**11)
    require(q==F(21,20) and final>F('3.11119'),'full continuation')
    return dict(nodes=i+1,series_terms=73,last_ratio=str(q),
                floor_rate_times_10_pow_12=int(final*10**12),bound='3.11')


if __name__=='__main__':
    print(json.dumps(independent(),sort_keys=True,indent=2))
