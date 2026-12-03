"""Log cost for a single empty reflection plane. Requires the hypotheses of DEFECT.md."""
from fractions import Fraction as Q
from math import ceil
import argparse,json
def budget(pairs):
    W=Q(0);groups=0;hard=0;d=Q(0)
    for count,x in pairs:
        n=int(count);l=Q(x)
        if n<0 or not 0<=l<=1:raise ValueError('Use nonnegative counts and a fraction in [0,1].')
        if n==0 or l==1:continue
        groups+=n
        W+=n*(1-l)
        if l<Q(2,3):hard+=n
        else:d+=n*(l**-2-1)
    n=ceil(Q(4,5)*d)
    upper=Q(379,10)*hard+Q(15,4)*d
    lower=Q(15,4)*d if hard==0 else Q(8,3)*hard*Q(379,10)+Q(25,2)*n*Q(347,500)+Q(5,3)
    if d==0:lower=upper
    assert max(lower,upper)<=335*W
    def encode(x):return [str(x),float(x)]
    return dict(scope='limit only, fixed upper budget per physical time, grid and source hypotheses in DEFECT.md',
                affected=groups,hard=hard,max_sampled_light=n,total=encode(W),
                upper_log_bound=encode(upper),lower_log_cost=encode(lower),coarse_symmetric=encode(335*W))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--group',action='append',nargs=2,metavar=('COUNT','REMAINING_FRACTION'))
    a=p.parse_args()
    pairs=a.group or [(1,'0'),(1000000,'999999/1000000')]
    print(json.dumps(budget(pairs),indent=2))
