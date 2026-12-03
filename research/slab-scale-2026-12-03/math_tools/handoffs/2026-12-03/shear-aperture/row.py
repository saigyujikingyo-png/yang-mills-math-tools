"""One simultaneous interval for B, one for H. Cost bound one, no plug-in ratio."""
from fractions import Fraction as Q
import argparse,json
def test(lo,hi,upper,M):
    if lo>hi or upper<=0 or M<2:raise ValueError('ordered B, positive upper H, and M>=2 required')
    a=lo if lo>0 else hi if hi<0 else Q(0)
    r=Q(2,3)**M
    v=a*a-Q(2,5)*upper
    return dict(lambda_choice=str(a),score_lower=str(v),certified=bool(v>=0),
                finite_loss_if_certified=str((1-3*r)/(12*(1+r))))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('lo',type=Q)
    p.add_argument('hi',type=Q)
    p.add_argument('upper_H',type=Q)
    p.add_argument('periods',type=int)
    a=p.parse_args()
    print(json.dumps(test(a.lo,a.hi,a.upper_H,a.periods),indent=2))
