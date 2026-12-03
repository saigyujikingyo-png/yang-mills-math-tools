"""Exact homogeneous rows. Inputs must be simultaneous bounds with the same scale."""
import argparse,json
from fractions import Fraction as Q
def row(n,eta,q,periods):
    if n<=0 or n%2 or eta<=0 or not 0<q<1 or periods<2:raise ValueError('n even and positive, eta>0, 0<q<1, M>=2')
    a=(1-q*q)*(1-q**periods)/(1+q**periods)
    return {'fixed_shift_H_C':[str(n-eta),str(-n)],'finite_slack_H_C_score':[str(1+q*q),str(-2*q),str(-a)],
            'sufficient_score_H':[str(a),str(-((1-q)**2+2*q*eta/n))]}
def bound(coeff,boxes):
    if len(coeff)!=len(boxes):raise ValueError('incorrect number of intervals')
    v=[Q(0),Q(0)]
    for c,pair in zip(map(Q,coeff),boxes):
        if any(isinstance(t,float) for t in pair):raise ValueError('use exact strings')
        x,y=map(Q,pair)
        if x>y:raise ValueError('empty interval')
        v[0]+=min(x*c,y*c)
        v[1]+=max(x*c,y*c)
    return list(map(str,v))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('--eta',type=Q,default=Q(1,4))
    p.add_argument('--q',type=Q,default=Q(1,2))
    p.add_argument('--periods',type=int,default=6)
    p.add_argument('--boxes',help='JSON [H, C, score], each a simultaneous [lower,upper] interval')
    a=p.parse_args()
    r=row(a.n,a.eta,a.q,a.periods)
    if a.boxes:
        h,c,s=json.loads(a.boxes)
        r['intervals']=[bound(v,b) for v,b in zip(r.values(),([h,c],[h,c,s],[s,h]))]
    print(json.dumps(r,indent=2))
