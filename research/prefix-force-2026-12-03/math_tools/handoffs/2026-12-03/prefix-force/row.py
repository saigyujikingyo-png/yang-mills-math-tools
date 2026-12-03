"""Compile an exact signed affine row on the concatenated 61+90 fixed columns."""
from fractions import Fraction as Q
import argparse,json
from itertools import product

BETA=Q('2.299188')
def compile_row(z,c,t,eta,mode='prefix',r=1,lam=Q(1),rb=True):
    z=tuple(map(Q,z));c=tuple(map(Q,c))
    t=Q(t);eta=Q(eta);lam=Q(lam)
    if len(z)!=3 or len(c)!=3 or not any(z) or not any(c):raise ValueError('expected two nonzero triples')
    if r<1 or int(r)!=r or lam<=0:raise ValueError('r >= 1 integer, lambda positive')
    if mode not in ('prefix','direct'):raise ValueError('unknown mode')
    if mode=='prefix' and c[1]:raise ValueError('height two requires a separate ordered certificate')
    w=[Q(0)]*151
    for i,j in product(range(3),repeat=2):
        w[61+42+4*(i+j)]-=eta*z[i]*z[j]
    scale=1 if mode=='prefix' else 4
    for i,j in product(range(3),repeat=2):
        w[(61+21 if rb else 6)+3*(4+i)+j]+=scale*2*t*z[i]*c[j]
    env=2*(9+36*BETA**2)*sum(map(abs,c))**2
    free=-t*t*env*lam**(r-1)/r if mode=='prefix' else Q(0)
    charge=t*t*(Q(r-1,2*r)/lam if mode=='prefix' else 4)
    for k,(i,j) in enumerate(((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))):
        w[k]-=charge*c[i]*c[j]*(1 if i==j else 2)
    return dict(intercept=free,weights={i:v for i,v in enumerate(w) if v})
def main():
    import numpy as np
    from replay import read,IN,HERE
    charts=read()
    with np.load(IN/'confirm.npz',allow_pickle=False) as f:old=f['frames']
    x=np.concatenate([old,charts],axis=-1)
    records=json.loads((HERE/'measure.json').read_text())
    def apply(s):return float(s['intercept'])+sum(float(v)*x[...,i] for i,v in s['weights'].items())
    tests=0; maximum=0.
    for z,c,mode,r,lam,rb in product([(1,0,0),(-Q(1,101),Q(1,101),1)],[(1,0,0),(2,0,-1),(1,-1,2)],
                                     ['prefix','direct'],[1,7],[Q(1),Q(1,2)],[True,False]):
        if mode=='prefix' and c[1]:continue
        u=Q(1,2000);eta=Q(1,80)
        s=compile_row(z,c,u,eta,mode,r,lam,rb)
        a,b,d=map(float,z)
        den=a*a*x[...,103]+2*a*b*x[...,107]+(b*b+2*a*d)*x[...,111]+2*b*d*x[...,115]+d*d*x[...,119]
        vals=x[...,94:103] if rb else x[...,18:27]
        signal=(np.array(z,float)@vals.reshape(2,32,96,3,3))@np.array(c)
        l,m,n=c
        cost=x[...,:6]@np.array([l*l,2*l*m,2*l*n,m*m,2*m*n,n*n])
        bound=2*(9+36*float(BETA)**2)*(abs(l)+abs(m)+abs(n))**2
        if mode=='prefix':v=2*float(u)*signal-float(u)**2*(float(lam)**(r-1)*bound/r+(r-1)*cost/(2*r*float(lam)))
        else:v=4*(2*float(u)*signal-float(u)**2*cost)
        maximum=max(maximum,float(np.max(np.abs(apply(s)-v+float(eta)*den))))
        tests+=1
    assert maximum<1e-14
    for mode,t,eta,key in [('prefix','1/50000','1/1000000','fixed_J1_minus_1ppm'),
                          ('direct','1/1000','1/5000','fixed_direct_minus_200ppm')]:
        s=compile_row([1,0,0],[1,0,0],t,eta,mode)
        for y,b in zip(apply(s),records['boxes']):
            assert abs(y.mean()-b[key]['mean'])<1e-18
            assert abs(y.mean(1).std(ddof=1)/32**.5-b[key]['se'])<1e-18
    return dict(rows=tests,cells=tests*6144,worst=maximum)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--z',nargs=3);p.add_argument('--c',nargs=3)
    p.add_argument('--mode',choices=['prefix','direct'],default='prefix')
    p.add_argument('--t',default='1/50000');p.add_argument('--eta',default='1/1000000')
    p.add_argument('--r',type=int,default=1);p.add_argument('--lam',default='1')
    p.add_argument('--original',action='store_true')
    a=p.parse_args()
    if a.z or a.c:
        s=compile_row(a.z or [1,0,0],a.c or [1,0,0],a.t,a.eta,a.mode,a.r,a.lam,not a.original)
        print(json.dumps(s,default=str,indent=2))
    else:print(json.dumps(main(),indent=2))
