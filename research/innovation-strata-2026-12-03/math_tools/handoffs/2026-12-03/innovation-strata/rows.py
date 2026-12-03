"""Compile a fixed h=4a same-denominator cut row, or budget a general h=4da exactly."""
from pathlib import Path
from fractions import Fraction as Q
import argparse,json
import numpy as np
from bounds import degree
from analyze import summary,untri,HERE

def budget(side,beta,d,eta):
    if side<4 or side%2 or min(beta,d,eta)<=0:raise ValueError('even side >= 4, positive inputs')
    def order(m,k):
        # Since e > 27/10 this proves 2 k exp(-a) < eta/(4d).
        a=1
        while 8*k*d>=eta*Q('2.7')**a:a+=1
        return dict(pieces=k,degree=degree(beta*m,a),exponent=a,
                    scaled_error_upper=str(8*k*d/Q('2.7')**a))
    return dict(side=side,beta=str(beta),d=d,eta=str(eta),whole=order(3*side**3,1),star=order(6,side**3//2))

def read(side,index,kappa,scale):
    if side not in (4,6) or index not in range(5) or kappa<0:raise ValueError('archived geometry, index 0..4, kappa>=0')
    lim=json.loads((HERE.parent/'z2-color-paths/reference.json').read_text(),parse_float=Q)
    U=lim['boxes'][str(side)]['u'][1];i=side//2-2
    ref=np.load(HERE/'frames.npz',allow_pickle=False)['frames'][i]
    c=np.load(HERE/'cuts.npz',allow_pickle=False)['frames'][i]
    w=ref[:,:,:,30:].sum(2)
    N=np.stack([w[:,:,4],-2*(w[:,:,2]-w[:,:,3]),w[:,:,0]-2*w[:,:,1]+w[:,:,2]],axis=-1)
    H=untri(c[:,:,5:,:].transpose(0,1,3,2),5)
    A=c[:,:,index,2:];B=H[:,:,2:,index,4];C=H[:,:,2:,index,index]
    a=float(scale);u=float(U)
    T=4*(2*a*(A-B)-a*a*(A-C))-float(kappa)*N
    v=T.mean(1)
    b=np.stack([v[:,0],v[:,0]+u*v[:,1]/2,v[:,0]+u*v[:,1]+u*u*v[:,2]],axis=-1)
    return dict(side=side,h='4a',f='P z2',degree_index=index,scale=str(scale),kappa=str(kappa),
        u_max=str(U),joint_row='4*(2*r*(A-B)-r^2*(A-C))-kappa*N2',
        bernstein_chain_statistics=[summary(x) for x in b.T],
        scope='retrospective, individual unadjusted 95% t intervals, not a vacuum event')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    s=p.add_subparsers(dest='command',required=True)
    b=s.add_parser('budget')
    for name,kind in [('side',int),('beta',Q),('d',int),('eta',Q)]:b.add_argument(name,type=kind)
    r=s.add_parser('row')
    r.add_argument('side',type=int)
    r.add_argument('index',type=int)
    r.add_argument('--kappa',type=Q,default=Q(1,4))
    r.add_argument('--scale',type=Q,default=Q(1))
    v=vars(p.parse_args());cmd=v.pop('command')
    print(json.dumps((read if cmd=='row' else budget)(**v),indent=2))
