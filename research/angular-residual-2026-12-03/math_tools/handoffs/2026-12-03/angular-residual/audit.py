"""Compile frozen trial, Gram and angular correction by signed time-space supports."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from math import sqrt
import json,numpy as np
from scipy.stats import t
p=Path(__file__).resolve().parent
x,y,b=Q(27,1000),Q(1,5000),Q(29,1000)
def scale(z,u=1,t=0,s=0):
    return [(a+t,h+s,v*u) for a,h,v in z]
def minus(z,w):return z+scale(w,-1)
def refl(z):return [(-a,h,v) for a,h,v in z]
def pair(z,w,v):
    def read(t,a):
        t=abs(t)%8;t=min(t,8-t)
        return v[4*t+abs(a)]
    return sum(c*d*read(t-u,a-h) for t,a,c in z for u,h,d in w)
def rows(v):
    def f(s):return [(1,s,Q(1)),(2,0,Q(-2))]
    def g(t):return [(t,1,Q(1)),(t,2,Q(-1))]
    def inner(z,w):return pair(z,w,v)
    def os(z):return inner(refl(z),z)
    D=os(f(0));C=(os(f(1))+os(f(-1)))/2-D
    H=minus(f(1),scale(f(-1),s=3))
    A=os(H)/2
    K=inner(g(0),g(0))/2
    N=inner(g(0),g(-1))/2
    L=inner(g(0),H)/2;M=inner(g(-1),H)/2
    B=2*x*L-x*x*K
    X=scale(g(0),x-b*y)+scale(g(-1),y)
    B2=inner(X,H)-inner(X,X)/2
    s=b*K-N
    J=2*y*(M-b*L)-y*y*K-D/65536
    assert B2-B-D/65536==J+2*y*(x-b*y)*s+b*b*y*y*K
    cross=inner(refl(f(1)),scale(f(-1),s=3))
    five=inner(refl(f(0)),scale(f(0),t=1))
    assert D-cross==A-C
    return [D,C-D/10,B-C-9*D/32,2*B-A,A-B,L,s,J,C,A,B,cross,five,cross-five,A-B2,M-b*L]
def main():
    v=[rows([Q(i==j) for i in range(20)]) for j in range(20)]
    matrix=np.array(v,float)
    data=json.loads((p/'measure.json').read_text())['boxes']
    out=[]
    names=['D','orientation','net','covered','residual','response','slope','addition',
           'C','A','B','cross','five','geometry','residual2','orthogonal_response']
    for n,s,j,min1,min2 in [(8,'3.48857e-5','-7.676e-13','1.8761e-10','3.7591e-10'),
                           (12,'3.66584e-5','5.19421e-10','7.1737e-10','9.1524e-10')]:
        a=np.load(p/('fresh%d.npz'%n),allow_pickle=False)['raw']
        for i,k in enumerate(('raw','arms')):
            import measure
            r=a[:,:,i].reshape(-1,20)@matrix
            err=np.max(abs(r-measure.read(a[:,:,i].reshape(-1,5,4))))
            assert err<3.e-15
            z=r.reshape(64,48,-1).mean(1)
            for col,name in enumerate(names):
                w=z[:,col]
                mean=w.mean();se=np.linalg.norm(w-mean)/sqrt(63*64)
                ref=data[str(n)][k]['rows'][name]
                assert abs(mean-ref['mean'])<1.e-9*abs(mean)+2.e-18
                assert abs(se-ref['se'])<1.e-9*abs(se)+2.e-18
                if col<8:
                    floor=mean-t.isf(.05/16,63)*se
                    assert abs(floor-ref['lower'])<1.e-9*abs(floor)+2.e-18
        rr=data[str(n)]['arms']['rows']
        assert all(rr[t]['lower']>0 for t in names[:7])
        assert (rr['addition']['lower']<0)==(n==8)
        assert Q(str(rr['slope']['lower']))>Q(s)
        assert Q(str(rr['addition']['lower']))>Q(j)
        G=Q(j)+x*y*Q(s);Y=Q(j)+2*y*(x-b*y)*Q(s)
        assert G>Q(min1)>0 and Y>Q(min2)>0
        out.append(dict(side=n,optimal_net=str(G),fixed_net=str(Y),
                planned_eighth_positive=rr['addition']['lower']>0))
    print(json.dumps(dict(sides=out,frame_entries=64*48*2*2*20,
         transformed=64*48*2*2*16,basis=20,physical_bound=False),indent=2))
if __name__=='__main__': main()
