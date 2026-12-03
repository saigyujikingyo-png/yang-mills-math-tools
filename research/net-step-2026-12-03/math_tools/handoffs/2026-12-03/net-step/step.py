"""Exact coarse-step bounds for fixed and unrestricted coefficient matrices."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'net-time'))
from rational import matrix,tr,mul,add,sc,psd,project,require,block


def sharp(eta,alpha):
    """Safe rational lower evaluation of the scalar maximization on [0,1]."""
    if not 0<eta<=1 or alpha<0:raise ValueError('expected 0 < eta <= 1 and alpha >= 0')
    n=10**30
    x=(1-eta)*n*n
    k=isqrt(x.numerator//x.denominator)
    if k*k!=x:k+=1
    assert k*k>=x
    u=max(eta/2,1-Q(k,n))
    assert 0<=u<=1 and (1-u)**2>=1-eta
    a=u*u
    t=min(Q(1),(eta+a)/(2*(alpha+a)))
    return t,t*eta+t*(1-t)*a-t*t*alpha

def render(m):return [list(map(str,r)) for r in m]
def price(d):
    A,E,K,J=[matrix(d[k]) for k in ['A','E','K','J']]
    b=d['b']
    if type(b)!=int or b<1:raise ValueError('b must be a positive integer')
    if not psd(block(K,E,A)) or not psd(J):
        raise ValueError('invalid spatial or excess cost Gram')
    C=add(K,sc(Q(1,b),J))
    net=project(C,E)
    require(A,net)
    out=dict(cost=render(C),net=render(net))
    if 'X' in d:
        X=matrix(d['X'])
        y=mul(tr(E),X)
        B=mul(tr(X),mul(K,X))
        R=add(add(y,tr(y)),B,-1)
        L=mul(tr(X),mul(sc(Q(1,b),J),X))
        eta,alpha=Q(d['eta']),Q(d['alpha'])
        t,h=sharp(eta,alpha)
        require(R,sc(eta,A));require(sc(alpha,A),L)
        fixed=add(sc(t,R),sc(t*(1-t),B))
        fixed=add(fixed,L,-t*t)
        require(fixed,sc(h,A));require(net,fixed)
        out.update(spatial=render(R),excess=render(L),scale=str(t),floor=str(h),
                   fixed=render(fixed))
    return out

def demo():
    total=0;scaled=0
    for b in range(1,65):
        for i in range(41):
            x=Q(i,41)
            j=x/(1-x)
            assert 1/(1-x**b)<=1+j/b
            total+=1
    for eta in [Q(1,200),Q(1,16),Q(7,16),Q(3,4),Q(1)]:
        for alpha in [Q(0),Q(1,64),Q(1,2),Q(10),Q(100)]:
            t,h=sharp(eta,alpha)
            for j in range(81):
                u=Q(j,40)
                if 2*u-u*u<eta:continue
                assert u*u/(u*u+alpha)>=h>0
                assert 2*t*u-t*t*(u*u+alpha)>=h
                scaled+=1
    # Physical one-step covariance x=1-1/b^2, normalized score Y=X0/b.
    trials=[]
    for b in [2,4,8,16,32,64,128]:
        x=1-Q(1,b*b)
        w=price(dict(A=[[1]],E=[[1/Q(b)]],K=[[1-x]],J=[[x]],X=[[b]],
                     b=b,eta=1,alpha=x*b))
        assert Q(w['floor'])==Q(w['net'][0][0])==1/(1+x*b)
        assert 1-x**b<=Q(1,b)
        trials.append([b,w['floor'],str(Q(1,b))])
    d=dict(A=[[1,0],[0,1]],K=[[1,1,0],[1,1,0],[0,0,1]],J=[[4,4,0],[4,4,0],[0,0,4]],
           E=[[1,0],[1,0],[0,1]],X=[['1/2',0],['1/2',0],[0,1]],b=4,eta=1,alpha=1)
    r=price(d)
    assert r['floor']=='1/2' and r['net']==[['1/2','0'],['0','1/2']]
    rejected=0
    for row in [dict(d,b=0),dict(d,alpha='99/100'),dict(d,eta='101/100'),
                dict(d,E=[[1,0],[0,1],[0,1]])]:
        try:price(row)
        except ValueError:rejected+=1
    assert rejected==4
    return dict(power=total,scaling=scaled,slow_ar=trials,duplicate=r,rejected=rejected)

if __name__=='__main__':
    if sys.argv[1:]==['row']:r=price(json.load(sys.stdin))
    elif len(sys.argv)==1:r=demo()
    else:raise SystemExit('use row or omit for tests')
    print(json.dumps(r,indent=2,sort_keys=True))
