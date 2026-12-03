"""Signed prices for a single original source. All public inputs are rational."""
from fractions import Fraction as Q
import sys
import json
from rational import matrix, mul, tr, block, add, sc, sq, solve, project, require, psd


def dot(x,y):
    return sum(i*j for i,j in zip(x,y,strict=True))


def cut(a,start,end):
    return [r[start:end] for r in a[start:end]]


def residual(K,u,m,W):
    if not 0<=m<len(K) or W<=0:
        raise ValueError('invalid split or denominator')
    v=tr([u])
    if not psd(block(K,v,[[W]])):
        raise ValueError('joint data fail positivity')
    if m:
        A=cut(K,0,m)
        C=[r[m:] for r in K[:m]]
        U=v[:m]
        D=add(cut(K,m,None),project(A,C),-1)
        V=add(v[m:],mul(tr(C),solve(A,U)),-1)
        old=project(A,U)[0][0]/W
    else:
        D,V,old=K,v,Q(0)
    gain=project(D,V)[0][0]/W
    singles=[r[0]**2/(W*D[i][i]) if D[i][i] else Q(0) for i,r in enumerate(V)]
    assert 0<=max(singles)<=gain<=1-old and old+gain==project(K,v)[0][0]/W
    return dict(old=old,single=max(singles),position=singles.index(max(singles)),
                all_new=gain,total=old+gain)


def build(C,t):
    def z(fun):
        return [[fun(i,j) for j in t] for i in t]
    N=z(C)
    A=z(lambda i,j:2*(C(i+j,0)-C(i+j,2)))
    B=z(lambda i,j:2*(C(i+j+1,0)-C(i+j+1,2)))
    G=z(lambda i,j:(C(0,abs(i-j))-C(0,i+j+2))/2)
    J=z(lambda i,j:C(i,j)-C(i,j+2))
    radial=add(N,z(lambda i,j:C(i+2,j+2)),-1)
    Q2=z(lambda i,j:C(i,j)-C(i+2,j)-C(i,j+2)+C(i+2,j+2))
    if not psd(block(A,J,G)):
        raise ValueError('Gram block fails positivity')
    return A,B,G,J,N,radial,Q2


def direction(C,t,p,axial=True,disk=True):
    if not t or min(t)<0 or t!=sorted(set(t)) or len(p)!=len(t):
        raise ValueError('ordered distinct nonnegative times and matching coefficients required')
    A,B,G,J,N,H,Q2=build(C,t)
    W,b,g,j,i,radial,q=[sq(M,p) for M in (A,B,G,J,N,H,Q2)]
    if W<=0:
        raise ValueError('zero norm')
    if axial:
        require(A,B)
        if not psd(B):
            raise ValueError('not a positive transfer compression')
    result=dict(W=W,raw_pair=j,raw_cost=g,raw_fraction=j*j/(W*g) if g else Q(0),
                raw_all=project(G,mul(tr(J),tr([p])))[0][0]/W)
    if axial:
        result.update(time_loss=1-b/W)
    if disk:
        if not all(psd(M) for M in (N,H,Q2)) or 2*j!=radial+q or 8*i*j<W*W:
            raise ValueError('local diagonal checks fail')
        if i<=0 or g<=0:
            raise ValueError('degenerate disk input')
        result.update(I=i,radial=radial,q_norm=q,raw_bound=W**3/(64*i*i*g))
    return result


def row(d):
    if 'K' in d:
        return residual(matrix(d['K']),list(map(Q,d['u'])),int(d['old']),Q(d['W']))
    t,p=d['times'],list(map(Q,d['p']))
    r=matrix(d['C'])
    if not t or len(r)<=max(2*t[-1]+1,t[-1]+2) or len(r[0])<=2*t[-1]+2:
        raise ValueError('incomplete moment rectangle')
    return direction(lambda i,j:r[i][j],t,p,d.get('vacuum',True),d.get('disk',True))


def test():
    n=0
    for a in range(-2,3):
        for b in range(-2,3):
            for c in range(-2,3):
                H=matrix([[1,0,1,0],[a,1,0,b],[a+c,1,0,b+c],[0,-1,1,2]])
                K=mul(H,tr(H))
                w=tr([list(map(Q,(2,1,3,4)))])
                z=tr(mul(H,w))[0]
                residual(K,z,1,Q(30))
                residual(K,z,2,Q(30))
                n+=2
    # A null new column and a redundant old one are legitimate.
    ex=row(dict(K=[[1,1,1,0],[1,1,1,0],[1,1,2,0],[0,0,0,0]],
                old=2,u=['1/4','1/4','3/4',0],W=1))
    assert ex['all_new']==Q(1,4) and ex['old']==Q(1,16)
    try:
        residual(matrix([[1,1],[1,1]]),[Q(1),Q(0)],1,Q(2))
    except ValueError:
        pass
    else:
        raise AssertionError('null response accepted')
    return dict(cases=n,rank_example=ex,invalid_null_rejected=True)


if __name__=='__main__':
    print(json.dumps(row(json.load(sys.stdin)) if sys.argv[1:]==['row'] else test(),
                     sort_keys=True,indent=2,default=str))
