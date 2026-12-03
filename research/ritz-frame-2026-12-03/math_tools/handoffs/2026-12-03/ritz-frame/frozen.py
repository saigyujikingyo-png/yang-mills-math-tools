"""Fixed linear readout of the cone residual and trial. No fit in score mode."""
from fractions import Fraction as Q
import json
import sys
from rational import block, matrix, solve, mul, tr, add, sc, project, require, psd
from price import fmt, eye, form
from sandwich import flatten, row


def joint(data,m,c,S,M):
    # Every operand here depends linearly on the raw observations at fixed (m,c,S,M).
    J,K=([form(matrix(x),M) for x in data[key]] for key in ('J','K'))
    if not (len(J)>=2*m+2 and len(K)>=2*m+1):
        raise ValueError('insufficient times for cone residual')
    A=form(matrix(data['A']),S)
    E=mul(tr(M),mul(matrix(data['E']),S))
    C=add(K[0],sc(c,add(J[0],J[1],-1)))
    if m:
        D=[add(sc(c,add(add(J[i],J[i+1],-2),J[i+2])),K[i+1],-1) for i in range(2*m)]
        V=[r for d in D[:m] for r in d]
        H=flatten([[add(D[i+j],D[i+j+1],-1) for j in range(m)] for i in range(m)])
        C=block(C,sc(-1,tr(V)),H)
        E=E+sc(0,mul(V,E))
    return A,C,E


def train(data):
    if 'old' in data:
        raise ValueError('supply the frozen full column transformation as mix')
    ans=row(data)
    m=data['m']
    c=Q(data.get('ratio2',Q(1,data.get('b',1)**2)))
    S=matrix(data.get('S',eye(len(data['A']))))
    M=matrix(data.get('mix',eye(len(data['K'][0]))))
    A,C,E=joint(data,m,c,S,M)
    assert project(C,E)==matrix(ans['energy_paid'])
    X=solve(C,E)
    return dict(S=fmt(S),mix=fmt(M),m=m,ratio2=str(c),eta=str(Q(data.get('eta',0))),
                test=fmt(X))


def score(raw,design):
    # No inverse and no data-dependent pivot, spectral direction or threshold.
    S,M,X=[matrix(design[k]) for k in ('S','mix','test')]
    m=design['m']
    c=Q(design['ratio2'])
    if type(m)!=int or not 0<=m<=48 or c<=0:
        raise ValueError('bad order or cone scale')
    A,C,E=joint(raw,m,c,S,M)
    R=mul(tr(X),E)
    cost=form(C,X)
    total=add(add(R,tr(R)),cost,-1)
    margin=add(total,A,-Q(design['eta']))
    return dict(response=fmt(R),cost=fmt(cost),target=fmt(A),paid=fmt(total),margin=fmt(margin))


def test():
    from models import diagonal, powers
    s=[Q(1,3),Q(1,2),Q(4,5),Q(1)]
    Y=matrix([[1,2],[1,0],[-1,1],[3,1]])
    W=powers(s,3)
    u=[(1-x)**2/(2*x) for x in s]
    def raw(weights):
        def obs(i,a):
            return diagonal([v*z*x**i for v,z,x in zip(weights,a,s)])
        K=[form(obs(i,u),Y) for i in range(7)]
        J=[form(obs(i,[Q(1)]*4),Y) for i in range(8)]
        A=form(obs(0,u),W)
        E=mul(tr(Y),mul(obs(0,u),W))
        L=form(obs(0,[v*(1-x) for v,x in zip(u,s)]),W)
        return dict(A=A,K=K,J=J,E=E,loss=L)
    p=[1,2,1,5]
    q=[4,1,3,2]
    S=matrix([[1,1],[0,1],[1,0]])
    M=matrix([[1,0,1],[0,1,0]])
    records=[]
    for m in range(4):
        for duplicate in (False,True):
            fit=dict(raw(p),m=m,S=S,mix=M if duplicate else eye(2),eta='1/9')
            design=train(fit)
            check=score(fit,design)
            assert check['paid']==row(fit)['energy_paid']
            shadow=score(raw(q),design)
            require(form(raw(q)['loss'],S),matrix(shadow['paid']))
            require(matrix(row(dict(fit,**raw(q)))['energy_paid']),matrix(shadow['paid']))
            # Include a signed, non-PSD combination to test linearity.
            z=score(raw([3*x-2*y for x,y in zip(p,q)]),design)
            for k in z:
                assert matrix(z[k])==add(sc(3,matrix(check[k])),matrix(shadow[k]),-2)
            records.append([m,int(duplicate),len(design['test']),shadow['margin']])
    for m in range(4):
        assert records[2*m][3]==records[2*m+1][3]
    return dict(signed_tests=len(records),columns=['order','duplicated','rows','holdout margin'],
                data=records,new_wilson_data=False)


if __name__=='__main__':
    cmd=sys.argv[1:]
    if cmd==['train']:
        ans=train(json.load(sys.stdin))
    elif cmd==['score']:
        d=json.load(sys.stdin)
        ans=score(d['raw'],d['design'])
    else:
        ans=test()
    print(json.dumps(ans,indent=2,sort_keys=True))
