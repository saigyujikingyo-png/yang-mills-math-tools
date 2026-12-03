"""Rational cone-saturating controls. No Wilson field or fitted coefficient."""
from fractions import Fraction as Q
from math import prod
import json
from price import row, form, fmt, eye, backward, val
from rational import tr, mul, add, matrix, sc, psd, require, project, solve


def diagonal(v):
    return [[x if i==j else Q(0) for j in range(len(v))] for i,x in enumerate(v)]


def coefficient(p):
    q=[Q(1)]
    for a in p:
        q=[x-a*y for x,y in zip([0]+q,q+[0])]
    return q


def powers(s,d):
    return [[x**j for j in range(d)] for x in s]


def fixture(s,b,m,skip,W,Y):
    t=[z**b for z in s]
    u=[(1-z)**2/z for z in s]
    assert all(0<x<=4 for x in u)
    A=mul(tr(W),W)
    L=form(diagonal([1-x for x in t]),W)
    E=mul(tr(Y),W)
    K=[form(diagonal([v**i for v in t]),Y) for i in range(m+skip)]
    J=form(diagonal([v**skip/x for v,x in zip(t,u)]),Y)
    raw=dict(A=A,E=E,K=K,J=J,b=b,skip=skip,loss=L,bits=34)
    inv=form(diagonal([1/(1-v) for v in t]),Y)
    return raw,inv


def endpoints(x):
    return [int(Q(x[0])*10**9),-int((-Q(x[1])*10**9)//1)]


def test():
    s=[Q(1,2),Q(3,4),Q(9,10)]
    w=powers(s,3)
    g=[prod(-y/(x-y) for y in s if x!=y) for x in s]
    full=mul(diagonal(g),w)
    single=[[v] for v in g]
    # The two largest transfer eigenlines, in coordinates of the original time table.
    S=tr([coefficient([y for y in s if y!=x]) for x in s[1:]])
    assert not any(mul(w,S)[0])
    assert mul(tr(single),w)==matrix([[1,0,0]])
    # Conditional propagation uses i+j, never the stationary |i-j| argument.
    moments=[sum(z**i*y for z,y in zip(s,g)) for i in range(5)]
    assert mul(tr(full),w)==[moments[i:i+3] for i in range(3)]
    false=[[moments[abs(i-j)] for j in range(3)] for i in range(3)]
    assert false==eye(3) and false!=mul(tr(full),w)
    cases=[]
    for b in (1,2,4):
        for m in (1,2,3,4,8,16):
            for skip in (0,2):
                data,inv=fixture(s,b,m,skip,w,full)
                r=row(dict(data,S=S))
                require(inv,matrix(r['inverse_lo']))
                require(matrix(r['inverse_hi']),inv)
                assert r['space_min']==['1','1']
                assert form(project(inv,data['E']),S)==form(data['loss'],S)
                lo,hi=endpoints(r['energy_min'])
                assert 0<lo<=hi and Q(lo,10**9)<=1-max(s)**b
                cases.append([b,m,skip,lo,hi,r['coefficient_l1']])
    a,inv=fixture(s,1,4,0,w,single)
    alone=row(dict(a,S=S))
    assert Q(alone['space_min'][0])==0
    assert all(x for x in mul(tr(single),mul(w,S))[0])
    # Duplicate old column. True old/new cross blocks are needed at every lag.
    dup=[[z[0]]+z for z in full]
    a,_=fixture(s,1,5,1,w,dup)
    old=row(dict(a,S=S,old=2))
    a0,_=fixture(s,1,5,1,w,full)
    old0=row(dict(a0,S=S,old=1))
    assert old==old0
    # A rank-one channel can be spatially perfect even for arbitrarily small loss.
    collapse=[]
    for exponent in (4,12,24):
        h=Q(1,2**exponent)
        z,_=fixture([1-h],1,1,0,eye(1),eye(1))
        out=row(z)
        assert Q(out['energy'][0][0])==h*h/(1-h+h*h)
        collapse.append([str(h),out['space'][0][0],out['energy'][0][0]])
    # Exact poles violate naive use of a collection of unrelated diagonal tests.
    e=matrix([[1],[1]])
    assert project(matrix([[1,1],[1,1]]),e)==matrix([[1]])
    assert project(eye(2),e)==matrix([[2]])
    # Distinct backward polynomials on the identical single trial.
    a=backward(4)
    new=matrix([[q*val(a,z)**j for j in range(3)] for z,q in zip(s,g)])
    d,_=fixture(s,1,5,0,w,new)
    report=row(d)
    assert report['space_min']==['1','1'] and Q(report['energy_min'][0])>0
    return dict(phase='positive spectral controls, not Wilson samples',g=list(map(str,g)),
                slow_columns=fmt(S),true_cross=fmt(mul(tr(full),w)),wrong_toeplitz=fmt(false),
                one_trial_slow_min=alone['space_min'],old_energy_min=endpoints(old['energy_min']),
                backward_energy_min=endpoints(report['energy_min']),actual_loss_one='1/10',
                price_columns=['step','order','skip','lower 1e-9','upper 1e-9','absolute l1'],
                prices=cases,collapse_columns=['true loss','space','certified energy'],
                collapse=collapse)


if __name__=='__main__':
    print(json.dumps(test(),indent=2,sort_keys=True))
