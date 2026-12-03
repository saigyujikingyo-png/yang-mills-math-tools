"""Verify two rational spectral models on three independent Wilson moment cohorts."""
from fractions import Fraction as F
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np

BASE=Path(__file__).resolve().parents[1]/'math_tools/handoffs/2026-12-03'
SPECS=[('propagated-inner-arms','8ef5f20da2bbaecf299e148a839decef2852eaf4770b8a9b49c25f4f551bea93'),
       ('column-wall-confirm','693e86b52b88e0513737febf4f181d7b54536f9f119b29bedade774748c65db4'),
       ('common-k2','44918d1f9ba976db35d2c7f3a6c9827a3421c02f9f2d241692061153da5eee18')]


def moments(x,grams,k):
    def mom(i,power):
        return sum(z**power*row[i] for z,row in zip(x,grams))
    return ([mom(i,j) for j in (k+1,k+2) for i in (3,4)]
            +[mom(i,j) for j in (k,k+1) for i in (0,1,2)]
            +[mom(5,j) for j in (k+1,k+2)])


def row(x,j):
    a,b=j
    return (2*a*(x[0]-x[2])+2*b*(x[1]-x[3])-a*a*(x[4]-x[7])
            -2*a*b*(x[5]-x[8])-b*b*(x[6]-x[9])-x[11]/16)


def archive(folder,digest):
    path=BASE/folder/'fresh.npz'
    assert sha256(path.read_bytes()).hexdigest()==digest
    with np.load(path,allow_pickle=False) as z:
        raw=z['frames'][:,:,1,:]
    chains=[[sum(map(F.from_float,column))/len(frames) for column in frames.T] for frames in raw]
    n=len(chains)
    m=[sum(r)/n for r in zip(*chains)]
    cov=[[sum((t[i]-m[i])*(t[j]-m[j]) for t in chains)/(n*(n-1)) for j in range(12)]
         for i in range(12)]
    return n,m,cov


def distance(mean,cov,point):
    # LDL Schur elimination computes delta^T C^{-1} delta by positive increments.
    a=[r.copy() for r in cov]
    b=[x-y for x,y in zip(point,mean)]
    d=F(0)
    for j in range(len(b)):
        pivot=a[j][j]
        assert pivot>0
        d+=b[j]**2/pivot
        for i in range(j+1,len(b)):
            ratio=a[i][j]/pivot
            b[i]-=ratio*b[j]
            for k in range(j+1,len(b)):
                a[i][k]-=ratio*a[j][k]
    return d


def accepts(n,d):
    # Integer-parameter beta tail of Hotelling's T^2 under the working model.
    # Test at the next whole number to keep the exact binomial powers small.
    upper=-(-d.numerator//d.denominator)
    t=F(n-1,n-1+upper)
    a,b=(n-12)//2,6
    degree=a+b-1
    tail=sum(comb(degree,i)*t**i*(1-t)**(degree-i) for i in range(a,degree+1))
    assert tail>F(35,1000)
    return {'distance_squared':float(d),'tested_integer_upper':upper,'survival_lower':float(tail)}


def report():
    spec=json.loads((BASE/'column-wall-confirm/k2-atoms.json').read_text())
    x=list(map(F,spec['eigenvalues']))
    assert all(0<z<1 for z in x) and len(x)==len(set(x))==10
    zs=lambda t:1+6*sum(z**t for z in x)
    u8=zs(16)/zs(8)**2
    u24=zs(48)/zs(24)**2
    assert u8>F('0.583473') and u24>F('0.8716718') and zs(8)-1<F('.43')
    samples=[archive(*s) for s in SPECS]
    out={}
    for sign,tab in spec['grams'].items():
        grams=[[F(y) for y in r] for r in tab]
        assert len(grams)==len(x)
        for g,h,k,b,c,d in grams:
            assert g>0 and g*k>h*h
            assert (g*k-h*h)*d>k*b*b-2*h*b*c+g*c*c
        first,second=moments(x,grams,1),moments(x,grams,2)
        derivatives=[second[i]-second[i+2]-(second[i+4]+second[i+5]-second[i+7]-second[i+8])/64
                     for i in (0,1)]
        assert derivatives==[0,0]
        norm=[sum(r[i] for r in grams) for i in (0,2,5)]
        assert all(v<cap for v,cap in zip(norm,(256,256,4096)))
        old=row(first,(F(26151,131072),-F(123747,1048576)))
        j=(F(1,64),F(1,64))
        new,second_score=row(first,j),row(second,j)
        assert F('-0.0000515898')<old<F('-0.0000254340')
        assert F('0.000000545349')<new<F('0.00000758451')
        assert F('-0.00000143553')<second_score<F('0.00000840604')
        assert second_score!=0 and (second_score>0)==(sign=='positive')
        checks=[]
        for (n,m,c),v in zip(samples,(first,first,second)):
            checks.append(accepts(n,distance(m,c,v)))
        out[sign]={'exact_k2':str(second_score),'scores':[float(v) for v in (old,new,second_score)],
                   'derivative_pairings':['0','0'],'source_norms_squared':list(map(float,norm)),
                   'full_12_coordinate_checks':checks}
    minus,plus=([[F(t) for t in r] for r in spec['grams'][key]] for key in ('negative','positive'))
    assert all(a[:5]==b[:5] for a,b in zip(minus,plus))
    differences=[sum(t**j*(b[5]-a[5]) for t,a,b in zip(x,minus,plus)) for j in range(5)]
    assert differences==[0,0,0,0,-F(6,10**7)]
    assert moments(x,minus,1)==moments(x,plus,1)
    assert moments(x,minus,2)[:11]==moments(x,plus,2)[:11]
    assert all(F(out[k]['exact_k2'])==s*F(3,16*10**7) for k,s in [('negative',-1),('positive',1)])
    epsilon=F(1,128)
    # A plane rotation fixing the two entire word cyclic spaces identifies the input.
    # Its perturbation of P stays inside the strict entrywise-Markov margin.
    vac_floor=(1-max(x))/61
    spread=max(x)-min(x)
    assert (spread*epsilon)**2 < vac_floor**2*(1-epsilon)
    return {'common_markov_input_perturbation':str(epsilon),
            'common_markov_input_k2_abs':str(epsilon*F(3,16*10**7)),
            'states':61,'nonvacuum_eigenvalue_max':float(max(x)),'S8':float(zs(8)-1),
            'u8':float(u8),'u24':float(u24),'matched_v_moments':[0,1,2,3],
            'positive_minus_negative_W4':str(differences[-1]),'controls':out}


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
