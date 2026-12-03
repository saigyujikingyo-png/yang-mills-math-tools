"""Price exact time-zero score columns. Only for the score and stationarity hypotheses in PRICE."""
from fractions import Fraction as Q
import json,sys
from rational import matrix, tr, mul, add, sc, psd, project, require, block

def as_strings(a):
    return [list(map(str,r)) for r in a]

def price(raw):
    A,K,E,G,H=[matrix(raw[k]) for k in ('A','K','E','G0','G1')]
    if not psd(block(K,E,A)) or H!=tr(H):
        raise ValueError('invalid space Gram or reflection symmetry')
    require(G,K)
    near=add(H,tr(H))
    if not psd(add(G,near)):
        raise ValueError('negative frequency-zero score Gram')
    alt=add(G,near,-1)
    require(alt,K)
    C=sc(Q(1,2),add(K,alt))
    net=project(C,E)
    space=project(K,E)
    reward=net
    if 'old_cost' in raw or 'old_response' in raw:
        # The old fields must annihilate Y before applying the time difference.
        reward=add(net,project(matrix(raw['old_cost']),matrix(raw['old_response'])))
    require(A,reward)
    eta=Q(raw.get('eta',0))
    margin=add(reward,A,-eta)
    return dict(cost_upper=as_strings(C),net_space=as_strings(space),
                net_loss=as_strings(net),paid=as_strings(reward),
                margin=as_strings(margin),passes=psd(margin))

def demo():
    n=0
    for i in range(40):
        x=Q(i,40)
        g=(1+x*x)/(1-x*x);h=-x/(1-x*x)
        for copies in (1,2,3):
            def sq(t):return [[t]*copies for _ in range(copies)]
            row=dict(A=[[1]],K=sq(1),E=[[1]]*copies,G0=sq(g),G1=sq(h),eta=1-x)
            r=price(row)
            assert r['passes'] and r['paid']==[[str(1-x)]] and r['margin']==[['0']]
            assert not price(dict(row,eta=1-x+Q(1,1000)))['passes']
            n+=1
    ex=dict(A=[[1,0],[0,1]],K=[[1]],E=[[0,1]],G0=[['5/3']],G1=[['-2/3']],eta='1/2')
    first=price(ex)
    both=price(dict(ex,old_cost=[['3/4']],old_response=[['3/4',0]]))
    assert not first['passes'] and both['passes']
    rejected=0
    for bad in [dict(ex,K=[[0]]),dict(ex,G1=[[1]]),dict(ex,G0=[[0]]),
                dict(ex,old_cost=[[0]],old_response=[[1,0]])]:
        try:price(bad)
        except ValueError:rejected+=1
    assert rejected==4
    return dict(ar_checks=n,rejected=rejected,one=first,with_old=both)
if __name__=='__main__':
    if sys.argv[1:]==['row']:out=price(json.load(sys.stdin))
    elif len(sys.argv)==1:out=demo()
    else:raise SystemExit('use row, or omit it for built-in controls')
    print(json.dumps(out,sort_keys=True,indent=2))
