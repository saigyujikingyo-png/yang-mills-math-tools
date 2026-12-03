"""Enumerate the plaquettes read by two staples, check the open-path transport identity."""
from itertools import product,combinations
from radial import mul,inv,dot,F
import json
def shift(x,i,n,L):
    return tuple((t+(j==i)*n)%L[j] for j,t in enumerate(x))
def test(L):
    per=(L,L,L,4)
    O=(0,0,0,0)
    incidence={}
    for x in product(*(range(i) for i in per)):
        for i,j in combinations(range(4),2):
            for a in [(x,i),(x,j),(shift(x,i,1,per),j),(shift(x,j,1,per),i)]:
                incidence.setdefault(a,set()).add((x,i,j))
    assert all(len(v)==6 for v in incidence.values())
    n=m=0
    for i in range(3):
        for j in range(3):
            if i==j:continue
            trips=[]
            for t in (-1,1):
                A=shift(O,j,min(0,t),per)
                E={(A,j),(shift(O,j,t,per),i),(shift(A,i,1,per),j)}
                S=[incidence[e] for e in E]
                joined=set.intersection(*S)
                allfaces=set.union(*S)
                assert len(joined)==1 and joined<incidence[(O,i)]
                assert len(allfaces)==16 and sum(a[-1]==3 for a in allfaces)==6
                assert all(sum(f in s for s in S)==1 for f in allfaces-joined)
                trips.append(allfaces);n+=1
            assert trips[0].isdisjoint(trips[1]);m+=1
    return n,m
def links():
    U=[tuple(F(x,3) for x in z) for z in [(2,1,0,-2),(1,-2,-2,0),(0,1,-2,2)]]
    trials=0
    for x,y,u,a,b,v in product(U,repeat=6):
        left=mul(mul(x,u),inv(y));right=mul(mul(a,v),inv(b))
        W=mul(inv(a),x);T=mul(inv(b),y)
        assert dot(left,right)==dot(W,mul(mul(v,T),inv(u)))
        trials+=1
    return trials
if __name__=='__main__':print(json.dumps(dict(geometry=[test(L) for L in (4,6)],open_path=links()),indent=2))
