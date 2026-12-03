"""Rational checks for the two Haar starting penalties and the rooted count."""
from fractions import Fraction as Q
from math import comb,prod
import json

def compute():
    assert Q(8,3)<sum(Q(1,prod(range(1,i+1))) for i in range(5))
    assert sum(Q(1,prod(range(1,i+1))) for i in range(5))+Q(1,100)<Q(11,4)
    assert 384*10**9>Q(11,4)**20*Q(12,5)**6
    assert 4/(1-Q(9,4)*Q(3,8)**8)<Q(401,100)
    assert 10**10<26*9**9
    for m in range(4,257):
        assert comb(10*m,m)% (9*m+1)==0
        assert comb(10*m,m)//(9*m+1)<26**(m-1)
    def rooted(m):
        return sum((Q(5,4) if k==4 else Q(5**(k-2),k))*
                   prod(4*i for i in range(k,m)) for k in range(4,m+1))
    rows={}
    for key,r,K,d,J,limit in [
        ('relative_entropy',Q(6,5),Q(107,20),Q(7,1000),9,Q(6975,10**9)),
        ('log_inverse',Q(12,5),Q(16),Q(21,1000),11,Q(9404,10**6))]:
        assert 1-Q(5,6)*r==int(key=='log_inverse')*(-1)
        assert Q(401,100)**2*r**3<K*K
        assert K**4<d**4*10**9*384 and 26*d<1
        body=sum(rooted(m)*d**(m-4) for m in range(4,J+1))
        tail=26**J*d**(J-3)/((J+1)*(1-26*d))
        bound=5*K**4*(body+tail)/10**9
        assert bound<limit
        rows[key]=dict(K=str(K),d=str(d),J=J,fiveV=str(bound),strict_limit=str(limit))
    # Width four includes the straight noncontractible cycles.
    def four(N):
        zero=(0,0,0)
        def nbr(pt):
            return {tuple((t+(step if j==i else 0))%N for j,t in enumerate(pt))
                    for i in range(3) for step in (1,-1)}
        one=(1,0,0)
        return sum(1 for b in nbr(one)-{zero} for c in nbr(b)-{one,zero} if c in nbr(zero))
    assert [four(j) for j in range(4,14)]==[5]+[4]*9
    return dict(table=rows,rooted_orders=253,cycle_counts=[four(4),four(5)])
if __name__=='__main__':print(json.dumps(compute(),indent=2,sort_keys=True))
