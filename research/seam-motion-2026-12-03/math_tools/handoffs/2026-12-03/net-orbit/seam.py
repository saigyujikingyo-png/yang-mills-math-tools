"""Rational enclosures for unchanged and one-colour-integrated SU(2) seam changes."""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
import json
@lru_cache(None)
def z(x):
    # z(x) = 2 I_1(x)/x. All arguments here lie in [0,16].
    assert 0<=x<=16
    u=(x/2)**2
    a=Q(1)
    s=a
    for k in range(1,33):
        a*=u/(k*(k+1))
        s+=a
    r=u/(33*34)
    return s,s+a*r/(1-r)
def power(u,n):
    i=0
    w=u**n
    while w*10<1:i+=1;w*=10
    return i
def run():
    out={}
    for b,a,k in [(Q('2.299188'),Q('.757'),Q('.79')),(Q('2.510363'),Q('.724'),Q('.75'))]:
        assert z(b/2)[1]**2<a*z(b)[0]
        t=Q(3,5)
        # Strict majorant for sqrt(z(x)) z(tb)^6 / [z(tx) z(b)^3].
        n=128
        for i in range(16*n):
            assert z(Q(i+1,n))[1]*z(t*b)[1]**12 < k**2*z(t*Q(i,n))[0]**2*z(b)[0]**6
        out[str(b)]={}
        for l in (4,6,12,24):
            v=l**3
            out[str(b)][l]=dict(raw_one=power(a,v-1)//2,raw_two=power(a,v-1),
                                marginal_one=power(k,v//2)//12,marginal_two=power(k,v//2)//6)
    return out
if __name__=='__main__':print(json.dumps(run(),indent=2))
