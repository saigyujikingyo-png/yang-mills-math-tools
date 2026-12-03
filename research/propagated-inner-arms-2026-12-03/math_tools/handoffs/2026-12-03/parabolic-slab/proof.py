"""Exact arithmetic on both sides of the proposed spatial test."""
from fractions import Fraction as Q
import json

def check():
    assert 8*32*(1-Q(3,64))**2==Q(3721,16)>216
    for j in range(401):
        b=2+Q(j,8)
        mu=1-Q(3,2)/b
        lam=b*mu/(b+2)
        xy=8*b*(1-2*lam*mu+lam**2)+16*lam**2
        assert xy==40-98/(b+2)
        F=xy+min(16*b,48)+48+128/b+128/b**2
        F2=xy+16*b*(1-mu**2)+48+128/b+128/b**2
        assert F2<=F<=Q(383,2)
        assert (379-2*F2)*(b+2)*b*b==(b-2)*(107*b*b+440*b+256)
        assert (196/(b+2)-64/b-64/b**2)*(b+2)*b*b==132*(b-2)**2+336*(b-2)+16
    cycles=0
    for m in range(2,26):
        for q in (Q(1,7),Q(2,5),Q(1,2),Q(7,8),Q(99,100)):
            # (1-qU)^-1 (1-qU*)^-1 e0 on a cycle
            f=[(q**k+q**(m-k))/((1-q*q)*(1-q**m)) for k in range(m)]
            H=sum(x*x for x in f)
            C=sum(x*f[i-1] for i,x in enumerate(f))
            assert (1+q*q)*H-2*q*C==(1-q*q)*(1-q**m)/(1+q**m)*f[0]**2
            cycles+=1
    for j in range(2,257):
        q=1-Q(1,j)
        assert q**(2*j)<Q(1,7)
        assert (Q(3,4*j)*(1-q*q)-(1-q)**2)*j*j/(2*q)==Q(2*j-3,8*(j-1))
    for n in range(1,2001):
        C=Q(n*n-4,(n*n+1)**6)
        H=Q(1,n**10)
        assert 0<n*(1-C/H)<=Q(10,n)
        for b in (1,2,3,10):
            assert (n*n-b*b)**2+(2*n*b)**2==(n*n+b*b)**2
    a=Q(19,104*1458+19)
    assert 1/a==1+Q(104*1458,19)
    return dict(beta32='3721/16',beta_checks=401,sharp_cycles=cycles,wrap_cases=255,
                shifted_massless=2000,triangles=8000,bare_transfer=str(a),
                massless_fixed={str(n):str(n*(1-Q((n*n-4)*n**10,(n*n+1)**6))) for n in (2,4,10,100,1000)})
if __name__=='__main__':print(json.dumps(check(),indent=2))
