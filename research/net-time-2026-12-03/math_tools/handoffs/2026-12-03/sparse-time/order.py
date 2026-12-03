"""Numerical cross-check only. The inequalities are proved analytically in ORDER.md."""
from functools import lru_cache
from mpmath import mp
mp.dps=38

@lru_cache(None)
def entry(t,L,m):
    if not m:
        return mp.log1p((L/t)**2)/2
    return mp.besselk(0,m*t)-mp.besselk(0,m*mp.sqrt(t*t+L*L))

def pencil(r,h,L,m):
    def gram(j):
        return mp.matrix([[entry(mp.mpf(x+y+j),L,m) for y in r] for x in r])
    A,B=gram(0),gram(h)
    C=mp.inverse(mp.cholesky(A))
    e=mp.eigsy(C*B*C.T,eigvals_only=True)
    assert 0<e[0] and e[len(r)-1]<1
    return list(e)

def run():
    count=0
    for L in (mp.mpf(2),mp.mpf(9)):
        for r in [(1,),(1,2),(1,2,4),(1,2,4,5)]:
            for h in (1,3):
                old=None
                for m in map(mp.mpf,('0','.1','.25','1')):
                    lam=pencil(r,h,L,m)
                    gaps=[(mp.log(x)/h)**2-m*m for x in lam]
                    assert min(gaps)>0
                    if old is not None:
                        assert all(u>v for u,v in zip(gaps,old))
                        count+=len(gaps)
                    old=gaps
                    if h==1 and L==2 and r==(1,2,4):
                        print('M',mp.nstr(m,4),'ratios',*[mp.nstr(x,12) for x in lam])
    print('strict changes in effective energy squared minus mass squared',count)
if __name__=='__main__':run()
