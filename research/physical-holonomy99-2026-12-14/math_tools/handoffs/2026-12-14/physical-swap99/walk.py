"""Rational finite-horizon checks of the first-hit coverage trial."""
from fractions import Fraction as F
from math import comb


def run():
    out=0
    for i in range(33):
        q=F(i,32)
        def target(p):
            return min(F(1),p/(1-p)) if p!=1 else F(1)
        h=target(q)
        alive={0:F(1)}
        exact=F()
        positive=F()
        for n in range(1,32):
            nxt={}
            for a,v in alive.items():
                for b,p in ((a+1,q),(a-1,1-q)):
                    if b==1:
                        exact+=p*v
                    else:
                        nxt[b]=nxt.get(b,F())+p*v
            alive=nxt
            if n%2==1:
                j=n//2
                l=j+1
                positive+=F(comb(2*j,j),j+1)*q**l*(1-q)**j
                g=1-F(comb(2*l,l),4**l)
                assert g*h<=exact<=h and positive==exact
                if q==F(1,2):
                    assert g==exact
                out+=1
        for loss in (F(1,100),F(1,5),F(1,2)):
            assert target((1-loss)*q)>=h*(1-loss)/(1+loss)
    return out


if __name__=='__main__':
    print(run())

