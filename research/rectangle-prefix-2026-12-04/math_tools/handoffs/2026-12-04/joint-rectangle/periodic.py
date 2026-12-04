"""Finite torus block tests and the sharp local periodic correction example."""
from fractions import Fraction as F
from itertools import product
from math import floor

def block_checks():
    total=0
    for L in (4,6,8):
        for step in (d for d in range(1,L+1) if L%d==0):
            H=range(0,L,step)
            for width in (1,2,3,L):
                b=[int(i<width) for i in range(L)]
                # A common momentum-zero component plus deterministic nonconstant fields.
                for n in range(7):
                    values=[F((13*i*i+11*i+7)%19,13)*(1+F(1,3)**n) for i in range(L)]
                    v=[sum(b[u]*values[(u+j)%L] for u in range(L)) for j in range(L)]
                    z=[sum(v[(j+s)%L] for s in H)/len(H) for j in range(L)]
                    sq=lambda x:sum((a*a for a in x),F(0))/L
                    difference=sum(sum((v[j]-v[(j+s)%L])**2 for j in range(L)) for s in H)/(2*L*len(H))
                    assert sq(v)-difference==sq(z)
                    assert (sum(values)*sum(b)/L)**2<=sq(z)
                    total+=1
    return total

def spectral_checks():
    count=0
    for k in (2,4,8,16,32):
        a=F(1,k)
        for sidephys in (1,2,3):
            L=sidephys*k
            volume=L**3
            n=k
            slow=(1-a)**n
            local=F(1,2)**n+slow/(volume*a)
            rest=F(1,2)**n+slow/a
            G=F(3,4)+2-a
            assert F(1,81)<G<104
            assert volume*(local-F(1,2)**n)*a==slow
            assert a*rest>=F(1,4)
            for m in (1,2**3,volume):
                block=F(1,2)**n+m*slow/(volume*a)
                assert rest <= F(volume,m)*block
                assert a*volume/m*(block-F(1,2)**n)==slow
            count+=1
    return count

def readout_checks():
    corr=F(1,2)
    vals=(-1,1)
    law=lambda x,z:(1+corr*x*z)/4
    same=sum(law(x,z)*z*(x-corr*z) for x,z in product(vals,repeat=2))
    split=sum(2*law(x,z)*law(x,w)*z*(x-corr*w) for x,z,w in product(vals,repeat=3))
    assert same==0 and split==F(3,8)
    return str(split)

if __name__=='__main__':
    print('subgroup checks',block_checks(),'periodic slow controls',spectral_checks(),'independent arms',readout_checks())
