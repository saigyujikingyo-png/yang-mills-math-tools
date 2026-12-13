"""Independent rational mixture and Poisson tests of (44), (49)–(51)."""
from fractions import Fraction as F
from math import factorial
import json
from moments import convolve, product, rising, units


def nb(no,scale,shape):
    # P_j / P_0 for the counts in a Gamma(shape,scale) mixture
    # of positive Gamma laws at scale one.
    x=[F(1)]
    for j in range(1,no+1):
        x.append(x[-1]*(shape+j-1)/j*(1-1/scale))
    return x


def mix(no,scales,shape):
    mass=F(1)
    row=[F(1)]
    for s in scales:
        row=convolve(row,nb(no,s,shape))[:no+1]
        mass*=F(s)**(-int(2*shape))
    return row,mass


def poisson(scales,shape):
    for t in [F(1,9),F(4,5),F(3),F(27,2)]:
        # integer 2*shape makes P0 rational
        p,mass=mix(63,[1+x*t for x in scales],shape*2)
        p0=product((1+x*t)**(-int(2*shape)) for x in scales)
        assert p0*p0==mass
        tails=[F(1)]
        for j,w in enumerate(p):
            tails.append(tails[-1]-p0*w)
            assert tails[-1]>0
            if j>=1:
                assert tails[-2]**2>=tails[-1]*tails[-3]
        assert all(tails[2*j]<=tails[2]**j for j in range(1,33))


def contrast(scales,shape,k=6,n=50):
    assert min(scales)==1 and max(scales)<=F(9,4)
    row,m2=mix(n,scales,shape)
    rem=1-m2*sum(row)**2
    assert 0<=rem<F(1,10**6)
    # X and Y have independent counts. Given the two counts,
    # D=2T-1 where T~Beta(a,b). Integration of the Jacobi weight
    # computes its moments with no Laplace or tail formula for D.
    moments=[F(0)]*k
    a0=len(scales)*shape
    for i in range(n+1):
        for j in range(i+1):
            a,b=a0+i,a0+j
            d=[F(1),(a-b)/(a+b)]
            for l in range(2,2*k+1):
                d.append(((a-b)*d[-1]+(l-1)*d[-2])/(a+b+l-1))
            weight=row[i]*row[j]*m2*(1+(j<i))
            for l in range(1,k+1):
                moments[l-1]+=weight*d[2*l]
    K=sum(scales)/max(scales)
    for l,ev in enumerate(moments,1):
        cap=product(F(2*j-1)/(2*shape*K+2*j-1) for j in range(1,l+1))
        assert ev+rem<=cap
        if l>1:
            c=F(factorial(2*l),factorial(l))*rising(shape,l)/(2*shape)**l
            assert ev+rem<c*moments[0]**l
    v=moments[1]
    sd=units(v/(moments[0]+rem)**2-1,(v+rem)/moments[0]**2-1)
    return dict(scales=list(map(str,scales)),alpha=str(shape),
                square=units(moments[0],moments[0]+rem),relative_variance=sd)


def run():
    examples=[[F(1),F(9,4)],[F(1),F(6,5),F(3,2)],
              [F(1),F(1),F(1),F(11,10),F(2)]]
    rows=[]
    for shape in [F(1,2),F(1),F(3,2),F(2)]:
        for scales in examples:
            poisson(scales,shape)
            rows.append(contrast(scales,shape))
    return dict(scale=10**10,examples=rows,poisson_tails=32*4*len(rows),
                contrast_orders=6*len(rows))


if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True,indent=2))
