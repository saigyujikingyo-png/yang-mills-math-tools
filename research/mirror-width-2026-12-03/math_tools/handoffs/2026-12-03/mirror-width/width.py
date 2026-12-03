"""Only bit lengths appear. No huge physical box or matrix is allocated."""
from fractions import Fraction as Q
from itertools import product
from math import factorial,comb
import json


def price():
    # KL and Pinsker for three radii, on a common translate of a true two-layer marginal.
    radius=1
    assert 2*3*(12+6)==108
    assert (16-8)**3*(16-4)*16>=16**4
    assert 3*9**3*5*108*16<2**25 and 26==2*13
    L=2**28
    Rbits=2**80
    costs=[]
    d=4*L
    # The Taylor cut in the far sign test is for its expectation only.
    assert d==2**30 and 2*7*6*3==252
    assert 378*2**4<L and 1+504-4*(L+1)<-3*L
    assert 11*31<d
    while radius<=3:
        s=3*(2*radius+1)**3
        assert s<4096 and 15*s<2**16 and 3*s<2**14
        assert 2**30<=d<=2**60 and 17*d+1<=2**65
        # K norm, inverse, diagonal kernel, then the final polynomial.
        jbits=65*(17*d+2*s)+d+2**18
        assert jbits<=4096*d
        assert 17*d+4*4096*d<2**15*d
        assert jbits+2**17+1<2**15*d
        for n in (4*d,4096*d):
            assert 3*2**16*2**4<n+1
            assert 2**17-4*(n+1)<-2*n
        assert 2**17+1-7*d<-3*L
        costs.append(dict(radius=radius,links=s,degree_in=d,degree_out=d*2**15,
                          max_log2_inverse_output=jbits))
        d*=2**15
        radius+=1
    assert d==2**75
    assert 3-3*L<=-L-1 and 2+14+d-Rbits//2<=-L-1
    assert 36*3*3<512
    assert 2**24+1-L//4<-10 and 2**24+10-Rbits<-10
    assert 2*Q(1,2**10)<Q(1,100)
    return dict(log2_R=Rbits,log2_W=Rbits+1,log2_per_link_degree=8*Rbits,
                log2_pairing_error=-L,relative_norm_lt='1/100',squared_lt='1/10000',
                polynomial_lifts=costs,gram_log2_lower=-2**25)


def geometry():
    count=0
    for n in range(2,26):
        A=set(product(range(n),repeat=2))
        B={(x-1,y) for x,y in A}
        C={(x,y-1) for x,y in A}
        assert len(A|B|C)-len(A&B&C)<=4*n
        count+=1
    # Closure of the radius update under all spatial staples.
    terms=0
    e=[tuple(int(k==i) for k in range(3)) for i in range(3)]
    def shift(x,d,n):return tuple(a+n*b for a,b in zip(x,e[d]))
    for r in (1,2,3):
        S=set(product(range(-r,r+1),repeat=3))
        faces=set()
        for x,i,j in product(S,range(3),range(3)):
            if i==j:continue
            for y in (x,shift(x,j,-1)):
                faces.add((y,*sorted((i,j))))
        for x,i,j in faces:
            for y in [x,shift(x,i,1),shift(x,j,1)]:
                assert max(map(abs,y))<=r+1
                terms+=1
        assert len(faces)<=12*len(S)
    return dict(face_boxes=count,staple_origins=terms)


def harmonic():
    # Recompute coefficients of the S^3 transform by one-coordinate moments,
    # without using Gaussian radial integration.
    def moment(j):
        return Q(comb(j,j//2),4**(j//2)*(j//2+1)) if not j%2 else Q()
    cases=0
    for j,n in product(range(18),range(34)):
        coefficient=sum((-1)**k*comb(j-k,k)*2**(j-2*k)*moment(j-2*k+n)
                        for k in range(j//2+1))/((j+1)*factorial(n))
        expected=Q()
        if n>=j and not (n-j)%2:
            l=(n-j)//2
            expected=Q(1,2**n*factorial(l)*factorial(j+l+1))
        assert coefficient==expected
        cases+=1
    return cases


if __name__=='__main__':
    print(json.dumps(dict(costs=price(),geometry=geometry(),harmonic_coefficients=harmonic()),indent=2))
