"""ODD 1-5, the W-subsampled law and shorter separations. Rationals in the bounds."""
from fractions import Fraction as Q
from itertools import product
from math import factorial,pi,sin,cos
import numpy as np
import json


def bounds():
    c=16*6*19**3
    m=c//16+19**3
    assert (c,m,c+7*m)==(658464,48013,994555)
    assert Q(3*(c+7*m),2*64**4)<Q(89,1000)
    assert Q(7,4)**2>3 and Q(1,4)+2+Q(7,4)==4
    # Uniform low-energy ball.
    s=1+sum(2*Q(1,4)**j/factorial(2*j+2) for j in range(1,7))
    s+=4*Q(1,4)**7/factorial(16)
    assert s<Q(41,40)
    assert 3*Q(41,40)/4<Q(4,5)
    assert 4*(Q(3,10)-Q(3,10)**3/6)**2>Q(41,160)
    assert (1-Q(3,10)**2/6)**2>Q(97,100)
    assert Q(10,9)*Q(41,40)*Q(100,97)<Q(11,10)**2
    # pi > 3.14 from Machin, e > 2.71.
    pl=16*(Q(1,5)-Q(1,3*125))-Q(4,239)
    el=sum(Q(1,factorial(i)) for i in range(7))
    assert pl>Q(314,100) and el>Q(271,100)
    V=Q(11,10)**3/(6*pl**2)
    C=2*2*3*2*3**3
    C1=C//3+3**3
    C2=C//2+2*C1
    assert (C,C1,C2)==(648,243,810)
    assert 1+3*(1+3+6+6)==49
    old=1/el**8+C2*V*49/(16*el*4**4)
    other=1/el**10+3*C*V/5**4
    assert old<Q(82,1000) and other<Q(71,1000)
    assert Q(287,1000)**2>Q(82,1000)
    gain=Q(99,100)-(Q(1,10)+Q(287,1000))**2
    assert gain>Q(84,100)
    return dict(original=[c,m,c+7*m],improved=[C,C1,C2],
                old_at_4W_up_e9=-int((-old*10**9)//1),
                any_at_5W_up_e9=-int((-other*10**9)//1),
                projected_floor=str(gain))


def systems():
    # A W-fold pullback can concentrate entirely on a single sheet.
    # A second independent double covering may again concentrate on just one sheet.
    cases=0
    for w in [2,4,6,10]:
        L=240*w
        bins=np.arange(L)
        vals=np.bincount((w*bins)%L,minlength=L)
        assert np.count_nonzero(vals)==L//w and max(vals)==w
        for n in [4,5,6,7,12,16]:
            table=np.zeros((n,n),dtype=int)
            for a,b in product(range(n),repeat=2):
                table[(a-b)%n,(a+b)%n]+=1
            assert table.max()==(2 if n%2==0 else 1)
            cases+=1
    # Negative tail supported at lambda=0 saturates the pointwise bound 2W.
    # For odd coefficients b_j all of their signs must be kept.
    for l,c in product([0,.1,.6,.99,.999999], [.04,.39,.7,2*pi/3,3.1]):
        v=sin(c) if l==0 else np.arctan2(l*sin(c),1-l*cos(c))/l
        assert 0<=v and 0<=c/pi-(1-l)*v/pi<=c/pi
        cases+=1
    count=0
    for w,r,l,j in product([1,2,3,8],[0,.25,.99,.99999],[0,.5,.96,1],range(41)):
        z=r*np.exp(2j*pi*j/41)
        P=(1-(r*l)**2)/abs(1-l*z)**2
        assert abs(2*(z**w/(1-l*z)).real-1-P)<=4*w+1e-5
        count+=1
    # Complex windows in a stationary 3-state positive reversible chain.
    # Translation by w gives a diagonal vector on a single underlying chain state.
    rng=np.random.default_rng(121219)
    checked=0
    for w in (2,4):
        paths=np.array(list(product(range(3),repeat=w+1)))
        rev=np.ravel_multi_index(tuple(paths[:,::-1].T),[3]*(w+1))
        for _ in range(36):
            Y=rng.random((3,4))
            S=Y@Y.T
            p=S.sum(1);p/=p.sum()
            K=S/S.sum(1)[:,None]
            mu=p[paths[:,0]]*np.prod(K[paths[:,:-1],paths[:,1:]],axis=1)
            f=rng.normal(size=len(paths))+1j*rng.normal(size=len(paths))
            for sign in (-1,1):
                v=f+sign*f[rev];v-=mu@v;v/=np.sqrt(mu@(abs(v)**2))
                x=np.array([mu@(v*(paths[:,0]==i))/p[i] for i in range(3)])
                y=np.array([mu@(v*(paths[:,-1]==i))/p[i] for i in range(3)])
                assert np.max(abs(x-sign*y))<1e-12
                for j in (0,1,3,8):
                    g=np.linalg.matrix_power(K,j)@x
                    c=(p*y.conj())@g
                    assert abs(c.imag)<1e-12 and sign*c.real>=-1e-12
                    assert abs(c-sign*(p*x.conj())@g)<1e-12
                    checked+=1
                if sign<0:
                    b=(p*x.conj())@np.linalg.solve(np.eye(3)-np.linalg.matrix_power(K,w)+p[None,:],x)
                    assert abs(b.imag)<1e-12 and -1e-12<=b.real<=.5+1e-12
    return dict(folds_and_arcs=cases,abel=count,complex_time_tails=checked,zero_transfer='kept',
                unit_transfer='negative atom ruled out by the Abel sum')


if __name__=='__main__':
    print(json.dumps(dict(bounds=bounds(),controls=systems()),indent=2))
