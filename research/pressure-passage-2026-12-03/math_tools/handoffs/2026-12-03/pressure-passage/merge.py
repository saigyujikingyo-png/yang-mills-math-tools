"""Positive circulant transfer tests of the joint shifted ordinary-circle reading."""
import json,cmath,math
from fractions import Fraction as F
from itertools import product
def conv(a,b):
    L=len(a)
    return [sum(a[i]*b[(k-i)%L] for i in range(L)) for k in range(L)]
def run():
    checks=spectral=uniform=0
    ex={}
    for L in range(3,10):
        for c,z in [(3,1),(8,2),(120,1),(2000,1)]:
            # Matrix T = c I + S + S* + z all-ones has strictly positive kernel and spectrum.
            a=[z]*L;a[0]+=c;a[1]+=1;a[-1]+=1
            u=[[1]+[0]*(L-1)]
            for _ in range(14):u.append(conv(u[-1],a))
            for N,t in [(8,2),(8,6),(10,4),(14,6)]:
                midway=(t+N)//2;den=u[t][0]*u[N][0]
                d=1-F(u[midway][0]**2,den)
                values=[]
                for g in range(L):
                    delta=1-F(u[N][g],u[N][0])
                    joint=1-F(u[midway][g]**2,den)
                    assert 0<=d<=joint<=1 and 0<=delta<=2*joint
                    assert joint<=3*(d+delta)
                    dot=sum(u[t//2][i]*u[N//2][(i+g)%L] for i in range(L))
                    assert dot==u[midway][g]
                    # x,y and x',y' on the two independent circles, all ordered pairs of differences
                    direct=sum(u[t//2][i]*u[N//2][(i+g)%L]*u[N//2][j]*u[t//2][(j-g)%L]
                               for i,j in product(range(L),repeat=2))
                    assert direct==dot*dot
                    values.append(joint);checks+=1
                w=[(c+2*math.cos(2*math.pi*j/L)+(L*z if not j else 0))**N/(L*u[N][0]) for j in range(L)]
                assert abs(sum(w)-1)<1e-13
                assert 1-F(sum(a)**N,L*u[N][0])<=sum(values)/L
                uniform+=1
                for scale in [1,2,L]:
                    weights=[F(int(g<scale),scale) for g in range(L)]
                    loss=sum(a*b for a,b in zip(weights,values))
                    chars=[abs(sum(float(f)*cmath.exp(2j*math.pi*g*j/L) for g,f in enumerate(weights))) for j in range(L)]
                    large=[j for j,v in enumerate(chars) if v>=.5-1e-12]
                    assert len(large)<=4*L*sum(q*q for q in weights)
                    assert sum(w[j] for j in range(L) if j not in large)<=float(8*loss/3)+1e-12
                    spectral+=1
                if (L,c,N,t)==(7,2000,8,2):ex=dict(unshifted=float(d),uniform=float(sum(values)/L))
    assert ex['uniform']>.8 and ex['unshifted']<.001
    return dict(shifted_pairs=checks,filter_tests=spectral,uniform_tests=uniform,
                equal_basis_nearly_frozen=ex,wilson_joint_upper=None)
if __name__=='__main__':print(json.dumps(run(),indent=2))
