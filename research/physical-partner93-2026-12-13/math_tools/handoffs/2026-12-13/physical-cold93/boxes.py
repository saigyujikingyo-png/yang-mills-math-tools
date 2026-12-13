"""四轴外推式的有限核验。所有系数取有理数，检查单调所需的多项式不等式。"""
from fractions import Fraction as R
from itertools import product
from math import comb
from collections import defaultdict


def weights(c, z):
    # S_z^{⊗4} - (S_z^+)^{⊗4}
    p = ((c-z)/(c-1), (z-1)/(c-1), R(0))
    s = (R(0), (c-z/c)/(c-1), (z/c-1)/(c-1))
    curvature = (R(c,c-1), R(-c-1,c-1), R(1,c-1))
    for i in range(3):
        assert p[i]-s[i] == (1-z/c)*curvature[i]
    d = defaultdict(R)
    for t in product(range(3), repeat=3):
        # 逐一代入外推算子，不从最后的权重表反推系数。
        v = tuple(t.count(j) for j in range(3))
        for j in range(4):
            a = 1-z/c
            for i in range(3):
                a *= (s if i<j else p)[t[i]]
            d[v] += a
    return d


def bernstein(values):
    """至多四次多项式。五个等距函数值转四次 Bernstein 系数。"""
    dd = list(values)
    mono = [R(0)]*5
    base = [R(1)]
    for k in range(5):
        for i, a in enumerate(base):
            mono[i] += dd[0]*a
        dd = [(b-a)*4/(k+1) for a,b in zip(dd, dd[1:])]
        base = [a-b*R(k,4) for a,b in zip([0]+base,base+[0])]
    coef = [sum(mono[k]*R(comb(j,k),comb(4,k)) for k in range(j+1)) for j in range(5)]
    for j,x in enumerate(values):
        z=R(j,4)
        assert x==sum(coef[k]*comb(4,k)*z**k*(1-z)**(4-k) for k in range(5))
    return coef


def verify_boxes():
    c=16
    ww=[weights(c,R(i,4)) for i in range(5)]
    expected={(3,0,0):4096, (2,1,0):3328, (1,2,0):3632, (0,3,0):3855,
              (1,0,2):16,(0,1,2):47,
              (2,0,1):-256, (1,1,1):-480, (0,2,1):-737, (0,0,3):-1}
    assert {key:3375*a for key,a in ww[0].items()}==expected
    for triple, w0 in ww[0].items():
        v=[w[triple]/w0 for w in ww]
        assert min(bernstein(v)) >= 0
        if w0>0:
            assert min(bernstein([1+R(j,4*26)-v[j] for j in range(5)]))>=0
    # 4 次外推变化和三时长边界项只用上面的多项式恒等式。
    assert 16**3==8**4 and R(8,26)/(1-R(8,16))==R(8,13)
    assert R(3,4)/2>R(1,30)
    s=sum(R(1,c**i) for i in (1,2,3))
    a=R(c+1,c*c-c-1)
    den=1-a*(6-s)
    assert s==R(273,4096) and den==R(565793,978944)
    assert a*s/den==R(4641,565793)<R(1,120)
    ratios=[R(c-1,c**(j+1)*(c*c-c-1))*R(3375,w)/den
            for j,w in enumerate([256,480,737])]
    assert max(ratios)==R(50625,565793)<R(1,10)
    print("boxes: b <= F/120 + A/10 (three curvatures suffice)")
    print("boxes: 10 weights, Bernstein ratio <= 1+z/26 for B, contraction 8/13")


def verify_short_boxes():
    c=7
    ww=[weights(c,R(i,4)) for i in range(5)]
    expected={(3,0,0):343,(2,1,0):196,(1,2,0):266,(0,3,0):300,
              (1,0,2):7,(0,1,2):20,(2,0,1):-49,(1,1,1):-84,
              (0,2,1):-134,(0,0,3):-1}
    assert {key:216*a for key,a in ww[0].items()}==expected
    for triple,w0 in ww[0].items():
        v=[w[triple]/w0 for w in ww]
        assert min(bernstein(v))>=0
        if w0>0:
            assert min(bernstein([1+R(j,14)-v[j] for j in range(5)]))>=0
            assert v[-1]<=1+R(2,25)
    a=R(c+1,c*c-c-1)
    p=q=R(0)
    for j in range(3):
        den=1-(j+1)*a
        assert den>0
        p=(p+a/c**(j+1))/den
        ratio=R(c-1,c**(j+1)*(c*c-c-1))/(-ww[0][(2-j,j,1)])
        q=max(q,ratio)/den
    assert p/(1+p)==R(148264,1110379)<R(27,200)
    assert q/(1+p)==R(2178576,5551895)<R(2,5)
    assert 7**108<3**195
    assert R(6,25)+R(6,7)*R(3,7)/(1-R(3,7))==R(6,25)+R(9,14)<1
    print("boxes: c=7, b <= 27F/200 + 2A/5, contraction 309/350")


def verify_raw():
    c=7
    weights_3={(2,0,1):49,(1,1,1):84,(0,2,1):134,(0,0,3):1}
    weights_4=defaultdict(int)
    for key,weight in weights_3.items():
        for j,q in enumerate([c,-(1+c),1]):
            index=list(key)
            index[j]+=1
            weights_4[tuple(index)]+=weight*q
    assert weights_4=={(3,0,1):343,(2,1,1):196,(2,0,2):49,(1,2,1):266,
                       (1,1,2):84,(0,3,1):-1072,(0,2,2):134,(1,0,3):7,
                       (0,1,3):-8,(0,0,4):1}
    assert sum(weights_4.values())==0
    assert sum(w*c**(j+2*k) for (i,j,k),w in weights_4.items())==0
    assert R(3,2)*sum(weights_3.values())/216==R(67,36)
    print("raw: 10 boxes, common and volume coefficients vanish")


def verify_control():
    for c in (7,16):
        pw=weights(c,R(0))
        assert sum(w*c**(j+2*k) for (i,j,k),w in pw.items())==0
        assert (R(1,c*c)-R(c+1,c)+c)/(c-1)==1-R(1,c*c)
        assert sum(-w*c**(j+2*k) for (i,j,k),w in pw.items() if w<0)>0
    print("control: A-B=0 for additive inverse-square pressure, A>0")


def verify_projection():
    """不用系数表，直接在对称四元数组的逐个基向量上检验外推收支。"""
    for c in (7,16):
        for z in (R(0),R(1,c),R(2,5),R(1)):
            p=((c-z)/(c-1),(z-1)/(c-1),R(0))
            s=(R(0),(c-z/c)/(c-1),(z/c-1)/(c-1))
            lhs=defaultdict(R)
            for nodes in product(range(3),repeat=4):
                index=tuple(nodes.count(j) for j in range(3))
                a=b=R(1)
                for i in nodes:
                    a*=p[i]
                    b*=s[i]
                lhs[index]+=a-b
            rhs=defaultdict(R)
            for key,value in weights(c,z).items():
                for j,num in enumerate((c,-(c+1),1)):
                    index=list(key)
                    index[j]+=1
                    rhs[tuple(index)]+=value*R(num,c-1)
            assert lhs==rhs
        # 时长缩短一档后，C_030 的归一化是两割线之差本身。
        t0,t1,t2=R(1,c),R(1),R(c)
        triple=(1/(t1-t0),-1/(t1-t0)-1/(t2-t1),1/(t2-t1))
        assert triple==(R(c,c-1),R(-c-1,c-1),R(1,c-1))
    print("projection: tensor formula and shifted slope normalization verified")
