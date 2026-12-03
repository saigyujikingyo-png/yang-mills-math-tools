"""Exhaustive small posterior models. Every comparison uses rational arithmetic."""
from fractions import Fraction as F
from itertools import product
import json
import numpy as np

def table(d,f,groups):
    return sum(sum(d[i]*f[i] for i in A)**2/sum(d[i] for i in A) for A in groups)
def point(t,k,kind):
    # 16 fine hidden states -> 8 binary leaves. Emissions are squares, so all affinities are rational.
    h=np.array([[3+(i//2+u*3+t)%7, 2+(u+i//4)%4, 2+(i//2+t+2*u)%3] for i in range(16)
                for u in [i%2]],dtype=object)
    a=h*h*F(1)
    e=a.sum(1)
    nu=e*e/(e@e)
    X=a/e[:,None]
    pi=nu@X
    P=((X.T*nu)@X)/pi[:,None]
    f=np.array([[F(1),F(-1),F(2)],[F(3),F(-2),F(-2)]][kind],dtype=object)
    f-=pi@f
    g=np.linalg.matrix_power(P,k)@f
    Cprev=pi@(g*g)
    C=pi@(g*(P@g))
    m=X@g
    assert nu@(m*m)==C and C==pi@(f*(np.linalg.matrix_power(P,2*k+1)@f))
    # All stopping depths, including a nonuniform stopping partition.
    states=list(range(16))
    nodes=[[[i for i in states if i>>(4-j)==w] for w in range(2**j)] for j in range(5)]
    tree=[list(range(8)),list(range(8,12)),[12,13],[14,15]]
    b=[table(nu,m,row) for row in nodes]
    assert b[0]==0 and b[-1]==C and all(x<=y for x,y in zip(b,b[1:]))
    increments=[]
    for d in range(4):
        v=F(0)
        for parent in nodes[d]:
            z=sum(nu[parent])
            c=nu[parent]@m[parent]/z
            for child in (parent[:len(parent)//2],parent[len(parent)//2:]):
                z1=sum(nu[child])
                v+=((nu[child]@m[child])-c*z1)**2/z1
        assert v==b[d+1]-b[d]
        increments.append(v)
    # Integrate within each real observed cell, then retain proper source signs.
    def check(parts):
        base=table(nu,m,parts)
        caps=[F(0)]*4
        full=[F(0)]*4
        scores=[F(0)]*4
        rates=[]
        for idx in parts:
            d=nu[idx]
            c=m[idx]
            orig=d@c/sum(d)
            prob=np.array([np.outer(x,x).ravel() for x in X[idx]],dtype=object)
            mass=d@prob
            post=prob.T*d/(mass[:,None])
            assert all(q==1 for q in post.sum(1))
            roots=[h[idx,i]*h[idx,j] for i,j in product(range(3),repeat=2)]
            cost=max(F(int((v@v)*(w@w)),int(v@w)**2)-1 for v,w in product(roots,repeat=2))
            rate=cost/(1+cost)
            rates.append(rate)
            delta=np.array([(g[i]-g[j])**2 for i,j in product(range(3),repeat=2)],dtype=object)
            charge=cost*(mass@delta)/4
            gap=d@((c-orig)**2)
            assert gap<=charge
            full[0]+=gap
            caps[0]+=charge
            # Any predictor built from the complete leaf or a coarser observed prefix is legal.
            phi=F((idx[0]//8)*2-1,19)
            scores[0]+=d@((c-phi)**2)
            for j in range(1,4):
                r=post@c
                excess=mass@((r-orig)**2)
                assert excess<=rate**(2*j-1)*gap
                full[j]+=excess
                caps[j]+=rate**(2*j-1)*charge
                scores[j]+=mass@((r-phi)**2)
                c=prob@r
        assert C-base==full[0]
        assert all(x>=y>=0 for x,y in zip(full,full[1:]))
        assert all(scores[j]-full[j]==scores[0]-full[0] for j in range(4))
        assert all(x<=y for x,y in zip(full,caps))
        return [base]+[base+x for x in full[1:]],max(rates)
    u,rate=check(nodes[3])
    v,_=check(tree)
    assert u[0]==b[3] and b[1]<=v[0]<=b[3]
    assert sum(increments[:3])==u[0]
    return dict(prefix=[float(x) for x in b],stopped=float(v[0]),
                true_and_upper=[float(x) for x in u],ordered_upper=[float(x) for x in u[1:]],max_rate=float(rate))

def rare():
    # Rare block of probability 1/100. Within it hidden g=+/- with two iid noisy endpoint signs.
    p=F(1,100)
    signal=p*F(9,25)
    c=F(17,8)**2-1
    right=p*F(8,25)*c
    wrong=p*right
    assert wrong<signal<right
    # If the shared seed is not stationary, or coins are antithetic, even the upper sign can fail.
    good=F(1,4)
    anti=F(0)
    common=F(1,2)
    assert anti<good<common
    # Independent coordinates, parity is invisible at all proper prefixes.
    counts=[F(sum(sum((-1)**sum(z) for z in product([0,1],repeat=6) if z[:d]==u)**2
                  for u in product([0,1],repeat=d)),2**(12-d)) for d in range(7)]
    assert counts==[0]*6+[1]
    return dict(weighted=str(right),unweighted=str(wrong),missing=str(signal),
                parity=[int(x) for x in counts],coins=[str(x) for x in [anti,good,common]])

if __name__=='__main__':
    tests=[point(t,k,j) for t,k,j in product(range(4),range(6),range(2))]
    print(json.dumps(dict(models=len(tests),prefix_increments=4*len(tests),prefixes_and_stops=2*len(tests),
                local_bounds=12*len(tests)*3,example=tests[2],controls=rare()),indent=2))
