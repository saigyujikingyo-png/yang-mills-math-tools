"""Wilson Q8 fixed-start paired cycles. Integer outward bounds on (52)-(65)."""
import json
from fractions import Fraction as F
from itertools import product
from math import isqrt, comb
import numpy as np
from rotor import signed_mul, wilson, exact_K, ceil, SCALE

M=10**28


def generators(A):
    inv=[i ^ (4 if i & 3 else 0) for i in range(8)]
    conj = [[signed_mul(signed_mul(h,i),inv[h]) for i in range(8)] for h in range(8)]
    def orbit(t):
        return min(tuple(c[i] for i in t) for c in conj)
    reps=sorted(set(orbit(t) for t in product(range(8),repeat=3)))
    ind={t:i for i,t in enumerate(reps)}
    G=[]
    for gen in [lambda t:(t[1],t[2],t[0]),lambda t:(t[1],t[0],t[2]),
                lambda t:((t[0]^4),t[1],t[2]),lambda t:(inv[t[0]],t[1],t[2]),
                lambda t:tuple([0,2,1,7,4,6,5,3][x] for x in t),
                lambda t:tuple([0,2,3,1,4,6,7,5][x] for x in t)]:
        p=[ind[orbit(gen(t))] for t in reps]
        assert len(set(p))==len(A) and np.array_equal(A[np.ix_(p,p)],A)
        G.append(p)
    return G


def orbits(A):
    n=len(A)
    gs=generators(A)
    def decomp(pairs,flip):
        found={}
        ids=[]
        for x in pairs:
            if x in found:
                continue
            ident=len(ids)
            ids.append(x)
            found[x]=ident
            todo=[x]
            while todo:
                a=todo.pop()
                choices=[tuple(g[i] for i in a) for g in gs]
                if flip:
                    choices.append(a[::-1])
                for c in choices:
                    if c not in found:
                        todo.append(c)
                        found[c]=ident
                    assert ident==found[c]
        return ids,found
    pairs,record=decomp(product(range(n),repeat=2),True)
    reps,point=decomp(product(range(n),repeat=1),False)
    V=[[x for x in range(n) if point[(x,)]==i] for i in range(len(reps))]
    return pairs,record,V


def range_lambda(L,H,total):
    B=np.array(L,dtype=object)
    C=np.array(H,dtype=object)
    x=np.full(len(B),M,dtype=object)
    for _ in range(100):
        z=C@x
        x=(z*M)//max(z)
    assert min(x)>0
    u=min((v*SCALE)//(w*total) for v,w in zip(B@x,x))
    v=max(ceil(v*SCALE,w*total) for v,w in zip(C@x,x))
    assert 0<u<=v<=SCALE+1
    return [u,v]


def square(n,d):
    return isqrt((M*M*n)//d)


def partial(S,U,i,j,H):
    # score is min(1,t_l/t_r), t_k = U[k,j]/U[k,i].
    # pair l on i path, r on j path, W=H[i,i]*H[j,j] total
    n=len(S)
    left=[S[i,k]*U[k,i] for k in range(n)]
    right=[S[j,k]*U[k,j] for k in range(n)]
    assert sum(left)==H[i,i] and sum(right)==H[j,j]
    if i==j:
        return [M,M]
    keys={}
    for l in range(n):
        if left[l] or right[l]:
            key=F(U[l,j],U[l,i])
            if key not in keys:
                keys[key]=[0,0]
            keys[key][0]+=left[l]
            keys[key][1]+=right[l]
    L=H[i,i]
    a=b=c=d=0
    # sums of left times t or sqrt(t), rounded down to M
    old=0
    for t,(vl,vr) in sorted(keys.items()):
        f,g=t.numerator,t.denominator
        it,sq=(M*f)//g,square(f,g)
        a+=vr*(L*M+c*g//f)
        b+=vr*(L*M+d*M//(sq+1))
        # use an independent check of the precision via upper sums
        old+=vl
        L-=vl
        c+=vl*it
        d+=vl*sq
    W=H[i,i]*H[j,j]
    assert L==0 and old==H[i,i]
    assert M*min(keys)>=10**14 and max(keys)<=10**14
    # for the upper rounding allowance use absolute t bounds
    assert 0<a<=W*M and a<=b+W*(10**14+4) and b<=W*M
    return [a//W,b//W]


def metrop(R,n):
    a,b=R.numerator,R.denominator
    assert 0<a<=b
    if n==0:
        return square(a,b)
    return sum(comb(n,j)*a**j*(b-a)**(n-j)*square(j,n)
               for j in range(1,n+1))//(b**n)


def run(b):
    T,_=wilson(b)
    n=2*b
    pairs,idx,classes=orbits(T)
    V=np.linalg.matrix_power(T,b)
    H=V@V
    W=H.trace()
    perron=exact_K(V,W)
    answers={}
    def cond(values,gap):
        L=[[sum(values[idx[(c[0],y)]]*H[y,y] for y in B) for B in classes] for c in classes]
        U=[[x+gap*sum(H[y,y] for y in B) for x,B in zip(row,classes)] for row in L]
        return range_lambda(L,U,M*W)
    for s in sorted(set([1,b,n])):
        A,U=(np.linalg.matrix_power(T,a) for a in (n-s,s))
        data=[partial(A,U,i,j,H) for i,j in pairs]
        # min t >= 1e-14. Downwards coefficient error < 1e14+2
        # for Z and < 2e7+2 for sqrt(Z). Rounding down at final sum.
        answers[str(s)]=[cond(column,10**14+4) for column in zip(*data)]
    for j in [0,1]:
        vals=[row[j] for row in answers.values()]
        assert all(u[0]<=v[1] for u,v in zip(vals,vals[1:]))
    sources={}
    rho=[F(H[i,j]*H[j,i],H[i,i]*H[j,j]) for i,j in pairs]
    assert min(rho)>0 and max(rho)==1
    for l in [1,4,16,64,0]:
        sources[str(l)]=cond([metrop(x,l) for x in rho],3)
    for j,l in enumerate([1,0]):
        lo,hi=answers[str(n)][j]
        u,v=sources[str(l)]
        assert max(u,lo)<=min(v,hi) and hi-lo<=10
    u,v=sources["0"]
    assert v*perron[1]>=SCALE**2>=u*perron[0]
    assert all(a[1]<c[0] for a,c in zip(list(sources.values()),list(sources.values())[1:]))
    return dict(b=b,start_pairs=len(pairs),classes=len(classes),K=perron,
                partial=answers,integrated=sources)


if __name__=='__main__':
    print(json.dumps(dict(scale=SCALE,outputs=[run(b) for b in [2,4,8,12]]),
                     indent=2,sort_keys=True))
