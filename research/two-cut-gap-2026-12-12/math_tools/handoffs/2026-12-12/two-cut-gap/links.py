"""Exact contractions for the mixed derivative matrix on two SU(2) cuts.

Each word is the real part of a quaternion product. Positive indices mean w_e,
negative indices mean conjugates. The w_e are sums, NOT unit quaternions.
The optional final lift replaces w_e by the sum of two raw Wilson paths.
No commutation of links is used.
"""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
from math import prod


def rev(w):
    return tuple(-v for v in reversed(w))


def normword(w):
    return min(t[i:]+t[:i] for t in (w,rev(w)) for i in range(len(w))) if w else ()


def canonical(words):
    return tuple(sorted(normword(w) for w in words if w))


def reduce_unit(w):
    """Only on paths on the original Wilson group variables."""
    a=[]
    for i in w:
        if a and i==-a[-1]:
            a.pop()
        else:
            a.append(i)
    while a and a[0]==-a[-1]:
        a=a[1:-1]
    return tuple(a)


def pair(words, tag):
    result, marked = [], []
    for w in words:
        loc=[i for i,s in enumerate(w) if abs(s)==tag]
        if loc:
            i=loc[0]
            marked.append((w[i], w[i+1:]+w[:i]))
        else:
            result.append(w)
    if len(marked)==2:
        # Re(iA) Re(iB) summed over 1,i,j,k is Re(A conjugate(B)).
        (i,a),(j,b)=marked
        assert abs(i)==abs(j)==tag
        result.append(a+(rev(b) if i==j else b))
        return 1,tuple(result)
    assert len(marked)==1
    i, w=marked[0]
    k=next(k for k,s in enumerate(w) if abs(s)==tag)
    a,j,b=w[:k],w[k],w[k+1:]
    if i==j:
        # sum i A i = -2 conjugate(A)
        result.append(rev(a)+b)
        return -2,tuple(result)
    # sum i A conjugate(i) = 4 Re(A)
    result.extend((a,b))
    return 4,tuple(result)


def incidences(words):
    out=defaultdict(list)
    for i,w in enumerate(words):
        for j,s in enumerate(w):
            assert s
            out[abs(s)].append((i,j))
    return out


def assignments(left,right):
    a,b=incidences(left),incidences(right)
    common=sorted(a.keys()&b.keys())
    for choice in product(*[[None,*product(a[t],b[t])] for t in common]):
        if any(choice):
            yield tuple((t,where) for t,where in zip(common,choice) if where)


def replace(words, choice, side, shift):
    w=[list(a) for a in words]
    for e, positions in choice:
        i,j=positions[side]
        assert abs(w[i][j])==e
        w[i][j]=(e+shift)*(1 if w[i][j]>0 else -1)
    return tuple(map(tuple,w))


def mixed(left,right):
    """Return D in powers of 1/beta. Supports products and repeated links."""
    out=defaultdict(int)
    shift=max((abs(s) for w in left+right for s in w),default=0)
    for choice in assignments(left,right):
        words=replace(left,choice,0,shift)+replace(right,choice,1,shift)
        coeff=1
        for tag,_ in choice:
            weight,words=pair(words,tag+shift)
            coeff*=weight
        out[len(choice),canonical(words)]+=coeff
    return {k:v for k,v in out.items() if v}


def lift(words, options):
    """Expand sums into original Wilson paths. options[e] has two oriented paths."""
    out=defaultdict(int)
    def lift_one(w):
        paths=[options[abs(i)] if i>0 else tuple(map(rev,options[abs(i)])) for i in w]
        return [reduce_unit(sum(ch,())) for ch in product(*paths)]
    for sample in product(*(lift_one(w) for w in words)):
        out[canonical(sample)]+=1
    return dict(out)


def mult(a,b):
    s,x,y,z=a
    t,u,v,w=b
    return (s*t-x*u-y*v-z*w,s*u+t*x+y*w-z*v,
            s*v+t*y+z*u-x*w,s*w+t*z+x*v-y*u)


def value(words, vals):
    a=1
    for w in words:
        v=(1,0,0,0)
        for e in w:
            s,x,y,z=vals[abs(e)]
            v=mult(v,(s,x,y,z) if e>0 else (s,-x,-y,-z))
        a*=v[0]
    return a


def brute(left,right,vals):
    """Independent four-coordinate sum for every marked occurrence."""
    table=defaultdict(int)
    delta=lambda i:tuple(int(i==j) for j in range(4))
    shift=100
    for a in assignments(left,right):
        words=replace(left,a,0,shift)+replace(right,a,1,shift)
        for coordinates in product(range(4),repeat=len(a)):
            v=vals|{shift+e:delta(i) for (e,_),i in zip(a,coordinates)}
            table[len(a)]+=value(words,v)
    return dict(table)


def examples():
    face=((1,2,-3,-4),)
    other=((-1,5,6,-7),)
    V={i:(i-2,1+2*i,3-i,2-3*i) for i in range(1,9)}
    count=0
    for p in (face,other,face+other,((2,-1,3,4,-3),),((1,-1),)):
        for q in (face,other,((1,1,2,-2),),((2,-3,-4),)):
            rhs=defaultdict(int)
            for (r,ws),n in mixed(p,q).items():
                rhs[r]+=n*value(ws,V)
            got=brute(p,q,V)
            assert all(got.get(r,0)==rhs[r] for r in range(1,7))
            count+=1
    for k in range(1,5):
        import itertools
        norms=[sum(v*v for v in V[i]) for i in range(1,5)]
        expect=4**(k-1)*sum(prod(t) for t in itertools.combinations(norms,4-k))
        assert expect==brute(face,face,V)[k]
    # Raw paths: a 4-cycle, four time links 5...8 and four transported
    # edges 9...12. Time link 8 enters link 1, link 5 enters link 2.
    opt={i:((i,), (5+(i-2)%4,i+8,-(4+i))) for i in range(1,5)}
    E={i:(Q(3,5),Q(4,5),0,0) if i%3==0 else
           ((0,0,1,0) if i%2 else (Q(1,2),)*4) for i in range(1,13)}
    W={}
    for i,(_,path) in opt.items():
        u=(1,0,0,0)
        for v in path:
            x,y,z,t=E[abs(v)]
            u=mult(u,E[abs(v)] if v>0 else (x,-y,-z,-t))
        W[i]=tuple(a+b for a,b in zip(E[i],u))
    f=((1,2,3,4),)
    def raw_check(ws):
        expansion=lift(ws,opt)
        assert value(ws,W)==sum(n*value(w,E) for w,n in expansion.items())
        return len(expansion)
    gram=raw_check(f+f)
    rows=defaultdict(int)
    for (k,ws),n in mixed(f,f).items():
        raw_check(ws)
        for w,m in lift(ws,opt).items():
            rows[k,w]+=m*n
    return dict(derivative_cross_checks=count,face_gram_raw=gram,
                derivative_raw_by_order=[sum(k==i and n!=0 for (k,w),n in rows.items()) for i in range(1,5)])


if __name__=='__main__':
    print(examples())
