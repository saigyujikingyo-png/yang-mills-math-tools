"""Two increasing projections for a decreasing upper and an increasing lower energy cost."""
from fractions import Fraction as Q
import json
import sys
from rational import add, mul, tr, sc, block, matrix, require, psd, project, solve
from price import eye, form, fmt, smallest, product, plus, val


def residual(m):
    # U_(2m)(sqrt t)/(2m+1), with endpoint value 1
    a,b=[Q(1)],[Q(-1),Q(4)]
    for _ in range(m):
        a,b=b,plus(product([-2,4],b),a,-1)
    return [z/(2*m+1) for z in a]


def flatten(rows):
    return [[x for mat in blocks for x in mat[i]] for blocks in rows for i in range(len(blocks[0]))]


def lower(m,B):
    if not m:
        return sc(0,B[0])
    # Euclidean adjoint of the vertical block B_0,...,B_(m-1).
    V=[row for b in B[:m] for row in b]
    H=flatten([[add(B[i+j],B[i+j+1],-1) for j in range(m)] for i in range(m)])
    require(flatten([[B[i+j+1] for j in range(m)] for i in range(m)]),sc(0,H))
    return project(H,V)


def bounds(m,K,J,ratio2):
    if m<0 or len(K)<2*m+1 or len(J)<2*m+2 or ratio2<=0:
        raise ValueError('need K through 2m and J through 2m+1 with a positive squared scale')
    q=sc(ratio2,add(J[0],J[1],-1))
    if m:
        B=K[1:2*m+1]
        D=[add(sc(ratio2,add(add(J[i],J[i+1],-2),J[i+2])),B[i],-1) for i in range(2*m)]
        lo=add(K[0],lower(m,B))
        hi=add(add(K[0],q),lower(m,D),-1)
    else:
        lo,hi=K[0],add(K[0],q)
    require(hi,lo)
    require(lo,K[0])
    require(sc(ratio2/(2*m+1)**2,J[0]),add(hi,lo,-1))
    return lo,hi


def row(data):
    K,J=[list(map(matrix,data[key])) for key in ['K','J']]
    A,E=matrix(data['A']),matrix(data['E'])
    m=data['m']
    b=data.get('b',1)
    if type(b)!=int or b<1 or type(m)!=int or not 0<=m<=48:
        raise ValueError('positive integer step and order 0 through 48 required')
    ratio2=Q(data.get('ratio2',Q(1,b*b)))
    n=len(K[0])
    if not psd(block(K[0],E,A)):
        raise ValueError('inconsistent source and trial')
    for table in (K,J):
        for z in table:
            if not psd(z):
                raise ValueError('nonpositive moment')
        for l,r in zip(table,table[1:]):
            require(l,r)
    if 'mix' in data and 'old' in data:
        raise ValueError('choose one common transformation')
    M=matrix(data.get('mix',eye(n)))
    if 'old' in data:
        k=data['old']
        if type(k)!=int or not 0<k<n:
            raise ValueError('bad old column count')
        C=[r[:k] for r in K[0][:k]]
        R=[r[k:] for r in K[0][:k]]
        M=sc(-1,solve(C,R))+eye(n-k)
        assert not any(map(any,mul(K[0][:k],M)))
    S=matrix(data.get('S',eye(len(A))))
    E=mul(tr(M),mul(E,S))
    A=form(A,S)
    K,J=([form(z,M) for z in table] for table in (K,J))
    previous=None
    for j in range(m+1):
        lo,hi=bounds(j,K,J,ratio2)
        if previous:
            require(lo,previous[0])
            require(previous[1],hi)
        previous=(lo,hi)
    paid=project(hi,E)
    cap=project(lo,E)
    space=project(K[0],E)
    require(A,space)
    require(space,cap)
    require(cap,paid)
    if 'loss' in data:
        L=form(matrix(data['loss']),S)
        require(A,L)
        require(L,paid)
    out=dict(cost_lo=fmt(lo),cost_hi=fmt(hi),space=fmt(space),target=fmt(A),
             energy_paid=fmt(paid),trial_ceiling=fmt(cap),
             minimum_paid=list(map(str,smallest(A,paid,34))),
             minimum_trial_ceiling=list(map(str,smallest(A,cap,34))),
             width_multiplier=str(ratio2/(2*m+1)**2))
    if 'eta' in data:
        out['passes']=psd(add(paid,A,-Q(data['eta'])))
    return out


def test():
    from models import diagonal, powers
    # Physical equality u=(1-s)^2/s is included. Also include strict slack and
    # a translation-invariant component that must cancel from every paid row.
    s=[Q(1,3),Q(1,2),Q(2,3),Q(4,5),Q(9,10),Q(1)]
    v=[Q(1),Q(3,4),Q(1,3),Q(1,2),Q(1,4),Q(0)]
    w=powers(s,3)
    Z=matrix([[1,2],[1,0],[-1,1],[2,-1],[3,1],[5,-7]])
    records=[]
    count=0
    for b in [1,3]:
        t=[x**b for x in s]
        for equality in (False,True):
            u=[(1-x)**2/x*(1 if equality else y*y) for x,y in zip(s,v)]
            assert max(u)<=4
            K=[form(diagonal([x**i*y for x,y in zip(t,u)]),Z) for i in range(11)]
            J=[form(diagonal([x**i for x in t]),Z) for i in range(12)]
            inv=form(diagonal([y/(1-x) if x!=1 else Q(0) for x,y in zip(t,u)]),Z)
            # W=(1-V) applied to the three columns of w.
            A=form(diagonal(u),w)
            E=mul(tr(Z),mul(diagonal(u),w))
            L=form(diagonal([(1-x)*y for x,y in zip(t,u)]),w)
            exact=project(inv,E)
            require(L,exact)
            for m in range(6):
                raw=dict(K=K,J=J,E=E,A=A,loss=L,m=m,b=b)
                z=row(raw)
                lo,hi=matrix(z['cost_lo']),matrix(z['cost_hi'])
                require(inv,lo)
                require(hi,inv)
                require(exact,matrix(z['energy_paid']))
                require(matrix(z['trial_ceiling']),exact)
                assert Q(z['minimum_trial_ceiling'][1])<=Q(1,2**34)
                if equality and b==1:
                    assert hi==inv
                if m==5:
                    assert lo==hi==inv
                S=matrix([[1,0],[0,1],[0,0]])
                selected=row(dict(raw,S=S))
                l=Q(selected['minimum_paid'][0])
                h=Q(selected['minimum_trial_ceiling'][1])
                assert 0<l<=h
                dup=matrix([[1,0,1],[0,1,0]])
                duplicated=dict(raw,S=S,K=[form(r,dup) for r in K],J=[form(r,dup) for r in J],
                                E=mul(tr(dup),E))
                for base,new,T in [(selected,row(duplicated),dup),
                                   (row(dict(raw,S=S,old=1)),row(dict(duplicated,old=1)),matrix([[1,0]]))]:
                    for name in base:
                        if name in ('cost_lo','cost_hi'):
                            assert form(matrix(base[name]),T)==matrix(new[name])
                        else:
                            assert base[name]==new[name]
                records.append([b,int(equality),m,int(l*10**8),-((-h*10**8)//1),int(lo==hi)])
                count+=1
    samples=0
    for m in range(16):
        r=residual(m)
        assert sum(r)==1
        for i in range(101):
            x=Q(i,100)
            assert (1-x)*val(r,x)**2<=Q(1,(2*m+1)**2)
            samples+=1
    return dict(matrix_cases=count,scalar_checks=samples,
                columns=['b','saturated one-step cone','m','paid 1e-8','trial ceiling 1e-8','exact cost'],
                values=records,wilson=False)


if __name__=='__main__':
    print(json.dumps(row(json.load(sys.stdin)) if sys.argv[1:]==['row'] else test(),
                     indent=2,sort_keys=True))
