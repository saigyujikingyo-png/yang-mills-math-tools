"""Audit the support test with actual finite transforms.

Do not use the predicted span to build the test matrices. First find
orbits of elementary shears. Sum the Fourier rows over those orbits,
then eliminate modulo 97, which contains primitive roots of orders
2, 3 and 4. Modular rank is only used for a lower bound. The proposed
independent null vectors must actually attain the remaining dimension.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from support import Table

def orbits(T):
    seen={}
    n=0
    for xyz in product(T.E,repeat=3):
        if xyz in seen:continue
        seen[xyz]=n
        todo=[xyz]
        while todo:
            x=todo.pop()
            for i in range(3):
                for j in range(3):
                    if i==j:continue
                    u=list(x)
                    u[i]=T.add(x[i],x[j])
                    u=tuple(u)
                    if u not in seen:
                        seen[u]=n
                        todo.append(u)
                    else: assert seen[u]==n
        n+=1
    return seen,n

def reduce97(rows):
    # Rows are sparse over shear orbits. Exactly the same pivot operation
    # is used to compress repeated blocks and to compute the final rank.
    b={}
    for row in rows:
        v=dict(row)
        while v:
            k=min(v)
            if k not in b:
                a=pow(v[k],-1,97)
                b[k]={i:(a*u)%97 for i,u in v.items()}
                break
            a=v[k]
            for i,x in b[k].items():
                z=(v.get(i,0)-a*x)%97
                if z:v[i]=z
                else:v.pop(i,None)
    return list(b.values())

def matrices(T):
    seen,n=orbits(T)
    q=T.e
    root=pow(5,96//q,97)
    assert pow(root,q,97)==1 and all(pow(root,j,97)!=1 for j in range(1,q))
    values=[pow(root,j,97) for j in range(q)]
    inc=[sum((1<<i) for i,h in enumerate(T.lags) if y in h) for y in T.E]
    sets=defaultdict(list)
    generator={}
    for a,b,c in product(T.E,repeat=3):
        generator[seen[a,b,c]]=T.span((a,b,c))
        # Space rotations by a three-cycle make the other two axes redundant.
        row=Counter()
        for u,v in product(T.E,repeat=2):
            row[seen[a,u,v]]+=values[(T.pair(b,v)-T.pair(c,u))%q]
        sets[inc[a]&inc[b]&inc[c]].append({i:x%97 for i,x in row.items() if x%97})
    assert len(set(generator.values()))==len(generator)==n
    assert n==len(T.groups)-(T.mods==(2,2))
    proof={h:{i:1 for i,H in generator.items() if H<=h} for h in T.co}
    assert len(reduce97(proof.values()))==len(proof)
    blocked={}
    for key,block in sets.items():
        S=reduce97(block)
        forbidden=set()
        for h,v in proof.items():
            if any(sum(row.get(i,0) for i in v)%97 for row in S):
                forbidden.add(h)
        blocked[key]=forbidden
    return n,{mask:reduce97(rows) for mask,rows in sets.items()},blocked

def test():
    for mods in [(2,),(3,),(4,),(2,2)]:
        T=Table(mods)
        n,rows,blocked=matrices(T)
        num=0
        obstructions=0
        for a in range(1<<len(T.lags)):
            A=[i for i in range(len(T.lags)) if (a>>i)&1]
            hs={h for h in T.co if T.cover(h,A)}
            actual=set(T.co)
            for mask in rows:
                if not mask&a:actual-=blocked[mask]
            assert actual==hs
            obstructions+=len(hs)>len(A)
            if len(T.lags)>8 and a.bit_count() not in (0,1,14,15) and a%719:continue
            # The selected sets also test the dimension directly.
            rank=len(reduce97(r for mask in rows if not mask&a for r in rows[mask]))
            assert n-rank==len(hs),(a,rank,n,len(hs))
            num+=1
        print("transform",mods,"orbits",n,"support families",1<<len(T.lags),
              "obstructed",obstructions,"matrix ranks",num)
    for p in (7,11,13,17,19):
        price=Fraction((p*p+p+1)*(p**3+1-p),p*p)
        flat=Fraction((2*p)**6-8*(1+p*(p**3-1)),4*p*p*(4*p*p-2*(1+p*(p-1))))
        assert price>7*p*p and price>flat
        if p==7:assert price==Fraction(19209,49)
        print("factorization",2*p,"sharp",price,"constant",flat)

if __name__=='__main__':
    assert __debug__
    test()
