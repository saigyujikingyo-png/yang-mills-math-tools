"""Exact coweight supports and character tests from Cartan reflections."""
from collections import deque
from fractions import Fraction as F
from itertools import product


def cartan(kind, n):
    a = [[2*int(i==j) for j in range(n)] for i in range(n)]
    if kind=="E":
        pairs = [(1,3),(2,4)]+[(i,i+1) for i in range(3,n)]
    elif kind=="D":
        pairs = [(i,i+1) for i in range(1,n-1)]+[(n-2,n)]
    else:
        pairs = [(i,i+1) for i in range(1,n)]
    for i,j in pairs:
        a[i-1][j-1]=a[j-1][i-1]=-1
    if kind=="B":
        a[-2][-1]=-2
    if kind=="C":
        a[-1][-2]=-2
    if kind=="F":
        a[1][2]=-2
    if kind=="G":
        a[1][0]=-3
    return a


def matrix_inverse(a):
    n = len(a)
    b = [[F(x) for x in row]+[F(j==i) for j in range(n)]
         for i,row in enumerate(a)]
    det = F(1)
    for i in range(n):
        pivot = b[i][i]
        assert pivot>0
        det *= pivot
        b[i] = [x/pivot for x in b[i]]
        for k in range(n):
            if k!=i:
                b[k] = [x-b[k][i]*y for x,y in zip(b[k],b[i])]
    assert det.denominator==1
    return int(det), [row[n:] for row in b]


def reflect(a):
    n = len(a)
    roots = {tuple(int(i==j) for j in range(n)) for i in range(n)}
    queue = deque(roots)
    columns = [[(i,row[j]) for i,row in enumerate(a) if row[j]]
               for j in range(n)]
    while queue:
        x = queue.popleft()
        for j,axis in enumerate(columns):
            c = sum(x[i]*d for i,d in axis)
            y = x[:j]+(x[j]-c,)+x[j+1:]
            if y not in roots:
                roots.add(y)
                queue.append(y)
    assert all(max(x)<=0 or min(x)>=0 for x in roots)
    return roots


def add(x,y):
    return tuple((a+b)%1 for a,b in zip(x,y))


def span(gens, start):
    found = {start}
    queue = deque(found)
    while queue:
        x = queue.popleft()
        for y in gens:
            z = add(x,y)
            if z not in found:
                found.add(z)
                queue.append(z)
    return found


def group_check(kind,n):
    a = cartan(kind,n)
    det,inverse = matrix_inverse(a)
    roots = reflect(a)
    expected_total = {
        "A":n*(n+1), "B":2*n*n, "C":2*n*n, "D":2*n*(n-1),
        "E":{6:72,7:126,8:240}.get(n), "F":48, "G":12
    }[kind]
    assert len(roots)==expected_total
    costs = {i+1:sum(abs(x[i]) for x in roots)
             for i in range(n) if all(abs(x[i])<=1 for x in roots)}
    expected = {
        "A":{k:2*k*(n+1-k) for k in range(1,n+1)},
        "B":{1:4*n-2}, "C":{n:n*(n+1)},
        "D":{1:4*(n-1),n-1:n*(n-1),n:n*(n-1)},
        "E":{6:{1:32,6:32},7:{7:54},8:{}}.get(n),
        "F":{}, "G":{}
    }[kind]
    assert costs==expected,(kind,n,costs)
    zero = (F(0),)*n
    cols = {0:zero}
    for k in costs:
        cols[k]=tuple(row[k-1]%1 for row in inverse)
    assert len(set(cols.values()))==len(cols)==det
    labels = {v:k for k,v in cols.items()}
    # Build all characters from the fundamental weights.
    generators = [tuple(v[k] for v in cols.values()) for k in range(n)]
    chars = span(generators,(F(0),)*det)
    assert len(chars)==det
    index = {k:i for i,k in enumerate(cols)}
    # Here all groups are cyclic or the Klein four group.
    subgroups = {frozenset(cols.values())}
    for v in cols.values():
        subgroups.add(frozenset(span([v],zero)))
    for gamma in subgroups:
        if kind=="D" and 1 in cols:
            assert add(cols[n],cols[n])==cols[1 if n%2 else 0]
            assert add(cols[n],cols[n-1])==cols[0 if n%2 else 1]
        q = det//len(gamma)
        if kind=="A":
            assert {labels[g] for g in gamma}==set(range(0,n+1,q))
        coset_cost = {}
        for k,v in cols.items():
            lifted = [labels[add(v,g)] for g in gamma]
            cost = min(costs.get(x,0) for x in lifted)
            coset_cost[k]=cost
            if kind=="A":
                r = min(k%q,(-k)%q)
                assert cost==2*r*(n+1-r)
        allowed = [x for x in chars if all(x[index[labels[g]]]==0 for g in gamma)]
        assert len(allowed)==q
        for chi in allowed:
            if not any(chi):
                continue
            seen = [k for k in costs if chi[index[k]]!=0]
            mu = min(costs[k] for k in seen)
            assert min(coset_cost[k] for k in seen)==mu
            if kind=="D":
                assert mu==(4*(n-1) if 1 in seen else n*(n-1))
            else:
                assert mu==min(costs.values())
    return len(subgroups)


def check():
    types = ([("A",i) for i in range(1,16)]
             +list(product("BC",range(2,13)))
             +[("D",i) for i in range(4,15)]
             +[("E",6),("E",7),("E",8),("F",4),("G",2)])
    ngroups = sum(group_check(kind,n) for kind,n in types)
    print("exact Cartan systems",len(types),"centre quotients",ngroups)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    check()
