"""Short simple cycles and pairs of 4-cycles, independent of the deletion algorithm."""
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement
from walks import V,E
from matching import grid_checks
from pairs import exact_pair,orbits
from visits import exact


def verify_staples(adj,loops4):
    faces=[S for S in loops4 if all(f in adj[e] for e,f in combinations(S,2))]
    assert len(faces)==192
    for e,(i,j,d) in enumerate(E):
        count=Counter()
        for p,r in combinations([S for S in faces if e in S],2):
            left,right=p-{e},r-{e}
            if {f%3 for f in p}!={f%3 for f in r}:
                left={f for f in left if f%3==d or i in E[f][:2]}
                right={f for f in right if f%3==d or j in E[f][:2]}
            assert len(left)==len(right)
            assert all(a!=b and b not in adj[a] for a in left for b in right)
            count[len(left)]+=1
        assert count=={2:4,3:2}


def short_graphs():
    adj,loops=grid_checks(True)
    verify_staples(adj,loops[4])
    reps=(0,1,3,7)
    edge_orbits={h:orbits(h) for h in reps}
    signatures=[1<<d if V[x][d]==3 else 0 for x,y,d in E]
    short=defaultdict(lambda:[0,0,0])
    repeat=Counter()
    def add(edges,value):
        h=0
        vertices=set()
        for e in edges:
            h^=signatures[e]
            vertices.update(E[e][:2])
        if h not in reps:
            return
        n=len(edges)
        d=n-len(vertices)
        terms=value,d*value,d*d*value
        def insert(k):
            vals=short[h,n,k]
            for j,a in enumerate(terms):
                vals[j]+=a
        insert(0)
        for e in edges:
            insert(1+e%3)
        key=edge_orbits[h][0]
        for e,f in combinations(sorted(edges),2):
            if e==f:
                repeat[h,n]+=2*value
            else:
                insert(key[e,f])
    for n in (4,6,8):
        for edges in loops[n]:
            add(edges,4)
    for a,b in combinations_with_replacement(loops[4],2):
        A=set().union(*(E[e][:2] for e in a))
        B=set().union(*(E[e][:2] for e in b))
        shared=len(A&B)
        if a==b:
            assert shared==4
            price=10
        elif a&b:
            assert len(a&b)==1 and shared==2
            price=20
        else:
            assert shared in (0,1)
            price=16 if not shared else 24
        add(tuple(a)+tuple(b),price)
    assert repeat=={(0,8):65280,(1,8):10240}
    for h in reps:
        exact1=exact(h)
        exact2=exact_pair(h)
        for n in (4,6,8):
            for k,row in enumerate(exact1):
                assert tuple(short[h,n,k])==row[n//2]
            for k,row in exact2.items():
                size=edge_orbits[h][1][k]
                assert tuple(short[h,n,k])==tuple(size*u for u in row[n//2])


if __name__=='__main__':
    short_graphs()
    print('all short closed graphs and pair moments passed')
