"""Enumerate exactly the supports that can survive a mixed two-link difference."""
from functools import lru_cache
from itertools import combinations
import json
def geometry(L):
    side=(40,L,L,L)
    zero=(20,0,0,0)
    def mv(z,i,k=1):
        p=list(z);p[i]=(p[i]+k)%side[i]
        return tuple(p)
    def key(z,i,j):
        return z,min(i,j),max(i,j)
    @lru_cache(None)
    def edges(p):
        z,i,j=p
        return frozenset([(z,i),(z,j),(mv(z,j),i),(mv(z,i),j)])
    @lru_cache(None)
    def faces(e):
        z,i=e
        return frozenset(key(x,i,j) for j in range(4) if j!=i for x in (z,mv(z,j,-1)))
    @lru_cache(None)
    def near(e):
        return frozenset.union(*(edges(p) for p in faces(e)))-{e}
    @lru_cache(None)
    def ext(p):
        return frozenset.union(*(near(e) for e in edges(p)))-edges(p)
    def objects(pair):
        a,b=pair
        raw=faces(a)&faces(b)
        stars=near(a)&near(b)
        possible=set().union(*(faces(e) for e in near(a)))
        four={p for p in possible if a in ext(p) and b in ext(p)}
        return raw,stars,four
    def electric(z,i):return key(z,0,i)
    def test(p):
        marked=set();done4=set();done1=set();pairs=[]
        def record(pair):
            raw,stars,four=objects(pair)
            for q in raw:marked.update(edges(q))
            for e in stars:marked.update(near(e))
            for q in four:marked.update(ext(q))
            pairs.append((len(raw),len(stars),len(four)))
            return raw,stars,four
        def fourth(q):
            if q in done4:return
            done4.add(q)
            z,i,j=q
            if i==0:
                pair=((mv(z,0,-1),j),(mv(z,0,2),j))
            else:pair=((mv(z,0,-1),i),(mv(mv(z,j),0),i))
            raw,stars,four=record(pair)
            assert not raw and not stars and q in four
            if i==0:assert four=={q}
            for w in four-{q}:
                assert w[1]==0
                fourth(w)
            # Two out-of-plane +/- staples can each be turned to -I on both opposite edges.
            axis=next(k for k in (1,2,3) if k not in (i,j))
            parallel=j if i==0 else i
            for e in edges(q):
                if e[1]!=parallel:continue
                signs={(mv(e[0],axis,k),parallel) for k in [-1,1]}
                assert len(signs)==2 and signs<=near(e)-edges(q)
                assert len(near(e)&set(pair))==1
                for f in edges(q)-{e}:assert not (signs&near(f))
        def single(q):
            z,i,j=q
            e=(z,j if i==0 else i)
            if e in done1:return
            done1.add(e)
            a,h,k=record(((mv(z,0,-1),e[1]),(mv(z,0),e[1])))
            assert not a and h=={e} and len(faces(e))==6 and len(near(e))==18
            for w in k:fourth(w)
        z,i,j=p
        pair=((z,j),(mv(z,0),j)) if i==0 else ((z,i),(mv(z,j),i))
        a,h,k=record(pair)
        assert a=={p}
        for w in k:fourth(w)
        for e in h:
            for w in faces(e):single(w)
        single(p);fourth(p)
        span=[min(v[0][0]-20 for v in marked),max(v[0][0]-20 for v in marked)]
        radius=max(min(k,L-k) for x,j in marked for k in x[1:])
        assert span[0]>=-3 and span[1]<=4 and radius<=5
        return [len(pairs),len(marked),*span,radius]
    data=[test(key(zero,i,j)) for i,j in combinations(range(4),2)]
    return dict(L=L,electric=data[:3],magnetic=data[3:])
def cone(j,m):
    # Uniform lower endpoint for each type of updated link in outward coordinates.
    # r denotes a spatial slice and the temporal link from r to r+1.
    assert 0<=m<=j-1
    a,b=j-1,j+3
    for i in range(m,0,-1):
        # Reverse a stage. Temporal updates can read spatial layers r,r+1 only.
        # For either parity a spatial sweep needs at most r-1 through r+1.
        if i%2:b+=1
        assert a>=1
        a-=1;b+=1
    assert a>=0 and 2*b+5<288
    return [j,m,a,b]
if __name__=='__main__':
    print(json.dumps(dict(stencils=[geometry(n) for n in [4,5,6,7,8,12,32]],
        support=[cone(j,m) for j in (1,5,9) for m in (0,4,8) if m<j]),indent=2))
