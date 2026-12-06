"""Exact tetrahedral single-face multiplication from normalized 3j/CG tensors.

All spin labels are doubled integers. No asserted three-6j formula is input.
Outputs exact negative four-cycle witnesses in a specified trivalent basis.
"""
from functools import lru_cache
from itertools import product,combinations
import json,time
import sympy as s
from sympy.physics.wigner import wigner_3j,clebsch_gordan


def require(value,message):
    if not value: raise ArithmeticError(message)


def admissible(t):
    a,b,c=t
    return min(t)>=0 and (a+b+c)%2==0 and abs(a-b)<=c<=a+b


@lru_cache(None)
def invariant(t):
    if not admissible(t):return ()
    a,b,c=t
    result=[]
    for m in range(-a,a+1,2):
        for n in range(-b,b+1,2):
            p=-m-n
            if -c<=p<=c and (p+c)%2==0:
                coefficient=wigner_3j(s.Rational(a,2),s.Rational(b,2),s.Rational(c,2),s.Rational(m,2),s.Rational(n,2),s.Rational(p,2))
                if coefficient:result.append(((m,n,p),coefficient))
    require(s.simplify(sum(v*v for _,v in result))==1,'unit invariant')
    return tuple(result)


@lru_cache(None)
def cg(a,b,c,m,n):
    return clebsch_gordan(s.Rational(a,2),s.Rational(b,2),s.Rational(c,2),s.Rational(m,2),s.Rational(n,2),s.Rational(m+n,2))


@lru_cache(None)
def vertex_overlap(old,new):
    loop=(1,1,0)
    target=dict(invariant(new))
    total=0
    for ms,vs in invariant(old):
        for ns,ws in invariant(loop):
            ts=tuple(m+n for m,n in zip(ms,ns))
            if ts not in target:continue
            value=vs*ws*target[ts]
            for a,b,c,m,n in zip(old,loop,new,ms,ns):value*=cg(a,b,c,m,n)
            total+=value
    return s.simplify(total)


def valid_state(state,spokes):
    a,b,c=state;x,y,z=spokes
    return all(admissible(t) for t in ((a,c,x),(a,b,y),(b,c,z),spokes))


@lru_cache(None)
def face_entry(old,new,spokes):
    if not valid_state(old,spokes) or not valid_state(new,spokes):return s.S.Zero
    if any(abs(a-b)!=1 for a,b in zip(old,new)):return s.S.Zero
    a,b,c=old;A,B,C=new;x,y,z=spokes
    factor=s.sqrt(s.prod(s.Rational((j+1)*2,J+1) for j,J in zip(old,new)))/2
    return s.simplify(factor*vertex_overlap((a,c,x),(A,C,x))*vertex_overlap((a,b,y),(A,B,y))*vertex_overlap((b,c,z),(B,C,z)))


def audit(spokes,cutoff):
    labels=[v for v in product(range(cutoff+1),repeat=3) if valid_state(v,spokes)]
    idx={v:i for i,v in enumerate(labels)}
    entries={};adj={i:set() for i in range(len(labels))}
    for i,a in enumerate(labels):
        for steps in product((-1,1),repeat=3):
            b=tuple(x+y for x,y in zip(a,steps))
            if b not in idx:continue
            j=idx[b]
            if i>=j:continue
            v=face_entry(a,b,spokes)
            require(s.simplify(v-face_entry(b,a,spokes))==0,'Hermitian multiplication entry')
            if v:
                entries[i,j]=entries[j,i]=v;adj[i].add(j);adj[j].add(i)
    cycles=set();counts={-1:0,1:0};negative=None
    for i,k in combinations(range(len(labels)),2):
        for j,l in combinations(sorted(adj[i]&adj[k]),2):
            path=(i,j,k,l)
            variants=[]
            for seq in (path,path[::-1]):
                variants.extend(seq[t:]+seq[:t] for t in range(4))
            key=min(variants)
            if key in cycles:continue
            cycles.add(key)
            values=[entries[key[t],key[(t+1)%4]] for t in range(4)]
            prod=s.simplify(s.prod(values));sign=int(s.sign(prod));counts[sign]+=1
            if sign<0 and negative is None:
                negative={'states_doubled':[labels[t] for t in key],
                          'states_spins':[[str(s.Rational(q,2)) for q in labels[t]] for t in key],
                          'matrix_elements_exact':[str(v) for v in values],
                          'cycle_product_exact':str(prod)}
    return {'spokes_doubled':spokes,'triangle_doubled_cutoff':cutoff,'states':len(labels),'undirected_edges':len(entries)//2,
            'positive_four_cycles':counts[1],'negative_four_cycles':counts[-1], 'negative_witness':negative}


def main():
    started=time.perf_counter()
    # Vacuum-to-fundamental loop equals 1/2; the triangle character is 2h.
    require(face_entry((0,0,0),(1,1,1),(0,0,0))==s.Rational(1,2),'normalized fundamental character')
    result={'method':'exact direct normalized 3j tensor overlap and edge Clebsch-Gordan decomposition; no 6j product formula input',
            'basis':'K4 edges (01,12,02,03,13,23); each vertex invariant orders (01,02,03),(01,12,13),(12,02,23),(03,13,23); standard real 3j and epsilon dual orientation',
            'operator':'h_012=Tr(U01 U12 U02^-1)/2; spokes fixed',
            'cases':[audit((0,0,0),4),audit((1,1,2),4),audit((2,2,2),4)],
            'elapsed_seconds':time.perf_counter()-started}
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
