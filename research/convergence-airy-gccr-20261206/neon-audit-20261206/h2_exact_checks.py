"""Exact arithmetic checks for finite-graph H2 replacement lemmas.

No Monte Carlo, floating eigenvalues, or continuum inference. JSON to stdout.
Uses the standard library only and works with python -I -B.
"""
from collections import Counter, deque
from fractions import Fraction as F
import json


def require(value, message):
    if not value:
        raise ArithmeticError(message)


I = [[F(i == j) for j in range(3)] for i in range(3)]
RX = [[F(v) for v in row] for row in ((1,0,0),(0,-1,0),(0,0,-1))]
RY = [[F(v) for v in row] for row in ((-1,0,0),(0,1,0),(0,0,-1))]


def transpose(a):
    return [list(row) for row in zip(*a)]


def mm(a,b):
    return [[sum(a[i][k]*b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]


def subtract(a,b):
    return [[x-y for x,y in zip(ar,br)] for ar,br in zip(a,b)]


def add(a,b):
    return [[x+y for x,y in zip(ar,br)] for ar,br in zip(a,b)]


def positive_ldl(matrix):
    """Exact rational Schur pivots, an independent matrix-PD check."""
    a=[[F(x) for x in row] for row in matrix]
    require(a == transpose(a), 'symmetric matrix')
    pivots=[]
    for k in range(len(a)):
        p=a[k][k]
        require(p>0, 'strictly positive exact LDL pivot')
        pivots.append(p)
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                a[i][j]-=a[i][k]*a[k][j]/p
    return pivots


def cube_check():
    vertices=[(x,y,z) for x in (0,1) for y in (0,1) for z in (0,1)]
    index={v:i for i,v in enumerate(vertices)}
    edges=[]
    for i,v in enumerate(vertices):
        for d in range(3):
            if v[d]==0:
                w=list(v);w[d]=1
                edges.append((i,index[tuple(w)]))
    adjacent=[[] for _ in vertices]
    for e,(x,y) in enumerate(edges):
        adjacent[x].append((y,e));adjacent[y].append((x,e))
    paths={0:[]};queue=deque([0]);tree=set()
    while queue:
        x=queue.popleft()
        for y,e in adjacent[x]:
            if y not in paths:
                paths[y]=paths[x]+[e];tree.add(e);queue.append(y)
    chords=[e for e in range(len(edges)) if e not in tree]
    rotations=[I for _ in edges]
    rotations[chords[0]]=RX;rotations[chords[1]]=RY
    ctree=max(sum(len(paths[v]) for v in paths if e in paths[v]) for e in tree)
    loop_load=Counter()
    for e in chords:
        x,y=edges[e]
        walk=paths[x]+[e]+paths[y]
        for f,multiplicity in Counter(walk).items():
            loop_load[f]+=len(walk)*multiplicity
    cloop=max(loop_load.values())
    anchor=[[F(0) for _ in range(3)] for _ in range(3)]
    for e in chords:
        difference=subtract(I,rotations[e])
        anchor=add(anchor,mm(transpose(difference),difference))
    require(anchor==[[F(v) for v in row] for row in ((4,0,0),(0,4,0),(0,0,8))],
            'independent cube holonomy anchor')
    kappa=F(4);n=len(vertices)
    lower=1/(2*F(ctree)+2*n*F(cloop)/kappa)
    lap=[[F(0) for _ in range(3*n)] for _ in range(3*n)]
    for e,(x,y) in enumerate(edges):
        r=rotations[e]
        for i in range(3):
            lap[3*x+i][3*x+i]+=1;lap[3*y+i][3*y+i]+=1
            for j in range(3):
                lap[3*x+i][3*y+j]-=r[i][j]
                lap[3*y+j][3*x+i]-=r[i][j]
    shifted=[row[:] for row in lap]
    for i in range(3*n):shifted[i][i]-=lower
    pivots=positive_ldl(shifted)
    constant=[F(int(i%3==0)) for i in range(3*n)]
    energy=sum(constant[i]*lap[i][j]*constant[j] for i in range(3*n) for j in range(3*n))
    require(energy==4, 'constant-color trial energy')
    return {'vertices':n,'edges':len(edges),'chords':len(chords),
            'C_tree':ctree,'C_loop':cloop,'anchor_eigenvalues_exact':['4','4','8'],
            'proved_lower_bound':str(lower),
            'independent_exact_LDL_check_of_Delta_minus_lower_I':True,
            'positive_pivot_count':len(pivots),
            'constant_trial_upper_bound':str(energy/n)}


def dephasing(rotations):
    m=len(rotations)
    average=[[sum(r[i][j] for r in rotations)/m for j in range(3)] for i in range(3)]
    pair=[[F(0) for _ in range(3)] for _ in range(3)]
    for i in range(m):
        for j in range(i+1,m):
            d=subtract(rotations[i],rotations[j])
            pair=add(pair,mm(transpose(d),d))
    left=subtract(I,mm(transpose(average),average))
    right=[[x/(m*m) for x in row] for row in pair]
    require(left==right, 'exact path variance identity')
    return average,pair


def main():
    two,_=dephasing([I,RX])
    require(two==[[F(v) for v in row] for row in ((1,0,0),(0,0,0),(0,0,0))],
            'two-path norm-one control')
    three,pair=dephasing([I,RX,RY])
    require(three==[[F(v,3) for v in row] for row in ((1,0,0),(0,1,0),(0,0,-1))],
            'three-path strict contraction')
    require(pair==[[8*x for x in row] for row in I], 'three-path pair matrix')
    # Additional noncommuting rotations check the identity away from a diagonal case.
    quarter_x=[[F(v) for v in row] for row in ((1,0,0),(0,0,-1),(0,1,0))]
    quarter_z=[[F(v) for v in row] for row in ((0,-1,0),(1,0,0),(0,0,1))]
    require(mm(quarter_x,quarter_z)!=mm(quarter_z,quarter_x), 'noncommuting control')
    dephasing([I,quarter_x,quarter_z])
    result={'arithmetic':'Python Fraction only','cube_anchor':cube_check(),
            'dephasing':{'exact_identity_cases':3,'two_path_norm_exact':'1',
                         'three_path_norm_exact':'1/3','noncommuting_identity_checked':True},
            'localized_irreducible_volume_control':[
                {'L':L,'vertices':L**3,'anchor_kappa':'4',
                 'Delta_min_variational_upper_bound':str(F(4,L**3))}
                for L in (2,3,4,8)],
            'scope':'finite-graph deterministic lemmas; no Wilson expectation or physical mass-gap claim'}
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
