"""Exact periodic-lattice odd-flux construction and K4 cutoff resource counts.

Python standard library only. No Monte Carlo, floating eigenvalues or large
matrices. The L=2 torus retains all 3 L^3 independent positive-direction links.
"""
from collections import Counter
from itertools import product,combinations
from fractions import Fraction
import json,time


def require(test,message):
    if not test:raise ArithmeticError(message)


def shift(x,axis,L):
    y=list(x);y[axis]=(y[axis]+1)%L;return tuple(y)


def singlet_multiplicity(doubled_spins):
    total=Counter({0:1})
    for n in doubled_spins:
        new=Counter()
        for j,multiplicity in total.items():
            for q in range(abs(j-n),j+n+1,2):new[q]+=multiplicity
        total=new
    return total[0]


def periodic_line(L):
    vertices=list(product(range(L),repeat=3))
    edges=[(x,d) for x in vertices for d in range(3)]
    # One noncontractible loop in direction 0, at transverse coordinates (0,0).
    loop={(x,0) for x in vertices if x[1:]==(0,0)}
    spin={edge:int(edge in loop) for edge in edges} # doubled spin
    cuts=[{(x,d) for x in vertices if x[d]==L-1} for d in range(3)]
    phases=[(-1)**len(loop&cut) for cut in cuts]
    require(phases==[-1,1,1],'Nontrivial electric-center character')
    plaquette_checks=0
    for x in vertices:
        for i,j in combinations(range(3),2):
            # Reverse traversals use the same link; a central minus is its own inverse.
            face=((x,i),(shift(x,i,L),j),(shift(x,j,L),i),(x,j))
            require(len(set(face))==4,'Four independent plaquette links')
            for cut in cuts:
                require(sum(e in cut for e in face)%2==0,'Wilson plaquette is center invariant')
                plaquette_checks+=1
    active=0;patterns=Counter()
    for x in vertices:
        incident=[]
        for e in edges:
            start,d=e
            if start==x or shift(start,d,L)==x:incident.append(spin[e])
        require(len(incident)==6,'Cubic torus degree including independent L=2 bonds')
        require(singlet_multiplicity(incident)==1,'Unique local invariant tensor')
        pattern=tuple(sorted(incident,reverse=True));patterns[pattern]+=1
        if any(incident):
            active+=1
            require(pattern==(1,1,0,0,0,0),'Only two fundamental legs at an active vertex')
    require(len(loop)==L and active==L,'One straight winding cycle')
    return {'L':L,'vertices':len(vertices),'independent_positive_links':len(edges),
            'fundamental_loop_links':len(loop),'nonzero_spin_vertices':active,
            'active_vertex_fraction_exact':str(Fraction(active,len(vertices))),
            'center_characters_xyz':phases,'center_plaquette_invariance_checks':plaquette_checks,
            'local_invariant_multiplicity':1,'local_spin_patterns_doubled':[{ 'pattern':p,'count':n} for p,n in sorted(patterns.items())],
            'L2_loop_links_explicit':[[*x,d] for x,d in sorted(loop)] if L==2 else None}


def tetra_count(N):
    total=0
    # Edges (01,12,02,03,13,23) have doubled spins (a,b,c,x,y,z).
    for a in range(N+1):
        for b in range(N+1):
            ys=range(abs(a-b),min(a+b,N)+1,2)
            for c in range(N+1):
                for x in range(abs(a-c),min(a+c,N)+1,2):
                    for y in ys:
                        lower=max(abs(b-c),abs(x-y));upper=min(b+c,x+y,N)
                        # The two allowed z ranges automatically have the same parity.
                        require((b+c-x-y)%2==0,'Fusion parity intersection')
                        if lower<=upper:total+=(upper-lower)//2+1
    return total


def main():
    started=time.perf_counter()
    counts=[]
    for N,expected in ((2,47),(4,570),(6,3418),(8,13691),(10,42393),(12,109900)):
        d=tetra_count(N);require(d==expected,'K4 dimension regression')
        counts.append({'j_max':str(Fraction(N,2)),'doubled_spin_cutoff':N,'dimension_exact':d,
                       'one_dense_float64_matrix_bytes':8*d*d,
                       'csr_nonzero_upper_bound':32*d,
                       'csr_float64_values_int64_indices_bytes_upper_bound':520*d+8,
                       'large_matrix_constructed':False})
    print(json.dumps({'scope':'Exact kinematic center-sector counterexample and combinatorial dimensions; no claim of magnetic invariance or low energy',
                     'periodic_center_checks':[periodic_line(L) for L in (2,3,4,5)],
                     'full_tetrahedron_counts':counts,'elapsed_seconds':time.perf_counter()-started,
                     'all_checks_passed':True},indent=2))


if __name__=='__main__':main()
