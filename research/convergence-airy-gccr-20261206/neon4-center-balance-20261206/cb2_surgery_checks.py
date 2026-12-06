"""Exact CB-2 surgery counterchecks in SU(2), with no spectral truncation.

Quaternion convention: U=a I+i u.sigma, so multiplication uses -u cross v.
All lattice entries below lie in the exact quaternion group Q8.
"""
from itertools import product
from pathlib import Path
import json
import sympy as sp

I=(1,0,0,0)
R=(0,1,0,0)
T=(0,0,1,0)

def neg(q): return tuple(-x for x in q)
def mul(q,p):
    a,x,y,z=q;b,X,Y,Z=p
    return (a*b-x*X-y*Y-z*Z,
            a*X+b*x-y*Z+z*Y,
            a*Y+b*y-z*X+x*Z,
            a*Z+b*z-x*Y+y*X)
def inv(q):return (q[0],-q[1],-q[2],-q[3])
def word(*qs):
    out=I
    for q in qs:out=mul(out,q)
    return out
def transport(q,v):return word(q,v,inv(q))
def sign_compare(q,r):
    if q==r:return 1
    if q==neg(r):return -1
    raise AssertionError((q,r))
def shift(x,d,N):
    y=list(x);y[d]=(y[d]+1)%N[d];return tuple(y)
def plaquette(U,x,i,j,N):
    return word(U[x,i],U[shift(x,i,N),j],
                inv(U[shift(x,j,N),i]),inv(U[x,j]))
def surgery(U,positions):
    V=dict(U)
    for x in positions:
        if x[2]==0:V[x,2]=mul(R,U[x,2])
        if x[3]==0:V[x,3]=mul(T,U[x,3])
    return V
def holonomy(U,d,N):
    x=(0,0,0,0);p=I
    for _ in range(N[d]):p=mul(p,U[x,d]);x=shift(x,d,N)
    return p
def twisted_action_over_beta(U,N,m):
    value=0
    for x in product(*(range(n) for n in N)):
        for i in range(4):
            for j in range(i+1,4):
                twist=m and i==2 and j==3 and x[2]==0 and x[3]==0
                value+=1-(-1 if twist else 1)*plaquette(U,x,i,j,N)[0]
    return value

def lattice_case(N):
    points=list(product(*(range(n) for n in N)))
    U={(x,d):I for x in points for d in range(4)}
    # One complete 2-cut, with U2=R. This is a flat SU(2) connection.
    for x in points:
        if x[2]==0:U[x,2]=R
    V=surgery(U,points);V2=surgery(V,points)
    V3=surgery(V2,points);V4=surgery(V3,points)
    counts=[0,0];corner_checks=0
    for x in points:
        # R director on H2: tangent edges in directions 0,1,3.
        if x[2]==0:
            for d in (0,1,3):
                s=sign_compare(transport(U[x,d],R),R);counts[s==-1]+=1
        # T director on H3: tangent edges in directions 0,1,2.
        if x[3]==0:
            for d in (0,1,2):
                s=sign_compare(transport(U[x,d],T),T);counts[s==-1]+=1
        for i in range(4):
            for j in range(i+1,4):
                assert plaquette(U,x,i,j,N)==I
                assert plaquette(V,x,i,j,N)==I
                assert plaquette(V2,x,i,j,N)==I
        if x[2]==0 and x[3]==0:
            assert plaquette(V,x,2,3,N)==plaquette(U,x,2,3,N)==I
            corner_checks+=1
    assert V4==U and V2!=U
    assert all(V2[k] in (U[k],neg(U[k])) for k in U)
    changed=[k for k in U if k[0][k[1]]==0 and k[1] in (2,3)]
    assert all(V2[k]==neg(U[k]) for k in changed)
    assert all(V2[k]==U[k] for k in U if k not in changed)
    comm=[]
    for W in (U,V):
        P2=holonomy(W,2,N);P3=holonomy(W,3,N)
        C=word(P2,P3,inv(P2),inv(P3));assert C==I
        comm.append({'P2':P2,'P3':P3,'commutator':C})
    cost=twisted_action_over_beta(V,N,1)-twisted_action_over_beta(U,N,0)
    assert cost==2*N[0]*N[1]
    return {'periods':N,'links':len(U),'plaquettes_per_configuration':6*len(points),
            'all_original_and_transformed_plaquettes_identity':True,
            'director_transport_positive':counts[0],
            'director_transport_negative':counts[1],
            'corner_faces_without_claimed_trace_flip':corner_checks,
            'twisted_target_cost_over_beta':cost,
            'directors_adj_parallel_energy':0,
            'Psi_squared_is_SU2_identity':False,
            'Psi_squared_descends_to_SO3_identity':True,
            'Psi_fourth_is_SU2_identity':True,
            'flat_holonomy_commutators':comm}

def matrix_sign_identity():
    ii=sp.I
    sig=[sp.Matrix([[0,1],[1,0]]),sp.Matrix([[0,-ii],[ii,0]]),
         sp.Matrix([[1,0],[0,-1]])]
    eye=sp.eye(2);rr=ii*sig[0];tt=ii*sig[1]
    group=[eye,-eye]+[s*M for M in [ii*x for x in sig] for s in (1,-1)]
    checks=0;sign_counts={'+,+':0,'+,-':0,'-,+':0,'-,-':0}
    def sg(A,B):
        if A==B:return 1
        if A==-B:return -1
        raise AssertionError()
    for a,d,b,c in product(group,repeat=4):
        # Constant local fields R2=rr,R3=tt; all Q8 transports preserve their lines.
        e3=sg(a*tt*a.H,tt);e2=sg(d*rr*d.H,rr)
        P=a*b*c.H*d.H
        Pp=(rr*a)*(tt*b)*(rr*c).H*(tt*d).H
        expected=-e2*e3*(rr*tt)*P*(rr*tt).H
        assert Pp==expected
        assert sp.trace(Pp)==-e2*e3*sp.trace(P)
        sign_counts[('+' if e2==1 else '-')+','+('+' if e3==1 else '-')]+=1
        checks+=1
    # The minimal counterexample has opposite director signs.
    a=rr;b=eye;c=rr;d=eye
    P=a*b*c.H*d.H
    Pp=(rr*a)*(tt*b)*(rr*c).H*(tt*d).H
    assert P==Pp==eye
    return {'exact_matrix_identities':checks,'paired_sign_counts':sign_counts,
            'counterexample_original_half_trace':1,
            'counterexample_transformed_half_trace':1,
            'counterexample_epsilon2':1,'counterexample_epsilon3':-1}

def main():
    if not __debug__:raise RuntimeError('run without -O')
    out={'arithmetic':'integer Q8 quaternions and exact SymPy Pauli matrices',
         'matrix_sign_identity':matrix_sign_identity(),
         'lattice_counterexamples':[lattice_case((N,N,N,N)) for N in (2,4)],
         'scope':'CB-2 independent-sign director hypothesis does not imply target magnetic-label flip. No Monte Carlo, spectral cutoff or continuum extrapolation.'}
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
