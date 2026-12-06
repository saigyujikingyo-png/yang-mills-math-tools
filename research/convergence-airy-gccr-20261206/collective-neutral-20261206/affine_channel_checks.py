"""Exact finite controls for affine character transfer and reflected traces.

Standard library only. These are positive finite binary kernels, not a
Wilson coarse action, an RG simulation, or a physical gap certificate.
"""
from fractions import Fraction as F
from itertools import product
from math import prod
import json
import random


def bitdot(a,b):
    return (a & b).bit_count() & 1


def rank(rows):
    pivots={}
    for x in rows:
        while x:
            j=x.bit_length()-1
            if j not in pivots:
                pivots[j]=x
                break
            x ^= pivots[j]
    return len(pivots)


def zero(n,m=None):
    return [[F(0) for _ in range(n if m is None else m)] for _ in range(n)]


def eye(n):
    a=zero(n)
    for i in range(n):a[i][i]=F(1)
    return a


def transpose(a):
    return [list(x) for x in zip(*a)]


def mm(a,b):
    bt=transpose(b)
    return [[sum((x*y for x,y in zip(row,col)),F(0)) for col in bt] for row in a]


def mix(mats,weights):
    n=len(mats[0]);m=len(mats[0][0])
    return [[sum((w*a[i][j] for a,w in zip(mats,weights)),F(0))
             for j in range(m)] for i in range(n)]


def trace(a):
    return sum((a[i][i] for i in range(len(a))),F(0))


def power(a,n):
    ans=eye(len(a))
    for _ in range(n):ans=mm(ans,a)
    return ans


def walsh_operator(a):
    n=len(a)
    W=[[F(-1 if bitdot(x,g) else 1) for g in range(n)] for x in range(n)]
    ans=mm(mm(W,a),W)
    return [[x/n for x in row] for row in ans]


def affine_relation(d,A,B,c):
    r=len(A);n=1<<d
    assert len(B)==r and rank(A)==rank(B)==r
    P=zero(n)
    for x,y in product(range(n),repeat=2):
        if all(bitdot(a,x)^bitdot(b,y)==((c>>j)&1) for j,(a,b) in enumerate(zip(A,B))):
            P[x][y]=F(1<<r,n)
    assert all(sum(row)==1 for row in P)
    assert all(sum(col)==1 for col in transpose(P))
    mapping={}
    expected=zero(n)
    for eta in range(1<<r):
        left=right=0
        for j,(a,b) in enumerate(zip(A,B)):
            if eta>>j&1:left^=a;right^=b
        sign=-1 if bitdot(eta,c) else 1
        assert right not in mapping
        mapping[right]=(left,sign)
        expected[left][right]=F(sign)
    assert walsh_operator(P)==expected
    return P,mapping,expected


def random_basis(d,r,rng):
    out=[]
    while len(out)<r:
        x=rng.randrange(1,1<<d)
        if rank(out+[x])>len(out):out.append(x)
    return out


def random_affine_controls():
    rng=random.Random(20261207)
    relations=gram_entries=mixes=0
    for d in (1,2,3):
        n=1<<d
        for _ in range(12):
            pieces=[];maps=[];fouriers=[]
            for j in range(4):
                r=rng.randrange(d+1)
                A=random_basis(d,r,rng);B=random_basis(d,r,rng)
                P,M,C=affine_relation(d,A,B,rng.randrange(1<<r))
                pieces.append(P);maps.append(M);fouriers.append(C)
                relations+=1
            # A full-space relation makes the positive mixture strictly positive.
            P,M,C=affine_relation(d,[],[],0)
            pieces.append(P);maps.append(M);fouriers.append(C)
            z=[rng.randrange(1,9) for _ in pieces]
            weights=[F(x,sum(z)) for x in z]
            T=mix(pieces,weights)
            C=mix(fouriers,weights)
            assert min(x for row in T for x in row)>0
            assert walsh_operator(T)==C
            gram=mm(transpose(C),C)
            for g,h in product(range(n),repeat=2):
                collision=F(0)
                for a,b in product(range(len(maps)),repeat=2):
                    if g in maps[a] and h in maps[b] and maps[a][g][0]==maps[b][h][0]:
                        collision+=weights[a]*weights[b]*maps[a][g][1]*maps[b][h][1]
                assert gram[g][h]==collision
                gram_entries+=1
            mixes+=1
    return {'balanced_affine_relations':relations,'strictly_positive_mixtures':mixes,
            'exact_signed_collision_gram_entries':gram_entries}


def translation_kernel(pi):
    n=len(pi)
    assert sum(pi)==1 and all(x>=0 for x in pi)
    return [[pi[x^y] for y in range(n)] for x in range(n)]


def sector_traces(T,v=1):
    C=walsh_operator(T)
    even=sum((C[g][g] for g in range(len(C)) if not bitdot(g,v)),F(0))
    odd=sum((C[g][g] for g in range(len(C)) if bitdot(g,v)),F(0))
    z0=trace(T)
    z1=sum((T[x][x^v] for x in range(len(T))),F(0))
    assert z0==even+odd and z1==even-odd
    return even,odd,z0,z1


def phase_translation(d,delta,epsilon):
    n=1<<d
    pi=[epsilon/n]*n
    pi[0]+=(1-epsilon)*(1+delta)/2
    pi[1]+=(1-epsilon)*(1-delta)/2
    T=translation_kernel(pi)
    C=walsh_operator(T)
    rho=(1-epsilon)*abs(delta)
    for g,h in product(range(n),repeat=2):
        expected=F(0)
        if g==h:
            expected=F(1) if not g else ((1-epsilon)*delta if g&1 else 1-epsilon)
        assert C[g][h]==expected
    return T,rho


def phase_cancellation_and_actual_skeleton():
    d=3;n=1<<d;odd_dim=n//2
    T,rho=phase_translation(d,F(1,10),F(1,100))
    H=power(T,6)
    plus,minus,z0,z1=sector_traces(H)
    assert minus==odd_dim*rho**6
    assert plus==1+(odd_dim-1)*F(99,100)**6
    # Every component can be represented by a full-rank translation relation.
    assert z0>0 and z1>0 and minus/plus<=odd_dim*rho**6
    rows=[]
    for prior,kappa,delta,eps in [(F(1,3),F(1),F(1,10),F(1,10)),
                                  (F(2,3),F(3),F(1,3),F(1,4))]:
        Tq,rhoq=phase_translation(d,delta,eps)
        Sq=power(Tq,2)
        Hq=mm(transpose(Sq),Sq)
        pe,po,_,_=sector_traces(Hq)
        mass=prior*kappa**4
        rows.append({'prior':prior,'kappa':kappa,'rho':rhoq,'plus':pe,'minus':po,'mass':mass})
    den=sum(r['mass']*r['plus'] for r in rows)
    num=sum(r['mass']*r['minus'] for r in rows)
    Q=[r['mass']*r['plus']/den for r in rows]
    b=num/den
    actual_expectation=sum(w*r['minus']/r['plus'] for w,r in zip(Q,rows))
    bound=sum(w*odd_dim*r['rho']**4 for w,r in zip(Q,rows))
    wrong_prior=sum(r['prior']*r['minus']/r['plus'] for r in rows)
    assert b==actual_expectation<=bound
    assert b!=wrong_prior
    return {'dimension_bits':d,'each_translation_relation_rank':d,
            'unsigned_relation_count_budget':n-1,'odd_operator_norm':str(rho),
            'reflected_six_step_bias':str(minus/plus),'reflected_six_step_trace_bound':str(odd_dim*rho**6),
            'actual_skeleton_probabilities':[str(x) for x in Q],
            'actual_common_skeleton_bias':str(b),'actual_common_skeleton_bound':str(bound),
            'incorrect_prior_average':str(wrong_prior)}


def shared_phase_counterexample():
    eps=F(1,100)
    T0=translation_kernel([1-eps/2,eps/2])
    T1=translation_kernel([eps/2,1-eps/2])
    averaged=mix([T0,T1],[F(1,2),F(1,2)])
    assert walsh_operator(averaged)==[[F(1),F(0)],[F(0),F(0)]]
    correctly_glued=mix([mm(T0,T0),mm(T1,T1)],[F(1,2),F(1,2)])
    incorrectly_glued=mm(averaged,averaged)
    pe,po,_,_=sector_traces(correctly_glued)
    qe,qo,_,_=sector_traces(incorrectly_glued)
    assert pe==qe==1 and po==(1-eps)**2 and qo==0
    return {'each_skeleton_averaged_odd_operator':0,'true_reflected_cycle_bias':str(po/pe),
            'false_bias_if_skeleton_averages_multiplied':str(qo/qe),
            'all_unaveraged_kernels_strictly_positive':True}


def closed_denominator_counterexample():
    eps=F(1,100)
    pi=[eps,eps**2,(1-eps-eps**2)/2,(1-eps-eps**2)/2]
    T=translation_kernel(pi)
    C=walsh_operator(T)
    rho=eps-eps**2
    assert C[1][1]==C[3][3]==rho
    assert all(C[g][h]==0 for g in (1,3) for h in range(4) if h!=g)
    pe,po,z0,z1=sector_traces(T)
    assert pe==2*eps*(1+eps) and po==2*eps*(1-eps)
    assert po/pe==(1-eps)/(1+eps)
    H=mm(transpose(T),T)
    he,ho,_,_=sector_traces(H)
    assert he>=1 and ho==2*rho**2
    return {'epsilon':str(eps),'odd_operator_norm':str(rho),'unreflected_even_trace':str(pe),
            'unreflected_twist_bias':str(po/pe),'reflected_even_trace':str(he),
            'reflected_twist_bias':str(ho/he),'reflected_HS_bound':str(2*rho**2),
            'strictly_positive_bistochastic_center_equivariant':True}


def rare_mode_counterexample():
    d=4;n=1<<d;D=n//2;eps=F(1,20)
    kernels=[]
    for a in range(D):
        P=zero(n)
        for x in range(n):
            y=x ^ bitdot(a,x>>1)
            P[x][y]=F(1)
        kernels.append(P)
    S=mix(kernels,[F(1,D)]*D)
    J=[[F(1,n) for _ in range(n)] for _ in range(n)]
    T=mix([S,J],[1-eps,eps])
    C=walsh_operator(T)
    odds=[g for g in range(n) if g&1]
    assert all(C[a][b]==(1-eps)/D for a in odds for b in odds)
    assert all(C[a][b]==0 for a in range(n) if not a&1 for b in odds)
    gram=mm(transpose(C),C)
    diagonal=[gram[g][g] for g in odds]
    assert set(diagonal)=={(1-eps)**2/D}
    row_sums=[sum(abs(gram[g][h]) for h in odds) for g in odds]
    assert set(row_sums)=={(1-eps)**2}
    # All-ones odd Fourier vector is an exact slow eigenvector.
    assert all(sum(C[g][h] for h in odds)==1-eps for g in odds)
    return {'dimension_bits':d,'number_of_odd_characters':D,
            'each_odd_column_norm_squared':str(diagonal[0]),
            'true_odd_operator_norm_squared':str(row_sums[0]),
            'slow_mode':'(-1)^x0 times the indicator of x_rest=0, normalized',
            'strictly_positive_kernel':min(x for row in T for x in row)>0}


def local_projection_counterexample():
    t=F(3,4)
    K1={(x,m):1+t*(-1)**x for x,m in product(range(2),repeat=2)}
    K2={(x,m):1+t*(-1)**(x^m) for x,m in product(range(2),repeat=2)}
    marginals=[[sum(K[x,m] for x in range(2))/2 for m in range(2)] for K in (K1,K2)]
    assert marginals==[[1,1],[1,1]]
    Z=[sum(K1[x,m]*K2[x,m] for x in range(2))/2 for m in range(2)]
    b=(Z[0]-Z[1])/(Z[0]+Z[1])
    assert b==t*t
    return {'t':str(t),'both_local_target_biases':0,'glued_bias':str(b),
            'all_kernel_values_strictly_positive':True}


def common_projection_compression():
    # W={0,1} in F2^2, target flip 1 preserves W, flip 2 does not.
    N=4;W=[0,1];eta=F(len(W),N)
    K1=[[F((x+1)*(y+2)) if x in W and y in W else F(0) for y in range(N)] for x in range(N)]
    K2=[[F(3+x+2*y) if x in W and y in W else F(0) for y in range(N)] for x in range(N)]
    for x,y in product(W,repeat=2):
        full=sum(K1[x][z]*K2[z][y] for z in range(N))/N
        reduced=sum(K1[x][z]*K2[z][y] for z in W)/len(W)
        assert full==eta*reduced
    K=[[F(1) if x in W and y in W else F(0) for y in range(N)] for x in range(N)]
    P=[[x/N for x in row] for row in K]
    Z0=trace(P)
    Zpres=sum(P[x][x^1] for x in range(N))
    Zoutside=sum(P[x][x^2] for x in range(N))
    assert Z0==Zpres==eta and Zoutside==0
    return {'restriction_fraction':str(eta),'exact_gluing_scalar_retained':True,
            'preserved_target_twist_bias':str((Z0-Zpres)/(Z0+Zpres)),
            'twist_leaving_restricted_support_bias':str((Z0-Zoutside)/(Z0+Zoutside))}


def main():
    if not __debug__:raise RuntimeError('Run without -O')
    result={'scope':'Exact finite affine-kernel algebra and counterexamples; no Wilson RG or mass-gap claim',
            'random_balanced_affine_controls':random_affine_controls(),
            'phase_cancellation_and_actual_skeleton':phase_cancellation_and_actual_skeleton(),
            'shared_skeleton_phase_counterexample':shared_phase_counterexample(),
            'closed_trace_denominator_counterexample':closed_denominator_counterexample(),
            'rare_collective_odd_mode_counterexample':rare_mode_counterexample(),
            'local_target_projection_counterexample':local_projection_counterexample(),
            'common_projection_compression':common_projection_compression()}
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
