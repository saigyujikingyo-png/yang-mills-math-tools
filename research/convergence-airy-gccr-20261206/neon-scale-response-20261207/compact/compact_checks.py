#!/usr/bin/env python3
"""Independent finite algebra checks for SC1--SC3, with scoped numerical guards.

No Monte Carlo; no claim to check a continuum mass-gap proof.  Exact statements
use rational arithmetic.  Heat-function checks are labelled numerical diagnostics.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib
import json
import mpmath as mp

mp.mp.dps = 70
ROOT = Path(__file__).resolve().parent
records = []


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(x, y):
    return (x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2], x[0]*y[1]-x[1]*y[0])


def qmul(a, b):
    v = cross(a[1:], b[1:])
    return (a[0]*b[0]-dot(a[1:], b[1:]),) + tuple(a[0]*b[j+1]+b[0]*a[j+1]+v[j] for j in range(3))


def qinv(a):
    assert dot(a, a) == 1
    return (a[0], -a[1], -a[2], -a[3])


def qcomm(a, b):
    return qmul(qmul(qmul(a, b), qinv(a)), qinv(b))


def stereographic(t):
    d = 1+dot(t, t)
    return ((1-dot(t, t))/d,) + tuple(2*x/d for x in t)


def exact_record(name, cases, details):
    records.append(dict(name=name, evidence="EXACT-FINITE-CHECK", cases=cases, passed=True, details=details))


def numerical_record(name, cases, details):
    records.append(dict(name=name, evidence="NUMERICAL-DIAGNOSTIC", precision_digits=mp.mp.dps, cases=cases, passed=True, details=details))


# SC1: exact unit-quaternion identity, independently evaluated by multiplication.
qvals = [stereographic(tuple(F(t, 3) for t in ts)) for ts in product((-1, 0, 1), repeat=3)]
cases = 0
for a, b in product(qvals, repeat=2):
    cr = cross(a[1:], b[1:])
    assert 1-qcomm(a, b)[0] == 2*dot(cr, cr)
    cases += 1
exact_record("SC1 Wilson commutator quartic identity", cases, "All 27x27 rational stereographic quaternion pairs; direct fourfold multiplication.")


# The tube estimate samples its independent parameters exactly. The proof in
# SC1-RETURN establishes the whole domain, not just these sample points.
discs = [(F(0),F(0)), (F(1),F(0)), (F(0),F(1)), (F(3,5),F(4,5))]
cases = 0
max_q = F(0)
for r in (F(1), F(5,4), F(2), F(7)):
    for aa in product((r/2, r), repeat=3):
        for bb in product(discs, repeat=3):
            x = [(F(0), F(0), r)] + [(b[0]/r, b[1]/r, a) for a,b in zip(aa,bb)]
            q = sum(dot(cross(x[i],x[j]),cross(x[i],x[j])) for i in range(4) for j in range(i+1,4))
            assert q <= 18
            assert sum(dot(v,v) for v in x) <= 7*r*r
            max_q = max(max_q,q)
            cases += 1
exact_record("SC1 commuting tube bounds", cases, {"sample_max_Q":str(max_q), "analytic_Q_bound":18, "not_an_integral_estimator":True})


I = (F(1),F(0),F(0),F(0))
axes = [(F(0),F(1),F(0),F(0)), (F(0),F(0),F(1),F(0)), (F(0),F(0),F(0),F(1))]
cases = 0
for a0,a1,sg2,sg3 in product((-1,1),repeat=4):
    for i,j in product(range(3),repeat=2):
        if i==j:
            continue
        u = [tuple(a0*v for v in I), tuple(a1*v for v in I), tuple(sg2*v for v in axes[i]), tuple(sg3*v for v in axes[j])]
        action = sum(1-(-1 if (r,s)==(2,3) else 1)*qcomm(u[r],u[s])[0] for r in range(4) for s in range(r+1,4))
        assert action == 0
        cases += 1
exact_record("SC1 single-twist zero-action representatives", cases, "All choices of two distinct Pauli axes, axis signs and two remaining central holonomies.")


normal_spectrum = []
for d in ((0,0,0,-2),(0,0,-2,0),(0,0,-2,-2)):
    d2 = dot(d,d)
    M = [[F(d2*(i==j)-d[i]*d[j]) for j in range(4)] for i in range(4)]
    assert [dot(row,d) for row in M] == [0]*4
    assert [[sum(M[i][k]*M[k][j] for k in range(4)) for j in range(4)] for i in range(4)] == [[d2*M[i][j] for j in range(4)] for i in range(4)]
    assert sum(M[i][i] for i in range(4)) == 3*d2
    normal_spectrum.extend([d2]*3)
exact_record("SC1 exact Hessian normal ranks",3,{"normal_eigenvalues_up_to_common_normalization":normal_spectrum,"gauge_nullity":3})
assert 2-2*F(2,3) == 4*F(2,3)-2 == F(2,3)
exact_record("SC1 quartic Hamiltonian dilation",1,"q=g^(2/3)y makes both kinetic and quartic energies scale as g^(2/3); does not identify a thermal state with a vacuum.")


# SC2: phases from adjoint Pauli conjugation.
phase_pairs = []
for color in axes:
    pair = []
    for hol in (axes[1],axes[2]):
        transformed=qmul(qmul(hol,color),qinv(hol))
        if transformed==color:
            pair.append(F(0))
        else:
            assert transformed==tuple(-v for v in color)
            pair.append(F(1,2))
    phase_pairs.append(tuple(pair))
assert set(phase_pairs)=={(F(0),F(1,2)),(F(1,2),F(0)),(F(1,2),F(1,2))}
exact_record("SC2 compact color phases",3,[list(map(str,x)) for x in phase_pairs])


def theta(N,a,s,alpha):
    return mp.fsum(mp.exp(-4*s/a**2*mp.sin(mp.pi*(n+alpha)/N)**2) for n in range(N))


theta_cases = 0
max_theta_ratio = mp.mpf(0)
for N in (1,2,3,4,5,8,12,20):
    a=mp.mpf(1)/N
    for s in map(mp.mpf, ("0.001","0.02","0.2","1","10")):
        AA=1+mp.sqrt(mp.pi)/(4*mp.sqrt(s))
        for alpha in (mp.mpf(0),mp.mpf("0.5")):
            bound=AA if not alpha else 2*mp.exp(-4*s)*AA
            value=theta(N,a,s,alpha)
            assert value <= bound*(1+mp.mpf("1e-60"))
            max_theta_ratio=max(max_theta_ratio,value/bound)
            theta_cases += 1
numerical_record("SC2 finite compact heat sums",theta_cases,{"maximum_ratio_to_analytic_bound":mp.nstr(max_theta_ratio,30),"length":1})


gap_cases=0
heat_cases=0
max_heat_ratio=mp.mpf(0)
gap_table=[]
for N2,N3 in ((2,3),(3,3),(4,6),(5,7),(8,12),(16,24)):
    a=mp.mpf(1)/N2
    L2,L3=a*N2,a*N3
    Lmax=max(L2,L3)
    direct=min(4/a**2*(mp.sin(mp.pi*(n2+mp.mpf(p[0].numerator)/p[0].denominator)/N2)**2+mp.sin(mp.pi*(n3+mp.mpf(p[1].numerator)/p[1].denominator)/N3)**2) for p in phase_pairs for n2 in range(N2) for n3 in range(N3))
    formula=min(4/a**2*mp.sin(mp.pi/(2*N2))**2,4/a**2*mp.sin(mp.pi/(2*N3))**2)
    assert abs(direct-formula) <= mp.mpf("1e-60")*max(1,formula)
    assert formula >= 4/Lmax**2*(1-mp.mpf("1e-60"))
    gap_table.append(dict(N2=N2,N3=N3,gap=mp.nstr(formula,25),lower=mp.nstr(4/Lmax**2,25)))
    gap_cases+=1
    for mult in (mp.mpf(1),mp.mpf(2),mp.mpf(5)):
        s=mult*Lmax**2
        x=2*s/a**2
        k=mp.exp(-x)*mp.besseli(0,x)/a
        tt=mp.fsum(theta(N2,a,s,mp.mpf(p[0].numerator)/p[0].denominator)*theta(N3,a,s,mp.mpf(p[1].numerator)/p[1].denominator) for p in phase_pairs)
        density=k*k*tt
        bound=4/s*mp.exp(-4*s/Lmax**2)
        assert density <= bound
        max_heat_ratio=max(max_heat_ratio,density/bound)
        heat_cases+=1
numerical_record("SC2 exact-spectrum formula sampled numerically",gap_cases,gap_table)
numerical_record("SC2 per-area heat density",heat_cases,{"max_ratio_to_large_time_bound":mp.nstr(max_heat_ratio,30),"same_a_in_all_four_directions":True})


def f2rank(rows):
    rows=[row[:] for row in rows]
    pivot=0
    for col in range(len(rows[0])):
        where=next((r for r in range(pivot,len(rows)) if rows[r][col]),None)
        if where is None:
            continue
        rows[pivot],rows[where]=rows[where],rows[pivot]
        for r in range(len(rows)):
            if r!=pivot and rows[r][col]:
                rows[r]=[x^y for x,y in zip(rows[r],rows[pivot])]
        pivot+=1
    return pivot


all_ranks={0:0,2:0,4:0}
fixed_ranks={0:0,2:0,4:0}
rows_out=[]
for k1,k2,k3,m in product((0,1),repeat=4):
    M=[[0,k1,k2,k3],[k1,0,0,0],[k2,0,0,m],[k3,0,m,0]]
    rank=f2rank(M)
    pf=k1*m
    assert (rank==4)==bool(pf)
    all_ranks[rank]+=1
    if m:
        fixed_ranks[rank]+=1
    rows_out.append(dict(label=[k1,k2,k3,m],rank=rank,pf=pf))
assert all_ranks=={0:1,2:11,4:4}
assert fixed_ranks=={0:0,2:4,4:4}
exact_record("SC3 four-bit twist classification",16,{"all_ranks":all_ranks,"fixed_m23_one_ranks":fixed_ranks,"labels":rows_out})


gas_cases=0
for M in range(1,8):
    for zeta in (F(1,20),F(1,8),F(1,5)):
        even=F(0); odd=F(0)
        # Each cell state is empty, + vortex, or - vortex.
        for state in product((0,1,-1),repeat=M):
            K=sum(s!=0 for s in state)
            weight=zeta**K
            if K%2:
                odd+=weight
            else:
                even+=weight
        assert even+odd==(1+2*zeta)**M
        assert even-odd==(1-2*zeta)**M
        assert (even-odd)/(even+odd)==((1-2*zeta)/(1+2*zeta))**M
        assert odd/even==((1+2*zeta)**M-(1-2*zeta)**M)/((1+2*zeta)**M+(1-2*zeta)**M)
        val=mp.mpf((even-odd).numerator)/((even-odd).denominator) / (mp.mpf((even+odd).numerator)/(even+odd).denominator)
        zz=mp.mpf(zeta.numerator)/zeta.denominator
        assert val<=mp.exp(-4*M*zz)
        gas_cases+=1
exact_record("SC3 parity projection, direct finite gas enumeration",gas_cases,"All three-state cells enumerated for M=1..7 and three rational activities; no closed formula used in the enumeration.")
numerical_record("SC3 finite-gas exponential comparison",gas_cases,"70-digit guard for b<=exp(-4 M zeta); the logarithmic series proof is analytic.")


results={
    "date":"2026-12-07",
    "repository_head_read_only":"f9e888ab0687965b25f1b01fd4976a2c72aab90d",
    "scope":"SC1--SC3 finite algebra and quadratic-reference diagnostics; no Wilson MC, continuum gap proof or external audit.",
    "records":records,
    "all_passed":True,
    "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
}
(ROOT/"SC-CHECKS.json").write_text(json.dumps(results,ensure_ascii=False,indent=2)+"\n")
print(json.dumps({"all_passed":True,"record_count":len(records),"script_sha256":results["script_sha256"],"output":str(ROOT/"SC-CHECKS.json")},indent=2))
