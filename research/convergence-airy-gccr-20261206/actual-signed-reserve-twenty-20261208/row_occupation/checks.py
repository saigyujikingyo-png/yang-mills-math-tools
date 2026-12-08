"""Exact finite controls for actual-kernel phase-cycle inequalities.

These finite positive joint laws are controls, not samples of 4D Wilson fields.
Only standard-library rational arithmetic is used for acceptance checks.
"""
from fractions import Fraction as F
from itertools import product, combinations
import json
import random

rng = random.Random(2026120821)
counts = {}


def check(condition, kind):
    assert condition, kind
    counts[kind] = counts.get(kind, 0) + 1


def mm(a, b):
    return [[sum((a[i][k] * b[k][j] for k in range(len(b))), F(0))
             for j in range(len(b[0]))] for i in range(len(a))]


def mv(a, v):
    return [sum((x * y for x, y in zip(row, v)), F(0)) for row in a]


def form(pi, f, a, g=None):
    g = f if g is None else g
    ag = mv(a, g)
    return sum((p*x*y for p, x, y in zip(pi, f, ag)), F(0))


def mass(pi, f):
    return sum((p*x*x for p, x in zip(pi, f)), F(0))


def det(a):
    if not a:
        return F(1)
    if len(a) == 1:
        return a[0][0]
    return sum(((-1)**j*a[0][j]*det([row[:j]+row[j+1:] for row in a[1:]])
                for j in range(len(a))), F(0))


def build(joint, xi):
    nx, ny = len(joint), len(joint[0])
    px = [sum(row) for row in joint]
    py = [sum(joint[i][j] for i in range(nx)) for j in range(ny)]
    q = [[joint[i][j]/px[i] for j in range(ny)] for i in range(nx)]
    qa = [[joint[i][j]/py[j] for i in range(nx)] for j in range(ny)]
    t = [[q[i][j]*xi[i][j] for j in range(ny)] for i in range(nx)]
    ta = [[qa[j][i]*xi[i][j] for i in range(nx)] for j in range(ny)]
    return py, mm(qa, q), mm(ta, t)


def data(pi, dmat, bmat):
    n = len(pi)
    c = [[abs(x) for x in row] for row in bmat]
    sig = [[1 if x >= 0 else -1 for x in row] for row in bmat]
    a = [[c[i][j]/dmat[i][j] if dmat[i][j] else F(0)
          for j in range(n)] for i in range(n)]
    loss = [1-sum(row) for row in c]
    d2 = mm(dmat, dmat)
    marg = [[[F(0) for _ in range(n)] for _ in range(n)] for _ in range(4)]
    root = [F(0)]*n
    kappa = [F(0)]*n
    weighted_marg = [[[F(0) for _ in range(n)] for _ in range(n)] for _ in range(4)]
    triangles = [[[F(0) for _ in range(n)] for _ in range(n)] for _ in range(3)]
    total3 = F(0)
    for i, j, k, l in product(range(n), repeat=4):
        if not d2[i][k]:
            continue
        nu = pi[i]*dmat[i][j]*dmat[j][k]*dmat[i][l]*dmat[l][k]/d2[i][k]
        root[i] += nu
        edges = [(i,j),(j,k),(k,l),(l,i)]
        weight, phase = nu, 1
        for u,v in edges:
            weight *= a[u][v]
            phase *= sig[u][v]
        if phase >= 0:
            weight = F(0)
        kappa[i] += weight/pi[i]
        for e,(u,v) in enumerate(edges):
            marg[e][u][v] += nu
            weighted_marg[e][u][v] += weight
    for i,j,k in product(range(n),repeat=3):
        if not d2[i][j]:
            continue
        # endpoint density overlap times its genuine two-step bridge
        nu = pi[i]*min(dmat[i][j],d2[i][j])*dmat[i][k]*dmat[k][j]/d2[i][j]
        total3 += nu
        for e,(u,v) in enumerate([(i,j),(j,k),(k,i)]):
            triangles[e][u][v] += nu
    for i in range(n):
        check(root[i] == pi[i], 'four_cycle_root_normalization')
        check(F(0) <= kappa[i] <= 1-loss[i], 'phase_root_bound')
    for e,i,j in product(range(4),range(n),range(n)):
        check(marg[e][i][j] == pi[i]*dmat[i][j], 'four_cycle_edge_marginal')
        check(weighted_marg[e][i][j] <= pi[i]*c[i][j], 'weighted_edge_congestion')
    for e,i,j in product(range(3),range(n),range(n)):
        check(triangles[e][i][j] <= pi[i]*dmat[i][j], 'triangle_overlap_marginal')
    check(total3 == sum((pi[i]*min(dmat[i][j],d2[i][j])
                        for i,j in product(range(n),repeat=2)),F(0)), 'triangle_overlap_mass')
    ell = [loss[i]+kappa[i]/8 for i in range(n)]
    # Every principal minor gives an exact PSD certificate in each finite model.
    residual = [[pi[i]*((1 if i==j else 0)-bmat[i][j])
                 -(pi[i]*ell[i] if i==j else 0) for j in range(n)] for i in range(n)]
    for size in range(1,n+1):
        for subset in combinations(range(n),size):
            check(det([[residual[i][j] for j in subset] for i in subset]) >= 0,
                  'phase_cycle_operator_PSD_minor')
    return c, sig, loss, kappa, ell


def perimeter(pi,c,sig,loss,subset,signs=None):
    n=len(pi)
    aset=set(subset)
    out=sum((pi[i]*c[i][j] for i in aset for j in range(n) if j not in aset),F(0))
    out+=sum((pi[i]*loss[i] for i in aset),F(0))
    if signs is not None:
        out+=sum((pi[i]*c[i][j] for i in aset for j in aset
                  if signs[i] != sig[i][j]*signs[j]),F(0))
    return out


def profile(pi,c,sig,loss,r,signed):
    n=len(pi)
    best=F(1)
    for k in range(1,n+1):
        for sub in combinations(range(n),k):
            p=sum(pi[i] for i in sub)
            if p<=r: continue
            if not signed:
                best=min(best,perimeter(pi,c,sig,loss,sub)/p)
            else:
                for choices in product([-1,1],repeat=k-1):
                    signs=dict(zip(sub,(1,)+choices))
                    best=min(best,perimeter(pi,c,sig,loss,sub,signs)/p)
    return best


def test_model(pi,d,b,full=True):
    n=len(pi)
    c,sig,loss,kappa,ell=data(pi,d,b)
    delta=sum(p*x for p,x in zip(pi,loss))
    cp=[[F(int(i==j)) for j in range(n)] for i in range(n)]
    powers=[]
    for exponent in range(1,8):
        cp=mm(cp,c)
        powers.append(cp)
        survival=form(pi,[F(1)]*n,cp)
        check(survival >= (1-delta)**exponent,'Blakley_Roy_all_n')
    for r in [F(0),F(1,8),F(1,3)]:
        h=profile(pi,c,sig,loss,r,False)
        hs=profile(pi,c,sig,loss,r,True)
        check(h<=delta,'unsigned_profile_mean_loss_ceiling')
        for _ in range(8):
            f=[F(rng.randrange(-4,5),4) for _ in range(n)]
            g=list(map(abs,f)); m=mass(pi,f)
            if not m: continue
            eb=m-form(pi,f,b)
            ec=m-form(pi,g,c)
            check(ec>=h*h*max(F(0),m-r)**2/(2*m),'killed_weak_Cheeger')
            check(eb>=hs*hs*max(F(0),m-r)**2/(2*m),'signed_weak_Cheeger')
            check(eb>=sum((p*e*x*x for p,e,x in zip(pi,ell,f)),F(0)),
                  'phase_cycle_source_energy')
            for exponent in range(1,6):
                check(form(pi,f,b)**exponent <= m**(exponent-1)*form(pi,g,powers[exponent-1]),
                      'auxiliary_moment_interpolation')
            alpha=sorted(ell)[n//2]
            bad=sum(p for p,e in zip(pi,ell) if e<alpha)
            check(form(pi,f,b)<=(1-alpha)*m+alpha*bad,'actual_majority_row_contraction')
    return {'delta':str(delta),'kappa':[str(x) for x in kappa],
            'ell':[str(x) for x in ell]}


def main():
    for case in range(48):
        nx=3+(case%2); ny=3+((case//2)%2)
        entries=[[rng.randrange(1,8) for _ in range(ny)] for _ in range(nx)]
        z=sum(map(sum,entries))
        joint=[[F(x,z) for x in row] for row in entries]
        xi=[[F(rng.randrange(-4,5),5) for _ in range(ny)] for _ in range(nx)]
        test_model(*build(joint,xi))
    controls=[]
    q0=[[F(1,2),F(1,2),F(0)], [F(0),F(1,2),F(1,2)], [F(1,2),F(0),F(1,2)]]
    t0=[[F(1,2),F(1,2),F(0)], [F(0),F(1,2),F(1,2)], [F(1,2),F(0),-F(1,2)]]
    for eps in [F(0),F(1,1000),F(1,10),F(1,2)]:
        q=[[(1-eps)*q0[i][j]+eps/3 for j in range(3)] for i in range(3)]
        joint=[[x/3 for x in row] for row in q]
        xi=[[(1-eps)*t0[i][j]/q[i][j] if q[i][j] else F(0) for j in range(3)] for i in range(3)]
        pi,d,b=build(joint,xi)
        report=test_model(pi,d,b)
        check(mm(b,b)==[[F(3,4)*(1-eps)**2*x for x in row] for row in b],
              'strict_positive_triangle_exact_spectrum')
        check(F(report['delta'])==2*eps-eps**2,'triangle_small_loss_formula')
        report.update(epsilon=str(eps), odd_norm_squared=str(F(3,4)*(1-eps)**2))
        controls.append(report)
    # Rare closed component is retained, not erased by a small stationary mass.
    rare=F(1,1000)
    pi=[rare,(1-rare)/2,(1-rare)/2]
    q=[[F(1),F(0),F(0)],[F(0),F(1,2),F(1,2)],[F(0),F(1,2),F(1,2)]]
    joint=[[pi[i]*q[i][j] for j in range(3)] for i in range(3)]
    xi=[[F(1),F(0),F(0)],[F(0),F(1,2),-F(1,2)],[F(0),-F(1,2),F(1,2)]]
    _,d,b=build(joint,xi)
    c,sig,loss,kappa,ell=data(pi,d,b)
    check(ell[0]==0,'rare_trap_retained')
    check(form(pi,[F(1),F(0),F(0)],b)==rare,'rare_bounded_source_floor')
    check(profile(pi,c,sig,loss,F(0),True)==0,'rare_trap_blocks_full_gap')
    print(json.dumps({'status':'PASS','random_positive_joint_laws':48,
                      'triangle_controls':controls,'rare_trap_mass':str(rare),
                      'checks_by_kind':counts,'total_exact_assertions':sum(counts.values()),
                      'scope':'Exact finite rational controls; no Wilson Gibbs sampling, no continuum claim.'},indent=2))


if __name__=='__main__':
    main()
