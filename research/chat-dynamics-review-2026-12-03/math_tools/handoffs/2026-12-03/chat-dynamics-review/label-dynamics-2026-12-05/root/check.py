#!/usr/bin/env python3
"""Exact finite controls for a loss-priced observation certificate."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

COUNTS = Counter()


def check(label, condition):
    if not condition:
        raise AssertionError(label)
    COUNTS[label] += 1


def transpose(a):
    return [list(x) for x in zip(*a)]


def mm(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def power(a, n):
    b = [[F(i == j) for j in range(len(a))] for i in range(len(a))]
    for _ in range(n):
        b = mm(b, a)
    return b


def sub(a, b):
    return [[x-y for x, y in zip(r, s)] for r, s in zip(a, b)]


def scale(a, q):
    return [[q*x for x in row] for row in a]


def psd(a):
    a = [row[:] for row in a]
    if a != transpose(a):
        return False
    for k in range(len(a)):
        if a[k][k] < 0:
            return False
        if a[k][k] == 0:
            if any(a[k][j] for j in range(k+1, len(a))):
                return False
            continue
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                a[i][j] -= a[i][k] * a[k][j] / a[k][k]
    return True


def scalar_controls():
    for rho, q, s in product([F(1,3), F(2,3), F(5,6), F(19,20)],
                              [F(1,4), F(1,2), F(3,4), F(1)], range(1,9)):
        c = (1-q*q)/(1-rho)
        r = q*q*rho**s
        check("sharp_binary_spectral_sandwich", r == rho**s*(1-c*(1-rho)))
        check("linear_gap_lower", 1-rho >= (1-r)/(s+c))
        for x in [F(1,4), F(1,2), F(3,4), F(7,8), F(15,16), F(31,32)]:
            check("strict_candidate_exclusion", not (x**s*(1-c*(1-x)) > r) or rho < x)
    for rho1, rho2, k in product([F(1,4), F(1,3)], [F(2,3), F(3,4)], range(1,6)):
        c = F(1)
        eps = F(1,32)
        a = [[rho1+eps, eps], [eps, rho2+eps]]
        eye = [[F(1), F(0)], [F(0), F(1)]]
        defect = [[1-rho1, F(0)], [F(0), 1-rho2]]
        check("noncommuting_observation_contraction", psd(a) and psd(sub(eye,a)))
        check("noncommuting_loss_domination", psd(sub(defect,sub(eye,a))))
        p = [[rho1**k,F(0)],[F(0),rho2**k]]
        m = mm(mm(p,a),p)
        check("reversed_product_upper", psd(sub(scale(eye,rho2**(2*k)),m)))
        check("top_Ritz_lower", m[1][1] >= rho2**(2*k)*(1-c*(1-rho2)))


def gauge_replica_controls():
    states = list(product([-1,1], repeat=2))
    u = [x[0] for x in states]
    e0 = [[F(u[i]*u[j],4) for j in range(4)] for i in range(4)]
    eg = [[F(x[0] == y[0],2) for y in states] for x in states]
    pi = F(1,4)
    for lu, lv, qu, qv, lag in product([F(1,3),F(3,5)], [F(9,10)],
                                        [F(1,2),F(3,4)], [F(4,5)], [1,2,5]):
        p = [[(1+lu*x[0]*y[0])*(1+lv*x[1]*y[1])/4 for y in states] for x in states]
        kernel = [[(1+qu*x[0]*b[0])*(1+qv*x[1]*b[1])/4 for b in states] for x in states]
        q = mm(transpose(kernel), e0)
        ks = mm(mm(q,power(p,lag)),transpose(q))
        joint = scale(mm(mm(mm(transpose(kernel),power(p,lag)),eg),kernel),pi)
        cov = [[joint[i][j]-F(1,16) for j in range(4)] for i in range(4)]
        check("one_endpoint_gauge_replica_identity", ks == scale(cov,4))
        check("joint_probability_and_marginals", all(x>=0 for row in joint for x in row)
              and all(sum(row)==pi for row in joint)
              and all(sum(row)==pi for row in transpose(joint)))
        expected = scale(e0,qu*qu*lu**lag)
        check("physical_coarse_spectrum", ks == expected)
        upper = sub([[F(i==j)*qu*qu*lu**lag for j in range(4)] for i in range(4)],ks)
        check("finite_probability_matrix_certificate", psd(upper))
        raw_joint = scale(mm(mm(transpose(kernel),power(p,lag)),kernel),pi)
        raw_cov = [[raw_joint[i][j]-F(1,16) for j in range(4)] for i in range(4)]
        v = [x[1] for x in states]
        charged = sum(v[i]*4*raw_cov[i][j]*v[j] for i in range(4) for j in range(4))/4
        check("omitted_gauge_projection_changes_spectrum", charged == qv*qv*lv**lag
              and charged > qu*qu*lu**lag)
    ordinary = sum(F(x1*x1,8) for x0,x1,x2 in product([-1,1],repeat=3))
    replica = sum(F(a*y,16) for x,a,y,b in product([-1,1],repeat=4))
    check("overlapping_iid_windows_are_not_replica", ordinary == 1 and replica == 0)


def shape_controls():
    xs = [-3,-1,1,3]
    zvals = [-1,1]
    laws = {}
    for z in zvals:
        un = {x:F(2)**(z*x) for x in xs}
        total=sum(un.values())
        laws[z]={x:un[x]/total for x in xs}
    joint={(z,x,y):F(1,2)*laws[z][x]*laws[z][y] for z,x,y in product(zvals,xs,xs)}
    pi={x:sum(joint[z,x,y] for z,y in product(zvals,xs)) for x in xs}
    center=sum(pi[x]*x*x for x in xs)
    w={x:F(x*x)-center for x in xs}
    ww={(z,x,y):(w[x]+w[y])/2 for z,x,y in joint}
    sums=defaultdict(F)
    numerator=defaultdict(F)
    for key,p in joint.items():
        z,x,y=key;s=x+y
        sums[s]+=p;numerator[s]+=p*ww[key]
    a={s:numerator[s]/p for s,p in sums.items()}
    residual=sum(p*(ww[key]-a[key[1]+key[2]])**2 for key,p in joint.items())
    variance=sum(pi[x]*w[x]**2 for x in xs)
    covariance=sum(p*w[x]*w[y] for (z,x,y),p in joint.items())
    d=variance-covariance
    vz=F(0);va=F(0)
    for z in zvals:
        denom=sum(p for (zz,x,y),p in joint.items() if zz==z)
        hw=sum(p*ww[key] for key,p in joint.items() if key[0]==z)/denom
        ha=sum(p*a[key[1]+key[2]] for key,p in joint.items() if key[0]==z)/denom
        check("shape_predictor_identity", hw==ha)
        vz+=sum(p*(ww[key]-hw)**2 for key,p in joint.items() if key[0]==z)
        va+=sum(p*(a[key[1]+key[2]]-ha)**2 for key,p in joint.items() if key[0]==z)
        for s in sums:
            pzs=sum(p for (zz,x,y),p in joint.items() if zz==z and x+y==s)
            azs=sum(p*ww[key] for key,p in joint.items() if key[0]==z and key[1]+key[2]==s)/pzs
            check("shape_internal_residual_is_observation_orthogonal", azs==a[s])
    check("shape_terminal_variance_split", vz==residual+va)
    check("actual_conditional_independence_terminal_identity", vz==d/2)
    check("nonzero_shape_remainder_paid_by_loss", 0<residual<=d/2)
    return {"shape_residual":str(residual),"physical_loss":str(d),
            "model":"Finite exponential-mixture pair; not Wilson data."}


def physical_controls():
    result=[]
    for n in [16,32,64,128,256]:
        c=F(4);rho=F(n-1,n);s=n
        r=rho**s*(1-c*(1-rho))
        test=1-F(1,2*n)
        check("fixed_physical_lag_half_mass_test", test**s*(1-c*(1-test))>r)
        check("physical_simple_bound", (1-r)/(1+c/n)<=1)
        result.append({"inverse_spacing":n,"lag_steps":s,
                       "coarse_norm_rounded":float(r),
                       "simple_physical_lower_rounded":float((1-r)/(1+c/n)),
                       "certified_test_mass_lower":"1/2"})
    return result


def main():
    scalar_controls()
    gauge_replica_controls()
    shape=shape_controls()
    physical=physical_controls()
    out={"passed":sum(COUNTS.values()),"counts":dict(COUNTS),
         "shape_control":shape,"physical_scale_controls":physical,
         "scope":"Exact rational finite controls, with labelled rounded illustrations. No Wilson production data or collective-matrix enclosure."}
    Path(__file__).with_name("CHECKS.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
