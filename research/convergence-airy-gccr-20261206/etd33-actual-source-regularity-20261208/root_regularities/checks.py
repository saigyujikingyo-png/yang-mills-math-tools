#!/usr/bin/env python3
"""Independent continuous diagnostics and exact positive-kernel checks.

No interacting Wilson Gibbs sampling or interval arithmetic is performed.
Run from any working directory. Uses numpy/scipy for continuous quadrature;
the actual four-cycle reconstruction and its perturbations use Fraction.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json
import math
import random

import numpy as np
from scipy.special import eval_chebyu, ive

COUNTS = Counter()
ERRORS = {}


def require(ok, category):
    COUNTS[category] += 1
    if not bool(ok):
        raise AssertionError(category)


def close(x, y, category, tol=3e-10):
    error = float(abs(x-y))
    ERRORS[category] = max(ERRORS.get(category, 0.0), error)
    require(error <= tol * (1+abs(x)+abs(y)), category)


N = 1024
theta = np.arange(1, N+1) * np.pi/(N+1)
c = np.cos(theta)
haar = 2*np.sin(theta)**2/(N+1)
grad2 = 1-c*c


def integral(f):
    return float(np.dot(haar, f))


def tilt(h):
    weight = np.exp(h*c-abs(h))
    return weight / integral(weight)


def r1_ward():
    for h in [0, .01, .2, 1, 3, 6, 12, 32, 64, 128]:
        density = tilt(h)
        mean = integral(density*c)
        ratio = float(ive(2,h)/ive(1,h)) if h else 0.0
        close(mean, ratio, "R1_Bessel_mean")
        score = h*h*integral(density*grad2)
        close(score, 3*h*mean, "R1_continuous_Ward")
        require(score <= 3*h+2e-10, "R1_actual_linear_budget")
        for t in [-3, -.3, .7, 4]:
            src = tilt(h+t)
            d = (t*t/4)*integral(src*grad2)
            lhs = ((h+t)**2/4)*integral(src*grad2)
            rhs = d + (3*h/2)*integral(src*c)
            rhs -= h*h/4*integral(src*grad2)
            close(lhs, rhs, "R1_source_ground_state")
            require(lhs <= d+1.5*h+2e-9, "R1_paid_source_budget")


def mixture(weights, slopes):
    # Genuine continuous SU(2) densities with a finite hidden component.
    hs = np.asarray(slopes, dtype=float)
    ws = np.asarray(weights, dtype=float)
    raw = ws[:, :, None]*np.exp(hs[:, :, None]*c[None,None,:])
    raw /= sum(integral(raw[s,k]) for s in range(2) for k in range(2))
    w = raw.sum(axis=1)
    derivative = (raw*hs[:,:,None]).sum(axis=1)
    u = derivative/w
    pi = w.sum(axis=0)
    g = derivative.sum(axis=0)/pi
    posterior = integral(grad2*w[0]*w[1]/pi*(u[0]-u[1])**2)
    pool = integral(grad2*pi*g*g)
    full = sum(integral(grad2*raw[s,k]*hs[s,k]**2)
               for s in range(2) for k in range(2))
    hidden = sum(integral(grad2*raw[s,k]*(hs[s,k]-u[s])**2)
                 for s in range(2) for k in range(2))
    close(full, pool+posterior+hidden, "R2_continuous_decomposition")
    b = (w[0]-w[1])/pi
    bprime = 2*w[0]*w[1]/(pi*pi)*(u[0]-u[1])
    covariance = (derivative[0]-derivative[1])/pi-b*g
    require(np.max(np.abs(bprime-covariance)) < 2e-13,
            "R2_conditional_score_covariance")
    # Stable square-root posterior form, with no rare prior division.
    p = w/pi
    pprime = (derivative-p*derivative.sum(axis=0))/pi
    stable = integral(grad2*pi*np.sum(pprime*pprime/p, axis=0))
    close(stable, posterior, "R2_sqrt_posterior")
    return w, derivative


def r2_r3_density():
    rng = random.Random(3302)
    # Exact orthogonal conditional-variance identity at rational density values.
    for _ in range(80):
        mass = [[F(rng.randint(1,19)) for _ in range(3)] for _ in range(2)]
        slopes = [[F(rng.randint(-7,7),3) for _ in range(3)] for _ in range(2)]
        z = sum(map(sum,mass))
        mass = [[v/z for v in row] for row in mass]
        ps = list(map(sum,mass))
        us = [sum(mass[s][k]*slopes[s][k] for k in range(3))/ps[s]
              for s in range(2)]
        g = sum(ps[s]*us[s] for s in range(2))
        full = sum(mass[s][k]*slopes[s][k]**2 for s in range(2) for k in range(3))
        hidden = sum(mass[s][k]*(slopes[s][k]-us[s])**2
                     for s in range(2) for k in range(3))
        post = ps[0]*ps[1]*(us[0]-us[1])**2
        require(full == g*g+post+hidden, "R2_exact_information_split")
    cases = [([[1,2],[3,1]], [[2,-3],[.4,4]]),
             ([[1,4],[1e-10,2e-10]], [[-2,1],[6,-5]]),
             ([[1,1],[2,3]], [[8,3],[-7,2]])]
    polys = np.stack([eval_chebyu(n,c) for n in range(65)])
    for weights, slopes in cases:
        w, wp = mixture(weights, slopes)
        h = np.sqrt(w)
        energy = sum(integral(grad2*wp[s]**2/(4*w[s])) for s in range(2))
        coef = np.stack([polys @ (haar*h[s]) for s in range(2)])
        for degree in [0,1,2,3,4,6,8,12,20,32]:
            low = coef[:,:degree+1] @ polys[:degree+1]
            removed = sum(integral((h[s]-low[s])**2) for s in range(2))
            lowmass = sum(integral(low[s]**2) for s in range(2))
            close(lowmass+removed, 1, "R3_projection_Pythagoras", 2e-12)
            require(removed <= energy/((degree+1)*(degree+3))+2e-12,
                    "R3_Casimir_tail")
            approx = low*low/lowmass
            tv = .5*sum(integral(np.abs(w[s]-approx[s])) for s in range(2))
            require(tv <= math.sqrt(removed)+2e-11, "R3_positive_TV")
            source = np.stack([1+.7*c+.15,1+.7*c-.15])
            z = sum(integral(w[s]*source[s]) for s in range(2))
            zd = sum(integral(approx[s]*source[s]) for s in range(2))
            bias = (integral(w[0]*source[0])-integral(w[1]*source[1]))/z
            biasd = (integral(approx[0]*source[0])-integral(approx[1]*source[1]))/zd
            bound = 2*(1.85/z)*math.sqrt(removed)
            require(abs(bias-biasd) <= bound+5e-11, "R3_paid_source_bias")
            require(np.min(approx) >= 0, "R3_positivity")


def r4_heat():
    ps = np.array([.72,.28])[:,None]
    al = np.array([.30,-.28])[:,None]
    de = np.array([.18,-.15])[:,None]
    last_information = None
    for t in [0,.001,.01,.05,.2,.5,1,2,5,10]:
        e3,e8 = np.exp(-3*t),np.exp(-8*t)
        w = ps*(1+al*e3*c+de*e8*(c*c-.25))
        wc = ps*(al*e3+2*de*e8*c)
        wt = ps*(-3*al*e3*c-8*de*e8*(c*c-.25))
        pi, pic, pit = w.sum(0),wc.sum(0),wt.sum(0)
        b = (w[0]-w[1])/pi
        bc = (wc[0]-wc[1]-b*pic)/pi
        bt = (wt[0]-wt[1]-b*pit)/pi
        info = sum(integral(w[s]*np.log(w[s]/(ps[s,0]*pi))) for s in range(2))
        derivative = sum(integral(wt[s]*np.log(w[s]/(ps[s,0]*pi))) for s in range(2))
        j = integral(grad2*w[0]*w[1]/pi*(wc[0]/w[0]-wc[1]/w[1])**2)
        close(derivative,-j,"R4_deBruijn_identity",1e-12)
        varprime = integral(pit*b*b+2*pi*b*bt)
        close(varprime,-2*integral(pi*grad2*bc*bc),"R4_posterior_variance",1e-12)
        close(integral(pi*b),.44,"R4_preserved_class_scalar",1e-12)
        if last_information is not None:
            require(info <= last_information+1e-13,"R4_information_monotonicity")
        last_information = info
    require(abs(last_information) < 1e-12,"R4_information_erasure_biased_prior")


def determinant(matrix):
    a=[row[:] for row in matrix]
    ans=F(1)
    for j in range(len(a)):
        pivot=next((k for k in range(j,len(a)) if a[k][j]),None)
        if pivot is None:
            return F(0)
        if pivot != j:
            a[j],a[pivot]=a[pivot],a[j]
            ans=-ans
        v=a[j][j]
        ans*=v
        for k in range(j+1,len(a)):
            u=a[k][j]/v
            for l in range(j+1,len(a)):
                a[k][l]-=u*a[j][l]
    return ans


def normalize(lift):
    total=sum(v for sign in lift for row in sign for v in row)
    return [[[v/total for v in row] for row in sign] for sign in lift]


def cycle(lift):
    nx,ny=len(lift[0]),len(lift[0][0])
    p=[[lift[0][x][y]+lift[1][x][y] for y in range(ny)] for x in range(nx)]
    o=[[lift[0][x][y]-lift[1][x][y] for y in range(ny)] for x in range(nx)]
    a=[sum(row) for row in p]
    b=[sum(p[x][y] for x in range(nx)) for y in range(ny)]
    r=[[sum(p[x][y]*p[x][z]/a[x] for x in range(nx))
        for z in range(ny)] for y in range(ny)]
    rb=[[sum(o[x][y]*o[x][z]/a[x] for x in range(nx))
         for z in range(ny)] for y in range(ny)]
    r2=[[sum(r[y][v]*r[v][z]/b[v] for v in range(ny))
         for z in range(ny)] for y in range(ny)]
    u=[[rb[y][z]/r[y][z] for z in range(ny)] for y in range(ny)]
    d=[1-sum(abs(rb[y][z]) for z in range(ny))/b[y] for y in range(ny)]
    probs=[]
    kappa=[]
    edge=[[[F(0) for _ in range(ny)] for _ in range(ny)] for _ in range(4)]
    for y0 in range(ny):
        row={}
        k=F(0)
        for y1,y2,y3 in product(range(ny),repeat=3):
            ys=(y0,y1,y2,y3)
            pairs=[(ys[j],ys[(j+1)%4]) for j in range(4)]
            joint=math.prod(r[i][j] for i,j in pairs)/(r2[y0][y2]*b[y1]*b[y3])
            prob=joint/b[y0]
            row[(y1,y2,y3)]=prob
            up=math.prod(u[i][j] for i,j in pairs)
            amplitude=math.prod(abs(u[i][j]) for i,j in pairs)
            old=amplitude if up<0 else F(0)
            new=(amplitude-up)/2
            require(old==new,"R5_signfree_cycle_exact")
            k+=prob*new
            for j,(l,h) in enumerate(pairs):
                edge[j][l][h]+=joint
        require(sum(row.values())==1,"R5_exact_conditional_normalization")
        probs.append(row)
        kappa.append(k)
        require(0<=k<=1-d[y0],"R5_exact_cycle_amplitude")
    for j,y,z in product(range(4),range(ny),range(ny)):
        require(edge[j][y][z]==r[y][z],"R5_four_actual_edge_marginals")
    ell=[d[y]+kappa[y]/8 for y in range(ny)]
    residual=[[((1-ell[y])*b[y] if y==z else 0)-rb[y][z]
               for z in range(ny)] for y in range(ny)]
    for size in range(1,ny+1):
        for sub in combinations(range(ny),size):
            require(determinant([[residual[y][z] for z in sub] for y in sub])>=0,
                    "R5_inherited_reserve_PSD_exact")
    return dict(p=p,o=o,a=a,b=b,r=r,r2=r2,u=u,d=d,kappa=kappa,
                ell=ell,probs=probs)


def r5_stability():
    rng=random.Random(3305)
    cases=[]
    for i in range(16):
        nx,ny=2+i%2,3+i%2
        cases.append(normalize([[[F(rng.randint(1,17)) for _ in range(ny)]
                                  for _ in range(nx)] for _ in range(2)]))
    # Strictly positive smoothing of ASR20's genuinely negative signed triangle.
    q0=[[F(1,2),F(1,2),F(0)],[F(0),F(1,2),F(1,2)],[F(1,2),F(0),F(1,2)]]
    t0=[row[:] for row in q0]
    t0[2][2]=-t0[2][2]
    e=F(1,100)
    q=[[(1-e)*q0[x][y]+e/3 for y in range(3)] for x in range(3)]
    tt=[[(1-e)*t0[x][y] for y in range(3)] for x in range(3)]
    cases.append([[[(q[x][y]+sign*tt[x][y])/6 for y in range(3)]
                   for x in range(3)] for sign in [1,-1]])
    maximum_actual=F(0)
    for i,p in enumerate(cases):
        nx,ny=len(p[0]),len(p[0][0])
        pt=normalize([[[p[s][x][y]*F(rng.randint(99,101),100)
                         for y in range(ny)] for x in range(nx)] for s in range(2)])
        a,b=cycle(p),cycle(pt)
        ratio=max(max(pt[s][x][y]/p[s][x][y],p[s][x][y]/pt[s][x][y])
                  for s,x,y in product(range(2),range(nx),range(ny)))
        t1=(ratio-1)/(ratio+1)
        t3=(ratio**3-1)/(ratio**3+1)
        t21=(ratio**21-1)/(ratio**21+1)
        gamma=min(F(2),4*t1+2*t3)
        ellbound=min(F(1),F(3,2)*gamma+t3+t21/8)
        for y,z in product(range(ny),repeat=2):
            require(ratio**-3<=b['r'][y][z]/a['r'][y][z]<=ratio**3,
                    "R5_positive_bridge_ratio")
            require(ratio**-7<=b['r2'][y][z]/a['r2'][y][z]<=ratio**7,
                    "R5_positive_two_step_ratio")
            require(abs(a['u'][y][z]-b['u'][y][z])<=gamma,
                    "R5_signed_bridge_response")
        for y in range(ny):
            tv=sum(abs(a['probs'][y][k]-b['probs'][y][k])
                   for k in a['probs'][y])/2
            require(tv<=t21,"R5_projective_conditional_cycle_TV")
            require(abs(a['d'][y]-b['d'][y])<=gamma+t3,"R5_row_killing_stability")
            require(abs(a['kappa'][y]-b['kappa'][y])<=4*gamma+t21,
                    "R5_phase_cycle_stability")
            diff=abs(a['ell'][y]-b['ell'][y])
            require(diff<=ellbound,"R5_full_reserve_stability")
            maximum_actual=max(maximum_actual,diff)
        if i==len(cases)-1:
            require(min(a['kappa'])>F(1,10),"R5_nonzero_negative_cycle_control")
        if i<8:
            # A second comparison keeps the actual even pair law EXACTLY fixed.
            cp=[[a['o'][x][y]/a['p'][x][y] for y in range(ny)] for x in range(nx)]
            ct=[[(1-F(1,31))*cp[x][y]+F(rng.choice([-1,1]),31)
                 for y in range(ny)] for x in range(nx)]
            fixed=[[[a['p'][x][y]*(1+sg*ct[x][y])/2 for y in range(ny)]
                    for x in range(nx)] for sg in [1,-1]]
            ff=cycle(fixed)
            delta=max(abs(cp[x][y]-ct[x][y]) for x,y in product(range(nx),range(ny)))
            require(ff['p']==a['p'],"R5_fixed_Q_is_actual_same_law")
            for y in range(ny):
                require(abs(a['ell'][y]-ff['ell'][y])<=3*delta,
                        "R5_fixed_Q_sharp_stability")
    return dict(relative_kernel_cases=len(cases), fixed_Q_cases=8,
                maximum_actual_reserve_change=float(maximum_actual),
                linear_error_coefficient="165/16")


def main():
    r1_ward()
    r2_r3_density()
    r4_heat()
    cycle_summary=r5_stability()
    result=dict(status="PASS", seed=[3302,3305], quadrature_nodes=N,
                counts=dict(sorted(COUNTS.items())),
                total_assertions=sum(COUNTS.values()),
                maximum_floating_identity_errors=ERRORS,
                cycle_summary=cycle_summary,
                scope="Continuous quadrature diagnostics plus exact finite Fraction certificates; no Gibbs, interval, Lean, or continuum certificate")
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
