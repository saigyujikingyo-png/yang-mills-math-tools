# COL-09 — Constant-priced strong-staple columns and heterogeneous color noise

2026-12-04 UTC. Actual original finite ordinary SU(2) Wilson two-slice comparison, conditional on exterior, supplement to [COL-05](../column-dynamics-1204/PAIR-POLYNOMIAL.md). The central insight is to apply a parameter Lipschitz contraction in the high-field region and convert it into an L² spectral bound, not attempt a global lower Hessian. Earlier vMF moment estimates can be cross-checked in the AI-assisted independent preprint [One Cube Estimate Implies the Yang–Mills Mass Gap, v4, Appendix I Lemmas 122–124 and J.4](https://hexagonmath.org/2610.00341v4). That paper explicitly leaves the continuum cube estimate open; no claim that its authors or an internal model supplied our new pair result. The proof below rederives its needed elementary moment facts. No worldwide priority claim.

## 1. A sharper high-field covariance estimate for any chord-Lipschitz observable

Let ν_h(dq) ∝ exp(h·q)dσ(q), q∈S³, r=|h|>0, n=h/r, u(r)=E(q·n). Rotational symmetry gives E q=u n. Spherical integration by parts gives r E(1−(q·n)²)=3u and u'=1−u²−3u/r. The positive power series Z(r)=Σ_(k≥0)(r²/4)^k/[k!(k+1)!] yields
    u(r)/r=(1/2) E_s[1/(K+2)], s=r²/4,
where K has those normalized positive series weights. This decreases with s by covariance with K, so 0≤u'≤u/r≤1/r. The covariance eigenvalues of q are axial u' and tangent u/r; hence Cov(q)≤I/r. 
For r≥2 compare the ODE with g(r)=1−2/r, starting at g(2)=0<u(2). At contact RHS−g'=1/r>0. Therefore u≥1−2/r for r≥2, and also for r≤2 because u≥0. Consequently E|q−n|²=2(1−u)≤4/r. 
For any complex chord-Lipschitz f of Lipschitz constant L, Var(f)≤E|f−f(n)|²≤4L²/r. Differentiating in parameter h and applying covariance Cauchy–Schwarz gives for any real direction v
    |D_v E_h f|=|Cov(f,v·q)|≤2 L|v|/r.
This includes all smooth/continuous Lipschitz f, no finite polynomial restriction. Bounds are conservative. Parameter line segments with r bounded away from zero can be integrated directly.

## 2. Actual two-slice pair with good external fields

For an independent spatial color release at two adjacent times, condition on all other variables in a legitimate temporal-gauge representative of the ordinary vacuum. Each pair has exactly
    dμ(x,y)∝ exp(β x·y+A·x+B·y)dσ(x)dσ(y),
    |A|,|B|≤5β.
A,B are four spatial staples plus one fixed exterior temporal neighbor each, with factor β. They are exterior-measurable. For β>0, if |A|>β, the map Qf(y)=E[f(X)|Y=y] satisfies
    Lip(Qf)≤2β/(|A|−β) Lip(f).
Indeed parameter A+βy has norm at least |A|−β along the ENTIRE straight segment joining any two y's, even if the intermediate y is in the ambient ball. Similarly Lip(Q* g)≤2β/(|B|−β) Lip(g). On the x marginal, Q*Q is a compact positive self-adjoint Markov operator. Its smooth bounded positive integral kernel (at this fixed finite pair) maps L² into Lipschitz functions: one can differentiate the normalized conditional kernels, whose parameters and strictly positive normalizers are bounded on compact S³. Every eigenfunction with nonzero eigenvalue is Lipschitz; a nonconstant one has positive Lipschitz seminorm. Applying the two Lipschitz estimates to an eigenfunction proves
    ||Q*Q||_centered ≤ min(1,4β²/[(|A|−β)(|B|−β)])
when the denominators are positive. This is a spectral bound on ALL L² functions, not a Lipschitz-only Poincare claim. For |A|,|B|≥4β:
    ||Q*Q||_centered ≤4/9,
    E Var(f(X)|Y) ≥(5/9) Var(f(X)).
At β=0 the pair is independent and conditional loss coefficient is 1. This improves the generic sech²β and polynomial pair price in the actual good-field subset; it does not claim a uniform lower for arbitrary frustrating exterior fields.

## 3. Heterogeneous color aggregation, no worst link penalty

Given the true full two-time color exterior F, the active pairs are independent. On their x marginal μ_F let R_e=I−E_e be the coordinate innovation (E_e integrates the true x-marginal of pair e, fixing other x). Choose exterior-dependent
    c_e=max(sech²β,c_poly(β), [1−4β²/((|A_e|−β)(|B_e|−β))]_+)
where the last term is used only if both norms exceed β. c_poly is the separately derived COL-05 two-slice bound; any independently verified lower may be substituted. 
On each product Hoeffding sector S (nonconstant at coordinates S), the product Q*Q has norm ≤Π_(e∈S)(1−c_e). Hence exact expected conditional variance given the future and F dominates the conditional product-noise form
    I−Π_e(I−c_e R_e).
This is a Loewner comparison on the product central measure for arbitrary L² target. Average over the actual exterior distribution and compress to central physical space using the true ordinary vacuum one-arm D2=I−P². The heterogeneous product form is therefore ≤D2. No independence across different colors assumed; average their legitimate lower operators. If only a bound c_good=5/9 on a set I_good={|A|,|B|≥4β}, freeze the other pairs (both time variables). Then
    D2≥(5/9) T_good,
where T_good is the exact central expected conditional variance after releasing just the good pairs with F and remaining bad variables fixed. The selection is F-measurable, so it preserves conditional product structure and does not change the action. One cannot choose good set by inspecting released x or y after fixing F. Keep full gauge-covariant definitions and actual physical ordinary vacuum. Do not assume matching to finite thermal orbit bridge.

Compared with previous constant c_beta the factor does not vanish with beta. Direct k_(b/2) amplification or the physical low-band contradiction of COL-08 then asks for good conditional innovation of order a, rather than a beta^p or a exp(2β). Need actual normalized collective response at that scale. Lower ordinary probability of bad columns or averaged w² bad occupancy is not a lower bound on good conditional variance. A target can vary predominantly in bad coordinates, or be reconstructible from other colors.

## 4. Actual Wilson pilot, scope and acceptance

We executed a new floating-point finite thermal Wilson pilot (4³×16, ordinary periodic action, local SU(2) heatbath, 4D direction/parity independent update batches, hot/cold seeds). The script and complete completed-chain numbers accompany this package. For each time origin use a temporal gauge on just three adjacent time seams; good fields determined by actual four spatial staples + the other adjacent time neighbor. Compute for normalized raw shear M=Σ(B_xz−B_yz)/sqrt(V) the exact analytical conditional variance of its linear dependence on selected central links given y and F, via axial/tangent vMF covariance. Average over the six spatial orientation/parity colors. Read good subset contribution without changing the probability. These are raw local static source values, NOT propagated W=P^n M, NOT the physical vacuum, NOT validated stationarity or probability intervals. The first invocation timed out after four chains at β=2.299188 and three at β=4; a shorter independent β=8 run completed two chains. Preserve all completed rows; no selection by result. The 4D pilot's purpose is only to verify whether good field selection is numerically nontrivial. 
Results: good-link fraction .0729574/.7961155/.9997559, good fraction of the measured raw one-arm conditional variance .0480114/.7455889/.9996416, respectively. Strong field c=5/9 can be worthwhile asymptotically, but it excludes most columns at current β=2.299188; use heterogeneous prices, not discard all other columns.
Next: same actual two/three-time source, full central target Gram and genuine conditional independent future worlds, use the exterior-selected good update and actual T_good. No assertion of strong field coverage for true late states from this static pilot. No independent Lean or full continuum proof.
