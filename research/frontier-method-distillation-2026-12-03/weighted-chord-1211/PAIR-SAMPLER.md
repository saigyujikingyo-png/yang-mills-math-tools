# COL-16 — Direct rejection sampler for the true SU(2) adjacent-pair marginal

2026-12-04. Implements one missing component of the 09:14 [heterogeneous noise protocol](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/72a2d180eae5bd6bed1696e869f3694b406b08c6/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/dynamics-followup-0847/INNOVATION_PROTOCOL.md): draw an active central quaternion from the actual two-slice pair marginal, not from a different one-link heatbath that pins its future partner. Standard univariate log-concave rejection methods are well known; see [Gilks–Wild 1992](https://doi.org/10.2307/2347565) and [Devroye 2012](https://luc.devroye.org/Devroye-RNG-GIG-2012.pdf). The particular Wilson reduction and simple envelope below are rederived. No worldwide novelty claim or rigorous binary64 certification.

## 1. Exact one-dimensional reduction

For actual exterior fields A,B in R⁴ and beta≥0, the adjacent pair has joint law exp(beta x·y+A·x+B·y) times probability Haar on S³×S³. Integrate y. The x marginal is proportional to exp(A·x) Z_4(|B+beta x|), where Z_d(r) is the tilted normalizer for S^(d-1).

Let b=|B|, e1=B/b if b>0 (any direction if b=0), alpha=A·e1, q=|A-alpha e1|, e2 the normalized orthogonal component if nonzero. Complete the orthonormal frame. Put t=x·e1, and x=t e1+sqrt(1-t²) n where n∈S² in the perpendicular subspace. The true scalar marginal density is proportional to
    p(t)=sqrt(1-t²) exp(alpha t)
         Z_4(sqrt(b²+beta²+2 beta b t))
         Z_3(q sqrt(1-t²)), -1<t<1.                    (1)
Z_3(r)=sinh(r)/r, Z_4(r)=2 I_1(r)/r, both normalized at zero.

For every ambient dimension d≥2, the positive power series
    Z_d(r)=Σ_(k≥0) (r²/4)^k/[k! (d/2)_k]
gives d/ds log Z_d(sqrt s)=(1/4) E_s[1/(K+d/2)], a positive nonincreasing function of s; differentiate via covariance or monotone likelihood ratio. Hence log Z_d(sqrt s) is increasing concave. The argument of its square root in the d=4 factor is affine in t; the d=3 argument squared is concave. The logarithm of sqrt(1-t²) is strictly concave and goes to -∞ at endpoints. Thus log p is strictly concave, has a unique interior maximum, and admits two interior level-one knots. Arbitrary field magnitude and alignment allowed; no approximation of the two-slice pair.

Given t, n has density proportional to exp(q sqrt(1-t²) n·e2) on S². Its axial coordinate v=n·e2 has density proportional to exp(k v) on [-1,1], k=q sqrt(1-t²). Sample
    v=-1+log[1+U(exp(2k)-1)]/k, k>0,
using stable equivalent for large k, or uniform [-1,1] at k=0. The residual angle is uniform. This gives x exactly in ideal arithmetic. To obtain y as well, sample the ordinary S³ vMF law with field B+beta x. A standard exact real-arithmetic rejection: for r≥1, y_def~Gamma(3/2,scale=1/r), accept if y_def<2 with probability sqrt(1-y_def/2), set axial coordinate 1-y_def and uniform S² direction; for r<1 use Haar proposal accepted with exp[r(t-1)]. For r=0 use Haar. One may sample just x for the required masked update.

## 2. A constant-proposal envelope

Let m be the mode of log p, l<m<r the two knots with log p(l)=log p(r)=log p(m)-1. Strict concavity and endpoint limits guarantee existence. Put dL=m-l, dR=r-m. Shift log p(m) to zero. The envelope is 1 on [l,r], exp((t-m)/dL) for t<l, exp(-(t-m)/dR) for t>r, extending tails to the real line and rejecting outside [-1,1]. Concavity of log p makes these outside secant extensions upper bounds. On the interior, the same secant chords are lower bounds for p. Envelope mass (1+e^-1)(dL+dR), true mass ≥(1-e^-1)(dL+dR). Therefore mean number of proposals is at most
    (1+e^-1)/(1-e^-1)=coth(1/2)<2.165.
This bound is independent of beta, A, B. Setup (mode and two knot searches, positive normalizer evaluations) and finite-precision error are separate computational costs. This is a simple sufficient envelope, not an optimal general rejection algorithm. With fixed finite fields, bisection can locate the mode using derivative of (1); log p(t)-log p(m)+1 has one root on each side. For a rigorously implemented sampler, bracket mode and knots, use certified upper/lower normalizer intervals (positive series tail), construct an outward envelope with slack, then refine interval comparison to the uniform acceptance variable. The mathematical ideal sampler has the stated bound; such interval implementation was NOT executed here. One must not treat floating-point samples as exact conditional draws in a certified physical bound.

## 3. Executed implementation pilot

[pair-pilot.mjs](pair-pilot.mjs) is the exact source of the function run in this turn, with deterministic seeded binary64 arithmetic, positive-series normalizers, mode/level bisection, independent rejection draws, sphere conditional angle and vMF y. [PAIR-PILOT.json](PAIR-PILOT.json) stores all 12 fixed field cases, seeds recoverable from code, beta=0,2.299188,4,8,16,64 with zero, aligned, opposing and nonparallel fields. 4096 pairs per case, 49,152 total. The x central envelope proposals per accepted draw averaged 1.54170736, largest case average 1.63256836. Compare four moments t,t²,x·e2,x·y to Simpson one-dimensional integrals using conditional angular means:
    E[x·e2|t]=q(1-t²) u_3(k)/k,
    E[x·y|t]=u_4(r)/r (beta+b t).
Largest sample-mean deviation in its own estimated iid standard errors 2.623619; largest absolute difference of the two quadrature mesh sizes 2048/4096 was 4.78e-15. These are diagnostic finite numerical checks, not guaranteed intervals or a formal joint statistical acceptance. No actual four-dimensional parent-chain data were generated, and the script not separately invoked in Node. The theoretical proposal bound does not depend on the numerical test.

## 4. Apply to the original conditional noise measurement

At a true full two-slice exterior of a conflict-free color, compute A_e,B_e from the original Wilson staples and frozen exterior times (as in COL-09). Sample x'_e from (1) independently for each selected mask e; leave unselected x unchanged. The price c_e is chosen from proved exterior-measurable constants (COL-09,12,15). This is the exact *central marginal* update in the intended conditional product law; sampling x_e conditional on a fixed old y_e would be the wrong marginal. No need to solve the long-column polynomial contraction or run a heatbath mixing chain for this particular two-slice release.

The state W_N is still a true conditional future mean. Exact draws of selected central links do not supply independent conditional future worlds given the resulting full central configuration. Keep the actual parent equilibrium, physical orbit endpoint alignment, future reconditioning and source-relative error budgets. This result removes one concrete local sampling obstacle, not the global nonperturbative response. For raw central observables, exact conditional-mask covariance can be measured directly. For propagated W_N, use the reviewed independent-future difference Gram and legitimate errors. No assertion of a new physical lower or uniform mixing of the full Wilson model.
