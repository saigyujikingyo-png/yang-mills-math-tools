# Actual row-loss workstream: timestamped obstacles

Base: 2585ba1ca1a4ca6edbe2f1004f3b335e1f423bc8.

## RO1 (recorded before retrieval, 2026-12-08 ordered tool-event record)
ETD30 one-step row quantiles discard access from a low-loss row to a high-loss row. Direct multiplication of C_i=|T_i^*T_i| is not justified across different slice spaces. Need a mathematically legal way to use repeated *auxiliary* actual route dynamics without changing the original band kernel or claiming auxiliary time is physical time. Trigger: unjustified composition/normalization. Search: killed-chain survival and Feynman--Kac, with source-restricted moment interpolation.

## RO1 return / RO2 trigger (2026-12-08 ordered tool-event record, before RO2 retrieval)
For actual D=Q*Q, B=T*T, C=|B| and a=|B|/D, C^n is exactly the edge Feynman--Kac kernel along the original stationary D-chain. The spectral measure of B gives ||Tf||² <= ||f||^(2-2/n) <|f|,C^n|f|>^(1/n) for n>=1. This is an auxiliary certificate for one band; no physical time or cross-space composition claim.
Obstacle: replacing the endpoint test by 1 gives stationary survival S_n, but this may be *less* useful after taking the required nth root. Need an all-n lower bound instead of hoping that auxiliary iterations amplify mean loss. Search: Blakley--Roy/path homomorphism inequalities, stationary edge-product survival.

## RO2 return / RO3 trigger (2026-12-08 ordered tool-event record, before RO3 retrieval)
For symmetric nonnegative C, h=C1 and s=integral h, the degree-biased stationary chain C/h gives S_n >= s^n by Jensen and convexity of h log h. Consequently S_n^(1/n)>=1-delta for EVERY auxiliary n: the averaged survival certificate cannot improve the one-step constant-marker estimate. In the inherited actual short-band regime delta is exponentially small, so increasing auxiliary route repetitions cannot create a strong per-physical-band reserve through this method.
Obstacle: meaningful progress must use how loss and access interact at specific rows rather than average survival. Existing row quantile cannot exploit access to loss; existing WPI asks for a separate even mixing input. Seek a *killed* isoperimetric profile combining actual escape and actual signed loss, tolerating sets of small mass. Search: Dirichlet/killed Cheeger coarea proof, weak spectral profiles.

## RO3 return / RO4 trigger (2026-12-08 ordered tool-event record, before proof retrieval)
Adapt the coarea/Cauchy--Schwarz proof in Goel--Montenegro--Tetali Lemma 2.4 to actual C=|B| with cemetery killing d=1-C1. Let h_r inf [C(A,A^c)+integral_A d]/pi(A) over pi(A)>r. For 0<=g<=1, m=||g||², E_C(g)>=h_r² (m-r)_+²/(2m), hence the original signed one-step ||Tf||² has the same bound with g=|f|. This requires no separate even Poincare inequality; access and killing occur in a single actual isoperimetric profile.
Obstacle: taking A=whole slice proves h_r<=delta. Worse, a valid joint-law triangle incidence kernel has delta=0 but ||T||²=3/4: absolute B can erase the very phase frustration we want. Signed Cheeger paper was discovered in RO3 search, but not its proof read or imported. Trigger now is a concrete positive-law phase-loss counterexample. Retrieve its signed coarea/threshold proof and adapt to continuous actual slice, cemetery and bounded-source exceptional mass.

## RO4 return / RO5 trigger (2026-12-08 ordered tool-event record, before RO5 retrieval)
For B=C sigma with C=|B|, define the signed killed perimeter of (A,epsilon) as C(A,A^c)+integral_A d+integral_(A x A) C 1_{epsilon(y) != sigma(y,z)epsilon(z)}. Coarea with sign(f) and levels |f|², plus Cauchy--Schwarz, proves E_B(f)>=h_sigma,r²(m-r)_+²/(2m). This preserves phase frustration and gives a bounded marker floor 2r with reserve h_sigma,r²/2. Exact triangle joint law (strictly positive after epsilon smoothing) has delta=2epsilon-epsilon² but ||T||²=3(1-epsilon)²/4; hence phase profile is quantitatively distinct.
Obstacle: an infimum over every measurable signed cut is not yet checkable Wilson occupation. Need explicit real-law negative-cycle flows whose marginal congestion is controlled, paying normalization for unequal route lengths. Search: frustration-index cycle covers, cycle packing duality and canonical-path congestion. Avoid unnormalized trace cycles and fictitious independent endpoints.
