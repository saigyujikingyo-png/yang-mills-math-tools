# Scoped cold review of AM2 / AM3

Reviewer task: `/root/actual_source_moments`, 2026-12-07. This is a separate same-team analytical review, not an external Fable/Neon/Lean audit. Review/replay counts as zero ETD cycles.

Read in full: `AM2-RETURN.md`, `AM3-RETURN.md`, `am_checks.py` from `/actual-star-work`. Verdict: **PASS within the displayed original finite Wilson and eligible-source scope**, subject to the guards below. No physical gate promotion.

## Independent derivation checks

1. **One-face contrast.** Write F(r)=log int exp(r u0)du. Haar symmetry gives F'>=0 for r>=0 and F''=Var(u0)>=0. At fixed |h|, differentiation in the cosine between h and the marked staple makes the half-log contrast monotone. Its aligned magnitude is [F(r+beta)−F(|r−beta|)]/2. For r>=beta its r derivative is [F'(r+beta)−F'(r−beta)]/2>=0; for r<beta it is [F'(r+beta)+F'(beta−r)]/2>=0. Thus the sharp H_beta bound at r=5beta is valid, including h=0 and r=beta by continuity.

2. **Exact Haar factorization.** STAR1's one-private-edge-per-face property ensures that no Wilson factor contains two integrated links. Every integrated link has six incident factors, including temporal twists; their sum is linear in its quaternion. Therefore Haar integration is a true product of conditional star factors, not an independent replacement of the exterior. Source H must be retained-link measurable. An internal source can destroy this factorization.

3. **One mark per private star.** Only private links in directions2 or3 can meet a23-face. Such a link meets two23-faces whose base locations differ by one in the other coordinate. With all sides even and chosen stack positions both even, at most one of those faces is marked. Distinct positive links at period2 remain distinct; no one-site lattice claim is used. Hence all mark dependence after integration is singleton, and each full stack field is a sum of N0*N1 such contributions.

4. **Topology and source.** A stack contains every x0,x1 plaquette at a fixed (x2,x3). It is closed. Relocation by 2/3-link center changes independent of x0,x1 changes only23-faces, preserving every temporal k. Full integration gives allocation dependence only through total parity. This uses changes on retained links as well as private ones. A source depending only on retained SO3 links and k is invariant and survives. Arbitrary fundamental boundary observables or general physical sources need a separate transformation argument.

5. **Common scalar and neutral sum.** Factoring each positive pair as its geometric mean times exp(h s) retains all original scalar weights in W0. Summation of marks gives the actual outer weight W0*product(2cosh h). There are 2^(K−1) allocations of each total parity, so the conditional product parity equals (Z(k,0)−Z(k,1))/(Z(k,0)+Z(k,1)) after averaging. Taking absolute values yields r^K without any RP assumption. A sum over k with the same nonnegative coefficients on both m sectors remains a positive weighted average. This includes the neutral temporal projector. It does not include a signed electric projector by this argument alone.

6. **Compatibility with AM2.** AM2's private-only changes fix Q pointwise and force a full K-mark interaction. AM3's relocation acts on retained Q. Thus it avoids, rather than contradicts, the premise of AM2. Singleton fairness from private-only moves remains an invalid replacement for total parity control.

7. **Finite certificate.** For A=4 and R=Z4(6beta)/Z4(4beta), tanh(AH)=(R^4−1)/(R^4+1). The code encloses R upward using a positive Bessel tail, then compares its Kth power to1/40000 using exact integers. Its printed high-precision Decimal value is a display; the separate outward_display_upper is the advertised rigorous decimal bound. The algebraic certificate accepts the stated four finite anisotropic boxes.

## Required scope guards

- The actual plaquette coupling is isotropic, but the box shape2×2×n×n is anisotropic. The estimate is not an isotropic physical-scale RG certificate.
- This is one exact bare-link decimation. No effective Wilson action with a fitted beta is assumed, and no lattice-spacing enlargement is certified.
- A=N0*N1 is an extensive full-stack area. In isotropic n^4, K=n²/4 while r=tanh(n²H_beta), so K(−log r) tends to0 at every fixed beta>0. This sufficient upper bound tends to1.
- U1 has the same topology and Haar argument with I0 instead of2I1/r. Its applicability is a useful countercontrol, not a contradiction with the four-dimensional Coulomb phase.
- P2 neutral spectrum, source coverage beyond the displayed invariant class, fixed positive physical time and P3 continuum remain OPEN.

The independent checker run is saved as `AM-COLD-REPLAY.json`; it verifies the encoded face incidence, closed cochains and relocation, then the rational finite bounds. This replay does not prove arbitrary-lattice assertions by exhaustive sampling; those assertions are supported by the analytical incidence and change-of-variable arguments above.
