# Positive multistage seam ratio and twist orbit compression — T11

Goal: operationalize the single half-cube seed without one exponentially difficult global replica reconnection, using [TWIST-DOMINANCE.md](TWIST-DOMINANCE.md). Related standard methods: Bennett acceptance ratio / bridge sampling, e.g. [Shirts et al.](https://doi.org/10.1103/PhysRevLett.91.140601). This is a concrete measurement contract, not an executed Wilson simulation.

## 1. Ordinary seed on common Haar space

Take two copies of (N,2N,2N,2N) periodic box, probability Haar on all links. Keep the link variables and reconnect their two closing temporal seams into one (2N)^4 box. Temporal seam links connect to the next copy instead of the same copy. Only electric plaquettes crossing the two old seams change; each transverse spatial edge gives a pair of old and new terms. Exactly 3V_transverse pairs. All other factors and measures coincide.

Change one pair at a time, in any frozen order. For SU(2) half-traces in [−1,1], changing a pair changes the exponent by ≤4β in absolute value. Interpolate each pair linearly in the exponent in M=max(1,ceil(4β)) equal increments. The intermediate action need not be a physical reflection-positive Wilson action; it is a strictly positive sampling law on the same Haar variables. Its only purpose is ratio computation. There are J=3V_transverse M elementary stages; neighboring unnormalized densities f_j,f_{j+1} obey |log(f_{j+1}/f_j)|≤1 pointwise. Their normalizations telescope exactly to Q_0=Z((2N)^4)/Z(N,(2N)^3)^2.

## 2. Bounded bridge readout

At one stage define δ(x)=log(f_{j+1}(x)/f_j(x)) and
    A_j=E_j[e^δ/(1+e^δ)],
    B_j=E_{j+1}[1/(1+e^δ)].
Both integrands are in [1/(1+e),e/(1+e)]⊂[1/4,3/4].
Since the unnormalized integrals both equal ∫ f_j f_{j+1}/(f_j+f_{j+1}),
    Z_{j+1}/Z_j=A_j/B_j,
    log Q_0=Σ_j(log A_j−log B_j).
This exact fixed-shift Bennett identity avoids a global area-exponential overlap loss at any one elementary step. It does not solve mixing of the interpolating laws, and the number of stages and statistical precision can still be extremely costly.

If valid simultaneous intervals [a_j^-,a_j^+],[b_j^-,b_j^+] with positive lower endpoints are known, propagate logarithmic intervals by summation, or positive ratio products by exact rational arithmetic. For independent exact samples, Hoeffding union bound with 2J sample means and n draws each gives error≤ε with risk≤4J exp(−2nε²). Clip intervals to the deterministic [1/4,3/4] bounds; log range per mean ≤8ε by mean-value theorem, hence log Q_0 interval width ≤16Jε. Choose ε=δ_goal/(16J) and n≥log(4J/α)/(2ε²), a conservative polynomial-in-J sampling count conditional on exact sampling. Do NOT apply this Hoeffding calculation to correlated, nonstationary Wilson chains. Existing rigorous mixing/conditional integration or a validated bias allowance is separate. For statistical work intervals, state their equilibrium and whole-chain assumptions.

A deterministic alternative is thermodynamic integration of d/dt log Z(t)=E_t Δ, monotone since derivative of E_t Δ is Var_t Δ. For each pair |Δ|≤4β, left/right Riemann sums on an M'-mesh differ by ≤8β/M'. Across all pairs the quadrature error is explicit; the expectation errors and mixing still need payment. Compare bridge and monotone quadrature on one small box before choosing.

## 3. Twist weights can be measured in a positive ensemble

For each geometry Z_-=r Z_0/[8p_0], where p_0=p(w=0)≥1/64 and r=E_p[(-1)^Pf(w)]≥1/8. The exact ratio is
    Q_-=Q_0 · 8 r' p_0²/(r² p'_0).
Obtain intervals for r,p_0 at both shapes and for Q_0, propagate all signs/normalization jointly. The seed threshold is Q_-≥63/64 (or 47/48). No exponentially small sign denominator; absolute ratio accuracy is still demanding. Use positive twist sampling as in [2025 PTEP](https://academic.oup.com/ptep/article/2025/6/063B04/8131510), or estimate 63 relative Z(w)/Z(0) via local plaquette-stack interpolants (one sign flip has |Δ|≤2β, so ceil(2β) fractional stages makes neighbor ratio bounded). The latter does not require a single global twist tunnelling move; mixing remains a separate problem. Never assume a uniformly sampled twist label has probability proportional to Z(w).

### Exact rotation orbit compression

Label w by a 6-bit mask in order 01,02,03,12,13,23. Under permutations of coordinate axes, it is a graph on four vertices; Pf is the parity of perfect matchings. In the full cubic (2N)^4 geometry the S4 orbits number 11. In the half-cube N×(2N)^3, keep the short axis 0 fixed; S3 orbits number 20. Table [TWIST-ORBITS.json](TWIST-ORBITS.json) gives every representative, multiplicity, sign and member. Thus 29 nontrivial relative ratios across the two shapes, not 126, suffice if the measurement uses exact isotropy and the indicated symmetries (10+19=29; 31 representatives total including the two zeros). Check actual orientation transformations; SU(2) center signs are self-inverse. Any anisotropic couplings or boundary selection may invalidate the reduction. Orbit-weighted signed sums must retain multiplicities, not give equal weight per orbit.

## 4. Acceptance experiment

1. Small geometry, β=0 exact: Q_0=Q_-=1, Z_+=8, p_0=1/64, r=1/8; verify seam variable bijection and twist Fourier conventions.
2. Fixed β=2.299188 or other agreed test value, measure Q_0 on first feasible staggered pair; use orbit reduction and stable twist weights to get Q_-.
3. A failed seed is not evidence of gaplessness; check original full trace vs paired trace, measurement uncertainty, physical reference length.
4. A passed finite bare-β seed is valuable for that fixed lattice model. It is NOT a continuum theorem; hold aN(a)→ℓ and prove/validate the same uniform certificate along the actual refining trajectory, then match the original OS state and field words.

The only executed controls in this package are finite algebra/interval toy checks. No physical partition ratio or true seed has been measured.
