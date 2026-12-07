# Scoped hostile review of ETD14 R4–R6

Date: 2026-12-07. Reviewer task: `/root/actual_source_moments`.
Reviewed file: repository `research/convergence-airy-gccr-20261206/ETD14-MARK-QUOTIENT-BARE-HOLONOMY.md`, shared incoming checkpoint `d88f6f0`.

This is a separate same-team analytical review and adds **zero** ETD cycles. I read the complete R4–R6 proofs and their surrounding scope declarations. I did not retrieve or replay the absent `ETD14_checks.zip`, validate its reported SHA files, run a Lean kernel or simulate an external Fable/Neon review. Search-visible source excerpts in the original report remain search-visible excerpts; the review below checks the self-contained arguments.

## Verdict

- **R4 BARE-MIX: PASS** in its finite original-Wilson, at-most-one-private-link-per-face, retained-source scope.
- **R6 BARE-FISHER: PASS** in its stated fixed-observation and exterior/factorized-source scope, with the exact original score and actual exterior-marginal derivative retained.
- **R5 pointwise source-relative comparison and BS1: PASS in the eligible source scope.** Two source qualifications need to be made explicit before broad composition: (a) an arbitrary nonfactorizing W(R,Y), followed by hiding part of R, does not preserve the stated `(V,Y)` versus V affinity comparison; (b) pure total-parity mass reduction after homologous allocations additionally requires the CMH1 source-invariance/transport hypothesis. Neither qualification invalidates the core normalized bare-path theorem.
- **No class-prior balance or physical spectrum follows.** The report correctly keeps the scalar F, physical source matching, P2 and P3 open.

## R4: all representation modes and exact path geometry

For normalized SU2 Haar and K_r(g)=exp(r Re g)/Z4(r), character integration gives

\[
 \int K_r(g)\chi_d(g)dg=d I_d(r)/I_1(r),
\]

so the Fourier matrix in the dimension-d irrep is `(I_d/I1)I`. For integer j>=1, the positive integral representation of I_j gives `I_(j+1)/I_j=E(cos theta)` under density proportional to exp(r cos theta)sin^(2j)theta. This is in (0,1) for r>0. Thus every nontrivial coefficient is at most I2/I1, not merely a finite truncation.

With A=I2/I1, the exact exponential-family derivative A'=Var(Re g)>=0 and the Riccati identity imply

\[
 A^2+3A/r\le1,
 \qquad A\le e^{-\operatorname{asinh}(3/(2r))}
       \le e^{-3/(2r+3)}.
\]

For r<=6beta this gives q=exp[-1/(4beta+1)]. At r=0 the density is Haar. Translation and inversion preserve the singular values/norm bound. The argument does not require commutation of the translated convolution operators.

The cap estimate is valid with geodesic angle radius a=(1+r)^(-1/2)<=1: sin(theta)>=theta/2 gives Haar cap mass at least a^3/(6pi), while cos(theta)>=1-theta²/2 gives numerator at least exp(r-1/2). Thus `||f||inf<=B_beta` and `||f-1||2<=sqrt(B_beta)` follow. Writing the convolution difference as the first and last centered densities with the middle mean-zero operators yields BM1 by L2 Cauchy–Schwarz. There is no representation-tail assumption hidden in it.

For the coarse path construction, a private i-edge has both endpoint i-coordinates nonzero modulo L, whereas every private j-edge, j!=i, has i-coordinate a multiple of L. Hence a perpendicular private pair cannot share an elementary face. Parallel private paths have transverse separation at least L; successive links on one line do not form the two parallel sides of a plaquette. Distinct path private sets are disjoint. The conditions L>=4, divisible fine periods, and coarse periods>=2 avoid aliasing. Period-one variants are not licensed.

Consequently the conditional independence and product Haar density enclosure are genuine original-law facts. At fixed physical spacing and finite physical box, K is fixed, n≈ell/a and beta=O(log(1/a)); B_beta is polynomial in beta and q^n is superpolynomially small. The claimed limit follows from the displayed finite inequalities. It is not a physical mass statement, and the analogous U1 estimate correctly prevents that inference.

## R5: exact scalar accounting and the two needed source guards

The initial joint comparison is correct:

\[
 l\,d\nu_h^R\,dH^K\le d\nu_h(R,Y)
                  \le u\,d\nu_h^R\,dH^K.
\]

Multiplication by **any common nonnegative W(R,Y)** preserves these unnormalized inequalities. However, after multiplication the weighted reference need not factor in Y or conditionally factor after replacing R by a smaller statistic V(R). The report itself warns against asserting Y-uniformity for general W; that warning must also govern the following affinity sentence.

### Guard 1: hiding R after a nonfactorizing source

The claim that affinities of `(V,Y)` differ from those of V only by l/u is valid for exterior-only/factorized sources in the stated setting, or with the complete R retained and the proper common conditional reference. It does **not** follow for arbitrary W(R,Y) and arbitrary proper subobservation V(R).

Exact positive countercontrol: take two classes h=±, R=h deterministic in class h, Y uniform on {±} independent of R, and V constant. Initially k≡1, so l=u=1. Use the common strictly positive source

\[
 W_\epsilon(R,Y)=1_{Y=R}+\epsilon1_{Y\ne R},\quad0<\epsilon<1.
\]

After weighting, the two normalized Y laws have affinity `2sqrt(epsilon)/(1+epsilon)`, whereas the V laws have affinity1. Thus the claimed comparison at l/u=1 is false under this broad source reading. This is a countercontrol to the composition inference, not to BM1 or to the source-relative RN inequality.

With exterior-only source, the actual conditional Y density given V remains between l and u. Consequently `l A_V<=A_(V,Y)<=A_V` (and the normalized analogue) holds directly. For factorized W_ext(R)W_Y(Y), the conservative l/u comparison follows after normalizing the common Y reference. General W requires keeping its weighted conditional reference rather than replacing it by Haar or the V marginal.

The displayed BS1 is valid for the unweighted/exterior-source two-class observation. It keeps the true masses:

\[
 \mathcal A_Y=\operatorname{sech}(F/2)a_Y.
\]

Therefore proving a_Y→1 only pays the observation-dependent cost. It leaves log cosh(F/2), which may be arbitrarily large. A further common Y-only source may be treated with the corresponding weighted reference and normalization bounds; its masses must again be retained.

### Guard 2: homologous allocations and source invariance

The assertion that `Z(m_1,...,m_K)` depends only on total parity is the CMH1 change-of-variables identity. It needs the source to be invariant under those center changes, or to be explicitly transported with them. An arbitrary exterior-only source W_ext(R) is eligible for BM1/BF1 but may change under relocation of the twist stacks. It therefore does not automatically justify the pure total-parity scalar formula. Under CMH1's correct source hypothesis, that formula is exact and the high-order scalar term cannot be placed in S_adj.

The nonconstant coarse-link Walsh estimate follows from the pointwise log-density bound and Parseval on the K ordinary center bits. It never includes a pure twist-label coefficient in its harmless zero row. This is consistent with AM2's private-coboundary collapse and with OM3's original-Wilson scalar countercontrol.

## R6: original-score derivative, constants and source coverage

The private density derivative is exactly

\[
 \partial_s f_e=(H'_e\cdot U-E[H'_e\cdot U])f_e.
\]

Its mean is zero, its L1 norm is at most2||H'_e|| and its L2 norm at most2||H'_e||sqrt(B_beta). This remains valid through H_e=0; no derivative of the radial norm is needed there. The incidence condition gives `sum_e||H'_e||<=A`; faces touching no private link still contribute through the exterior score and have not been discarded.

In a differentiated path convolution, an endpoint derivative leaves n−2 undifferentiated contracting middle factors; an interior derivative has L2-operator norm bounded by its L1 norm and leaves n−3 contracting factors. Replacing the stronger endpoint estimate by the common q^(n−3) bound is safe. Product differentiation across K paths yields exactly the report's first term in H_*.

The essential second term is also correct: for the actual normalized exterior marginal,

\[
 \partial_s\log\nu_s(R)=E[X_s\mid R]-EX_s,\qquad |\cdot|\le2A.
\]

Its integral is zero, so it acts on `k_s-1`. This gives2A epsilon. Omitting this term would lose the original law. No surrogate effective-action derivative is used.

Since Haar^K has mass1 and p_s>=l,

\[
 I_Y(s)=\int (\partial_s p_s)^2/p_s\le H_*^2/l.
\]

The half-length on [-1,1] is consequently <=H_*/sqrt(l), with the interval length and one-half normalization correctly accounted for. The polynomial A,K and logarithmic beta scaling cannot defeat exp[-n/(4beta+1)] in the stated fixed-physical or stronger mesoscopic windows.

For a further fixed nonnegative Y-only source, the normalized score is `p'_s/p_s` minus its weighted mean, hence its absolute value is at most2H_*/l and the reported half-length <=2H_*/l is valid. This covers arbitrary nonnegative Y tilts with finite positive mass, and measurable gauge-invariant functions of Y inherit data processing. It does not cover arbitrary private-dependent or nonfactorizing source observables. Nor does nonnegative Y-source coverage establish density of the required signed physical source algebra, Perron/neutral spectral matching, or absence of rare modes outside Y.

## Integration with OM3 and R10

ETD14 proves a much stronger and more geometrically relevant normalized forgetfulness result than the local OM examples: actual bare path observations Haarize at fixed physical spacing, even through the interpolation. OM3 explains why this is still consistent with total common affinity tending to zero through scalar imbalance. R10's original-law private control functions can certify response refunds on less trivial finite observations, while ETD14 pays an all-mode refund for this particularly forgetful raw observation.

The shared next input remains actual **marked scalar or physical coarse connected response**, with correct sources, admissible global twist geometry and continuum field matching. No amount of improvement to normalized bare-line Fisher constants alone pays that input. Retain both quantitative gains and the explicit source guards, and leave physical P1/P2/P3 open.
