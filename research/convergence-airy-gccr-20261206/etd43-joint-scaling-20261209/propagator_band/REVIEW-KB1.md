# KB1: scoped cold review of positive fractional kinetics and the actual G bridge

2026-12-09. Reviewer: the parallel `physical_power` agent, same model/team.
Verdict: **scoped analytic PASS**. This review adds zero research events. It
does not constitute an external-model audit, formal verification, Hartman–Watson
sampling, numerical replay, or physical mass-gap proof.

## Read scope and primary-source verification

Read the complete sibling `closed_cell/POSITIVE-KINETIC-BRIDGE.md`, ETD17 R6,
the relevant ETD18 heat-carrier construction, the ETD40-PKR positive-native
construction scope, and the complete incoming
`ETD43-PHYSICAL-CONDITIONAL-VARIANCE-AND-COLLECTIVE-OBSTRUCTION.md` for scoped
deduplication. Repository search also located the explicit earlier cautions
that positivity of the coordinate kernel of K^(1/2) had not been assumed.

Opened [Hartman's original 1976 article](https://www.numdam.org/article/ASNSP_1976_4_3_2_267_0.pdf)
and read its extracted theorem text, Theorem 1.2 endpoint statement, and the
proof text on printed pp.276–277. The extraction drops several displayed
formulas, so this review does not claim a visual transcription of the scan.
The normalized Bessel formula and the infinite-divisibility endpoint were
cross-checked against primary research papers:

- [Patie, 2009](https://www.numdam.org/article/AIHPB_2009__45_3_667_0.pdf),
  introduction formula (1.1) and Remark 2.7: the finite-endpoint normalized
  Bessel ratio is infinitely divisible, and its endpoint limit is the
  Hartman–Watson law.
- [Jakubowski and Wiśniewolski, 2019](https://d-nb.info/1205725202/34),
  introduction formula (1) and its explicit infinite-divisibility statement.

The common convention there has transform `I_sqrt(2s)(beta)/I0(beta)`.
Rescaling the positive clock gives exactly the sibling's
`I_sqrt(s)(beta)/I0(beta)` under heat multiplier `exp(-t n(n+2))`.
There is no missing factor of two in the subsequent tilt at s=1.

## 1. Fractional positivity is justified by the specific theorem

Exponential tilting of a positive infinitely divisible law preserves
infinite divisibility: tilt each convolution root and multiply its
normalizations. Rational powers and continuity at zero of the limiting
Laplace transform give all alpha>0. Evaluating at `s=n(n+2)` gives exactly
`[I_(n+1)(beta)/I1(beta)]^alpha`.

The positive Bessel-series estimate in (KB.4) is correct: bound the successive
denominator factors by `(m+1)^k` and sum the exponential series. It yields
every polynomially weighted summability assertion for fixed beta and alpha.
Consequently:

- The clock has no mass at zero, by its transform along `n(n+2)->infinity`.
- The mixture expansion is absolutely and uniformly summable.
- Every invariant derivative is summable, so the kernel is smooth.
- Each positive-time heat kernel is strictly positive, and the mixture is a
  strictly positive probability density.

The finite product of these kernels is the actual spectral power K^alpha by
commuting link functional calculus. Restriction to the Gauss space is valid
because the original central link convolution and its powers commute with
the full gauge action. This proves positivity of this particular square root;
the argument never infers pointwise positivity from generic operator
positivity.

The warning about an untruncated heat prefix also checks: any positive
probability convolution remainder would have Fourier operator norms at most
one, but `c_n^alpha exp(t0 n(n+2))` is unbounded for every t0>0 because
`log c_n=-n log n+O_beta(n)`. A fractional Wilson kernel is not a Wilson
kernel with a substituted coupling.

## 2. Perron normalization and Gauss scope

On a finite compact configuration space, M is a bounded strictly positive
gauge-invariant multiplier, and Q is smooth and strictly positive. Thus the
raw A and G kernels are positivity improving and compact. Their unique
positive unit Perron vectors are gauge invariant by covariance and
uniqueness. The raw and physical Perron roots therefore agree.

For V=QM, the formulas
`Omega_A=M Q Omega_G/sqrt(lambda)` and
`Omega_G=Q M Omega_A/sqrt(lambda)` are normalized, not merely proportional:
their norms follow by inserting A=V*V or G=VV*. A common magnetic scalar shift
has to be made in both operators and lambda, as the contract states.

Integrating (KB.6) over the endpoints gives
`M(Z)^2 [Q Omega_G(Z)]^2/lambda=Omega_A(Z)^2`.
Integrating over Z and the opposite endpoint gives `Omega_G(U)^2` using the
G eigenvalue equation. The total mass is one. Symmetry of Q then gives the
conditional iid law (KB.8). All magnetic interactions remain in this exact
law; there is no independent vacuum or independent-link replacement for its
endpoints.

The raw augmentation is a legitimate route to physical source identities:
apply it to gauge-invariant functions, or average the kernels over Gauss.
One should not interpret arbitrary raw coordinate functions as physical
states. The sibling explicitly preserves this restriction. For the periodic
electric-sector setting, the symmetry also preserves the common neutral
Perron vector, so the maps respect all center sectors with the same lambda.

## 3. Full source identity and window map

For a complex f the conditional variance is
`E(|f|^2|Z)-|E(f|Z)|^2`. Conditional iid endpoints yield (KB.9) directly;
centering is unnecessary for the identity and necessary only for the
nonvacuum use. Multiplication by Omega_G identifies the complete weighted
physical L2 space with the original physical Hilbert space, so phases and
linear combinations are retained.

The displayed T is conditional expectation from Z to U under the exact
two-variable marginal, and T* is conditional expectation from U to Z. Direct
substitution of the Perron formulas gives
`T*T=Omega_A^{-1}(A/lambda)Omega_A` and
`TT*=Omega_G^{-1}(G/lambda)Omega_G`.
Thus for fixed theta>0 the corresponding windows are carried bijectively
with singular values in `[sqrt(theta),1]`. T and T* preserve constants and
the true centered subspaces. No source-specific or sector-specific Perron
normalization enters.

## 4. Deduplication and limits

ETD17 supplies the alpha=1 heat mixture; it does not alone justify its square
root. ETD18's correlated heat generators do not prove fractional Wilson
positivity. PKR's native positive compression concerns full actual kernels
and does not supply this missing positive half-kinetic kernel. The incoming
ETD43 conditional-variance report uses A-native stationary pairs/triples,
patch conditional variance, and connected conditional scores. It does not
derive the present G-native positive half-kinetic realization or its exact
A-vacuum latent law.

Accordingly, the specific paid fractional-positivity hypothesis and its
G-source implementation are distinct within this inspected scope. Generic
conditional-expectation algebra, the alpha=1 mixture, and this cold review
do not receive additional novelty credit. The parent owns final event
accounting and any broader literature-priority assessment.

The actual conditional law still contains the unknown Omega_G tilt.
Conditional Jensen cannot discard it to import arbitrary A-window curvature
moments into the G window. No uniform positive lower bound on the centered
conditional variance is obtained. The same subordination idea has an
Abelian counterpart, and the alpha-semigroup of K is not the full physical
time evolution. These limitations are expressly stated in the reviewed file.

## Late concurrent intake: novelty verdict superseded

Later on 2026-12-09, the shared worktree received proof commit
`8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b`, indexed by
`e008ecb38153443593d16f9566e94eccdf619335`:
`ETD43-POSITIVE-BRIDGE-SIGNED-DYNAMICS.md` and its
`root/PK43-1-POSITIVE-FRACTIONAL-WILSON-BRIDGE.md`.
Those files were unavailable in the earlier comparison scope above.

After reading the incoming main report and the complete PK43-1 proof,
**I withdraw the earlier distinct-return novelty verdict for CC3/KB1. It
receives zero new-event credit in this packet.** The incoming result pays
the same Hartman infinite-divisibility input, all fractional Wilson kernels,
full Gauss implementation, true A/G Perron law, and both conditional-variance
directions. Composing its bipartite law through its A marginal gives exactly
KB1's G–A–G triple. The window singular-value statement is a direct
consequence of the same two conditional-expectation identities, not a separate
return. The incoming proof also records the primary source's published
erratum and pays the endpoint limit explicitly.

The scoped analytic correctness PASS above is preserved as a same-team review
and independent reconstruction record. The previous comparison with the
earlier *conditional-variance and collective-obstruction* ETD43 report was
accurate within its narrower scope, but does not establish novelty against
this later, differently named bridge report. No historical proof or earlier
read-scope statement has been erased. See [LATE-INTAKE-DEDUP.md](LATE-INTAKE-DEDUP.md)
for the exact identification and the remaining PB1/PB2/CC1/CC2 verdicts.
