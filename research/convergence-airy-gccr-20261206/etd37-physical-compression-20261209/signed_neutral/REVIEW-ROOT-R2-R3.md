# Scoped same-team cold review of root R2 and R3

2026-12-09. Reviewer: `signed_neutral37`, same model/team. This is not an
outside independent-model or human review and adds no research events.
Read the full `root/ABELIAN-EXCHANGE-SIGN.md`,
`root/MATCHING-LOCK-MASSIVE.md`, the incoming normalization contract in
`root/PHYSICAL-EXCHANGE.md`, and inherited
`etd34-physical-message-20261208/topological_source/TS4-DIAGONAL-SPECTRAL-SEPARATION.md`.
This review rederives the displayed algebra; no additional external
literature read or root checker replay is claimed here.

## R2: continuous Abelian exchange-sign control

**No blocking issue found.** Ordinary U(1) Gauss constraints on the four
oriented edges leave one integer Fourier label. Orientation reversals
change its sign, which does not change \(I_{|n|}/I_0\). Thus the full
physical kinetic multiplier is exactly its fourth power. Convolution
of four positive normalized Wilson densities is strictly positive; its
absolutely convergent Fourier expansion has positive coefficients.
Therefore \(d=k(0)>c=k(2\pi/3)=k(4\pi/3)>0\) for every \(\beta>0\),
with strictness already supplied by the \(n=1\) term.

For pairs \((0,1),(0,2),(1,2)\), the three displayed two-by-two
determinants are respectively \(c(d-c),-c(d-c),c(d-c)\). Their cycle
product is \(-[c(d-c)]^3\). Each occurrence of an endpoint magnetic,
Perron or legal cap factor appears as a positive common multiplier in
the two determinant terms, so it cannot change this sign. The quotient
kernel has a further factor \(1/2\) per edge, hence a positive
\(1/8\) in the product; it does not remove the negative cycle.

Changing a representative reverses all incident signed edges, so it
flips two factors in this triangle. This is a permutation-section
effect, not a physical gauge-coordinate issue. Nonzero continuous
minors remain nonzero on small open neighborhoods. The genuine
positive kernel and Perron density give positive finite-parameter
weight there. No lower bound uniform in beta, actual source-Gram
reserve or typical weak-coupling occupation follows, as the report
correctly says.

This is a stronger scope control than an arbitrary three-state matrix
or a raw gauge-coordinate swap: the entire example is continuous and
Gauss reduced with commuting physical U(1) holonomies and its original
magnetic face. It does not refute R1's exact signed norm identity.

## R3: normalization and Gaussian affinity

**No blocking issue found.** Under the standard Gaussian vacuum law,
the normalized Mehler kernel is the displayed \(p_\rho\), and the
complete tensor Hermites have eigenvalues \(\rho^{|\alpha|}\).
Thus the centered norm is \(\rho\) for every finite dimension.
For \(-\Delta+|x|^2\), the gap is 2 and the rescaled vacuum coordinate
has standard Gaussian law, so \(\rho=e^{-2t}\) is consistent.

On the **ordered** four-endpoint law,
\[
 \log(a/b)=\frac{\rho}{1-\rho^2}
   (x_1-x_2)\cdot(y_1-y_2)
 =\frac{2\rho}{1-\rho^2}u\cdot v.
\]
The posterior is therefore precisely the stated hyperbolic tangent.
The sum coordinates have the same normalized correlated Gaussian law
for both matchings and integrate to one. The difference laws have
covariance \(\Sigma_\pm\), determinants
\((1-\rho^2)^d\), and the displayed square-root density product with
respect to Lebesgue measure. Its integral is
\((1-\rho^2)^{d/2}\), confirming the factor, exponent and all
normalizations.

With mixture density \((a+b)/2\), direct integration gives
\(1-\mathbb E|\xi|=\int\min(a,b)\) and
\(\mathbb E(1-\xi^2)=\int2ab/(a+b)\). Both integrands are bounded
by \(\sqrt{ab}\). Markov's inequality applied to \(1-|\xi|\) gives
the stated typical-lock probability bound. All these integrands are
invariant under ordering changes, so their ordered expectations equal
the quotient \(\Gamma_d\) expectations.

### Minor wording clarification sent to root

The individual \(a,b\) have mass one on ordered
\(\gamma_d^{\otimes4}\). Once arbitrary representatives of unordered
pairs are selected, the separate \(a,b\) integrals against
\(\bar\pi\otimes\bar\pi\) need not each equal one; their half-sum
does. R3 performs its integral on the ordered law and then descends
invariant quantities, which is correct. An explicit sentence about
that distinction prevents a reader from importing individual quotient
normalizations that R1 does not assert. This is a clarification, not a
change to the computed affinity or estimates.

## Deduplication against TS4

TS4 fixes a massive oscillator and takes a **rare-coordinate essential
supremum** of a one-slice odd/even heat-diagonal ratio. Its compact
control also localizes a source on a rare orbit. R3 instead fixes the
massive transfer ratio, increases the number of ordinary physical
modes, and proves a **typical-law** concentration of global replica
matching from an exact product affinity. R3's signed operator norm
remains \(\rho\) on the complete source space. This new typical
matching calculation and its relevant law are not the TS4 supremum
counterexample; the shared massive-model warning alone receives no
novelty credit.

Both reports retain the required conclusion: negative exchange cycles
and global matching uncertainty are insufficient as physical
mechanisms on their own. They neither prove nor disprove the actual
four-dimensional non-Abelian spectral contraction.
