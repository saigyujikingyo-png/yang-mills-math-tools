# SP3 — interacting Wilson source coercivity without independent links

Status: **PROVED-DRAFT**. This supplies a previously missing actual-law input
to ETD30B W4; its generic source-matrix adapter is inherited, not recounted.

## Theorem SP3.1

Let mu be the original finite four-dimensional Wilson measure on periods at
least four, with nonnegative plaquette couplings and any fixed center twist or
any prior mixture of such twists. Arbitrary other original links may be frozen.
Let S be a set of unfrozen original links. The scalar source F depends only on
these links, is the same function in every twist class, and has degree at most
L_e in the quaternion coordinates of link e. Set

\[
b_e=\sum_{p\ni e}\beta_p,\quad
\alpha_e=c_{L_e}(1+b_e)^{-2L_e},\quad
a_S=\prod_{e\in S}\alpha_e,\quad D_S=\prod_{e\in S}d_{L_e}.
\]

Then for every complex coefficient vector in the entire tensor space,

\[
\boxed{E_\mu|F|^2\ge a_S\|F\|_{L^2(\mathrm{Haar}^S)}^2,\qquad
\frac{|F(U)|^2}{E_\mu|F|^2}\le R_S:=D_S/a_S.}\tag{SP3.1}
\]

The second statement assumes F is nonzero. In a Haar-orthonormal tensor basis,
the first statement is the actual full matrix inequality G_mu>=a_S I, not just
a bound for individual basis functions. The same conclusion holds for every
subspace, including gauge-invariant finite spin-network spans.

## Proof retaining the original common law throughout

Write H_e for the operation of integrating the argument e against independent
probability Haar, and C_e for conditional expectation in the **original** law
given every other original variable and all twist labels. For any squared
degree-L_e polynomial, SP2 gives pointwise

\[
C_e|f|^2\ge\alpha_e H_e|f|^2,
\]

because its true conditional field has norm at most b_e. This remains true for
positive sums or integrals of such squares with coefficients measurable in
the complement. Suppose a subset A of links has already been Haar-integrated.
The function H_A|F|^2 is exactly such an integral of squares as a function of
any e outside A. Hence, using the tower property for C_e,

\[
E_\mu H_A|F|^2
=E_\mu C_eH_A|F|^2
\ge\alpha_e E_\mu H_{A\cup\{e\}}|F|^2.
\tag{SP3.2}
\]

Iterate (SP3.2). At no stage is a conditional of an integrated marginal
mistaken for a single-link heatbath; every C_e still belongs to the original
interacting measure. At the last step H_S|F|^2 is the deterministic Haar norm.
This proves the first inequality. It applies separately to every twist and
therefore also to their actual normalized mixture.

For the full finite tensor space the Haar reproducing diagonal is D_S.
This follows from invariance of the full polynomial space under left
translations and from its integral equaling the dimension. Thus
|F(U)|^2<=D_S||F||_Haar^2 by Cauchy--Schwarz, proving the second inequality.
Equivalently the actual Christoffel envelope is at most D_S/a_S. QED.

## Quantitative improvement and source contract

At isotropic coupling b_e=6 beta,

\[
\log R_S=\sum_{e\in S}\log(d_{L_e}/c_{L_e})
             +2\Big(\sum_{e\in S}L_e\Big)\log(1+6\beta).
\tag{SP3.3}
\]

For bounded degrees this is O(|S| log beta), replacing the earlier
O(beta |S|) exponent from a minimum-density comparison. It is uniform in
every frozen exterior, but only when the entire source support is counted.
Arbitrary unpriced exterior coefficient functions, twist-dependent sources,
hard restrictions, source-weighted heatbaths, or arbitrary effective endpoint
laws are not included. Conditioning on an exterior lets coefficients depend
on that fixed exterior; a global supremum estimate for such variable
coefficients requires also controlling their outside norm. Merely saying
that a source is a polynomial in some selected links does not pay this price.

For legal exterior sources, this estimate leaves the interior band kernels
unchanged. For an internal source the algebraic lower bound still holds for
its normalization, but the old source-free band kernel itself changes. SP4
addresses that distinct obstruction.

## Targeted source distillation

[S5] M. Luescher and P. Weisz, *Locality and exponential error reduction in
numerical lattice gauge theory*, hep-lat/0108014v1,
https://arxiv.org/pdf/hep-lat/0108014, Sections 3.2--3.3, (3.6)--(3.9).
Read the normalized sublattice expectation and hierarchical conditional
integration. Its normalized-conditional mechanism motivates keeping C_e in
the original law; it supplies no independent-link assumption and no
four-dimensional mass-gap theorem.

[S6] A. Cohen and G. Migliorati, *Optimal weighted least-squares methods*,
SMAI J. Comput. Math. 3 (2017), 181--203,
https://numdam.org/item/10.5802/smai-jcm.24.pdf, Section 2.2, (2.6)--(2.7).
Read the basis-independent squared-basis sum, its dimension integral, and the
distinction between the original and deliberately changed sampling measures.
We keep the actual Wilson measure. The original conditional positive-form
iteration above supplies the new quantitative Gram input, while the
Christoffel-envelope interpretation is inherited also from ETD30B W4.

The version-suffixed arXiv requests initially failed; the unsuffixed Wilson
PDF (whose printed identifier is v1) and the published mathematics PDF were
then read successfully. A failed fetch is not recorded as a read.
