# SP4 — exact internal source messages and failure of source-free positivity

Status: **PROVED-DRAFT**. Conditional independence is used only for an actual
private-link set: every original plaquette contains at most one integrated
link. This does not assert independence of arbitrary Wilson links.

## Exact finite matrix message, including every interference term

Fix the complement z, all other labels, and a target class m. Suppose P is a
private-link set, the complete variable-dependent Wilson action is
sum_e H_(e,m)(z) dot u_e, and all remaining factors are C_m(z). Expand a common
finite source in probability-Haar orthonormal tensor coefficients,

\[
F(u,z)=\Phi_P(u)c(z),\qquad
G_{m,P}(z)=\bigotimes_{e\in P}G_{H_{e,m}(z),L_e}.
\]

Exact integration of the **square source** gives

\[
\boxed{K_m^F(z)=C_m(z)\prod_{e\in P}F_0(h_{e,m}(z))
                  \;c(z)^*G_{m,P}(z)c(z).}\tag{SP4.1}
\]

The source itself need not factor across the private links. Its cross terms
are the off-diagonal entries of this positive matrix, not independent source
draws or a product of scalar source norms. Gauge changes rotate the tensor
basis and coefficients compatibly, leaving this quadratic form invariant.
All class scalars C_m and all radial F0 factors remain in the formula.

At isotropic coupling, write a_P and D_P as in SP3. Since the full Haar
reproducing diagonal is D_P, the matrix satisfies

\[
a_PI\preceq G_{m,P}(z)\preceq D_PI.
\]

If the original source is target-independent, its coefficient vector is the
same at a fixed complement z in both classes. Wherever c(z) is nonzero,

\[
\left|\log\frac{K_0^F/K_1^F}{K_0/K_1}\right|
\le\log(D_P/a_P).
\tag{SP4.2}
\]

On a common zero-source fiber both kernels vanish, and no log ratio is
assigned. Formula (SP4.2) is a source-induced *increment* in log odds; it
neither cancels nor bounds the unsourced class scalar itself.

## The old nonnegative Gram response does not survive arbitrary internal sources

For one six-staple star, let h=|H|, L=2 beta+4 lambda. With a source independent
of lambda the exact normalized relative action is

\[
\psi^F=\log F_0(L)-\log F_0(h)-\log M_H,
\quad M_H=E_H|F|^2,
\quad R^F=R-\partial_\lambda\log M_H.
\tag{SP4.3}
\]

The extra term cannot be omitted just because M_H has a controlled magnitude.
Here is an actual original-Wilson conditional counterexample. Freeze the
complement flat and untwisted, so all six corrected staples are I. Every
original plaquette is retained, h=L, and the staple Gram mismatch D is zero.
Choose the gauge-invariant original source F=1+Re U_p for one of the two
longitudinal plaquettes through the integrated link. Its frozen expression
is 1+u_0. It does not depend on the coupling parameter. Then

\[
M(h)=E_h(1+u_0)^2=2+2A(h)-3A(h)/h,
\qquad R^F=-4M'(h)/M(h)<0.
\tag{SP4.4}
\]

Strict positivity of M'(h)=Cov_h(u_0,(1+u_0)^2) follows from the independent
copy covariance formula: both functions are increasing, nonconstant on a
continuous full-support law. At h=0, M=5/4, M'=1/2, so R^F=-8/5.
Thus both the inherited claim R^F>=0 and any bound |R^F|<=C D would be false
for this legitimate internal source, even though SP3 pays its normalization.
The source-free ETD27 inequalities remain valid under their original source
hypotheses; they are not refuted.

## Targeted source distillation

[S7] P. W. Stephenson, *Breaking of the adjoint string in 2+1 dimensions*,
hep-lat/9902002v3, https://arxiv.org/pdf/hep-lat/9902002, page 6 of the PDF,
equations (12)--(13) and the adjoining fundamental/adjoint distinction.
Read the explicit exact SU(2) multihit integral for links sharing no plaquette,
including the warning that the operator representation changes what is
averaged. The paper's three-dimensional dynamics and numerical spectrum are
not imported. Distilled mechanism: integrate the entire inserted operator,
not just its mean fundamental link. SP4.1 is the positive quadratic version
for the actual four-dimensional private-star geometry, and SP4.4 supplies a
new continuous source-response regression gate.
