# PM4 — Positive Haar evaluation of even residual moments

**ETD40-PKR; PROVED-DRAFT, conditional on certified kernel integration.** Historical packet name ETD39 is preserved. This is an actual physical Wilson evaluation interface, not a proof of a uniform spectral gap or of cheap integration.

## 1. The same exact physical cut

Let \(L=A^N\) be the full actual isotropic Wilson block on the Gauss-invariant spatial Hilbert space, with \(N\) even when midpoint columns are used and physical duration \(t=Na>0\). All spatial magnetic plaquettes, original temporal couplings, eight electric sectors and the true Perron normalization remain those of the original model. Let

\[
F=VV^*\le L,\qquad E=L-F\ge0. \tag{PM4.1}
\]

For example PK1 gives \(V=L_XT^{-1/2}\) after quotienting exact landmark null vectors, with \(T=(L(x_i,x_j))\). Full center orbits ensure that \(F\) commutes with the electric center group. The same formulas apply to the certified ridge cut after absorbing its finite positive coefficient inverse into \(V\). Nothing below constructs a new cut from approximate columns.

For \(j\ge1\), let \(B_j=V^*L^{j-1}V\), and retain the noncommuting PM2 recursion

\[
R_0=I,\qquad R_n=-\sum_{j=1}^n B_jR_{n-j}. \tag{PM4.2}
\]

The matrix order in this formula is essential.

## 2. Resolvent proof on the complete space

For sufficiently small complex \(z\), both \(I-zL\) and \(I-zE\) are boundedly invertible by their convergent Neumann series. Put

\[
D(z)=I+zV^*(I-zL)^{-1}V
    =I+\sum_{j\ge1}z^jB_j.
\]

Then \(D(0)=I\), so \(D^{-1}(z)=\sum_{n\ge0}z^nR_n\) near zero. Multiplication verifies the finite-rank resolvent identity directly on the infinite-dimensional physical Hilbert space:

\[
(I-zE)^{-1}
=(I-zL)^{-1}
-z(I-zL)^{-1}V D(z)^{-1}V^*(I-zL)^{-1}. \tag{PM4.3}
\]

This does not rely on a finite-dimensional determinant criterion for infinite-dimensional invertibility. All inverses already exist near zero. Comparing norm-convergent coefficients gives, for every integer \(q\ge1\),

\[
\boxed{
E^q=L^q-\sum_{\substack{a,b,c\ge0\\a+b+c=q-1}}
          L^aVR_bV^*L^c .}
\tag{PM4.4}
\]

For \(q=2\), the correction is
\(-LVV^*-VV^*L+V(V^*V)V^*\), as required by the noncommuting square. There are \(q(q+1)/2\) correction terms, after the \(R_b\) have been constructed; no exponential enumeration of words is used.

## 3. A positive integral with shorter primitive propagators

Let \(\mathcal X=SU(2)^{E_s}\) carry the full product probability Haar measure. Extend the physical operator by zero on the orthogonal complement of the Gauss-invariant subspace. Its exact Gauss-averaged continuous kernel remains the appropriate kernel on \(\mathcal X\). Define \(\mathcal E_q(x,y)\) as the kernel on the right side of (PM4.4). Since \(L\) is trace class at finite lattice size and \(F\) is finite rank, \(E^q\) is Hilbert–Schmidt. Parseval yields

\[
\boxed{
\operatorname{Tr}_{\rm phys}E^{2q}
=\|E^q\|_{\rm HS}^2
=\int_{\mathcal X^2}|\mathcal E_q(x,y)|^2\,dx\,dy.}
\tag{PM4.5}
\]

The added nonphysical space contributes only zero eigenvalues. The integral covers the full neutral space and all charged sectors together; it does not divide by a sector mass. The residual kernel or its power may take either sign: only its absolute square is the nonnegative integration weight. It is not declared a Markov transition kernel.

For exact native columns,

\[
(L^aV)(x)=L^{a+1}(x,X)T^{-1/2},\qquad
B_j=T^{-1/2}G_{j+1}T^{-1/2},\quad
(G_k)_{ij}=L^k(x_i,x_j).
\]

Since \(a,c\le q-1\) and only \(R_b\), \(b\le q-1\), occur, every primitive Wilson propagator in (PM4.4) has time at most \(qt\). The direct PM2 formula for the \(2q\)-th moment asks for node kernels through \((2q+1)t\). Thus the two-endpoint representation reduces the **longest separately evaluated primitive kernel**, with exact Gauss and magnetic factors retained.

This is not a reduction of the total path-integral dimension or an unconditional complexity theorem. The final double Haar integral composes two residual powers and still represents a \(2q\)-th moment. If one evaluates its norms by composing kernels or traces, the longer-time work returns. The shorter-time statement applies when these two-endpoint integrals are certified directly. It is a choice between two explicit evaluation architectures.

## 4. A complete deterministic evaluation-error budget

Suppose \(\widehat{\mathcal E}_q\) is a square-integrable approximation to the exact kernel in (PM4.4), with a proved bound

\[
\|\mathcal E_q-\widehat{\mathcal E}_q\|_{L^2(\mathcal X^2)}
\le\epsilon_q.
\]

Suppose a validated positive integration procedure returns

\[
I_+\ge\int|\widehat{\mathcal E}_q(x,y)|^2\,dx\,dy,\qquad I_+\ge0.
\]

Then the triangle inequality gives the complete residual enclosure

\[
\boxed{
\|E\|\le(\operatorname{Tr}E^{2q})^{1/(2q)}
\le\big(\sqrt{I_+}+\epsilon_q\big)^{1/q}
=:\tau_{2q,+}.}
\tag{PM4.6}
\]

For explicit inputs set \(U_a=L^aV\), and suppose

\[
\|U_a\|_{\rm HS}\le u_a,\quad
\|\widehat U_a-U_a\|_{\rm HS}\le d_a,\quad
\|R_b\|\le r_b,\quad
\|\widehat R_b-R_b\|\le e_b,
\]

together with a Hilbert–Schmidt error \(\kappa_q\) for the approximation of \(L^q\). Finite-column Hilbert–Schmidt norms mean the sum of squared original Haar \(L^2\) column norms followed by a square root, with all column interference retained in the constructed kernel. Let

\[
\widehat E_q=\widehat L_q-
\sum_{a+b+c=q-1}\widehat U_a\widehat R_b\widehat U_c^* .
\]

Telescoping each term and using \(\|UW^*\|_{\rm HS}\le
\|U\|_{\rm HS}\|W\|_{\rm HS}\) gives the sufficient budget

\[
\boxed{\epsilon_q=
\kappa_q+\sum_{a+b+c=q-1}\left[
d_a r_bu_c+
(u_a+d_a)e_bu_c+
(u_a+d_a)(r_b+e_b)d_c
\right].}
\tag{PM4.7}
\]

For \(b=0\), use \(r_0=1,e_0=0\). The coefficient errors \(e_b\) can be obtained from PM2's noncommuting recursion majorants. Errors in finite inverses, square roots or their nonsymmetric similar representations must be included; a small landmark Gram eigenvalue is not silently ignored. The norms \(u_a,d_a,\kappa_q\) may be certified by direct Haar integrations of the displayed shorter-time functions. Computing them instead from longer-time Gram identities is legal but forfeits the shorter primitive-time claim.

PK4's warning remains intact. An \(L^2\) error in columns does **not** establish a positive order relation for an approximate cut. Here \(F\le L\) is exact or separately admitted first; the \(L^2\) error only bounds evaluation of its already-defined power. Thus no unproved source-energy admission is used.

## 5. What improves, and what still costs

Write \(C=L/\operatorname{Tr}L\), \(Z_t=\operatorname{Tr}(P^N)\), so the true physical Perron scale of \(C\) is \(1/Z_t\). **In this paragraph apply PM4.1–7 to \(C\) and \(F/\operatorname{Tr}L\): \(I_+\) and \(\epsilon_q\) denote the normalized residual-power integral and amplitude error.** Starting from raw quantities requires division of the raw integral upper bound by \((\operatorname{Tr}L)^{2q}\), and of the raw amplitude error by \((\operatorname{Tr}L)^q\); if that normalization is only enclosed, its interval error must also be paid. If PM1 or PM3 requests a residual bound \(\eta/Z_t\), (PM4.6) requires

\[
\sqrt{I_+}+\epsilon_q\le(\eta/Z_t)^q. \tag{PM4.8}
\]

A direct alternating \(2q\)-moment evaluation subtracts large traces down to an absolute moment of order \((\eta/Z_t)^{2q}\). The positive-integral architecture instead permits a certified residual-power **amplitude** error of order \((\eta/Z_t)^q\). Its integral must still be evaluated at the moment scale, and (PM4.4) may itself involve cancellation. This is a precise precision reorganization, not a promise of stability for free.

Choose an even moment order meeting PM1 or PM3's logarithmic depth condition. Rounding the order up to the next even integer changes only that explicit order and associated cost. A successful positive-integral enclosure can be inserted as the same \(\tau\) into PK3/PK5's actual all-sector inertia certificate. No changes to the physical Perron trial, charged-sector coverage or neutral vacuum removal are allowed.

## 6. Source actually read, provenance and credit

The obstacle was written in PM4-TRIGGER.md after the clock reading **2026-12-09 01:40:07 UTC**, before source lookup. Cornell's legacy download and browser retrieval initially failed; the repository's stable content endpoint subsequently returned the original PDF, not merely a metadata page:

- H. V. Henderson and S. R. Searle, *On Deriving the Inverse of a Sum of Matrices*, Cornell Biometrics Unit **BU-647-M, June 1978**, original 10-page report.
- Original PDF: https://ecommons.cornell.edu/server/api/core/bitstreams/fb894fc2-6c69-4b6d-b1f6-28b41b44edcf/content .
- Persistent record: https://hdl.handle.net/1813/32749 .
- SHA-256: 50e90b7020b64027f9bf5bac8f7d0d980719e9ce19ca0a555be71da9f14b1688.
- The entire extracted 10-page text was read, including the complete derivations in §§2–4, printed pp.4–7, identities (8)–(26), and the singular-middle-factor caveat on p.3. The bibliographically distinct 1981 journal version was located but is not claimed read.

The extracted mechanism is ordered low-rank inverse reduction with invertibility hypotheses exposed. The bounded-operator identity, coefficient formula, exact physical Haar representation, primitive-time comparison and certified evaluation errors above are proved here. The generic Woodbury or Hilbert–Schmidt identity alone counts zero. PM4 is retained only as one substantive return to the actual PM1/PM3 Wilson residual-evaluation gate. Source retrieval, arithmetic tests and internal review are zero additional events.

**OPEN:** an affordable certified evaluation of these integrals on growing four-dimensional lattices, a true physical heat-trace budget, the signed matching/source-variance mechanism and a refinement-uniform nonvacuum spectral margin.

