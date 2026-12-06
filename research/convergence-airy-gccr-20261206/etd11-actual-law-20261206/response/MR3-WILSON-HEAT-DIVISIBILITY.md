# ETD11 MR3 — exact Wilson kernels are not positively heat divisible

Baseline `77edb4232bcd94bec19a7022147ae99233cd4fc2`; client date 2026-12-06.
Gate P1-MARKED-RENORMALIZED-RESPONSE remains OPEN.

## Trigger and fresh return

`MR3-TRIGGER.json` was recorded after the MR2 return and before retrieval. MR2 left a bare-coupling capacitance price. The attempted next repair was ETD10 R4's positive heat-convolution factorization. The actual obstruction was the large-representation tail of an exact Wilson kernel, even before inserting magnetic factors. NIST DLMF 10.25.2 (positive series), 10.37 (order monotonicity), and 10.41.1 (large-order asymptotics) were retrieved and inspected. The proof below needs only the positive series for its no-go; the asymptotic formula served as a diagnostic, not as a missing uniform remainder assumption.

## 1. A genuine finite Wilson-kernel no-go

Let normalized Haar measure on SU(2) have mass 1 and

\[
 f_\beta(g)=\frac{e^{\beta\operatorname{Re}g}}{Z_4(\beta)},\quad
 Z_4(\beta)=\frac{2I_1(\beta)}\beta,\qquad \beta>0.
\]

Write `d=2j+1`, `χ_d` for the irreducible character. Direct character integration gives

\[
 f_\beta=\sum_{d\ge1}d c_d\chi_d,
 \quad c_d=I_d(\beta)/I_1(\beta),\quad
 f_\beta^{*n}=\sum_{d\ge1}d c_d^n\chi_d.\tag{MR3.1}
\]

Fix the heat convention

\[
 H_t=\sum_{d\ge1}d\exp[-t(d^2-1)/8]\chi_d,
 \qquad t>0.
\]

**Proposition MR3-A.** For every finite integer `n≥1`, every finite `β>0`, and every `t>0`, there is no finite complex Borel measure `ν` such that

\[
 f_\beta^{*n}=H_t*\nu.
\tag{MR3.2}
\]

In particular, positive-probability heat divisibility is impossible.

**Proof.** The Fourier matrix of a finite measure in any unitary irreducible representation has operator norm at most `||ν||TV`. Equation (MR3.2), if true, would require the scalar Fourier matrix

\[
 \widehat\nu(d)=c_d^n e^{t(d^2-1)/8}I_d.
\]

The notation `I_d` on the right is the identity matrix; Bessel functions retain their argument explicitly below. The first positive term in the defining series gives

\[
 I_d(\beta)\ge\frac{(\beta/2)^d}{d!}.
\]

Since `d!≤d^d`,

\[
 \log\|\widehat\nu(d)\|\ge
 \frac{t(d^2-1)}8+nd\log(\beta/2)-nd\log d-n\log I_1(\beta)
 \longrightarrow+\infty.
\]

This contradicts finite total variation. No noncentral choice of `ν` avoids the contradiction, because multiplication by the heat Fourier matrix is scalar and invertible. ∎

The same obstruction already applies to the normalized reflected insertion of the one-link electric operator on `L²(SU(2))`:

\[
 R^{\rm el}_n(g)=\frac{\operatorname{Tr}(K_\beta^{2n}U(g))}{\operatorname{Tr}K_\beta^{2n}}
 =\frac{f_\beta^{*2n}(g)}{f_\beta^{*2n}(I)}.
\]

Normalization by a finite positive constant does not change unbounded inverse-heat Fourier coefficients. This electric one-link reflected state is not the full magnetic, gauge-projected four-dimensional state.

There is also an **original interacting Wilson conditional** application. Freeze all links other than an eligible single link `e`. Every plaquette involving `e` is linear in its four quaternion coordinates, so its exact conditional density is `exp(h·u)/Z4(|h|)`, including the sum of all oriented staples and center signs. For `|h|>0` it is a left or right translate of `f_|h|`. A central heat convolution commutes with translation; the translation only multiplies each Fourier matrix by a unitary matrix. Thus the same unbounded-coefficient contradiction rules out an exact positive-time finite-measure heat factorization of this actual conditional density. For `h=0` the density is Haar and the obstruction does not apply. This strengthens the warning against commuting auxiliary heat noise through the magnetic law; it does not determine a many-link, fully integrated dressed response.

The conclusion holds for arbitrarily large **finite** convolution powers. It does not rule out a diffusion limit with simultaneous parameter rescaling, an approximate heat factorization, or a different already-renormalized response. It also does not prove that the actual magnetic dressed response has precisely these tails. It rules out asserting exact positive heat divisibility merely from Wilson positivity, analytic smoothness or finitely many kinetic steps.

The same factorial-versus-Gaussian obstruction holds on U(1), where the coefficients are `I_k(β)/I_0(β)`. Therefore this obstruction has no non-Abelian discriminatory power. That is the correct counterexample status.

## 2. Repair: an exact whole-tail minorant without inverse heat

For the genuine electric convolution kernel, positivity can instead be retained directly. By `|χ_d|≤d`, character orthogonality, and monotonicity `I_d(β)≤I_2(β)` for `d≥2`, for every `n≥2`,

\[
 \|f_\beta^{*n}-1\|_\infty
 \le\sum_{d\ge2}d^2c_d^n
 \le c_2^{n-2}\left(\frac{Z_4(2\beta)}{Z_4(\beta)^2}-1\right)
 =:\varepsilon_n(\beta).\tag{MR3.3}
\]

If `ε_n<1`, this gives the actual pointwise kernel minorant and relative-response bound

\[
 f_\beta^{*n}(g)\ge1-\varepsilon_n,
 \qquad
 \frac{f_\beta^{*n}(g)}{f_\beta^{*n}(h)}
 \ge\frac{1-\varepsilon_n}{1+\varepsilon_n}.
\tag{MR3.4}
\]

All representations are included. This is not a finite-character truncation or an unverified deconvolution-positivity condition. At rational `β`, the Bessel series has positive rational terms and an explicit decreasing term-ratio tail, so (MR3.3) can be certified with the standard library. The attached script does so at `β=2`, `n=8,12,16`.

For the actual Wilson transfer operator the magnetic multipliers sit between kinetic steps. They do not commute with convolution, so `(MKM)^n` cannot be replaced by `K^n`, and the estimate above cannot be promoted unchanged. This identifies the exact remaining operation: preserve the full magnetic law while bounding its **relative effect on the whole-tail minorant**. The earlier heat-factorization theorem remains correct as a conditional statement; the generic finite-Wilson route to its exact hypothesis is now excluded.

## 3. Sources, checking and evidence

- https://dlmf.nist.gov/10.25#E2 — positive Bessel defining series.
- https://dlmf.nist.gov/10.37 — positive-real-argument order monotonicity.
- https://dlmf.nist.gov/10.41#i — large-order behavior, diagnostic cross-check only.

Propositions are PROVED-DRAFT. The exact checker is a finite algebra/rational certificate for specified instances, not a formal proof of the infinite-dimensional theorem. No claim of four-dimensional continuum dynamics is made.
