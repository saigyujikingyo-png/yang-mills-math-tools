# PK43-1 — Positive fractional Wilson kinetics and the actual A/G bridge

**Status: PROVED-DRAFT.** One source-triggered return. The positive semigroup and its conditional-variance consequences belong to one event; the consequences, checks and original-source refreshes do not add events. Baseline: 09b434494a4fb1aa8c26fca410f9e54113dd3ead. Trigger recorded before search in TRIGGERS.md.

## 1. Actual-law obstruction and source mechanism

ETD40-CBDV and ETD42 correctly decline to assume that the positive Hilbert operator \(K^{1/2}\) has a nonnegative coordinate kernel. Positive Fourier coefficients alone would not justify that assumption. This prevented the coordinate Gram operator \(G=K^{1/2}M^2K^{1/2}\) from automatically serving as a genuine positive bridge, even though it is spectrally equivalent to the original transfer \(A=MKM\).

The additional input is **infinite divisibility in the order of the Bessel function**. This is a classical theorem, not a new special-function discovery. Hartman (1976), Theorem 1.0 and its proof through Theorems 1.1–1.2, proves that, for every \(\beta>0\),
\[
 F_\beta(s)=I_{\sqrt{s}}(\beta)/I_0(\beta),\qquad s\geq0,
\]
is the Laplace transform of an infinitely divisible probability measure on \([0,\infty)\). The original Green-function argument, infinitesimal convolution-array argument, principal-solution limit and the published erratum were read. The erratum changes (3.4)–(3.6), qualifies Proposition 3.1 and deletes the remark after Proposition 3.2; we do not use that deleted remark.

Primary source: https://www.numdam.org/article/ASNSP_1976_4_3_2_267_0.pdf
Erratum: https://www.numdam.org/item/ASNSP_1976_4_3_4_725_0.pdf

Reading boundary: Hartman's Theorem1.2(b) says its proof is similar and omits the repetition. For the endpoint needed here, the finite-interval normalized transforms are
\[
 F_{\beta,T}(s)=\frac{I_{\sqrt{s}}(\beta)I_0(T)}{I_{\sqrt{s}}(T)I_0(\beta)},\qquad T>\beta.
\]
The fully written Theorem1.1(b) proof makes these infinitely divisible. For every fixed \(s\geq0\), the large-\(T\) Bessel asymptotic gives \(F_{\beta,T}(s)\to F_\beta(s)\). For every positive power, their Laplace transforms converge to \(F_\beta(s)^t\), which is continuous at zero and equals one there. The probability-Laplace continuity theorem therefore retains a probability law at the limit. This explicitly pays the \(T=\infty\) specialization rather than calling an omitted source paragraph a complete independent proof.

The mechanism needed here is stronger than merely representing one Wilson kernel as a heat mixture: infinite divisibility supplies every positive convolution power of the mixing law.

## 2. Exact single-link theorem, with the Casimir convention fixed

Use probability Haar on SU(2), identify SU(2) with the unit three-sphere, and let
\[
 C=-\Delta_{S^3},\qquad C D^{n/2}_{ab}=n(n+2)D^{n/2}_{ab},\quad n=0,1,\ldots.
\]
Thus our heat semigroup is \(H_u=e^{-uC}\). If Brownian motion is defined with generator \(\Delta/2\), the corresponding Brownian time is \(2u\).

The original normalized Wilson link convolution is
\[
 k_\beta(g)=\frac{\exp(\beta\,\operatorname{Re}g)}{2I_1(\beta)/\beta},
 \qquad K_\beta D^{n/2}_{ab}=c_n(\beta)D^{n/2}_{ab},
 \qquad c_n=\frac{I_{n+1}(\beta)}{I_1(\beta)}.
\]
The numerator deficit shift \(e^{-\beta}\), if used, cancels in this normalized kernel.

Define
\[
 L_\beta(s)=\frac{F_\beta(1+s)}{F_\beta(1)}
 =\frac{I_{\sqrt{1+s}}(\beta)}{I_1(\beta)},\qquad
 \phi_\beta(s)=-\log L_\beta(s).
\]
If \(F_\beta=e^{-\psi_\beta}\), its infinite divisibility gives a nonnegative Bernstein exponent \(\psi_\beta\). Hence
\(\phi_\beta(s)=\psi_\beta(1+s)-\psi_\beta(1)\) is again a Bernstein exponent, with \(\phi_\beta(0)=0\). This can also be checked directly from the Lévy measure: the shift multiplies it by \(e^{-u}\). It is an exponential tilt of the Hartman–Watson law, not a change of Wilson coupling.

Consequently for each \(t>0\) there is a probability law \(\nu_{\beta,t}\) on \([0,\infty)\), with
\[
 \int e^{-su}\nu_{\beta,t}(du)=e^{-t\phi_\beta(s)}=L_\beta(s)^t,
 \qquad \nu_{\beta,t+r}=\nu_{\beta,t}*\nu_{\beta,r}.
\]

Equivalently, if \(\mu_{\beta,t}\) has Laplace transform \(F_\beta^t\), set \(d\nu_{\beta,t}(u)=e^{-u}d\mu_{\beta,t}(u)/F_\beta(1)^t\). This direct exponential-tilt construction checks normalization and convolution consistency without assuming that an arbitrary heat mixture has positive convolution roots.
Spectral calculus, using \(\sqrt{1+n(n+2)}=n+1\), gives the **exact original Wilson identity**
\[
 \boxed{K_\beta^t=\int_0^\infty H_u\,\nu_{\beta,t}(du).}                 \tag{2.1}
\]
This is not the replacement \(K_\beta\mapsto H_{1/(2\beta)}\).

In particular \(K_\beta^t\) is a selfadjoint, positivity-preserving Markov convolution for every \(t>0\). Its central kernel is
\[
 k_{\beta,t}(g)=\sum_{n\geq0}(n+1)c_n(\beta)^t\chi_n(g).               \tag{2.2}
\]
The series and all of its derivatives converge absolutely. One elementary bound, from the positive Bessel series, is
\[
 I_{n+1}(\beta)
 \leq\frac{(\beta/2)^{n+1}}{(n+1)!}
       \exp\!\left(\frac{\beta^2}{4(n+2)}\right).
\]
Thus any polynomial in \(n\), multiplied by \(c_n^t\), is summable at fixed \(\beta,t>0\). The mixing law has no atom at zero, because \(L_\beta(s)^t\to0\) as \(s\to\infty\). On every compact interval of strictly positive heat times the SU(2) heat kernel is continuous and strictly positive. Some such interval has positive mixing mass. Therefore the continuous kernel (2.2) is **strictly positive everywhere**, not just nonnegative almost everywhere. Its integral is one and \(k_{\beta,t}*k_{\beta,r}=k_{\beta,t+r}\).

All statements are for the actual continuous compact group. No finite subgroup, representation cutoff or small-field approximation enters the proof.

## 3. Full original spatial slice and Gauss projection

Let \(E\) be the original spatial edges, with every original magnetic plaquette retained. Write \(T_\beta=\bigotimes_{e\in E}K_{\beta,e}\) on raw link Haar space. Its fractional powers have the independent-prior clock representation
\[
 T_\beta^t=\int
 \bigotimes_{e\in E}H_{u_e,e}\,
 \prod_{e\in E}\nu_{\beta,t}(du_e).                                  \tag{3.1}
\]
Let \(Q\) be the full vertex Gauss projection. Each central edge heat convolution commutes with both endpoint gauge actions, so \(Q\) commutes with every factor. On the physical space \(K=T_\beta|_{\operatorname{ran}Q}\), and on raw space its zero extension obeys
\[
 K^t=Q T_\beta^t Q=Q T_\beta^t,\qquad t>0.
\]
Gauss averaging is itself a positive integral. The original-edge kernel is therefore
\[
 {\cal K}_{\beta,t}(U,V)=
 \int\prod_{v}dg_v\,
 \prod_{e}k_{\beta,t}\!\left(U_e(g\cdot V)_e^{-1}\right)>0.            \tag{3.2}
\]
No gauge fixing, discarded loop, independent magnetic cell or center-sector prior is introduced.

The clocks in (3.1) are independent in the **auxiliary kinetic prior only**. Multiplication by the full magnetic action, endpoint weights and all Gauss integrals reweights their joint law. They are not independent under the resulting Wilson bridge.

For the original real Wilson multiplier \(M>0\), put
\[
 V=K^{1/2}M,\qquad A=V^*V=MKM,\qquad G=VV^*=K^{1/2}M^2K^{1/2}.
\]
Both \(A\) and \(G\), and also \(V\), now have actual strictly positive kernels on the complete Gauss space. This conclusion does not require SD5, reflection positivity, a cold limit, a heat-trace budget or a mass gap.

For a finite unpinned slice these kernels are compact and positivity improving. Their normalized top eigenfunctions \(\Omega_A,\Omega_G\) can be chosen strictly positive, and their common Perron root is the **true** \(\lambda_0\). Exactly,
\[
 \Omega_G=V\Omega_A/\sqrt{\lambda_0},\qquad
 V^*\Omega_G=\sqrt{\lambda_0}\Omega_A.
\]
If \(M\) has the original electric-center symmetries, uniqueness makes both vacua neutral, and \(V\) commutes with every center operator. All charged sectors remain available as signed sources; we do not pretend that the individual nontrivial character projections have positive kernels.

## 4. A genuine joint law between coordinate and kinetic-Gram sources

Define the positive probability measure
\[
 d\Pi(x,y)=\lambda_0^{-1/2}
 \Omega_A(x)V(y,x)\Omega_G(y)\,dx\,dy.                               \tag{4.1}
\]
Its marginals are exactly \(d\pi_A=\Omega_A^2dx\) and
\(d\pi_G=\Omega_G^2dy\), by the preceding two eigenfunction identities.

The conditional expectation from \(A\)-coordinates to \(G\)-coordinates is
\[
 (Cf)(y)=\mathbb E_\Pi[f(X)\mid Y=y]
 =\frac{V(\Omega_A f)(y)}{\sqrt{\lambda_0}\Omega_G(y)}.
\]
It is a genuine Markov contraction between the two weighted spaces. Direct multiplication yields
\[
 \boxed{C^*C=P_A,\qquad CC^*=P_G,}                                  \tag{4.2}
\]
where \(P_A=\Omega_A^{-1}A\Omega_A/\lambda_0\) and
\(P_G=\Omega_G^{-1}G\Omega_G/\lambda_0\) are the actual Doob transfers.

Consequently, for every complex square-integrable physical source,
\[
 \boxed{\mathbb E_\Pi\operatorname{Var}(f(X)\mid Y)
 =\|f\|_{\pi_A}^2-\|Cf\|_{\pi_G}^2
 =\langle f,(I-P_A)f\rangle_{\pi_A}.}                                \tag{4.3}
\]
The variance uses \(|f-\mathbb E(f\mid Y)|^2\). It retains all source interference. The reversed conditional variance gives \(I-P_G\). Thus the Gram representation now has a **positive common-law source realization**, not merely an abstract polar spectral equivalence.

For an original integer \(N\geq1\), define
\[
 C_N=\begin{cases}P_A^k,&N=2k,\\ C P_A^k,&N=2k+1.\end{cases}
\]
These are conditional-expectation kernels of stationary alternating chains made from (4.1). They satisfy \(C_N^*C_N=P_A^N\), so
\[
 \mathbb E\operatorname{Var}(f(X_0)\mid Z_N)
 =\langle f,(I-P_A^N)f\rangle.
\]
This includes \(N=\lceil\tau/a\rceil\) without an approximate step composition. It does **not** assert a positive lower bound for the right side on the nonvacuum subspace.

Here there are N auxiliary half-step conditionings. Squaring their operator norm produces the original N-step transfer in the variance identity. The auxiliary path must not itself be described as N original time steps.

The polar isometry remains different from \(C\). In weighted coordinates it is \(C P_A^{-1/2}\), defined first on positive spectral windows. Its inverse factor costs at most \(\theta^{-1/2}\) on \(P_A\geq\theta\). Positivity of \(C\) alone therefore does not move an arbitrary coordinate multiplier through the polar map for free. ETD39's paid curvature transfer and other existing source-admission costs are not erased.

## 5. Positive augmented Wilson path, with unchanged normalization

Each occurrence of a temporal factor can be split exactly into two copies of (3.2) at \(t=1/2\). Their convolution is the original \(t=1\) factor. The middle original spatial action is \(M^2\). Consequently the \(G\)-coordinate cylinder is a positive augmented path representation of the same original magnetic/kinetic system, with a half-kinetic boundary convention. In a closed trace, adjacent half factors recombine and
\(\operatorname{Tr}G^N=\operatorname{Tr}A^N\).
For open propagation the endpoints and sources are changed as displayed in (4.1)–(4.3); they cannot simply be relabelled.

This construction preserves original Wilson normalization and every magnetic interaction, including crossing faces. It creates no physical gap and assumes no ability to sample the unknown Perron law. Finite positive cylinder integrals are explicit; vacuum-conditioned sampling and a refinement-uniform signed loss are separate tasks.

## 6. Two guards against an incorrect heat interpretation

**One clock for the whole slice is wrong.** The correct generator is
\(\sum_e\phi_\beta(C_e)\), not \(\phi_\beta(\sum_e C_e)\).
The mixing law is nondegenerate, so \(\phi_\beta\) is strictly concave:
its second derivative is minus the variance under the exponentially tilted clock law.

Nondegeneracy follows without a numerical density test. The first positive Bessel series term and the displayed factorial upper bound give \(-\log c_n= n\log n+O_\beta(n)\). Hence \(\phi_\beta(n(n+2))/[n(n+2)]\to0\), whereas \(\phi_\beta(3)>0\). A point-mass clock would make this ratio constant. Exponential tilting retains nondegeneracy and has finite moments, so the variance is strictly positive. Thus for \(x,y>0\),
\(\phi_\beta(x+y)<\phi_\beta(x)+\phi_\beta(y)\).
Even on the complete four-link cycle, a physical character \(\chi_n\), \(n>0\), has kinetic eigenvalue
\[
 c_n(\beta)^4=e^{-4\phi_\beta(n(n+2))}
 <e^{-\phi_\beta(4n(n+2))}.
\]
The right side is what a single shared heat time would produce. Keeping all physical characters makes the mismatch explicit.

**The new semigroup is kinetic, not fractional full Wilson time.**
In general
\[
 (MKM)^t\ne M^t K^t M^t.
\]
The magnetic factors do not commute with kinetics. Formula (2.1) justifies splitting each original kinetic factor; it does not justify replacing the interacting Hamiltonian \(-\log A\) by \(-\log K+\beta D_{\rm sp}\), or changing the time discretization and retaining its spectrum.

The heat-mixture mechanism also has an Abelian counterpart. It is not a non-Abelian confinement discriminator. Any claimed lower source loss still has to defeat actual slow neutral/electric modes, including the controls in the other ETD43 lanes.

## 7. Source reading, verification and next gate

Read scope: Hartman (1976), printed pp.267–277, including Theorem1.0, assumptions, Lemma2.1's entire Green-function proof, corrected Proposition3.1, Proposition3.2, Theorem1.1(b)'s written convolution/infinitesimal-array argument and Theorem1.2(b)'s stated endpoint extension; Appendix3, printed pp.285–287, for the principal-solution limit; the entire one-page 1976 erratum. Rendered pages were inspected where OCR dropped formulas. Section1 supplies the needed endpoint passage explicitly. The general higher-order ODE material not needed for this specialization is not claimed as independently re-proved. The original source's deleted remark is excluded.

Source PDF SHA256: 0274caa75322d7f93146d9b350739eb91c4b103aaf79bfd2f4dc9c833f79cb8a.
Erratum PDF SHA256: a8c811a8a27692fa0083d9b8ce5b6171cab33f8af2f80e85dfb5c4e419616d7b.
PDFs remain a reading cache outside the repository deliverable.

SciSpace supplied discovery leads; its summaries are not used as proofs. Kent1977 was a corroborating bibliographic lead only, not a claimed complete proof read. Numerical checks in the companion program test conventions, exact convolution moments and the actual continuous square's bipartite identities; they do not prove infinite divisibility.

**Paid:** all-beta positivity of every fractional original SU(2) Wilson kinetic factor; full Gauss positive \(G\)-bridge; exact all-source, all-electric-sector conditional-variance admission with the true Perron normalization.

**Still OPEN:** a strictly positive, refinement/physical-volume controlled lower bound for that variance on the complete centered physical space, actual Perron/source sampling costs, source-weighted relative-Gram comparison and full continuum spectral matching. The known identity between conditional variance and spectral loss is standard; paying its actual fractional-Wilson positivity hypothesis is this event's substantive return.

