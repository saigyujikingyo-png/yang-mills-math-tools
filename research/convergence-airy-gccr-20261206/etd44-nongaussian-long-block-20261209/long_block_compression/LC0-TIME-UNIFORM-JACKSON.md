# ETD43-LC0 — Time-uniform Jackson filtering of the actual complete block

2026-12-09. **PROVED-DRAFT; inherited direct corollary, new-event count 0.** Baseline `09b434494a4fb1aa8c26fca410f9e54113dd3ead`. Read ETD36, PST20-T1/T2, and ETD42-BW2 before deriving this statement.

Let \(T=G/\lambda\) be the actual positive contraction from LC1, and let \(C\) be one legal partial boundary charge operator in BW2. That card proves

\[
 V^*C^{2k}V\preceq M_{2k}\beta^k\lambda I\quad(k=1,2).
\]

The polar factorization \(V=G^{1/2}U\) implies

\[
 \|C^kT^{1/2}\|^2\le M_{2k}\beta^k\quad(k=1,2).
\]

For every integer \(N\ge1\), write

\[
 T^N=T^{1/2}T^{N-1}T^{1/2}.
\]

Since \(\|T^{N-1}\|\le1\), this gives

\[
 \|C^2T^N\|\le\sqrt{M_4}\beta,
 \qquad\|CT^NC\|\le M_2\beta.
\]

The second expression denotes its bounded form extension; the adjoint bounds hold as well. Computing on finite charge vectors and then closing these bounded forms gives

\[
 \boxed{\|[C,[C,T^N]]\|\le
 2(\sqrt{M_4}+M_2)\beta\quad\hbox{for every }N\ge1.}
\]

Use the same even positive Jackson density as BW2,

\[
 j_w(t)=\frac{|\sum_{j=0}^{w-1}e^{ijt}|^4}{(2w^3+w)/3},
 \qquad\int_{-\pi}^{\pi}t^2j_w(t)\frac{dt}{2\pi}
 \le\frac{2\pi^2}{w^2}.
\]

Its conjugation average \(\mathcal J_w\) therefore satisfies

\[
 \boxed{\displaystyle
 \|T^N-\mathcal J_w(T^N)\|
 \le\frac{C_J\beta}{w^2},\qquad
 C_J=2\pi^2(\sqrt{M_4}+M_2).}
\]

The proof uses the symmetric second-difference estimate for conjugation by \(e^{itC}\), with the bounded double commutator above. As in BW2, finite charge cutoffs justify the unbounded-generator calculation and pass to the full space. For mutually commuting legal partial-charge operators the successive averages give the sum \(C_J\beta\sum_xw_x^{-2}\), without a factor \(N\).

This averages the actual completed long operator once. It does not assert \(\mathcal J_w(T^N)=\mathcal J_w(T)^N\), does not remove the interleaved magnetic integrations required to form \(T^N\), and does not provide a pointwise positive configuration-space kernel or a sampling law. Positivity here is operator positivity. The center actions and full physical source coverage are inherited from BW2.

The core algebra is an immediate endpoint-factorization consequence of the already proved BW2 moment bound. It is useful for choosing the correct budget but is not counted as a separate research breakthrough. LC1 addresses part of the still-uncomputed actual long-block cost by retaining exact high-charge return moments, without asserting that those moments have been evaluated on the target four-dimensional lattice.
