# CP1 — retain signed path integration before taking its absolute value

Status: PROVED-DRAFT. Baseline afbccabc. Actual same-law one-band kernels,
not a claim of physical occupation. This improves the route certificate,
not the known exact norm of the diagnostic rotor conditional.

Let Q be the actual conditional-expectation kernel and T its signed
counterpart, between the actual endpoint L2 spaces. Put B=T*T and D=Q*Q
on the actual input marginal pi. Thus 0<=B<=I as operators, D is symmetric
Markov, and |B(y,z)|<=D(y,z). Define for every integer k>=1

    C_k(y,z)=|B^k(y,z)|,   u_k=C_k 1,   h_k=1-u_k.

Powers are composed before taking the absolute value. They are not
|B|^k. Since |B^k|<=D^k, 0<=u_k<=1. For m=||f||²,

\[
 \boxed{\|Tf\|^2\le
 m^{1-1/k}\left(\int u_k|f|^2d\pi\right)^{1/k}
 \le m-\frac1k\int h_k|f|^2d\pi.}\tag{CP1.1}
\]

Proof: the positive spectral measure of B gives
<f,Bf>^k<=m^(k-1)<f,B^kf>. The latter quadratic form is at most
<|f|,C_k|f|><=int |f|² C_k1 by symmetry and 2ab<=a²+b².
Concavity of x^(1/k) gives the last assertion. This proof also covers
complex sources. At m=0 use zero. Equivalently I-B>=M_(h_k/k).

The spectral mechanism is the reversible spectral representation of
Levin–Peres, *Markov Chains and Mixing Times*, second edition, Lemma12.2,
pp.161–162, and its L2 representation in §12.6. The signed kernel and
continuous-law adaptation are proved above; no mixing theorem is imported.

## Exact normalized bridge interpretation

A k-step D path from y to z has signed multiplier product B/D. Therefore
B^k(y,z)/D^k(y,z) is its true conditional mean. Zero denominators are
irrelevant on path support. Set

\[
 J_k(y)=\int \frac{[B^k(y,z)]^2}{D^k(y,z)}d\pi(z).
\]

Cauchy–Schwarz under the probability row D^k gives

\[
 u_k(y)\le\sqrt{J_k(y)},\qquad h_k(y)\ge1-\sqrt{J_k(y)}.\tag{CP1.2}
\]

No D^k denominator is dropped. Compared with inherited APO20's
negative2k-cycle formula kappa=(A_k-J_k)/2 and A_k<=1, this also yields

\[
 h_k\ge1-\sqrt{1-2\kappa_{2k}}\ge\kappa_{2k}.\tag{CP1.3}
\]

Thus the same actual growing-cycle input can be used at cost1/k,
stronger than the inherited telescoping cost1/(2k²). The first estimate
in CP1.1 can be much stronger still; CP2 keeps it.

For bounded |f|<=1 the exact optimal source-only estimate is obtained by
integrating the increasing rearrangement of h_k under this same pi:
int h_k|f|²>=int_0^m h_k^up(s)ds. General source families require their
actual tails/Gram completion. This is a direct adapter, not another cycle.

## Difference from the earlier killed-path result

ETD31B RR1 uses 1-|B|^k1 and discards every cancellation between paths
sharing endpoints. Here h_k>=1-|B|^k1, strictly in the phase examples.
ASR20's stationary absolute-survival obstruction therefore does not bound
h_k. APO20's conditional product rotor has fixed k killing exponentially
small in M, but k growing logarithmically removes that obstruction.

The auxiliary count k is not physical Wilson time. B acts on one fixed
conditional input space. Nonstationary different-band products cannot be
substituted without rebuilding their genuine marginals and T*T.

## Section invariance and the physical interface

Changing the measurable endpoint center sections conjugates T by sign
multipliers on its true endpoint spaces. Consequently B changes to
M_zeta B M_zeta, every B^k changes by the same conjugation, and C_k,u_k,h_k
are unchanged. A root-dependent gauge-coordinate choice cannot create this
reserve. Root's separately derived exact Gauss/vacuum normalized physical
center channel can use CP1 only after its law and electric-character space
are matched. The engineered rotor and pinned corridor in CP2–5 do not pay
that matching, and their own parity must never be substituted for it.
