# IC3 — a common positive approximation for noncommuting feature cuts

Status: **PROVED-DRAFT**. The physical norm gate remains **OPEN**.

## Trigger and primary retrieval

Different spatial cuts can select incompatible intermediate fusion charges at the same vertex. Products of their orthogonal projections are generally not orthogonal projections. Applying separate cut estimates to separate approximate models does not produce one common physical operator. Replacing the product by an intersection can also discard much more than the individually small feature losses.

We retrieved Gao's [quantum union bound](https://arxiv.org/pdf/1410.5688), Theorem 1, and the complete elementary proof in O'Donnell–Venkateswaran, [2103.07827v2](https://arxiv.org/pdf/2103.07827), Theorems 1.1–1.3 and section 2. That proof applies to separable Hilbert spaces. Its application below is a deterministic operator inequality on the original Wilson feature space, not an independent probability model.

## Theorem IC3.1 — common positive Wilson compression

Let

\[
V=K_\beta^{1/2}P_G M,\quad A=V^*V,
\]

with every original magnetic plaquette included. Let `P_1,...,P_m` be orthogonal projections on this **same** feature Hilbert space. Set

\[
C=P_m\cdots P_1,\qquad B=V^*C^*CV.
\]

Then

\[
\boxed{0\le A-B\le4\sum_{i=1}^mV^*(I-P_i)V.} \tag{1}
\]

In particular, if each individual original feature loss obeys

\[
V^*(I-P_i)V\le\delta_i\lambda_0(A) I,
\]

then one common positive operator `B` has

\[
\|A-B\|/\lambda_0(A)\le4\sum_i\delta_i. \tag{2}
\]

If all projections commute, the constant four can be replaced by one. When electric-sector preservation is required, impose that each `P_i` commute with the electric center action; gauge covariance must also be retained. The fusion-charge projectors of IC5 meet these requirements individually.

### Complete proof of the union estimate

It suffices to prove, for a unit vector `x`,

\[
1-\|Cx\|^2\le4\sum_i\|(I-P_i)x\|^2. \tag{3}
\]

Put `x_0=x`, `x_i=P_i x_(i-1)`,

\[
q_i=\|(I-P_i)x_{i-1}\|^2,
\quad e_i=\|(I-P_i)x\|^2,
\quad f=1-\|x_m\|^2=\sum_iq_i,
\quad e=\sum_ie_i.
\]

Orthogonality gives the identity for `f`. Telescoping the overlaps and using that `I-P_i` is an orthogonal projection yields

\[
1-\operatorname{Re}\langle x,x_m\rangle
=\sum_i\operatorname{Re}\langle(I-P_i)x,(I-P_i)x_{i-1}\rangle
\le\sqrt{ef}.
\]

Also `Re<x,x_m><=sqrt(1-f)`, so

\[
1-\sqrt{1-f}\le\sqrt{ef}.
\]

For `f>0`, using `1-sqrt(1-f)=f/(1+sqrt(1-f))` gives `f<=4e`; the case `f=0` is immediate. Homogeneity proves

\[
0\le I-C^*C\le4\sum_i(I-P_i).
\]

Sandwiching by `V` proves (1). This proof needs no finite dimension or division by an intermediate success probability. ∎

## Long physical time: a central feature insertion

For odd `N=2r+1`, put `V_N=V A^r`, so `V_N^*V_N=A^N`. The same projections give

\[
B_N=A^rV^*C^*CVA^r,\qquad
0\le A^N-B_N\le4\Big(\sum_i\delta_i\Big)\lambda_0(A)^N I. \tag{4}
\]

Indeed `A^r V*(I-P_i)V A^r <=delta_i lambda_0 A^(2r) <=delta_i lambda_0^N I`. There is no multiplicative `N` in (4), since the full half-time blocks remain exact and the cuts are inserted only into the middle feature. Their contraction cost and tensor ranks have **not** thereby been computed. The one-central-insertion observation is inherited from the earlier transfer framework; its use here adds zero separate ETD events.

## Two exact guards

Let `x=(1,0)`, `a=(99,20)/101`, `b=(99,-20)/101`, `P=aa^T`, `Q=bb^T`. Both are exact rational rank-one projections. Their individual loss sum is `800/10201`, whereas the sequential loss of `QP` is strictly greater than that sum. Thus the commuting constant one is false even in dimension two. The factor-four operator inequality is checked exactly in `checks.py`.

Also, the range of `QP` is the line spanned by `b`, which is not contained in the range of `P`. Therefore a common product compression need not retain all previous cut support/rank constraints. Equation (1) solves the positivity and original-law error problem. It does **not** solve simultaneous low-rank tensor compatibility. A nested construction, a compatible decomposition, or a paid re-compression estimate is still required before claiming simultaneous rank control.

The next obstruction is dynamical: even a legitimate finite-rank boundary description cannot use a boundary-charge-independent local contraction without checking actual charged magnetic blocks. IC4 supplies an explicit obstruction to that uniform local gap.
