# COL-29 — Exact swap reserve, a full fixed-sum loss equivalent to physical D1

2026-12-04. Combine COL-24/26 sum-fibre price with M40 information reserve and PRE-02 Riccati. All identities on the original ordinary finite-space stationary reversible physical pair X,Y, P=e^-aH, and true Z_t=t(X+Y)+B_t. This is a structural improvement and an explicit distinction between the FULL sum conditional and local conditional updates. Does not prove uniform mass gap.

## 1. A two-sided price for the entire sum fibre

Let Q_S w=E[w(X)|S] on the full actual sum S=X+Y, not on S plus all other time slices or auxiliary fields. Let Q_Z w=E[w(X)|Z_beta]. The observation factors through S and P=Q_Z*Q_Z, so P<=Q_S*Q_S. By pair exchange symmetry,
    Q_S w=E[(w(X)+w(Y))/2|S].
Jensen and reversibility give
    ||Q_S w||² <= (||w||²+<w,Pw>)/2
for complex w as well (P self-adjoint, real quadratic form). Therefore exactly
    (I-P)/2 <= L_S:=I-Q_S*Q_S <= I-P.
This is an original physical full-space quadratic-form comparison, independent of beta, lattice volume and source. On physical states Q_S may equivalently be replaced by the even-or-full gauge orbit label of S (by COL-24 and invariance). Local fixed-sum colour updates in COL-26 still only have the upper comparison to L_S; adding exterior information reduces variance, no reverse price for the local forms has been proved.

For centered unit w set d=<w,(I-P)w> and ell_S=E Var(w(X)|S). The above gives d/2<=ell_S<=d. Thus the true FULL sum fibre carries at least half the physical loss, though the physical loss itself may be arbitrarily small in the desired limit. This is not PRE-01's local ell (conditioning on terminal seam + magnetic auxiliaries + exterior); do not impose ell_local>=d/2. It also does not contradict a possible ell_local/d=O(1/beta).

The exact geometric disintegration of S per link in COL-26 gives a product Haar reference on the S² difference fibres. In the stationary pair its true conditional density is proportional to phi(X(v)) phi(Y(v)), since beta X·Y fixed. Here phi=M psi, including the unknown ground-state factor; it is generally NOT a product of one-link fields. The density is invariant under simultaneous sign flip v->-v on all links (exchange X,Y), and that whole-fibre swap is an exact conditional reversible move. Its average squared half-difference is d by definition; this offers no lower by itself. Need actual fibre coercivity for the original conditional law, or a quantitative comparison to the legal local updates. Full L_S is equivalent to the physical gap with factor two, not a solved alternative theorem.

## 2. Symmetric and antisymmetric sources: sharpen the negative drift

Define
    W_+=(w(X)+w(Y))/2, W_-=(w(X)-w(Y))/2.
Every observation Z_t is invariant in law under X,Y swap, so conditional mean W_-=0 and conditional mixed covariance W_+ with W_- vanishes. The signal S is also symmetric; both mixed response c_t and mixed third tensor T_t of w(X) are exactly those of W_+. The antisymmetric component has constant integrated variance
    E |W_-|²=d/2.
Thus V_+(t)=V_w(t)-d/2 at all t, with V_+(0)=1-d/2 and V_+(beta)=d/2. The latter also follows from X,Y independent conditional on the terminal seam. For d>0 and centered w, define g_+=R_w/V_+. Then
    -V_+'=R_w,
    int_0^beta g_+ = log((2-d)/d).
Equivalently d=2/(1+exp(int g_+)). This exact reserve removes a symmetry-protected variance that cannot participate in the observation's prediction.

Use conditional joint Gram positivity for W_+ and S:
    c_t c_t* <= Var(W_+|Z_t) Cov(S|Z_t).
Consequently the same actual R derivative as PRE-02 satisfies the stronger negative feedback
    R' <= E||T_t||² - 2 R²/(V_w-d/2)
and
    g_+'+g_+² <= E||T_t||²/V_+(t).
The denominator V_+ is smaller than V_w but by at most factor two (V_w>=d), so one must pay it. This is an exact improvement in the damping term, not a free improvement of the mixed tensor production ratio. COL-25 Ward-Hardy applies because the posterior mean is the same h_t; it yields the analogous even-horizontal Riccati estimate with V_+ denominator. Full-gauge caps COL-27 can also be used. No uniform upper on those rates has been proved.

Combining the COL-24 aligned star quotient identity d=ell_S+(1-ell_S) exp(-J_star), ell_S>=d/2, yields
    d>= 2 exp(-J_star)/(1+exp(-J_star))=2/(1+exp(J_star)).
Thus a proven uniform J_star<=log(1/a)+C still suffices (now with improved finite constant). It is not the original worst K_w integral. No proof of the required J_star or full low-band lower obtained. The exact comparison focuses the next experiment on whether local sum-preserving moves recover a fixed fraction of the TRUE full sum loss, or whether it resides in collective covariance of the remaining radial/angular label. A static raw shear pilot is not a propagated-state result.

## 3. Scope
Ordinary matched physical transfer, no arbitrary heat-circle substitution, no claim of continuum or all groups. The swap identity is elementary Hilbert-space probability; the contribution is its use as a full-fibre physical loss equivalence and exact negative-drift reserve in our current proof framework. No simulation, Lean, or external audit in this note.
