# TW4 — A sixteen-face planar sheet defeats all isolated-face stability bounds

**Gate:** P1-RELATIVE-PHYSICAL-CLASS-SCALAR. **Status:** PROVED-DRAFT; the explicit instability and original 240-face action check are exact rational certificates.

## Trigger and primary proof reading

`TW4-TRIGGER.json` precedes retrieval. TW3 proves each isolated marked edge has grounded capacity at most \(1/3\). The failed extension was to use those diagonal bounds for an entire sheet: cross-capacities can add coherently.

Primary reading: Zelazo–Bürger, *On the Definiteness of the Weighted Laplacian and its Connection to Effective Resistance*, arXiv:1408.2187v1, Theorem III.3 and its Schur-complement proof, pp.4–5; Theorem III.4 and its **additional path-disjointness hypothesis**, pp.5–6: [primary PDF](https://arxiv.org/pdf/1408.2187). We retain the full matrix instead of importing its diagonal simplification. The abstract's wording reverses the single-edge inequality; the theorem and displayed Schur proof have the correct direction. Our criterion is derived below, so that abstract error is not inherited.

## 1. Exact collective criterion and relative determinant

With the actual graph and boundary staples from TW3, set
\[
 R_M=B_M^TQ_0^{-1}B_M.
\]
Congruence with \(Q_0^{-1/2}\), or the Schur complement, gives
\[
 Q_M\succ0\ \Longleftrightarrow\ I-2R_M\succ0
 \ \Longleftrightarrow\ \lambda_{\max}(R_M)<\tfrac12,
\tag{TW4.1}
\]
with non-strict inequalities for semidefiniteness. Nonzero eigenvalues of
\(Q_0^{-1/2}B_MB_M^TQ_0^{-1/2}\) and \(R_M\) agree. Also
\[
 \frac{\det Q_M}{\det Q_0}=\det(I-2R_M).
\tag{TW4.2}
\]
If the strict criterion holds, TW3's **exact** nonlinear identity proves that the coherent state is the unique global maximizer, not just a locally stable stationary point. For each fixed graph and mark set,
\[
 \frac{J_M(\beta)}{J_0(\beta)}
 =e^{-2\beta|M|}\det(I-2R_M)^{-3/2}[1+O_{G,M}(\beta^{-1})].
\tag{TW4.3}
\]
Original sources and outside factors are subject to the same explicit restrictions as in TW3; arbitrary sources remain inside the integral. Nothing permits replacing the actual exterior by the coherent one.

If \(\lambda_{\max}(R_M)>1/2\), then \(Q_M\) has a negative vector \(v\). Taking
\(u_i(t)=(\sqrt{1-t^2v_i^2},tv_i,0,0)\) for small \(t\) gives
\[
 F_M(I)-F_M(u(t))=\tfrac12t^2v^TQ_Mv+O(t^4)<0.
\tag{TW4.4}
\]
Consequently the coherent reference is unstable. Using (TW4.3) across this threshold is invalid.

## 2. Exact physical sheet example: 64 private links, 240 incident faces

Take \(G=\{0,1,2,3\}^3\), ordered as \((x_1,x_0,x_3)\), with private direction-2 links at \(x_2=0\). There are 64 vertices, 144 private graph edges, and 240 actual incident Wilson plaquettes. Mark the sixteen edges crossing \(x_1=1\to2\). This is exactly the restriction of the standard closed global \(12\)-twist sheet at \(x_1=1,x_2=0\); its remaining faces stay in \(C_1\). Freeze every retained link to \(I\).

Let
\[
 g=(1,3,3,1),\qquad f=(1,2,2,1),\qquad
 v_{xyz}=s_xg_xf_yf_z,
 \quad s_0=s_1=1,\ s_2=s_3=-1.
\]
Conjugating the marked matrix by the diagonal \(s_x\) restores all off-diagonal signs. It subtracts two from the diagonal on the two central x-layers. Hence the longitudinal matrix is
\(\operatorname{diag}(2,0,0,2)-A_{P_4}\), and each transverse matrix is \(2I-A_{P_4}\). The exact one-dimensional energies are
\[
 \|g\|^2=20,\quad g^T[\operatorname{diag}(2,0,0,2)-A]g=-26,
 \quad \|f\|^2=10,\quad f^T(2I-A)f=4.
\]
Their tensor product therefore satisfies
\[
 \|v\|^2=2000,\qquad v^TQ_Mv=-1000,
 \qquad \frac{v^TQ_Mv}{\|v\|^2}=-\tfrac12.
\tag{TW4.5}
\]
Thus the collective sheet lies above the capacity threshold although every one of its sixteen isolated edges obeys TW3.4.

For a finite, non-infinitesimal certificate, use rational stereographic quaternions
\[
 u_i=\left(\frac{1-t^2v_i^2}{1+t^2v_i^2},
           \frac{2tv_i}{1+t^2v_i^2},0,0\right),\qquad t=1/100.
\]
`check_tw4.py` verifies each \(|u_i|=1\), all 240 original plaquette terms and the exact reduced energy. The marked exponent improves over the coherent reference by
\[
 F_M(u)-F_M(I)=
 \frac{94178699772881810518227960416}{496138217629364656666033294477}
 >0.1898235137435776.
\tag{TW4.6}
\]
The actual Wilson exponent improves by \(\beta\) times this number. There is no Monte Carlo or floating eigenvalue acceptance in this result.

## 3. What this repairs, and what it does not

We now have an explicit **collective geometric test** for whether the coherent scalar determinant is legitimate. The isolated-face no-go cannot be applied to an extended sheet. Conversely, the negative mode by itself says nothing about the value of the full marked partition ratio or the source-weighted original-law probability of such boundaries.

The trial path uses a single U(1) subgroup. This classical instability therefore also occurs in the Abelian control; it cannot supply the required non-Abelian infrared balance. Its value is to prevent an incorrect weak-coupling determinant reference from entering the physical gate.

**Next obstacle:** as \(\lambda_{\max}(R_M)\uparrow1/2\), the Gaussian prefactor in (TW4.3) diverges. Does that divergence indicate useful class normalization, or merely a critical saddle requiring nonlinear regularization? TW5 addresses this at an exactly realizable critical four-link Wilson block, keeping the full Haar integral and all boundary staples.
