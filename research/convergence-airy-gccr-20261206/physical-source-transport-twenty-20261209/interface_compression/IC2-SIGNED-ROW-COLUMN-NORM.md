# IC2 — signed row/column certificates for the physical interface norm

Status: **PROVED-DRAFT** for the analytic certificate. Finite examples in `checks.py` are exact algebraic checks, not a completed full-Wilson low-spectrum certificate.

## Trigger and primary mechanism

IC1 rules out positive product factors for the complete transfer. Keeping signed factors but estimating a tensor sum by the sum of their individual norms can still spend a factor comparable to its interface rank. We retrieved the row/column factorization underlying the Haagerup norm, in Timoney, [Some formulae for norms of elementary operators](https://jot.theta.ro/jot/archive/2007-057-001/2007-057-001-006.pdf), J. Operator Theory 57 (2007), pages 124–127, particularly the row/column estimate and the invertible coefficient changes in the proof of Theorem 1.3.

Our conclusion below concerns the ordinary operator norm on the spatial Hilbert tensor product. It does not identify that norm with the norm of a map on a C-star algebra. We give its short complete proof to prevent such a substitution.

## Theorem IC2.1 — coefficient-space balancing

For bounded operators `L_i` on `H_L` and `R_i` on `H_R`, let

\[
E=\sum_{i=1}^rL_i\otimes R_i.
\]

For every positive definite complex `r by r` matrix `Q`,

\[
\boxed{
\|E\|^2\le
\left\|\sum_{i,k}Q_{ik}L_iL_k^*\right\|
\left\|\sum_{k,l}(Q^{-1})_{kl}R_k^*R_l\right\|.} \tag{1}
\]

All factors, including half-block magnetic factors and gauge multiplicity spaces, remain in the stated physical Haar Hilbert norms.

**Proof.** Write `S=Q^(1/2)` and define

\[
L'_j=\sum_iL_iS_{ij},\qquad
R'_j=\sum_k(S^{-1})_{jk}R_k.
\]

Then `E=sum_j L'_j tensor R'_j`. It factors as a row operator with entries `L'_j tensor I`, followed by a column operator with entries `I tensor R'_j`. Their squared norms are the norms of `sum L'_j L'_j*` and `sum R'_j* R'_j`, respectively. Expanding the two sums gives (1). No commutativity among the `L_i` or among the `R_i` is used. ∎

## Theorem IC2.2 — a rational matrix inequality certificate

Suppose `Q,W` are Hermitian scalar matrices and `a,b>=0` satisfy

\[
Q>0,\quad
\begin{pmatrix}Q&I\\I&W\end{pmatrix}\succeq0,\quad
aI\succeq\sum_{i,k}Q_{ik}L_iL_k^*,\quad
bI\succeq\sum_{k,l}W_{kl}R_k^*R_l. \tag{2}
\]

Then `||E||<=sqrt(ab)`. If the physical matrices and all certificate entries are rational in an exactly specified Gram basis, these inequalities can be checked by rational congruence/inertia arithmetic. It is unnecessary to compute a matrix square root of `Q`.

**Proof.** The first block inequality implies `W>=Q^-1` by completing the square. The map `W -> sum W_kl R_k*R_l` preserves positive order: it is `R_col* (W tensor I) R_col`. Apply (1). ∎

Choosing `a=b=t` gives a convex feasibility problem in `Q,W,t`, after fixing the actual factors. Rescaling `Q` balances the two bounds. A nonorthonormal spin-network coefficient basis must use its exact Gram adjoint; Euclidean coefficient norm is not an acceptable substitute.

This does not turn infinite half-space operators into finite matrices merely because the interface rank is finite. Their operator inequalities in (2) must still be proved, or they must be approximated with paid actual-law errors. An unbounded exterior supremum or a vacuum probability average does not supply those inequalities.

## Calibration on the actual IC1 compression

For the maximally entangled projector,

\[
P_D=\frac1D\sum_{i,j=1}^D E_{ij}\otimes E_{ij}.
\]

Use `L_ij=E_ij`, `R_ij=E_ij/D` and `Q=I`. The left row square is `D I`; the right column square is `I/D`. Thus (1) proves `||P_D||<=1`, with equality. In contrast, summing the norms of its `D^2` displayed terms gives `D`. This exactly calibrates the signed row/column mechanism on `c P_4`, a local compression of the full Wilson operator with every magnetic plaquette retained. It is not a full-transfer numerical certificate.

## Complete-spectrum admission, with the normalization cost stated

This is an adapter, counted zero additional events. Let `A>=0` be the actual compact physical transfer with simple vacuum eigenvalue `lambda_0`; order its remaining eigenvalues across **all** required electric sectors. Let `B>=0` be compact and approximate `A^N`. (The actual bounded feature sandwiches considered here are compact.) Let `v` be a unit vector, and suppose a signed factorization certifies

\[
\|B-\alpha|v\rangle\langle v|\|\le h,
\qquad 0<\ell\le\lambda_0(B).
\]

The vector `v` need not be the unknown true vacuum. Rank-one min–max gives `lambda_1(B)<=h`.

If the approximation is one-sided,

\[
0\le A^N-B\le\epsilon\lambda_0^N I,
\]

then

\[
\boxed{(\lambda_1(A)/\lambda_0(A))^N\le h/\ell+\epsilon.} \tag{3}
\]

For only a two-sided norm error `||A^N-B||<=epsilon lambda_0^N`, the valid bound is

\[
\boxed{(\lambda_1(A)/\lambda_0(A))^N
\le (1+\epsilon)h/\ell+\epsilon.} \tag{4}
\]

Indeed `lambda_1(A)^N<=h+epsilon lambda_0^N`. In (3), `ell<=lambda_0(B)<=lambda_0^N`; in (4), `ell<=lambda_0(B)<=(1+epsilon)lambda_0^N`. This distinction matters for magnetic polynomial sandwiches, which need not obey one-sided operator order.

Equations (3)–(4) require the entire physical source space or a complete certified Galerkin residual. Testing one trial vector or a finite set of uncompleted fields is insufficient. The physical-time gate asks for fixed positive physical time `Na -> tau` and a bound below one uniform along the prescribed volume/refinement path. No such value has been certified here. IC3 next builds one common positive approximation when several proposed feature cuts do not commute.
