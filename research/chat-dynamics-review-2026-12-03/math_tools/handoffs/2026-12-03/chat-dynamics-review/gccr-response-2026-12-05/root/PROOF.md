# An actual Wilson large-magnetic-field pivot for GCCR

This note supplies an original-action omitted-space estimate rather than assuming the terminal collective gap. It concerns the total magnetic action on a finite periodic spatial slice. It is not a worst-exterior estimate for each small cube, and does not control the remaining low-field collective modes.

## 1. Original transfer, vacuum and an explicit normalization price

Let the spatial torus have all periods at least four. Write N for its number of positively oriented spatial links. In three dimensions its number of unoriented elementary plaquettes is also N. Work at beta>=1 with product normalized SU(2) Haar m. Define

\[
\mathcal V(x)=\sum_{p\ {\rm spatial}}\bigl(1-\operatorname{Re}U_p(x)\bigr),
\qquad M_\beta(x)=e^{-\beta\mathcal V(x)/2}.
\]

The electric convolution kernel per link is

\[
k_\beta(x,y)=\frac{e^{\beta(x\cdot y-1)}}{a_\beta},
\quad
a_\beta=\int_{S^3}e^{\beta(q_0-1)}\,dm(q).
\]

Its product K_beta is a positive self-adjoint Markov contraction. It commutes with simultaneous spatial gauge transformations. The scalar normalization of the original raw Wilson transfer is therefore

\[
\widetilde T_\beta=M_\beta K_\beta M_\beta .
\]

On the physical space insert the commuting gauge projection. The strictly positive continuous raw kernel has a simple positive Perron vector psi. Uniqueness and gauge covariance make psi gauge invariant; consequently the raw and physical Perron eigenvalues agree. Normalize its Haar norm to one and denote its eigenvalue by lambda_beta. No gap bound is used in this statement.

The sphere marginal q0 has density (2/pi)sqrt(1-q0^2). With v=1-q0,

\[
a_\beta
\le \frac{2\sqrt2}{\pi}\int_0^\infty e^{-\beta v}\sqrt v\,dv
=\sqrt{\frac2\pi}\,\beta^{-3/2}
\le\beta^{-3/2}.
\tag{1}
\]

For 0<r<=1 a chord ball of radius r around the identity has Haar mass at least r^3/48. This follows by integrating imaginary coordinates of radius r/sqrt2 in the positive hemisphere; the surface Jacobian is at least one. Choose r=beta^{-1/2} and let C be the product of these balls on every link. For x in C, telescoping a plaquette product gives |U_p-1|<=4r, hence V(x)<=8N/beta. For x,y in C, |x_e-y_e|<=2r and k_beta(x_e,y_e)>=e^{-2} beta^{3/2}.

The normalized raw test 1_C/sqrt(m(C)) gives

\[
\boxed{
e^{-A_0N}\le\lambda_\beta\le1,\qquad
A_0=10+\log48<14 .
}
\tag{2}
\]

Indeed the two magnetic half-potentials cost e^{-8N}, the electric kernel costs e^{-2N} beta^{3N/2}, and m(C)>=(beta^{-3/2}/48)^N. The test is not gauge invariant; it is legitimate because the raw and physical top eigenvalues coincide, as established above. The upper bound uses M<=1 and ||K_beta||=1.

Let pi=psi^2 m and let P be the exact ground-normalized physical transfer on the full gauge-invariant L2(pi), including the constant vacuum vector. The multiplication projections in §2 and their operator norms are on this full space; they need not preserve centering. Section 3 subsequently restricts to the centered physical space. Multiplication by psi is unitary from L2(pi) to the physical Haar space and conjugates P to T_phys/lambda_beta. In particular all following norms use the actual Perron normalization, not an unshifted trial Hamiltonian.

## 2. High-field source and operator bounds

Fix a magnetic energy density threshold u>0 and set

\[
B_u=\{x:\mathcal V(x)\ge uN\},\qquad
\kappa=\exp\{-N(\beta u/2-A_0)\}.
\]

If B_u is empty all estimates are trivial. Multiplication by its indicator commutes with the gauge projection, psi and M. The original kernel factorization gives

\[
\|\mathbf1_{B_u}P\|=\|P\mathbf1_{B_u}\|
\le\lambda_\beta^{-1}e^{-\beta uN/2}
\le\kappa .
\tag{3}
\]

This norm includes every gauge-invariant source, not just a fixed loop dictionary. Taking the adjoint on the constant vector also gives the vacuum tail pi(B_u)<=kappa^2.

There is a stronger, source-relative statement on a declared low-energy band. If w belongs to the spectral subspace of P for [zeta,1], zeta>0, then v=P^{-1}w exists on that subspace and ||v||<=||w||/zeta. Hence

\[
\boxed{
\int_{B_u}|w|^2\,d\pi
\le\frac{\kappa^2}{\zeta^2}\|w\|^2 .
}
\tag{4}
\]

Thus the rare-field claim is paid under the actual source-square weight. It is not inferred merely from the small unweighted probability of B_u.

## 3. Eliminate high-field fluctuations while retaining their mean

On the centered physical Hilbert space define

\[
O_B f=\mathbf1_{B_u}f-
\frac{\mathbf1_{B_u}}{\pi(B_u)}
\int_{B_u}f\,d\pi ,
\tag{5}
\]

with O_B=0 if pi(B_u)=0. This is the orthogonal projection onto functions supported in B_u and of zero pi mean. It annihilates constants and preserves gauge invariance. Its complement E_B retains every degree of freedom outside B_u and the single average inside B_u, subject together to the same global zero-mean constraint. Discarding that average instead would change the centered/vacuum problem.

From (3), ||P O_B||<=kappa. With

\[
A_B=O_BPO_B,\quad F_B=O_BPE_B,
\]

one has 0<=A_B<=kappa I and ||F_B||<=kappa. At a target zeta>kappa the actual omitted energy pivot is therefore positive:

\[
\boxed{\zeta I-A_B\succeq(\zeta-\kappa)I.}
\tag{6}
\]

The exact Schur complement on E_B is

\[
S_B(\zeta)=
\zeta E_B-E_BPE_B-F_B^*(\zeta I-A_B)^{-1}F_B.
\]

Completion of squares gives equivalence between positivity of this form and positivity of zeta I-P on the original centered physical space. In addition,

\[
\boxed{
0\preceq
F_B^*(\zeta I-A_B)^{-1}F_B
\preceq
\frac{\kappa^2}{\zeta-\kappa}E_B .
}
\tag{7}
\]

This is a paid original-Wilson pivot and cross-term cost. It requires no small within-B cross ratio. It does not give a positive lower bound on S_B itself.

## 4. A finite hybrid partition, and its cross term

One may combine this pivot with COL-66. Partition B_u^c into finitely many invariant orbit cells of diameter delta, using exact restriction of a finite cover, and use B_u as one additional label. On the good-cell fluctuation space O_G, the original within-cell comparison gives

\[
\|PO_G\|\le\theta,\qquad
\theta=\tanh(\beta\delta/2).
\]

The conditional-channel proof still applies after restricting a cell to B_u^c; only the cell diameter enters. The spaces O_B and O_G are orthogonal, while their P images need not be. Cauchy--Schwarz retains that cross cost:

\[
\boxed{\|P(O_B+O_G)\|\le\sqrt{\kappa^2+\theta^2}.}
\tag{8}
\]

The complement of O_B+O_G is exactly the finite deterministic label space, including the high-field mean. Thus COL-67 applies with the displayed fast omitted norm whenever it is below zeta. This is not a claim that the hybrid observation satisfies the stronger global source-loss inequality (66.1) with that same constant; (8) is the fast omitted norm needed for the Schur pivot.

The number of good cells remains large. Equation (8) removes the obligation to resolve every high-field fluctuation individually; it does not make the retained low-field table tractable by itself.

## 5. Physical-scale quantifiers

For any beta,u with beta u>=30, (2)--(3) imply kappa<=e^{-N}<=2^{-N}. For instance beta=64,u=1/2 is an analytical parameter control for every admissible spatial torus; it is not a sampled spectrum or the project's production coupling.

Now take a family of actual Wilson cutoffs with beta(a)->infinity and fixed positive physical side lengths a L_i(a)->ell_i. Then N(a) is of order a^{-3}. At every fixed u>0, eventually beta(a)u>=30 and

\[
\kappa(a)\le e^{-N(a)}=o(a^p)
\quad\hbox{for every fixed }p>0.
\tag{9}
\]

For a fixed target physical mass Delta, zeta(a)=e^{-a Delta}->1. The large-field pivot is uniformly positive and its full Schur correction (7) is o(a^p) for every p. The retained collective lower at order a remains unproved.

The same conclusion holds for expanding physical boxes whose spatial periods are at least a fixed positive physical size, on the same coupling family. This is still a statement at each finite cutoff and in its Perron vacuum. No continuum identification or phase uniqueness follows from it.

### Compatibility with the new COL-70 mesoscopic clock

The same high-field bound holds for every integer power s>=1:
\[
\|P^s\mathbf1_{B_u}\|\le\|P\mathbf1_{B_u}\|\le\kappa,
\qquad
\|\mathbf1_{B_u}P^s\|\le\kappa .
\tag{10}
\]
Consequently (4)--(7) apply to P^s, with target zeta_s=exp(-a s Delta), without an additional factor s. If a s tends to zero, the pivot remains uniformly positive; the cross cost is still o(a^p) for every fixed p under (9), in particular o(a s). This places the bound on the same original-law physical clock as COL-70, including its s=409R. It requires no supposition that COL-70's raw path observation is a deterministic slice partition.

The COL-70 range projection E0 and the magnetic projection E_B need not commute. Neither estimate licenses composing their marginal actions or reusing the original action after one deletion. One may use either exact split, or explicitly split the original target quadratic form into joint retained/omitted subspaces and account for all off-diagonal blocks. Positivity of the remaining low-field Schur form is still required. Formula (10) is a compatible original-transfer estimate, not a proof of positivity for a second induced-action deletion.

## 6. Exactly what this pays, and what it leaves

This is a global magnetic-density cutoff on the finite spatial slice. The normalization price e^{-A0 N} is extensive. Applying the same estimate to a small subcube while leaving a much larger exterior arbitrary would retain that price and would not give a local volume-uniform theorem. A separate local relative estimate is necessary for that purpose.

The set V<uN contains flat connections, center/holonomy modes, many weakly curved collective fields and possible localized rough clusters. Equations (3)--(9) do not control their excitation gap. In particular:

- the companion physical note shows that a worst parent cross-ratio criterion can fail even for specified low-magnetic-action families;
- the companion non-Abelian note exhibits actual finite-cutoff center-sensitive slow sources, preventing an unchecked all-sector transfer of the reduced commutator-oscillator gap;
- the signed return/Krylov certificate must still enclose the retained operator on the whole required space.

The useful GCCR consequence is narrower and concrete: one class of high-field omitted modes can be eliminated with an actual original-law positive pivot and source-relative error, leaving the low-field collective problem exposed.

## 7. Verification scope

The proof is analytical. The companion finite rational script checks the projection, vacuum retention, noncommuting block split, fast-omitted norm and Schur cost on positive finite matrices with an explicit Perron vector, plus arithmetic used in the cap constants. These are finite controls, not Wilson sampling, interval eigenvalue enclosures, or formalization of the analysis.
