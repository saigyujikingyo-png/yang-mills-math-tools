# GI3 — dense actual anchors remove the box-volume loss

2026-12-09. **PROVED-DRAFT.** The gap below is the classical spatial adjoint
connection gap G(U), not the Wilson transfer gap. The probability/source law
is nevertheless the original finite4D Wilson law or its complete physical
spectral-source law from GI2.

## Trigger and source

TG2 selects one good seed in each box. Its path comparison pays the entire
box volume and gives order1/[beta log V]. But the conditional private law
supplies a positive density of good seeds. Read Bandeira–Singer–Spielman,
arXiv:1204.3873v2, Section3.1, scalar norm-vector argument and Lemma3.3 proof.
Use the modulus to transfer a scalar Poincare bound to vector amplitudes;
we derive the subset-anchor version below. Their synchronization theorem
does not provide Wilson occupation, and is not invoked for that purpose.

## Original geometry and deterministic estimate

Use the TG2 spatial seeds on the4-spaced grid of a time-2 slice; at seed x
the plaquette pair01,03 has private direction0 links x+hat1,x+hat3.
Set `C_beta=32(1+6 beta)`, `kappa0=1/(2 C_beta)`.
The inherited TG3 exact conditional tail implies each seed is good with
probability at least1/2 when good means `lambda_min(H_x)>=kappa0`.
All selected private links in the slice are noncofacial. Conditional on
their common original complement and labels the good indicators are
independent; no independence after averaging is claimed.

Let `n_j=floor(N_j/4)` for j=0,1,3, choose1<=r<=min n_j, and partition each
seed coordinate into chunks of between r and2r-1. Absorb remaining vertices
in the last chunk. Each vertex box Q then has at least r³ seeds, at most
M=(8r-1)³ vertices, and maximal side length ell<=8r-1. Let Y_Q be its good
seeds. Except on an event of conditional probability at most exp(-r³/16),

\[
 |Y_Q|\ge\tfrac14\#\{\hbox{seeds in }Q\}
          \ge\rho_0|Q|,\qquad \rho_0=1/2048.             \tag{GI3.1}
\]

This follows from the multiplicative Chernoff bound for independent
Bernoulli variables of means>=1/2. It can also be obtained directly by
Markov applied to2^(-#good): `Pr(#good<s/4)<=2^(s/4)(3/4)^s<=exp(-s/16)`.

Write `E_Q(f)=sum_(edges inside Q)|f_x-Ad(U_xy)f_y|²` and g_x=|f_x|.
Loop telescoping and disjoint seed-pair edge sets give

\[
 \kappa_0\sum_{x\in Y_Q}|f_x|^2\le8E_Q(f).             \tag{GI3.2}
\]

The factor8 includes the common edge of the two plaquettes at one seed.
The pointwise reverse triangle inequality gives `E_scalar(g)<=E_Q(f)`.
For the scalar Neumann box, the product cosine eigenfunctions give
`Var_Q(g)<=ell² E_scalar(g)/4`: in one dimension the first positive
eigenvalue is4 sin²(pi/(2ell))>=4/ell², and tensorization gives the stated
three-dimensional constant. If `m=|Q|^-1 sum g`, then

\[
 \|g\|_Q^2=\operatorname{Var}_Q(g)+|Q|m^2
 \le\frac2{\rho_0}\sum_{Y_Q}g^2
       +(1+2/\rho_0)\operatorname{Var}_Q(g).
\]

Combining these two bounds proves, for EVERY adjoint vector field,

\[
 \|f\|_Q^2\le K_r E_Q(f),\qquad
 K_r=\frac{16}{\rho_0\kappa_0}
       +(1+2/\rho_0)\frac{(8r-1)^2}{4}
 \le65552(C_\beta+r^2).                               \tag{GI3.3}
\]

Only amplitude fluctuation is controlled by the scalar Poincare inequality;
the actual loop anchors control the vector constant mode. No common gauge
axis or independent exterior is assumed.

## Actual full-source conclusion

Let `L_U` be the full spatial connection Laplacian and `G(U)=lambda_min(L_U)`.
Sum(GI3.3) over disjoint boxes and drop remaining nonnegative edge energies.
Writing B_box for the number of boxes,

\[
 \Pr\{G<K_r^{-1}\mid\hbox{middle-bridge endpoints}\}
 \le\delta_r:=B_{\rm box}e^{-r^3/16}\le V e^{-r^3/16}. \tag{GI3.4}
\]

The same estimate holds source-free in the periodic Wilson law. For the
actual spectral window of GI2 it becomes the complete operator bound

\[
 P_\theta\mathbf1_{\{G<K_r^{-1}\}}P_\theta
 \preceq\theta^{-2}\delta_r P_\theta.                 \tag{GI3.5}
\]

Thus for every normalized physical wavefunction in the entire admitted
window, not merely a fixed-degree source family, the bad probability is
at most theta^-2 delta_r. No source rank factor occurs. Choose
`r=ceil((16 log(V/delta))^(1/3))`, if it fits every seed side. Then the
classical gap is at least

\[
 \frac{c}{1+\beta+\log^{2/3}(V/\delta)}
\]

outside sourced mass theta^-2 delta. For fixed positive physical side
lengths, beta comparable to log(1/a), and delta a fixed power of a,
this is order1/log(1/a), improving the previous order1/log²(1/a).
These are dimensionless classical connection eigenvalues. Multiplying
them by a^-2 does not identify a physical Yang–Mills Hamiltonian.

## Next obstacle

A high-probability positive gap does not yet bound its expected inverse:
rare almost-flat configurations might dominate. GI1's genuine second
inverse moment supplies the separate integrability input for the next
return. Center signs remain invisible to the adjoint operator.
