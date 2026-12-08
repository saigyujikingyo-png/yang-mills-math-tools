# TS5 — full relative-stack orbit and an actual electric spectral bound

Status: PROVED-DRAFT. Original Wilson law, geometry and source contract:
REPORT.md §0. No deleted interactions, independent exterior, or tail
assumption. General abstract orbit factorization is inherited ETD27.

## Obstacle and inspected mechanism

TS4 shows that full one-slice source admission is stronger than a
physical spectral gap. It remains a sufficient route if an actual
quantitative estimate can be proved. An initial thermal-buffer repair
required a separate source-envelope/purity price; it is recorded below
but not passed off as paid dynamics.

Della Morte–Giusti, arXiv:1012.2562v1 §2 and §3.1–3.2, explicitly keeps
physical projectors, actual coordinate kernels and source insertions in
their correct order. Returning to TS1's relative cochains yields a
direct finite original-law estimate. The new input is the simultaneous
geometry of every temporal-spatial stack, its full-slice source contract,
and its electric-spectrum consequence; ETD27's abstract orbit algebra
is reused at zero novelty count.

## Commuting moves with every original face retained

For α=(r,s), use the explicit ζ_α of TS1 and define
\[
{\cal T}_\alpha:\quad h_3\mapsto h_3+1,\quad
 U_e\mapsto(-1)^{\zeta_{\alpha,e}}U_e.               \tag{TS5.1}
\]
These are commuting involutions. They preserve Haar, the equal h3 prior,
all other labels, and every source F(X). Combining the h3 change with
dζ_α=t_*+t_α multiplies each corrected face by (−1)^{t_α(p)}.
It reverses only the stack t_α, including at corners where other twists
are present: the multiplicative identity is cochain-wise and does not
depend on those other signs.

Write the complete original action as
\[
S=S_\perp+\sum_\alpha X_\alpha,\qquad
X_\alpha=\sum_{p\in t_\alpha}\beta_p W_{p,k,h}(U).
\]
Then S_perp is invariant under every move and
\[
X_\gamma({\cal T}_\alpha z)=(-1)^{1_{\gamma=\alpha}}X_\gamma(z),
\quad
\chi_e(h({\cal T}_\alpha z))=-\chi_e(h(z))\quad(e_3=1).
                                                               \tag{TS5.2}
\]
No original plaquette is deleted. The whole non-(2,3) action, including
magnetic and other temporal-twist faces, remains inside S_perp.

Let ν be product Haar and the original label prior times exp(S_perp).
It is invariant under the moves. For any admitted g(X)≥0, average over
all 2^(N2*N3) binary choices of moves. The action need not be free; only
invariance and TS5.2 are used. The exact integrals become
\[
Z_g=\int g\prod_\alpha\cosh X_\alpha\,d\nu,\quad
N_{e,g}=\int g\chi_e(h)\prod_\alpha\sinh X_\alpha\,d\nu.
\]
Thus, with the actual common normalizer,
\[
\boxed{\frac{N_{e,g}}{Z_g}
=E_{\nu_{\rm ev,g}}\!\left[\chi_e(h)\prod_\alpha\tanh X_\alpha\right],
\quad d\nu_{\rm ev,g}=
 \frac{g\prod_\alpha\cosh X_\alpha}{Z_g}\,d\nu.}     \tag{TS5.3}
\]
All exterior correlations remain in this positive measure. There are
no independently drawn stack fields.

For nonnegative couplings put C_α=Σ_{p∈tα}β_p. Since |W_p|≤1,
\[
\boxed{|N_{e,g}|/Z_g\le
       \Gamma:=\prod_\alpha\tanh C_\alpha.}        \tag{TS5.4}
\]
The proof works at each fixed X=x because all moves fix every link of
the slice. For arbitrary linear combinations of sources it follows that
−ΓB≤A_e≤ΓB as Hermitian forms. With the uniform full temporal prior,
TS3 strengthens this to 0≤A_e≤ΓB.

In the isotropic law, M_3=N0*N1 and every stack contains M_3 faces:
\[
\boxed{\|r_e(N)\|_\infty\le
 [\tanh(\beta M_3)]^{NN_3}\quad(e_3=1).}            \tag{TS5.5}
\]
This is a full-L² slice-source bound, with no representation cutoff.

## Actual physical electric spectrum

Set g=1 and use the uniform temporal H prior at fixed static k.
The exact ratio is Z_e(N)/Z_0(N) for the Gauss physical transfer.
Hold beta and the finite spatial geometry fixed and take N→∞.
Positive trace-class spectral root limits yield
\[
\boxed{\lambda_e/\lambda_0\le
 [\tanh(\beta M_3)]^{N_3}\quad(e_3=1).}             \tag{TS5.6}
\]
The bound holds for every N≥4, so one can also use only an even
subsequence without changing the limit. For general e≠0, relabel the
chosen spatial direction:
\[
\boxed{\lambda_e/\lambda_0\le
 \min_{i:e_i=1}[\tanh(\beta M_i)]^{N_i},\quad
 M_i=\prod_{j\in\{0,1,3\},\,j\ne i}N_j.}           \tag{TS5.7}
\]
These are global electric sectors inside the Gauss space. The estimate
does not cover neutral excited states or local Gauss violations.
Static magnetic mixtures require their separate Perron matching.

## Scale audit

For C>0,
\[
1-[\tanh C]^A\le A(1-\tanh C)\le2A e^{-2C}.         \tag{TS5.8}
\]
At fixed positive physical dimensions, A=NN_i is of order a^(−2),
M_i is of order a^(−2). Along a stipulated beta comparable to log(1/a),
the certified loss is at most
O(a^(−2) exp(−c a^(−2) log(1/a))). It tends to zero.
The electric energy lower bound produced by TS5.6 is
−(N_i/a) log(tanh(beta M_i)); this lower bound also tends to zero.
Neither conclusion says the true electric gap vanishes.

For the anisotropic diagnostic beta_(2i)=c/M_i, while all other original
couplings remain arbitrary nonnegative, the same argument yields
[tanh(c)]^(NN_i). This isolates the transverse-area price. It does not
transfer the diagnostic to the isotropic refinement for free.

The exact signed product can still contain useful collective
cancellation. An actual occupation or transport theorem must improve
the crude supremum C_α=beta M_i without changing the original measure.
That remains open.

## Positive two-time source repair — zero extra event

The proper vacuum source matrix is
\[
G^0_{ab}=\langle F_a\Omega,F_b\Omega\rangle,\quad
C^0_{ab}(N)=\langle F_a\Omega,(A/\lambda_0)^NF_b\Omega\rangle.
\]
A charge-e source maps the neutral vacuum to E_e; the neutral source
space needs vacuum subtraction. Finite spin networks exhaust the
finite-lattice physical space after multiplication by Ω>0. Their
two-time compressed norms tend to the corresponding physical norms,
not the diagonal posterior norm TS3.3. This standard density consequence
is documented to fix source placement, not counted as a new event.

A thermal-buffer adapter is available, with explicit unpaid inputs.
Let ρ_L=E_0 A^(2L)/Tr(E_0 A^(2L)), with Perron probability p0. Define
\[
G^L_{ab}=\operatorname{Tr}(\rho_L M_{\overline F_aF_b}),\quad
C^L_{ab}(N)=\operatorname{Tr}(\rho_L M_{\overline F_a}
                 (A/\lambda_0)^N M_{F_b}).
\]
For a finite source space suppose
||F||∞²≤K〈F,G^L F〉 and let u_L=Tr(ρ_L²). Then p0≥u_L.
Positivity gives C^L≥p0 C^0 and, by separating the Perron component,
\[
p_0G^0\ge[1-K(1-p_0)]G^L
        \ge[1-K(1-u_L)]G^L.
\]
If D=1−K(1−u_L)>0, the min-max principle implies
\[
\lambda_j(C^0,G^0)\le D^{-1}\lambda_j(C^L,G^L).      \tag{TS5.9}
\]
Use j=1 in a nonzero electric source sector and j=2 in a neutral finite
space containing 1. The latter's true vacuum compression has first
eigenvalue one. This adapter requires actual purity, source envelope,
Perron normalization, full source-tail control and physical time. It
does not independently solve the neutral-purity gate and is not used
in TS5.5–TS5.7.

## Limits

No ETD11 tail or reflection positivity estimate was used in the new
stack bound. The binary algebra also exists for compact U1 center
subgroups; these structural results do not distinguish confinement
from Coulomb physics. Physical signed contraction, neutral spectrum,
space/continuum matching and the mass gap remain OPEN.

