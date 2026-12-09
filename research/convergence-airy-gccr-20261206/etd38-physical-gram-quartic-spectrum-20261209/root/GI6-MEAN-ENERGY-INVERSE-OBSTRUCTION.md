# GI6 — mean physical energy cannot replace the strict window for an inverse

2026-12-09. **PROVED-DRAFT.** This is an exact continuous SU(2) Wilson
electric-graph countercontrol. It is not a theorem that the target interacting
four-dimensional measure violates a proposed estimate.

## Obstacle and dedicated source return

GI2 admits the complete strict physical spectral window. The incoming TC6
entropy theorem also admits states of bounded mean physical energy, but with
a weaker rare-event bound. Its complete proof and its finite two-state guard
were read at `1bdbe96d`. That abstract guard does not settle an unbounded
non-Abelian Gram inverse in a genuine continuous gauge theory.

After recording the trigger, read Hornik–Grün, *Amos-type bounds for modified
Bessel function ratios* (2013), Section2, including the complete positive-series
calculation and Lemma1 proof, and DLMF10.25.2. The useful mechanism is keeping
the positive leading coefficient of the Bessel series. The return below pays
the actual logarithmic Wilson energy of explicit finite polynomial sources;
it uses neither a diffusion generator in its place nor an artificial rare state.
The more elaborate optimal Amos bounds are not needed.

## 1. An actual continuous physical operator

Take four unfilled spatial cycles of length ell, attached at one vertex and
otherwise disjoint. Every original edge has its ordinary normalized temporal
Wilson kernel at beta=1; there are no spatial two-cells in this specified
graph. Tree gauge leaves four SU(2) holonomies with product probability Haar
and a single residual simultaneous-conjugation constraint. On the actual
physical Hilbert space the transfer is

    A = P_G tensor_i K_1^(ell),   lambda_0=1,   Omega=1.

Here the single-holonomy Peter–Weyl multiplier of degree n is
`c_n(1)=I_(n+1)(1)/I_1(1)`. The Hamiltonian, with step a=1, is the actual
`H=-log A` restricted to the physical space. On products of character modes,
its eigenvalue is `ell sum_i h_(n_i)`, where `h_n=-log c_n(1)`.
The Gauss-null complement of the raw space is excluded. These assertions
follow by leaf integration on each cycle, retaining every original kernel.

This fixed graph has a strictly positive physical spectral gap. The example
concerns admission of an unbounded multiplication observable, not failure of
that gap. A bouquet is not substituted for a periodic 3D spatial slice.

The positive series and `F0(1)<=e` give, for n>=1,

    c_n(1) >= 2^(-n)/[(n+1)! F0(1)],
    h_n <= 1+n log2+log((n+1)!).                         (GI6.1)

For `1/2<s<1` let `C_s=4+2/[e(2s-1)]`. Since
`log(n+1)!<=(n+1)log(n+1)` and
`log n<=n^(2s-1)/[e(2s-1)]`, the elementary estimates

    h_n <= 4n+2n log n <= C_s [n(n+2)]^s                 (GI6.2)

hold, with h0=0. Thus the true Wilson logarithmic energy is bounded above by
this fractional Casimir on the displayed source subspace. No uniform high-spin
quadratic approximation is used.

## 2. Polynomial concentration with a paid physical energy

Write `x_i=Re U_i` and let `I_(2m)=int x^(2m) dU`. Direct probability-Haar
integration, using density `(2/pi)sqrt(1-x^2)` on `[-1,1]`, gives

    I_(2m) = (2m)!/[4^m m!(m+1)!].                      (GI6.3)

For integer N>=1 define the nonnegative, center-even class polynomial

    b_N(U)=x^(2N)/sqrt(I_(4N)),
    u_N(U1,...,U4)=product_i b_N(U_i),
    m_N=int u_N=I_(2N)^4/I_(4N)^2.

Its norm is one. It is invariant under the full residual Gauss action and
under each of the four center flips. Formula (GI6.3), or its elementary
Beta-integral asymptotic, gives `m_N=O(N^-3)`.

Using `|grad x|^2=1-x^2` and the exact moment recurrence,

    int |grad b_N|^2 = 12 N^2/(4N-1) <= 4N.            (GI6.4)

The concavity of `z^s` applied to the probability spectral weights of b_N
therefore yields

    <u_N,H u_N> <= B_N := 4 ell C_s (4N)^s.             (GI6.5)

The source is a finite polynomial, so every spectral sum used here is finite.
In particular all energy and domain statements are literal, not limiting
claims about an unspecified bump.

Set `v_N=(u_N-m_N)/sqrt(1-m_N^2)`. It is a unit physical vector orthogonal
to the vacuum. Given E*>0, for N sufficiently large put

    delta_N = E*(1-m_N^2)/(2 B_N) <= 1/4,
    psi_N = sqrt(1-delta_N) + sqrt(delta_N) v_N.

Then `||psi_N||=1` and, since H1=0,

    <psi_N,H psi_N> <= E*/2.                            (GI6.6)

For N large enough that m_N<=1/2, the constant coefficient in
`psi_N=sqrt(delta_N/(1-m_N^2))u_N+
sqrt(1-delta_N)-sqrt(delta_N/(1-m_N^2))m_N` is nonnegative.
Consequently its square is at least
`delta_N u_N^2/(1-m_N^2)` pointwise. There is no subtraction of a rare-event
probability and no loss from uncontrolled source interference.

## 3. Divergent inverse under bounded mean energy

Use the actual four-holonomy adjoint matrix

    H4(U)=4 sum_i (|a_i|^2 I-a_i a_i^T),
    Lambda4=lambda_min(H4),     U_i=(x_i,a_i).

Under the probability density u_N², the exact radial moments are

    E |a_i|^2 = 3/(4N+4),
    E Lambda4 <= 4 sum_i E|a_i|^2 = 12/(N+1).

Jensen's inequality for `z^(-p)` and the pointwise source bound above give

    <psi_N, Lambda4^(-p) psi_N>
       >= [E*/(2 B_N)] [(N+1)/12]^p.                  (GI6.7)

For every `p>1/2`, choose `s` with `1/2<s<min(p,1)`. The right side grows
as `N^(p-s)` and diverges. For `p<3`, every term on the left is finite:
GI1 with four independent Haar holonomies gives a finite p-th inverse
moment, and each psi_N is a bounded polynomial. Thus, in particular,

    sup { <psi,Lambda4^(-2)psi> : ||psi||=1,
          psi physical and center-neutral, <psi,Hpsi><=E* } = infinity.
                                                                  (GI6.8)

This is already true at one fixed beta, on one fixed actual continuous graph.
It is stronger than a divergence caused solely by changing lattice volume or
the bare coupling. No assertion at the critical p=1/2 is made.

## 4. The obstruction also exists in the centered neutral channel

If vacuum orthogonality is required, attach a fifth unfilled cycle of the
same length. Let `chi_2(U5)=4(Re U5)^2-1`, whose Haar mean is zero and squared
norm is one. The source

    Psi_N = psi_N(U1,...,U4) chi_2(U5)

is normalized, gauge invariant, center-neutral in every loop, and orthogonal
to the true vacuum. Its actual physical mean energy is at most
`E*/2+ell h_2`, independent of N. Its first-four-holonomy inverse moment is
exactly the same as (GI6.7). Therefore the failure cannot be removed by
simply projecting away the vacuum or discarding charged sources.

## 5. Consequence for the main interface

The exact strict-window bridge estimate GI2 remains valid. Incoming TC6
remains valid too: its entropy price for a nonnegative unbounded observable
requires a finite corresponding thermal exponential moment. A polynomial
inverse singularity does not automatically have one. This example prohibits
using a bare mean-energy budget as a general substitute for GI2's strict
window when controlling Gram inverses. Additional source regularity or a
proved moment/thermal comparison is needed.

The example has no target4D spatial magnetic faces, so it does not disprove
a stronger, separately proved admission theorem exploiting that interaction.
It is a necessary regression control for any proposed general transfer or
source lemma. The U(1) adjoint matrix is identically zero and cannot satisfy
the same non-Abelian inverse premise in the first place. All physical4D
signed propagation and mass-gap obligations remain OPEN.

## Sources actually read

- Incoming [TC6 complete proof](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1bdbe96df246fdcef722991d5b8fe195329328b1/research/convergence-airy-gccr-20261206/etd36-low-energy-residual-20261208/thermal_compression/TC6-MEAN-PHYSICAL-ENERGY-ENTROPY.md).
- Hornik–Grün, [author article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4047631/),
  Section2 positive series and complete Lemma1 proof; Section4 Theorem3 proof
  was also read, but its stronger optimal-ratio conclusion is not needed.
- [DLMF10.25.2](https://dlmf.nist.gov/10.25.E2), positive defining series;
  its use as a formula is distinguished from reading a separate theorem proof.

This event is the actual continuous polynomial-source construction, not a new
count for the generic fact that a mean is weaker than a spectral cutoff.
