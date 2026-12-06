# DC-01: a center projection repairs the bookkeeping, but leaves a sector-weight estimate

Independent mathematical audit, 2026-12-06. This note concerns a finite lattice
at theta=0, the ordinary SU(2) Wilson theory, and the proposed use of
`Pi_+=(I+C_123)/2` in the H3 purity bridge. It does not establish a continuum or
infinite-volume mass gap. The exact results below are finite-dimensional or
trace-class operator algebra; the perturbative discussion is explicitly
separated from them.

## Verdict

The proposed projection is a legitimate intermediate construction. Its
partition function and purity have exact definitions and exact bridges. It
does **not**, by itself, convert the one-well ultraviolet estimate into an
estimate for the original full physical trace.

There are two separate costs:

1. Recovering the full trace requires the relative weight of the omitted
   center-parity sector at the same physical circumference. The correction
   depends on both `R(T)` and `R(2T)` and can be written exactly.
2. The earlier unprojected ordering `Z_m<=Z_0` does not automatically imply
   `Z_m^+<=Z_0^+`. The projected purity identity is exact, but dropping its
   negative doubled-circumference free-energy term needs a new inequality.
   A strictly positive transfer-kernel countermodel below disproves that
   inference from the old operator premises alone. It is not a Wilson gauge
   counterexample.

A safe repaired sufficient condition keeps the **unprojected** vortex free
energy and adds an explicit center-sector weight bound; see Proposition 4.

**Concurrent extension.** The separately proved coordinate-even comparison
for `Pi_S=product_(i in S)(I+C_i)/2`, including the full neutral projection,
is recorded in [UPSTREAM-DC01-INTEGRATION.md](UPSTREAM-DC01-INTEGRATION.md).
Its Wilson seam-pairing proof supplies a sign for that different projected
bridge. It does not resolve the single-C123-even ordering discussed here,
and full-trace restoration still costs the omitted-sector weight.

## 1. Definitions and physical scope

Fix a finite spatial lattice and magnetic background `m`. Let `T_m` be the
positive physical Wilson transfer operator. For readability write `t` for a
positive integer Euclidean circumference; the equations also hold for a
positive trace-class heat semigroup `exp(-t H_m)` whenever all displayed
traces are finite. Use the same transfer normalization at `t` and `2t`.

Let `C_i` multiply the links crossing the noncontractible cut in direction
`i` by the center element `-I`. On the gauge-invariant Hilbert space these
are commuting self-adjoint unitary involutions. They commute with `T_m`:
every plaquette is invariant under a cut flip, including a twisted spatial
plaquette, and both the electric convolution and the Gauss projector are
also invariant. Set

\[
C=C_{123}:=C_1C_2C_3,\qquad
\Pi_\pm=\frac{I\pm C}{2}.
\]

The projections are orthogonal, commute with `T_m`, and sum to the identity.
Define

\[
Z_m^\pm(t)=\operatorname{Tr}(\Pi_\pm T_m^t),\qquad
Z_m(t)=Z_m^+(t)+Z_m^-(t),
\tag{1}
\]

\[
Y_m(t)=\operatorname{Tr}(C T_m^t)
       =Z_m^+(t)-Z_m^-(t).
\tag{2}
\]

The temporal-twist representation identifies `Y_m(t)` with
`Z(k=(1,1,1),m;t)`. At theta=0 the latter is an integral of strictly positive
Wilson weights, so it is positive. Consequently, whenever the transfer
construction has the stated Wilson interpretation,

\[
0\le R_m(t):=\frac{Z_m^-(t)}{Z_m^+(t)}<1.
\tag{3}
\]

This inequality gives no small upper bound on `R_m`: it may be arbitrarily
close to one. At beta=0 a projected trace can vanish; formulas involving its
logarithm are restricted to a nonzero sector, or interpreted by a limit.

### 1.1 This is not the projection onto a single electric-flux sector

For electric flux `e in (Z_2)^3`, `C` has character
`(-1)^(e_1+e_2+e_3)`. Therefore

\[
\mathcal H_m^+
 =\bigoplus_{e_1+e_2+e_3=0\ ({\rm mod}\ 2)}\mathcal H_{m,e},
\qquad
\mathcal H_m^-
 =\bigoplus_{e_1+e_2+e_3=1\ ({\rm mod}\ 2)}\mathcal H_{m,e}.
\tag{4}
\]

Each parity subspace contains four electric-flux sectors. In particular,
`Pi_+` is not the projector onto `e=(0,0,0)`. At the triple-twist classical
ground doublet, the characters `e=000` and `e=111` have opposite parity,
but that two-state fact does not determine the center charges of every
excited state.

Ordinary periodic SU(2) gauge invariance does not already impose `C=+1`.
Using the projection as an intermediate estimate is legitimate. Replacing
the target Hilbert space by its range would narrow the original all-sector
claim; it would have to be stated and separately justified.

## 2. Exact full-to-projected purity correction

For a nonzero sector define

\[
u_m^\pm(t)=\frac{Z_m^\pm(2t)}{Z_m^\pm(t)^2},\qquad
\psi_m^\pm(t)=-\log u_m^\pm(t),
\]

and similarly `u_m=Z_m(2t)/Z_m(t)^2`, `psi_m=-log u_m`.
Because the projection commutes with the transfer and is idempotent,
`u_m^+` is the purity of an actual normalized density operator on
`H_m^+`; it is not a signed partition-function quotient.

### Proposition 1: exact correction

For every allowed `t`,

\[
\boxed{
\psi_m(t)=\psi_m^+(t)
 +2\log(1+R_m(t))-\log(1+R_m(2t)).
}
\tag{5}
\]

**Proof.** Substitute `Z_m(t)=Z_m^+(t)(1+R_m(t))` at `t` and `2t`
in `psi_m=2 log Z_m(t)-log Z_m(2t)`. No approximation is involved.

The equivalent purity and consistency formulas are

\[
\boxed{
u_m(t)=\frac{u_m^+(t)+R_m(t)^2u_m^-(t)}{(1+R_m(t))^2}
      =u_m^+(t)\frac{1+R_m(2t)}{(1+R_m(t))^2},
}
\tag{6}
\]

\[
R_m(2t)=R_m(t)^2\frac{u_m^-(t)}{u_m^+(t)}.
\tag{7}
\]

When the minus sector has zero trace, (6) is interpreted directly with its
contribution zero; no definition of `u_m^-` is then needed.

The correction in (5) has **no general sign**. In particular,
`psi_m>=psi_m^+` is not a general theorem about orthogonal projection.
For example, take the plus-sector transfer eigenvalues to be one eigenvalue
`1` and 99 eigenvalues `1/10`, and the minus-sector spectrum to be `9/10`.
At `t=1`,

\[
u_+=\frac{1.99}{10.9^2}\simeq0.01675,
\qquad
u=\frac{2.8}{11.8^2}\simeq0.02011>u_+.
\]

The full purity is larger, and the full `psi` smaller, than the projected
one. This example even has a largest eigenvalue in the plus sector and
`Tr(C T^n)=1+99(1/10)^n-(9/10)^n>0` for every integer `n>=1`.

### Proposition 2: usable sufficient and necessary weight bounds

Since `R_m(2t)>=0`, (5) immediately gives

\[
\boxed{\psi_m(t)\le\psi_m^+(t)+2\log(1+R_m(t)).}
\tag{8}
\]

Thus `psi_m^+(t)<=epsilon_+` and `R_m(t)<=r` suffice for
`psi_m(t)<=epsilon_++2 log(1+r)`.

In the opposite direction, each normalized sector purity is at most one,
so (6) gives

\[
\boxed{
\psi_m(t)\ge g(R_m(t)),\qquad
g(r)=2\log(1+r)-\log(1+r^2).
}
\tag{9}
\]

For the Wilson range `0<=r<=1`, `g` is increasing. If
`psi_m(t)<=epsilon<log 2`, a necessary condition is

\[
R_m(t)\le r_\epsilon
 :=\frac{e^\epsilon-1}
 {1+\sqrt{1-(e^\epsilon-1)^2}}
 =\frac\epsilon2+O(\epsilon^2).
\tag{10}
\]

The condition is attained by a model with a single state in each parity
sector. For `epsilon=1/4097`, the required ratio is of order `1.22e-4`,
not merely less than one. A proof of a small projected purity cannot pay
this missing ratio by itself.

Equivalently, with `p_+=1/(1+R)` and `p_-=R/(1+R)`,
`u=p_+^2 u_++p_-^2 u_-`. The required extra estimate is concentration of
the thermal state in one parity sector.

## 3. Projected vortex bridge: exact identity, unpaid sign

Use the same center cut and parity convention in the periodic magnetic
background `0` and in the twisted background `m`. Define

\[
F_m(t)=\log\frac{Z_0(t)}{Z_m(t)},\qquad
F_m^+(t)=\log\frac{Z_0^+(t)}{Z_m^+(t)}.
\tag{11}
\]

### Proposition 3: exact identities

Direct subtraction gives

\[
\boxed{
\psi_0^+(t)=\psi_m^+(t)+2F_m^+(t)-F_m^+(2t).
}
\tag{12}
\]

Also

\[
\boxed{
F_m^+(t)=F_m(t)-\log(1+R_0(t))+\log(1+R_m(t)).
}
\tag{13}
\]

Equation (12) is the valid projected version of the **identity** in 3A.
The inequality
`psi_0^+<=psi_m^++2F_m^+(t)` additionally requires
`F_m^+(2t)>=0`. It is not supplied by the identity.

The old two-direction transfer proof establishes `Z_m<=Z_0` for the
specified purely spatial twists. That proof drops a center insertion by
`|Tr(U A)|<=Tr A`. After the parity projection is inserted, changing a
spatial direction into transfer time changes which twists are residual
spatial twists and which are closing center insertions. The projector
becomes a sum of different twist sectors; the old trace estimate does not
preserve the needed same projected comparison automatically.

Equation (13) displays the missing information without any geometric
notation. Knowing only `F_m>=0` and `R_0,R_m in [0,1]` yields the weak bound

\[
F_m^+(t)\ge-\log2,
\tag{14}
\]

which is not small on the proposed `1/4097` scale. A sufficient extra
condition for `F_m^+(t)>=0` is `R_m(t)>=R_0(t)` together with `F_m(t)>=0`.
Alternatively one can prove the projected partition-function ordering
directly, or control the exact signed combination
`2F_m^+(t)-F_m^+(2t)` without discarding its last term.

### 3.1 A strictly positive-kernel countermodel to the automatic inference

This example is finite-dimensional operator algebra, **not** a Wilson
gauge-theory counterexample. It demonstrates that the old abstract
transfer premises do not suffice for projected ordering, even at even
circumferences and with positive center-inserted traces.

On `R^4`, put

\[
C=\begin{pmatrix}0&I_2\\I_2&0\end{pmatrix},\qquad
T_j=\begin{pmatrix}A_j&B_j\\B_j&A_j\end{pmatrix},
\]

\[
A_0=\begin{pmatrix}21/40&3/8\\3/8&21/40\end{pmatrix},\quad
B_0=\begin{pmatrix}1/40&3/40\\3/40&1/40\end{pmatrix},
\]

\[
A_m=\begin{pmatrix}99/200&1/20\\1/20&99/200\end{pmatrix},\quad
B_m=\begin{pmatrix}79/200&1/20\\1/20&79/200\end{pmatrix}.
\]

Both transfers are symmetric positive definite, all their matrix entries
are strictly positive, and each commutes with the same permutation
involution `C`. Their sector spectra are

| Operator | C-even spectrum | C-odd spectrum |
|---|---|---|
| `T_0` | `1, 1/10` | `4/5, 1/5` |
| `T_m` | `99/100, 79/100` | `1/10, 1/10` |

The decreasingly sorted full spectra obey

\[
(0.99,0.79,0.1,0.1)\le(1,0.8,0.2,0.1)
\]

coordinate by coordinate, so `Tr(T_m^n)<=Tr(T_0^n)` for every integer
`n>=1`. Furthermore

\[
\operatorname{Tr}(C T_0^n)
 =1+(0.1)^n-(0.8)^n-(0.2)^n>0,
\]

\[
\operatorname{Tr}(C T_m^n)
 =(0.99)^n+(0.79)^n-2(0.1)^n>0.
\]

Nevertheless,

\[
Z_m^+(2)=1.6042>1.01=Z_0^+(2),
\]

\[
Z_m^+(4)=1.35009682>1.0001=Z_0^+(4).
\]

Thus the projected free energies at both `t=2` and `2t=4` are negative.
A special Wilson theorem could still imply a projected ordering, but it
would have to use additional structure and supply a new proof.

The accompanying standard-library script `dc01_projection_checks.py`
reconstructs the displayed matrices with exact rational entries. It checks
the common involution, both projectors, strictly positive entries, an
explicit complete orthogonal eigenbasis, positive definiteness, commuting
relations, projected and unprojected traces, and the even-circumference
reversal. It also records the all-power analytic proof above; checking
powers 1 through 32 is supplementary and is not substituted for that proof.
Its deterministic output is `DC01-PROJECTION-CHECKS.json`. Reproduce it with

```sh
python -I -B dc01_projection_checks.py > DC01-PROJECTION-CHECKS.json
```

## 4. A safe repaired H3 sufficient condition

The unprojected identity and ordering from the previous audit remain
available:

\[
\psi_0(t)=\psi_m(t)+2F_m(t)-F_m(2t),\qquad F_m(2t)\ge0.
\tag{15}
\]

### Proposition 4: retain the magnetic free energy and pay sector weight

If, at one specified lattice and circumference,

\[
\psi_m^+(t)\le\epsilon_+,\qquad
R_m(t)\le r,\qquad F_m(t)\le f,
\]

then

\[
\boxed{\psi_0(t)\le\epsilon_++2\log(1+r)+2f.}
\tag{16}
\]

**Proof.** Insert (5) into (15), then use
`-log(1+R_m(2t))<=0` and `-F_m(2t)<=0`.

This condition needs no unproved sign of `F_m^+`. Its three inputs have
different meanings:

- `epsilon_+` controls excitations inside the retained parity sector;
- `r` controls the discarded center-parity thermal weight;
- `f` compares the full twisted and periodic magnetic backgrounds.

All three estimates must be uniform in the limits needed later. Projection
does not merge them into one ultraviolet calculation.

Alternatively, using only projected vortex data gives the exact full-target
formula

\[
\boxed{
\begin{aligned}
\psi_0(t)={}&\psi_m^+(t)+2F_m^+(t)-F_m^+(2t)\\
 &+2\log(1+R_0(t))-\log(1+R_0(2t)).
\end{aligned}}
\tag{17}
\]

Here the missing full-trace correction has moved to the periodic background.
It has not disappeared. If the proposed theorem concerns only `H_0^+`,
equation (12) is its target identity; if it concerns the original full
`H_phys`, equation (17) is the required bookkeeping.

## 5. When a single-well oscillator equals the even perturbative tower

There is a valid precise statement, but its hypotheses must be shown.

### Proposition 5: exact two-well intertwining lemma

Suppose an explicitly defined decoupled model has

\[
\mathcal H_{\rm dec}=\mathcal H_A\oplus\mathcal H_B,\qquad
H_{\rm dec}=H_A\oplus H_B,
\]

and a unitary involution `C` interchanges `H_A` and `H_B`, commutes with
`H_dec`, and hence satisfies `H_B C=C H_A` on the appropriate domain.
For `f in H_A`, define

\[
J_\pm f=\frac{f\pm Cf}{\sqrt2}.
\tag{18}
\]

Then `J_pm` is a unitary map from `H_A` onto the `C=pm1` subspace, and

\[
H_{\rm dec}J_\pm=J_\pm H_A.
\tag{19}
\]

**Proof.** The two wells are orthogonal, so (18) preserves inner products.
An eigenvector of `C` is determined uniquely by its `H_A` component,
which proves surjectivity. The intertwining identity follows from the
commutation hypothesis. The same proof applies directly to transfers.

It follows that the entire even and odd towers, not just their ground
states, have the same trace as one well:

\[
Z_+(t)=Z_-(t)=Z_A(t),\qquad
\psi_+(t)=\psi_-(t)=\psi_A(t).
\tag{20}
\]

For the triple-twist perturbative model, each center cut changes the
orientation sign of the flat holonomy triple. Consequently `C_123`, an
odd number of flips, exchanges the two classical wells. If perturbation
theory is defined as a direct sum of the two locally gauge-reduced towers,
and the center action is carried through this construction, Proposition 5
justifies equating the one-well oscillator trace with the `C_123`-even
trace of that **decoupled perturbative model**.

It does not justify the equality for the full Wilson transfer. A small
neighborhood of one classical well is not an invariant Hilbert subspace
of the interacting transfer. Tunnelling, configurations outside the
neighborhoods, and the uniform errors in replacing the transfer by local
oscillators remain to be controlled. Other center operators can act
nontrivially inside a well, so this argument also does not identify the
single-well oscillator tower with one particular electric-flux sector.

### 5.1 Fixed aspect ratio: retain the oscillator contribution

In the exactly decoupled perturbative model,

\[
Z_{\rm dec}(t)=2Z_{\rm osc}(t),\qquad
\psi_{\rm dec}(t)=\log2+\psi_{\rm osc}(t).
\tag{21}
\]

At a fixed aspect ratio `rho=t/L`, the formal weak-renormalized-coupling
limit retains the finite oscillator contribution. In particular, the
independently reproduced diagnostic at `rho=3` is

\[
\psi_{\rm osc}(3)\simeq7.8114729433\times10^{-5},\qquad
\log2+\psi_{\rm osc}(3)\simeq0.693225295289.
\]

The limiting expression is `log 2+psi_osc(rho)`, not exactly `log 2` at
fixed finite `rho`. An additional `rho->infinity` limit removes the
oscillator term in this decoupled model. It still does not remove the
doublet contribution.

None of (20)-(21) asserts exact degeneracy at finite Wilson coupling.
At theta=0 the finite-lattice positive transfer has a simple Perron
eigenvalue; the missing estimate concerns the size of the nonperturbative
splitting and the associated thermal-sector weights. Bare
`beta(a)->infinity` at fixed physical volume must also not be identified
with sending the renormalized coupling at scale `L` to zero.

## 6. Fractional instantons and a very long chimney: what they do not yet prove

The twisted-torus literature gives semiclassical tunnelling contributions
with the SU(2) fractional-instanton exponential
`exp(-4 pi^2/g^2)` and electric-flux splittings. Such a semiclassical
formula is not, without further estimates, a rigorous lower bound on a
finite-Wilson spectral splitting uniform in the lattice cutoff, physical
box, and the gluing operations required by a finite-volume criterion.

For the exact toy model consisting of two identical towers separated by
a positive splitting `Delta`,

\[
Z_-(t)=e^{-t\Delta}Z_+(t),\qquad
\psi(t)=\psi_+(t)+g(e^{-t\Delta}).
\tag{22}
\]

This is useful bookkeeping for the tunnelling cost. For a genuinely
interacting spectrum, excited-state ratios need not be given by one
common splitting; a bound on the two lowest energies alone is not an
upper bound on the full ratio `R(t)` without also controlling the
remaining tower.

If `Delta L` is exponentially small in the inverse renormalized coupling,
the aspect ratio needed to make `t Delta` large is correspondingly large.
Proving a statement at that circumference does not prove that it can be
transported to the geometric aspect ratio or spatial volume demanded by
the proposed amplification criterion. Spatial gluing, normalization,
cutoff uniformity and sector weights remain additional estimates. The
linear ground-energy contribution to magnetic free energy is another
cost when one replaces the exact free-energy difference by `2F_m(t)`;
it is treated separately in the companion audit.

## 7. Minimal revised claim suitable for the repository

The following is a mathematically honest replacement for an unconditional
projection repair:

> On each finite theta=0 SU(2) Wilson lattice, the `C_123` parity projection
> yields exact identities (5), (12), (13), (15) and (17). In a decoupled
> two-well model with an explicitly intertwined center action, its even
> trace equals the one-well trace. To obtain the original full periodic
> purity bound, one must additionally bound the discarded sector weight
> and the magnetic free energy as in (16), or supply a projected bridge
> together with its doubled-circumference sign and the periodic
> full-to-projected correction. These estimates, and the required
> spatial-volume propagation, remain open inputs.

This retains the useful projection while exposing exactly which estimates
would constitute new progress.

## Primary references and provenance

- All numbered operator identities, the intertwiners, and both algebraic
  countermodels in this note are proved above; they do not depend on a
  claimed external Yang--Mills proof.
- The fixed-background magnetic/temporal-twist Fourier distinction is
  explained in von Smekal and de Forcrand, *Electric and Magnetic Fluxes
  in SU(2) Yang--Mills Theory*, Section 2:
  <https://arxiv.org/pdf/hep-lat/0209149>.
- The RTN Collaboration studies `m=(1,1,1)` and the difference between
  `e=(1,1,1)` and `e=0` electric-flux energies in *Instanton-like
  contributions to the dynamics of Yang--Mills fields on the twisted
  torus*, Phys. Lett. B 305 (1993):
  <https://arxiv.org/abs/hep-lat/9302007>. Only its primary abstract was
  available in the present retrieval; no detailed formula from its full
  text is used here.
- Poppitz and Wandler, *Gauge theory geography: charting a path between
  semiclassical islands*, Section 3.2.1 and Section 5.1.1, distinguish
  center-related classical vacua, perturbative degeneracy, and
  semiclassical tunnelling in a unit spatial-twist example:
  <https://arxiv.org/pdf/2211.10347>. The two-orbit classification for the
  triple twist in this project is established directly in
  `H3-TWIST-PURITY-AUDIT.md`; the modern example is not silently substituted
  for that classification.
- The free-oscillator number is independently reproduced by
  `twist_purity_diagnostic.py` and recorded in
  `TWIST-PURITY-DIAGNOSTIC.json`. It is a floating diagnostic, not an
  interval certificate or an interacting full-trace estimate.
