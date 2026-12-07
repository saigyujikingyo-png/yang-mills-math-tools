# Root cold review of TS1–TS3

Status: PASS within the displayed finite conditional and exact scalar scopes. This is a separate same-team task review, not external Fable or Neon review; zero ETD events.

Reviewed TS1–TS3 proofs plus checks.py and geometry_checks.py in full. Re-derived the following rather than inferring validity from a successful script:

1. Two neighboring parallel private links share exactly one face; five additional staples per link give eleven faces. Quaternion left/right transport gives an SO(4) matrix and |a|,|b|<=5 beta. The full rational geometry replay covers both local marks and24 actual nonabelian exterior cases.
2. Conditional Haar integration is exactly e^(a.u)Z4(|b+beta O^T u|), retaining the scalar. Its antipodal log ratio is monotone in transported angle; the zero-radius value is continuous. A source depending on private links needs its conditional moment and is not exterior-measurable by assertion.
3. The full pair character coefficient contains the single Fourier inversion factor d, not d^2 until c=1. The three probability-density Fourier multipliers are I_d/I_1. Odd-d terms may have negative characters, so the even denominator cannot be bounded below by1 without proof.
4. The coherent twisted and untwisted saddles are unique; Hessian determinants15^3 and35^3 give the prefactor(7/3)^(3/2). This is a conditional exterior countercontrol, not a typicality result.
5. Tail(delta_D) follows from the positive Bessel series, I_1>=kappa/2, |U_(d-1)|<=d, other multipliers<=1, and a decreasing ratio starting at d=D+1. Signed coefficient intervals are propagated with sign-aware endpoint swapping. Decimal output is outward-rounded; the rational arithmetic supplies the certificate.
6. The exact external/local scalar is (E_Q d+E_Q p)/(1+E_Q dp), with Q proportional to W A S E. Source-dependent M_m belongs in the external scalar. Every odd/even harmonic contribution in the finite numerator/denominator is retained; either tail is bounded by delta_D, not independently normalized character totals.
7. The zero-dipole positive-carrier counterexample has strictly positive higher half-integer characters and remains above target after the full tail. It is correctly not identified with a Wilson exterior law.

Replayed107 main exact assertions and1203 exact geometry assertions. Independently evaluated the positive one-dimensional S3 integral at90 decimal working precision for beta1 and4; the values lie in the author's exact rational intervals. That quadrature is floating diagnostic only. See ROOT-TS-QUADRATURE.json. No new production Wilson simulation or Lean replay was run.

Remaining physical input: control both actual source- and class-weighted harmonic families M_d,N_d under the stated exterior measure, or construct a larger real transverse integration with its global cocycle scalar paid. This review does not close physical P1/P2/P3.
