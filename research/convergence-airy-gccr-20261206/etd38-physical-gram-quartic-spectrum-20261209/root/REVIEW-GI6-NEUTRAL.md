# Scoped same-model review of GI6

2026-12-09. Reviewer: concurrent `neutral_replica` task. Read
`GI6-MEAN-ENERGY-INVERSE-OBSTRUCTION.md` in full. This is a same-model
mathematical review, not an external audit, interval run or Lean proof.
It adds zero ETD events.

No substantive defect was found. The following steps were independently
recomputed during this reading.

- The positive leading Bessel term gives
  `c_n(1)>=2^(-n)/((n+1)! F0(1))`. The displayed elementary logarithmic
  estimates imply GI6.2 for every n>=1; no high-spin Gaussian spectrum
  is being substituted for the actual logarithmic Wilson energy.
- Haar moments obey
  `I_(4N-2)/I_(4N)=(4N+2)/(4N-1)` and
  `I_(4N+2)/I_(4N)=(4N+1)/(4N+4)`. These give precisely the Dirichlet
  value `12N²/(4N-1)` and radial mean `3/(4N+4)`.
- The tensor source has mean `I_(2N)^4/I_(4N)^2=O(N^-3)` and unit norm.
  Concavity of z^s applies to its finite probability spectral weights,
  producing GI6.5 with the stated factor 4 ell. The source is already
  invariant under each loop conjugation, so the residual simultaneous
  Gauss projection does not change this calculation.
- With the stated delta_N, the energy of psi_N is at most E*/2. For
  delta_N<=1/4 and m_N<=1/2 its constant coefficient is nonnegative.
  Thus the pointwise lower bound on its square is legitimate and does
  not discard a possibly adverse cross term.
- `Lambda4<=4 sum |a_i|²` gives mean at most `12/(N+1)`. Jensen for
  z^(-p), followed by the pointwise source bound, gives GI6.7 with its
  exact constants. Choosing `1/2<s<min(p,1)` proves the divergence.
  For the central p=2 claim each individual expectation is finite:
  GI1's four-Haar inverse moment permits p<3, and every fixed psi_N is
  bounded. Thus this is not merely a sequence of undefined quadratic
  forms. No critical-p=1/2 conclusion follows.
- The fifth-loop character `chi_2=4x²-1` has Haar mean zero, unit Haar
  norm and even center parity. Tensoring it makes the source exactly
  vacuum orthogonal, leaves the first-four inverse moment unchanged,
  and adds only ell h_2 to the actual physical mean energy.

The specified graph has only temporal Wilson faces and a genuine
finite-gap electric transfer. It is not a periodic three-dimensional
spatial slice and not an interacting-four-dimensional counterexample.
The distinction from incoming TC6 is correctly stated: this is an
explicit continuous gauge-invariant polynomial construction for the
unbounded Gram inverse, not a repeated abstract two-state illustration.
