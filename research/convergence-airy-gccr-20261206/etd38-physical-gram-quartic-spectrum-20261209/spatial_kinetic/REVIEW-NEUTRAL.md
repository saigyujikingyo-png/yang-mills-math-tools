# Scoped same-model review by neutral_replica

2026-12-09. Read the full SK1–SK5 proof text in REPORT.md. This is a same-model task review, not an external independent model/human audit, Lean verification, interval spectral computation, or a checker replay.

- SK1: the exact spanning-tree leaf integral, cycle covariance R R^T, Haar-rescaling constant, global unique-flat magnetic localization, and Hilbert–Schmidt dominated convergence are consistent at fixed geometry. The intermediate tree-reduced operator precedes the residual global SO(3) projection; the physical degree-two Hermite selection is correct. The original raw operator additionally has its Gauss-null complement, which should not be identified with the entire tree-coordinate L2 space.
- SK2: the complete rectangle incidence matrix gives the displayed dual Dirichlet eigenvalues and soft mode. The distinction between sequential cold/spatial limits and the unproved beta~log L limit is necessary and retained.
- SK3: the geodesic Dirichlet coefficient E(theta^2)/6, commuting-product estimate, compact radial trial space, magnetic error, and two-dimensional min–max in every center character are consistent. Delta=beta^(-1/3)<=1/4 starts at beta=64. Normalizing by lambda0<=1 gives the stated lower ratios.
- SK4: at scale h=beta^(-1/3), BCH and Haar-Jacobian errors vanish after division by h on the stated compact smooth tests. The cyclic transverse-oscillator form split gives coefficient sqrt(2), and the retained quarter Laplacian plus growing linear potential gives compact resolvent. This is not global spectral convergence of the compact multiwell problem.
- SK5: expanding the square gives -Delta+(4t^2+8t)q-4t = square form+4t^2 q^2, so the global S3 inequality and its beta coefficients are correct. The cap-volume/Hölder/Sobolev estimate, the displayed choice of d, and the threshold beta>=(2/d)^(3/2) are consistent. This controls the explicitly named Hamiltonian comparator, not -log of the Wilson transfer. Its ground-energy scale is not a lower bound on a gap between sectors.

No fatal algebraic or measure mismatch was found in this scope. The missing growing-geometry convergence, discrete-kinetic low-spectrum comparison, complete center splitting, physical source/vacuum matching and continuum dynamics remain open exactly as stated.

The reviewer independently reconstructed the theta covariance and Hermite degree selection before learning of this concurrent stream. Those reconstructions and this review add zero new ETD events.

## Addendum: actual-transfer comparison SK5.7–SK5.12

Read the appended comparison in full. The integrated Bessel lower derivative gives c_n<=[1+(n+2)/(2 beta)]^(-n); Bernoulli gives n(n+2)c_n<=2 beta(1-c_n). The product inequality is exactly the nonnegative higher-order remainder in prod(1+a_i), so L K<=2 beta(I-K) is valid on all representation labels. For V=2 sum cross^2 the ambient derivative estimate sums to32V (each unordered pair occurs twice), and sphere projection can only lower its norm. The product-rule factor is beta/4; thus kinetic cost is at most2 d_K+8 d_M and adding magnetic cost gives2 d_K+9 d_M<=9D. The norm identity ||M K^(1/2)psi||²=1-D and e_beta(1-D)<=9D are consistent. The resulting Theta(beta^(-1/3)) statement concerns the absolute Perron loss in the explicitly fixed common normalization. It does not compare lambda1/lambda0 or remove the vacuum shift. No issue found in this additional scope; no independent execution or external review is claimed.

## Addendum: SK6 complete eight-center spectral limit

Read `SK6-EIGHT-CENTER-SPECTRAL-LIMIT.md` in full. The following checks
support the new fixed-geometry claim; this review adds zero events.

- The two hemisphere charts for each SU2 link, including their Haar
  factor, give an exact isometry into eight full R9 copies. The range
  projection and residual simultaneous SO3 action are correct. The
  complement is penalized by h^-1 in T_h, so it is not silently omitted.
- For bounded q_h energy, `(I-Atilde)^2<=I-Atilde` gives the stated
  strong approximation by g=Atilde f. Choosing `psi=sqrt(K) M F` gives
  exactly `g_orig=A F` and deficit `<F,(A-A²)F>`. The homogeneous SK5
  bound therefore applies with 9Ch. This supplies local scaled H1
  control without requiring the input f to have finite gradient.
- The compact Hamiltonian coercivity and
  `sin(h|x|)>=2h|x|/pi` pay the global O(1/R) tail on all eight charts.
  Combining this tail, local Rellich and the strong approximation gives
  asymptotic compactness of every bounded-norm, bounded-q_h sequence.
  It also places the limit in the quartic form domain, initially with
  the intentionally nonsharp factor 9.
- The exact unitary-translation Taylor expansion is global. Third Lie
  derivatives of the lifted compact smooth core cost O(h^-3), and the
  Wilson third increment moment is O(beta^-3/2), leaving O(h^(3/2))
  before dividing by h. The covariance error is smaller. Multiplying
  by M preserves these estimates on the rescaled compact support.
  Thus generator convergence has an O(h^(1/2)) vanishing remainder and
  no unpriced chart-boundary term.
- Positivity gives the displayed dual quadratic inequality against
  every core test. Its supremum recovers exactly q_0, so the factor 9
  is used for domain admission and compactness, not as a false tangent
  coefficient. The form core and diagonal recovery argument are valid.
- The resolvent-minimizer argument yields strong convergence. For
  norm convergence, resolvents of weakly varying unit inputs have
  uniformly bounded q_h energy and hence are precompact. Selfadjointness
  identifies every limit by fixed-test strong convergence; compactness
  of R_0 then completes the norm argument. No finite-h resolvent
  compactness is assumed: its essential value h/(1+h) remains and tends
  to zero.
- Exact center equivariance restricts the norm limit to each character.
  Every fixed positive limiting resolvent eigenvalue eventually lies
  above that essential value, making ordered eigenvalue/min–max inversion
  legitimate. Perron uniqueness fixes the true trivial-character vacuum.
  The neutral gap coefficient and the o(h) leading electric splittings
  follow by division by that same Perron root.

No blocker was found. The result is a full fixed-cell low-spectrum
statement, stronger than a compact-test expansion. It supplies neither
the subleading electric tunneling rate nor a growing-geometry or target4D
limit; those limitations are explicit and remain essential.
