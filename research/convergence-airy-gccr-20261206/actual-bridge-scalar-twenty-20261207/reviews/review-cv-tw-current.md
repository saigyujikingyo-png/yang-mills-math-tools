# Root cold review of CV1–CV5 and TW1–TW5

Reviewer: `/root`, reviewing proofs and code produced by separate active tasks in
the same team, on frozen base `3a0d90b410aa1aaace9a0d27b4ded1c3bf09dc07`.
This is zero additional ETD cycles. It is neither an external Fable/Neon session
nor a Lean/Comparator replay. Author checks and the integration replay are
separate from the following analytical review.

## Verdict and scope

**PASS within the displayed original-law conditional and finite-reference scopes.**
The root independently checked the principal incidence, conditional-law,
normalizer, capacity and source-power calculations below. No claim of typical
external configurations, a global magnetic class bound, or a physical gap was
reviewed as established. All such gates remain OPEN.

## CV — real Wilson collars and partial source coverage

1. The four plaquettes shared by two orthogonal complete coordinate arms form
   the corner incidence graph K2,2. Its vertex cover has size two. Retaining
   those two links leaves no Wilson plaquette containing two fresh bulk links.
   Conditional factorization is consequently genuine after fixing all retained
   original links, labels and source variables; it is not physical plaquette
   independence. Spectator packing needs the stated checkerboard geometry.
2. The translated vMF Fourier coefficient is scalar `I_d(h)/I_1(h)` times the
   full representation matrix of its center. Convolution retains the ordered
   center product. The complete center-even L2 tail and the Bessel ratio bound
   yield `F(q_beta^(2n))`; no trace-to-operator substitution or spin truncation
   occurs. The resulting commutator contraction concerns a normalized bare
   observable. U(1)'s trivial commutator is an appropriate control of that
   particular representation mechanism, not a proof of SU(2) confinement.
3. A periodic center-link change adds a coboundary to the external twist.
   Its pairing with a closed two-cycle is zero. It cannot change the nontrivial
   magnetic class. Bare commutators near either central sign inside the same
   class therefore do not supply a global class detector.
4. The actual retained density includes `C_m(R) product Z4(h_e,m)`.
   For `S0=S+ + S-` and `S1=S+ - S-`, the norm-square difference is
   `4<S+,S->`. The derivative `(log Z4)'=I2/I1` is at most both 1 and h/4.
   Applying the latter to h squared gives the coefficient beta squared/2 in
   CV4's alignment-sensitive bound. Orthogonality cancels that local Bessel
   scalar exactly. The coherent six-versus-four staple example prevents an
   inference that long-arm normalized mixing removes the scalar.
5. Expanding every original positive factor as `a+(w-a)` gives the stated
   exact activation law. Given the activations and all covered original links,
   uncovered links retain their actual vMF product law. A fixed covered link
   is an interspersed matrix, not a reason to throw away every remaining fresh
   link on the arm. The pointwise activation coupling permits a monotone
   domination by p-star, but does not replace the posterior law by independent
   Bernoulli variables. Independence after source integration requires disjoint
   supports; the overlapping-support covariance control rules out that shortcut.
   The actual factor integrals stay in the outer normalization. Source
   directions must be prescribed across classes, rather than retuned by class.

The 13-handle numerical threshold is correctly conditional on an additional
exact heat-core interface. CV does not construct that interface for the full
Wilson class scalar. Its finite reference value is not a measured physical b.

## TW — real transverse integration and collective stability

1. The three-link path has 16 incident plaquettes and the square has 20.
   The private conditional integrals retain leaf-source expectations. At a
   zero direct middle field the leaf messages can still be odd. Gluing two
   open paths at shared endpoints is an integration against a common boundary
   variable, so their separate normalization does not erase the resulting
   closed representation current. All-spin tails in TW1/TW2 are separately
   certified. The ambient cocycle and compensating retained-only faces stay
   in the outside factor; a local negative edge is not identified with a
   global twist on its own.
2. For every finite induced transverse graph, retaining all `6-degree`
   boundary fields gives `Q0=6I-A`. Marking an edge subtracts `2bb^T`.
   Expanding `q_i=u_i-e0` and using `|u_i|=1` gives the exact nonlinear
   loss `one-half sum_a q_a^T Q_M q_a`, not only its Hessian.
   The infinite-lattice dipole ratio is 1/3 by coordinate symmetry of
   `sum_mu 2(1-cos k_mu)`; restricting to a finite graph preserves
   `bb^T <= Q0/3`. Thus one mark leaves a unique coherent maximizer and a
   fixed classical cost 2 beta. The determinant lemma gives
   `det Q_mark/det Q0=1-2r_G`, with `r_G<=1/3`. The Laplace remainder is
   explicitly fixed-graph only, and a source vanishing at the saddle is excluded.
3. With multiple marks, the exact positive-definiteness test is
   `lambda_max(B^T Q0^-1 B)<1/2`. The 64-link plane-sheet trial has
   norm squared 2000 and quadratic value -1000. The rational sphere map
   supplies an actual action increase, so this is not an eigenvector outside
   SU(2). It disproves additive single-edge stability. The witness lies in
   an Abelian subgroup and consequently does not establish the sought
   non-Abelian infrared mechanism.
4. In the four-link critical square, `Q0` has eigenvalues 4,6,6,8 and `Qc`
   has 0,2,2,4. The exact zero-loss condition together with both alternating
   sphere constraints forces the unique coherent maximizer. The three soft
   coordinates are quartic: loss is `|z|^4/8` to leading order.
   The bound `D_c >= |y|^2+|z|^4/16` follows from the nonnegative entries
   of Qc and the negative radial deviations. It supplies an integrable
   dominating function after the nine Gaussian/three quartic rescalings.
   Compactness controls the complement of the chosen chart.
5. Independently recomputing determinants and radial integrals gives
   `C=216*2^(9/4)*Gamma(3/4)/sqrt(pi)` in
   `Jc/J0 ~ C beta^(3/4) exp(-8 beta)`.
   For the same original source `W=sum_one-private(1-w_p)`, the leading
   expectations are `17/(4 beta)` and
   `4 sqrt(2) Gamma(5/4)/Gamma(3/4) beta^(-1/2)`.
   Their ratio gives precisely
   `C_W=216*2^(27/4)*Gamma(5/4)/(17 sqrt(pi))` and the power 5/4.
   Thus the source price is genuine; it cannot be cancelled by its zero
   saddle value. The floating quadrature is labelled a diagnostic and is not
   needed for these proofs.

## Integration consequences

CV's actual conditional arms, TW's exact private integrals, and DS's discrete
bridge anchor are composable only when the same prescribed source, actual
outside factors and global cocycle are retained. This review does not license
replacing the actual exterior law by coherent boundary data or a Haar mixture.
The main live missing input is a global source-relative scalar comparison or
an exact mark-changing coarse representation with its full normalization paid.
