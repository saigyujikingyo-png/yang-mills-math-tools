# MM1 — exact descent cannot manufacture noncommuting physical heat kernels

Frozen base: `46e71df7fa4911b84a6ff346eccd738662285e98`.
Gate: P1-POSITIVE-HEAT-NETWORK / P1-PHYSICAL-HANDLE-CHANNEL.
Evidence: PROVED-DRAFT; the eight-dimensional witness is EXACT-FINITE-CERTIFICATE.

## Trigger and actual reading

See MM1-TRIGGER.md, written before lookup. SciSpace returned Kurtz (1998), *Martingale Problems for Conditional Distributions of Markov Processes*; its record was an index/abstract discovery, not a full proof read. Rogers–Pitman and Kurtz publisher routes did not expose their full PDFs in this session. The accessible primary text actually read was Chorin–Hald–Kupferman, *Non-Markovian Optimal Prediction*, arXiv:math/0101022, section 2, especially the conditional projection definition and Eqs. (2.6)–(2.10). The distilled operation is to distinguish an exact factor from an evolution reconstructed by repeated conditional projection. The elementary theorems below are proved here, not imported as statements about Wilson theory from that paper.

## 1. All-representation factor obstruction

Let K_i be commuting contractions on the full state space and let J be an injective pullback from a retained observation space. Suppose exact retained kernels A_i satisfy K_i J = J A_i. Then

    J A_i A_j = K_i K_j J = K_j K_i J = J A_j A_i,

so [A_i,A_j]=0. This is independent of dimension and representation cutoff.

For a finite lattice with product Haar reference, fixed-time bi-invariant heat semigroups on distinct links commute. Each preserves gauge-invariant functions, because its one-link Laplacian commutes with both endpoint gauge actions. Their restrictions to the gauge-invariant subspace therefore still commute. A fixed gauge-coordinate identification is a conjugation of these restricted operators and cannot change this conclusion. A smaller observation must satisfy exact intertwining before it can be called an autonomous image of each physical link heat operation.

This does NOT say all coarse dynamics commute. Conditioning, source-dependent heat-bath kernels, time changes, inserted re-sampling, and genuinely interacting diffusions are different operations. Their actual laws and scalar weights must be paid. Nor does this assert that the full conditionally sampled Hartman–Watson clocks are independent fixed-time link processes.

If J is isometric and ||K_i J-J A_i|| <= epsilon_i with all operators contractions, then

    ||[A_i,A_j]|| <= 2(epsilon_i+epsilon_j).

Proof: compare J A_i A_j and K_i K_j J, and then reverse i,j; each comparison costs epsilon_i+epsilon_j. Thus a positive commutator norm gives an explicit minimum error in an approximate physical realization, not merely a qualitative failure of coordinates.

## 2. Exact SU(2) overlap witness

Use the repository convention SU(2)=unit S^3, heat generator Delta/2, Casimir d^2-1. On three fundamental factors, write P12 and P23 for the two adjacent tensor swaps. The same-left overlap Casimirs are

    C12 = 4(I+P12),   C23 = 4(I+P23).

They have pair eigenvalues 0 and 8. The square of the norm of [C12,C23] is 768; the nonzero singular value is 16 sqrt(3), multiplicity four. At heat times s,t,

    ||[exp(-s C12/2),exp(-t C23/2)]||
      = sqrt(3)/4 (1-exp(-4s))(1-exp(-4t)).

Indeed the only noncommuting terms in these kernels are their swap coefficients. The difference P12P23-P23P12 has eigenvalues 0 and +/-i sqrt(3).

At s=t=log(2)/4 the norm is sqrt(3)/16. Therefore any simultaneous isometric approximate descent of these two kernels from two commuting physical link kernels obeys

    epsilon_1+epsilon_2 >= sqrt(3)/32.

`check_mm1.py` checks all matrix entries and spectral multiplicities with exact rational SymPy arithmetic. This finite witness proves that an asserted exact all-spin identity already fails in its fundamental subspace; it is not a truncation approximation to a Wilson transfer spectrum.

For U(1), each character representation is scalar and the analogous overlap Casimirs commute. The witness isolates the nonabelian operation that an actual coarse construction must provide, rather than obtaining it from a coordinate change.

## Return / remaining obstacle

ETD18's same-left overlap remains a legitimate auxiliary nonabelian mixer, but no exact gauge fixing of two independent physical heat kernels realizes both of its generators. The source-free opposite-handed two-link kernels still commute. Next attack: isotropic heat noise can erase a *common* hidden transporter in law even when its deterministic action does not descend. Determine exactly what relative transporter survives jointly and whether averaging it restores a semigroup or leaves memory.
