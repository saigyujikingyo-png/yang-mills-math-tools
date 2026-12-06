# Independent review of the upstream theta spectral certificate

Date: 2026-12-06. Provenance: **AGENT-REPLAY**, by the independent full-clock/spectral audit worker. This report does not describe a complete root-agent replay. The reviewed upstream revision is `f4574d4ff197a237cf419e829a4b35969ed0edb8`. No upstream source file was modified. The root subsequently completed its own replay; that separate result is recorded in `UPSTREAM-POISSON-REPLAY.json` and `AUDIT.md`.

## Verdict

**T1–T3 are sound for the stated isolated two-square SU(2) graph and the four specified rational couplings.** The implementation accounts for the complete physical invariant Hilbert space, the infinite electric tail, omitted magnetic paths, and outward arithmetic rounding. Its acceptance gate is a genuine whole-spectrum bound, not positivity of a selected finite block. All four exact gates were independently replayed and passed.

The result is `rho < 1/10` at beta equal to `1`, `2.299188 = 574797/250000`, `4`, and `8`, with magnetic coupling equal to beta as defined upstream. Consequently the stated source class and both buffers at least one step give `TV < 3/25 = 0.12 < 1/8`. This is an isolated-graph, lattice-step conclusion. Neither uniformity in beta, general exteriors, nor a continuum mass gap is established.

One engineering weakness deserves hardening: the original script uses `assert` for acceptance and hypotheses, so `python -O` can remove its checks while preserving the printed PASS text. This does not affect the documented ordinary `python -B` execution or this replay. The independent wrapper refuses optimized execution and repeats the exact final gates using explicit `if`/`raise`; its JSON is authoritative, while all decimals and captured PASS lines are diagnostic.

## Independent replay and provenance

The replay script is `airy_theta_independent_replay.py`. Place it beside the original `airy_theta_network.py` and `airy_theta_certificate.py`; it loads both by absolute sibling paths and binds the network module explicitly. Thus isolated Python mode does not require PYTHONPATH or the current working directory to contain the source files.

```sh
python -I -B scalar/airy_theta_independent_replay.py \
  --provenance AGENT-REPLAY \
  --source-commit f4574d4ff197a237cf419e829a4b35969ed0edb8 \
  > UPSTREAM-POISSON-AGENT-REPLAY.json
```

The supplied commit string is explicitly labelled as provenance metadata, rather than a runtime verification of Git state. For this audit, each frozen input was separately compared byte-for-byte against `git show` at that commit; all matched. SHA256 values:

| File | SHA256 |
|---|---|
| `airy_theta_network.py` | `26b437a76628115022f3122d2e986f8f7e243ebfd2f744c0fd3c96522321611b` |
| `airy_theta_certificate.py` | `1ff8ffaa4ee6af399192589c38b6aaadd0ab2c46962c0a9750ab923a0ee36d33` |
| `THETA-CERTIFICATE.md` | `fd7c6ba8339d80761dbecf778ac8a74b9ab0e09a94fc59ebf207f4c571a1383b` |
| `airy_theta_independent_replay.py` | `c944bdef19a46e105542702997b89178a350eac7057a618ebb91626a56c91c2f` |

The replay used Python 3.12.16, NumPy 2.3.5, and SciPy 1.17.0, with optimization level zero. Full rational numerators and denominators for L, S2, tau, the margin, and the positive gate slack are recorded in `UPSTREAM-POISSON-AGENT-REPLAY.json` (77,707 bytes). No floating-point eigenvalue is an input to acceptance.

| beta | N | J | R | finite / walk dimensions | L, diagnostic | tau, diagnostic | rho upper, diagnostic | exact gate |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 4 | 22 | 15 | 42 / 1124 | 0.173173882891040 | 4.52024854e-12 | 0.004203160352959 | PASS |
| 2.299188 | 5 | 29 | 19 | 69 / 2155 | 0.036971388625716 | 2.69002721e-8 | 0.042070871542351 | PASS |
| 4 | 7 | 38 | 26 | 154 / 5201 | 0.014915200132200 | 2.96249481e-8 | 0.062710514798409 | PASS |
| 8 | 9 | 53 | 35 | 290 / 12159 | 0.008560873268851 | 1.21747827e-6 | 0.059810107621073 | PASS |

The four certificate calls plus their arithmetic preflights took approximately 3.3 seconds on this environment. The wrapper independently enforced positive stochastic fusion, exact detailed balance, and exact commutation on all 1,341 labels with doubled-spin cutoff 16, comprising 9,810 directed nonzero moves. These regressions support, but do not replace, the analytic argument below.

## T1: positive fusion and normalization

The two-terminal theta graph has a one-dimensional invariant intertwiner space at both ends of each admissible triple. Using the same normalized invariant at both ends makes each new coefficient in multiplication by a fundamental face trace the squared norm of the corresponding projected vector. Orthogonal representation decomposition makes these coefficients nonnegative and their sum one. There is no absolute-value replacement of a signed amplitude.

The explicit projector calculation is consistent: on `j tensor 1/2`, the two projectors are `(j+1+J dot sigma)/(2j+1)` and `(j-J dot sigma)/(2j+1)`. The added fundamental singlet has cross-slot Pauli correlation `-delta_ab`. Therefore its joint projection probability is `(a_j^e a_k^f - e f Q)/[(2j+1)(2k+1)]`, with `Q=[l(l+1)-j(j+1)-k(k+1)]/2`. Substitution of `j=(n+m)/2`, `k=(n+p)/2`, `l=(m+p)/2` gives precisely the four stated moves, including zero weights at absent channels.

The Haar norm is `||f_i||^2=1/D_i`. Consequently normalized matrix entries are `sqrt(D_i/D_j) R_ij`, and the stated detailed balance `D_i R_ij=D_j R_ji` is the correct orientation. For example, the vacuum-to-first-face probability is one, the reverse probability is one quarter, and the corresponding normalized matrix element is one half. This agrees with the SU(2) character normalization used in the independent angular/6j calculation.

The label conversion to that calculation is exact: outer doubled spins are `a=n+p`, `b=m+p`, and shared doubled spin is `c=n+m`. Its dimension product `(a+1)(b+1)(c+1)` and electric multiplier `r_a^3 r_b^3 r_c` are identical. Thus the upstream certificate addresses the same operator as the independent five-point magnetic-trace certificate, with a stronger spectral estimate at the overlapping certified couplings. An exact positive proof of the four move amplitudes is available directly from the projectors; numerical agreement of spectra is not needed to establish that identification.

The scalar positivity argument relies on identical endpoint tensors and multiplicity one. It makes no claim about arbitrary spatial lattices.

## T2: the stochastic representation and the physical operator

The continuous-time generator is `beta(R_A+R_B-2I)`. Its total jump attempt rate is the constant `2 beta`, so its Poisson construction is nonexplosive. Its reversible kernel E represents multiplication by `Mbar^2` after normalization of the basis. At the infinite-dimensional level, diagonal normalization should be understood as the unitary change between the appropriate weighted coefficient Hilbert space and the orthonormal coordinates, not as a bounded similarity by `sqrt(D)` within one unweighted sequence space.

The nonzero spectra of `Mbar K Mbar` and `sqrt(K) Mbar^2 sqrt(K)` coincide by the standard `A A*` / `A* A` construction. K is positive and compact, and `0 < Mbar <= 1`; hence positivity, compactness, and the eigenvalue ordering used in T3 hold. Connected positive fusion gives positive entries of the exponential and of B for beta positive.

The ground-normalized representation-label chain shares the physical transfer eigenvalue ratios. The text correctly does not identify its sources or path laws with the original Wilson configuration path law.

## T3: complete magnetic and electric error budgets

### Poisson paths and integer arithmetic

Every move changes every individual doubled spin by at most one. A path starting and ending with all spins at most N that leaves the cutoff R must contain at least `2(R-N+1)` moves. With `R=N+floor(J/2)`, this exceeds J. The included endpoint-to-endpoint paths therefore equal their infinite-state values exactly. The omitted orders are bounded by the total Poisson tail, since each transition probability is at most one.

The exponential and Bessel series are positive; their successive-term ratios decrease in the tail. The first-omitted-term indices and geometric ratios in `exp_bounds`, `bessel_bounds`, and `poisson` are correct. In particular, the Poisson remainder starts at J+1 and uses the subsequent ratio `2 beta/(J+2)`. Reciprocal exponential and Bessel-denominator interval orientations are correct.

Let `Q=2^30`. Lower matrix rows sum to at most Q, upper rows to at most Q+8, and all propagated entries are bounded by Q; clipping the upper entries to Q is valid because genuine probabilities are at most one. Positive sparse products cannot have larger hidden intermediate absolute sums than their final row sum. The wrapper independently checked every row, every rounded Poisson coefficient, the sparse multiplication bound, each weighted product, and the accumulation over all Poisson orders.

In all four runs the maximum upper row sum was `Q+6`. The resulting sparse multiplication-plus-rounding bound was `1,152,921,512,123,039,743`, below `2^63 = 9,223,372,036,854,775,808`. The largest Poisson cumulative sum including its tail was only `1,073,741,855`. All four Poisson tail upper bounds rounded to one grid unit. These supplementary bounds close the cross-order accumulation detail that is only implicit in the upstream prose. Rayleigh and trace-square sums explicitly convert entries to Python integers before multiplication, so those operations use arbitrary precision.

### Rayleigh and trace square

For the full magnetic compression, `E_N K_N` is self-adjoint in weights `D_i K_i` and is similar to B_N. The quotient in T3 has the correct `D_i K_i K_j` numerator and `D_i K_i` denominator. A nonnegative integer trial allows lower intervals in the numerator and upper intervals in the denominator. As there are three grid-scaled factors above and one below, the implemented denominator `Q^2 * den` is correct.

In `Tr(B_N^2)`, the two D ratios cancel, leaving `sum K_i K_j E_ij E_ji`. Its four grid factors give exactly `Q^4`. Positivity implies `lambda_1(B_N)^2 <= Tr(B_N^2)-lambda_0(B_N)^2 <= S2-L^2`. The independently enforced gates also require `L>0` and `S2-L^2>=0`.

### Infinite electric tail and final comparison

For `r_n=I_(n+1)/I_1`, the positive Bessel series gives `r_(n+1)/r_n <= beta/[2(n+2)]`. Under the checked condition at `r=ceil((N+1)/2)`, this ensures monotonicity throughout the needed tail. An omitted outer spin contributes at most `u^3`. An omitted shared spin forces at least one outer spin to be at least r, and contributes at most `u v^3`. Thus the correct operator tail is their maximum, with `u` bounding `r_(N+1)` and `v` bounding `r_r`; the code has exactly these indices.

Since `0 <= Tbar-T_N` and its norm is at most tau, min-max gives `lambda_0(Tbar)>=L` and `lambda_1(Tbar)<=sqrt(S2-L^2)+tau`. Consequently `qL>tau` and `S2-L^2<(qL-tau)^2` are sufficient for the full infinite-dimensional ratio to be strictly less than q. The wrapper verified both comparisons with exact Fractions, with q=1/10, and recorded their strictly positive rational slack.

## Scope of this review

This review covers T1–T3 and their two implementation files. It does not independently certify T4's general multiplicity-space extension, arbitrary DLR exteriors, the continuum limit, or any four-dimensional Yang–Mills conclusion. No new spectral obstruction was found in the reviewed finite-graph certificate.
