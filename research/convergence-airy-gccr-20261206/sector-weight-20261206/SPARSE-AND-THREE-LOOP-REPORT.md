# New sparse K4 spectra and an independent three-loop Haar audit

2026-12-06. This work advances the actual numerical cutoffs and independently
checks the new three-loop matrix specification. It makes no infinite-spin,
four-dimensional, or uniform physical mass-gap claim.

## 1. Complete K4 calculation now reaches jmax=6

All six edge labels, all invariant trivalent vertices and all four triangular
faces are retained up to the specified common cutoff. The convention is

    W=sum_faces Tr(U_face)/2,
    T~K^(1/2) exp(beta W) K^(1/2),
    K(state)=product_edges I_(2j+1)(beta)/I_1(beta).

The matrix is built sparsely and exp(beta W) is applied with expm_multiply
inside a symmetric Lanczos eigensolve. No dense magnetic exponential or
dense transfer matrix is stored.

The local normalized 3j/CG contraction was reduced to a single-half-spin
6j formula. In doubled labels, for loop (1,1,0),

    V(a,b,c;A,B,c)
     =(-1)^((A+b+c+1)/2) sqrt((A+1)(B+1)/2)
       {a/2 b/2 c/2; B/2 A/2 1/2}.

Permuting the spectator to the final position supplies the three invariant
permutation phases. Sixty-two low-spin identities were checked symbolically
against the independent 3j/CG implementation. The full 47-dimensional K4
matrix agrees to 1.12e-16 with that implementation, including all four loop
normalization phases (1,-1,1,1). The 570-dimensional spectra reproduce the
previous dense calculation.

### Sparse resources actually used

| jmax | Dimension | Stored nonzero W entries | CSR bytes for W |
|---:|---:|---:|---:|
| 4 | 13,691 | 279,792 | 3,412,272 |
| 5 | 42,393 | 943,704 | 11,494,024 |
| 6 | 109,900 | 2,593,416 | 31,560,596 |

These are storage for W only, not measured peak resident memory. Krylov
vectors and expm_multiply workspace require additional storage. They show
that the earlier dense-matrix memory figures were not a practical lower
bound on this calculation. The jmax=4,5,6 batch at beta=1,4,8,16 completed
in about 248 seconds in the present environment.

### Relative spectral ratios

| jmax | beta | lambda1/lambda0, true signs | lambda1/lambda0, absolute shadow |
|---:|---:|---:|---:|
| 4 | 1 | 0.0156476521014094 | 0.0156673755446058 |
| 5 | 1 | 0.0156476521014097 | 0.0156673755446062 |
| 6 | 1 | 0.0156476521014097 | 0.0156673755446062 |
| 4 | 4 | 0.0414792558974061 | 0.0557494430775057 |
| 5 | 4 | 0.0414922688032654 | 0.0557717490921603 |
| 6 | 4 | 0.0414923208433849 | 0.0557718376850818 |
| 4 | 8 | 0.0284295820365705 | 0.0412811130020593 |
| 5 | 8 | 0.0336505731022212 | 0.0527024915724992 |
| 6 | 8 | 0.0341409016486212 | 0.0540473511947094 |
| 4 | 16 | 0.00842655398794814 | 0.00297609303017861 |
| 5 | 16 | 0.0187763740644344 | 0.0120320312178539 |
| 6 | 16 | 0.0259871861383179 | 0.0278969263956980 |

The largest residual divided by the leading transfer eigenvalue is below
7e-16 in this batch. The residuals divided by their own eigenvalues are
also recorded. These are floating solver residuals, not interval enclosures
and not representation-truncation errors.

Two sign changes in the *cutoff diagnostic* matter:

- At beta=8 the previous jmax=2 and the new jmax=2.5 truncations had true
  rho larger than shadow rho; at jmax=3 this order already reverses.
- At beta=16 the order remains reversed at jmax=4,5 but reverses back at
  jmax=6. The values are still changing substantially with the cutoff.

Thus neither the low-cutoff apparent failure nor the high-cutoff apparent
success proves the full relative-gap claim. For beta=1 and 4 the observed
stability is much better; a rigorously paid magnetic collar and electric
tail would still be required to turn it into a certificate.

The construction exponentiates P_N W P_N. It does not compute the true
P_N exp(beta W) P_N. `COLLAR-LEMMA.md` supplies a separate analytic bound
for this difference using a larger outer cutoff. Its finite-range moment
agreement and Chebyshev/Skellam tail are the appropriate next interface.

## 2. Neon's three-loop matrix specification passes a substantial check

The new model is L2(SU(2)^3/Ad), with scalar/quadrupole magnetic decomposition
and the displayed 6j/9j reduced elements. The basis has 99 states at jmax=1
and 421 states at jmax=1.5. All center/inversion blocks are retained; the
reported target restricts C0-even, and sums both values of C1 and all
inversion characters within each C3 parity.

The following exact reduced values were recovered:

    <1/2,0|X|1/2,0>=1,
    <1/2,1|X|1/2,1>=-1/3,
    <1,1,0;2,2,0|Y13|0,0,0;0,0,0>=sqrt(5).

Each face has vacuum mean 1/4 and second moment 1/3. All three matrices
are symmetric; the numerical spectra lie in [-1,1]. At jmax=1.5, the
global compressed commutator is nonzero (maximum entry about 0.106961),
while its action on j<=jmax-1 has residual below 6e-17. The latter
one-sided identity follows analytically from full multiplication
commutativity plus the one-step collar, as detailed in COLLAR-LEMMA.

The listed allowed transitions are selection rules, not unconditional
nonvanishing assertions. Additional 6j/9j zeros can occur; the script
evaluates them rather than replacing them by a dense allowed pattern.

### Independent Haar integration, not a self-check of the 9j formula

`three_loop_haar_check.py` constructs a 120-node S3 cubature using rational
numbers and sqrt(5). It verifies exactly all 70 even monomial moments
through total degree 8 in Q(sqrt(5)); coordinate sign closure proves every
odd monomial moment zero. Each node is exactly on S3.

It then constructs D^(1/2) and D^1 as explicit quaternion polynomials,
forms the 14 local Peter-Weyl matrix functions using CG coefficients, and
couples the 99 invariant three-link basis functions with 3j tensors. The
magnetic operator is integrated from the independent pointwise polynomial

    W_ab=1-2 |u_a|^2 |u_b|^2+2 sum_ij u_ai u_aj u_bi u_bj.

Factorizing the SU(2)^3 product cubature avoids explicitly storing the
120^3 sample product. Every entry of all three 99-by-99 face matrices
agrees with the 6j/9j construction within 1.999e-15. The local Haar
orthogonality residual is 4.45e-16. The cubature moment identities are
exact; the final contractions are complex128 diagnostics without outward
rounding. This meets the intended small-model normalization/sign check
without claiming a rigorous interval spectrum.

## 3. Four-background toy spectra expose a necessary truncation safeguard

The complete jmax=1 and 1.5 finite spectra were computed at beta=1,4,8,16
for all four (k1,k3) backgrounds and the diagonal-preserving Metzler shadow.
Thermal powers L2=2,4 and their actual background weights are recorded.
Each background's temporary numerical scaling is undone before aggregation;
no equal-weight or separate-Perron shortcut is used.

For example, the true-sign *compressed* model at beta=4 gives:

| jmax | rho_(k1,k3=0,0) | aggregated p_odd(L2=2) | aggregated p_odd(L2=4) |
|---:|---:|---:|---:|
| 1 | 0.6395465469 | 0.2746402074 | 0.1391385045 |
| 1.5 | 1.1166937147 | 0.5684582741 | 0.6226907884 |

The second line violates the positive temporal-seam implication p_odd<1/2
of the full ordinary theta=0 Wilson integral. This is a concrete warning
about the truncation, not a physical prediction. At a half-integer cutoff
the odd sector receives a top shell absent from the even sector; at the
neighboring integer cutoff the imbalance reverses. More generally a
Peter-Weyl magnetic compression need not preserve positivity improving
configuration-space kernels or positive seam traces.

Accordingly these results must not be fed as actual Wilson probabilities
into the neutral-twist logarithms, nor used to decide the large-beta
physical asymptotic. The program records rho>1 and p>1/2 as explicit seam
positivity diagnostics. Very small negative eigenvalues due to floating
roundoff are separately counted before clipping to zero; they are tiny
relative to the leading block eigenvalue and are not the source of the
large positivity violations above.

The original K4 comparison has no physical torus center-sector split; its
lambda1/lambda0 is a different diagnostic from the three-loop lambda_-/
lambda_+. The two should not be conflated.

## 4. Reproduction

The fast independent gates and current low-cutoff toy spectra are:

```sh
python -I -B three_loop_haar_check.py
python -I -B collar_check.py
python -I -B three_loop_model.py --N 2 3 --beta 1 4 8 16 --output THREE-LOOP-SPECTRA.json
```

K4 can be replayed with `sparse_tetrahedral.py`. Its optional
`--audit-source-dir` points to the preceding neon-audit-20261206 folder
containing the independent 3j/CG implementation. The large batch is:

```sh
python -I -B sparse_tetrahedral.py --N 8 10 12 --beta 1 4 8 16 --output SPARSE-K4-LARGE.json
```

N is twice jmax. `--cache-dir` is optional and stores sparse magnetic
matrices only. The JSON records runtime fields which need not reproduce
exactly. The dense three-loop implementation is deliberately capped at
jmax=2; higher cutoffs require block-sparse storage and a separate resource
and tail-error audit, not a silent dense allocation.
