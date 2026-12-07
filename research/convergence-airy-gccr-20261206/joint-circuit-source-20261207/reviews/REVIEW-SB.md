# Cold review of SB1–SB3

Reviewer: `/root/physical_source_cycles`, a separate internal agent in this group. Date: 2026-12-07. **Review only: zero new ETD cycles.** This is not an external Fable review, a Lean replay, or an independent physical construction.

Reviewed current files in `/workspace/scratch/1b8bce5f82c8/scalar-bridge-work/`: SB1, SB2, SB3 and `sb_checks.py`. Also read the actual GR1/MT1 definitions and positive transfer setup in repository `ETD07-FIVE-TRIGGERS.md`, and the AC-Haar source scope in ETD15. The present review checks the new composition; it inherits, rather than re-proves every historical transfer, rank-comparison or aligned-Haar-moment lemma.

## Verdict

**SCOPED PASS after the source-redistribution repair in SB3.** SB1 and SB2 pass as stated. SB3's higher moments, no-source restored MT1 identity and augmented-law Holder inequality pass. Identifying its source-weighted augmented parity with an original one-seam Wilson source ratio requires the added projector-compatibility condition. The current revised file includes that condition and the exact countercontrol below. All physical RG/source-coverage/continuum gates remain open.

## SB1: finite-step order and literal Wilson geometry

The update order is correct: multiply `w_j/w_(j-1)` at `X_(j-1)`, then apply `K_j`, which preserves `w_j/Z_j`. Starting with `w_0/Z_0`, induction gives `w_j/Z_0`; integrating the endpoint yields `Z_n/Z_0`. Detailed balance is unnecessary. Using a kernel preserving the preceding distribution instead would require a different ordering/identity. The document does not make that error.

The frozen six-plaquette star is a legal original conditional Wilson subsystem. With all six staples identity, each corrected half trace is `u0`, including a plaquette where the link occurs inversely, because `ReTr u^-1=ReTr u`. A center flip of the one free link changes exactly its incident face signs: this is the coboundary `delta 1_e`, not a global magnetic class change. The conditional normalizers are equal by `u -> -u`. The raw second moment is exactly `Z4(18 beta)/Z4(6 beta)`; Bessel asymptotics give `3^(-3/2) exp(12 beta)`. The transported integrand is identically one only with the source/field transport rule displayed. The text correctly limits any independent-star product to a conditional calibration.

The positive-series recurrence and its geometric tail in `z4` are correct. The finite nonreversible three-state calculation implements the stated update order and returns `9/7`.

## SB2: bounded bridge, normalization and non-invariant source

Direct integration gives `A_c=N_c/Z_0`, `B_c=c N_c/Z_1`, where `N_c=int f_0 f_1/(c f_0+f_1)`. Thus `c A_c/B_c=Z_1/Z_0`; the interval ratio directions are correct. Positivity of the lower acceptance endpoint is necessary and stated. The conditional Jensen/chi-square identity retains the factor `r^2` correctly.

At `c=r`, both acceptance means are `h/2`. The harmonic-overlap bounds `Aff^2<=h<=Aff` follow from Cauchy–Schwarz and the pointwise harmonic/geometric mean inequality. The discussion does not propose knowing `r` in advance as an algorithmic input.

The literal one-face conditional star bridge is correct:

`int exp(5 beta x)/(2 cosh beta x) dH = Z4(4 beta)-Z4(2 beta)+1/2`.

This uses evenness of Haar and the stated hyperbolic identity. It need not be a global cocycle, as the text explicitly says.

The source `1+epsilon w_p` is positive and gauge invariant, but not invariant under the one-link center flip. Its frozen ratio `(Z-epsilon Z')/(Z+epsilon Z')` and its limiting value are correct. `dz4` has the correct initial coefficient `x/4` and recurrence. Hence the example detects the exact source error that an unqualified transport would make.

## SB3: posterior, parities, overlapping copies

To make the distinction explicit, at fixed endpoints and projective `q` write

`D(q)=sum_(sigma,k,m) exp H(q,sigma,k,m)`,

`N(q)=sum_(sigma,k,m) (-1)^m exp H(q,sigma,k,m)`.

Then `z(q)=N(q)/D(q)`, the actual `q` marginal is proportional to `D(q)`, and `E z=(int N)/(int D)=K_-/K_+`. Thus a pointwise posterior bound can be averaged, and an `L^p` posterior bound is stronger information than a bound only on the endpoint ratio. SB3 uses this distinction correctly.

For the unfrustrated even-edge expansion, `M_00` is the zero-winding mass after averaging both labels. It satisfies `M_00>=M_total/4`, because all four Fourier-transformed twisted spin partition functions are positive. An edge-even graph with odd direction-3 parity contains a simple odd-3 circuit. Deleting a contained circuit maps injectively to all even graphs and pays its edge-product weight. These two facts give the conservative factor four; no neutral-sector denominator is silently removed. `M_01/M_00<=1` also follows from the positive sum of the two relevant opposite-seam partition functions. Period-two parallel bonds must remain distinct; the statement does so.

For a tuple of `p` simple circuits on the bipartite slab, each private vertex sees at most `2p` factor occurrences, including multiplicities of repeated edges across different circuits. Conditional on the opposite color and both seam labels, each private spin is a tilted Haar variable with field magnitude at most `6 beta`, and private spins are independent. Generalized Holder followed by the inherited aligned moment bound and monotonicity of `L^q` norms yields `xi_(2p)^k` for `k` occurrences. Summing `k` counts every circuit-edge occurrence exactly once. An alternative independent derivation is Minkowski on the circuit sum and Holder for the two `p`-th-power edge factors at each private vertex. Both give the same exponent. Replacing repeated edges by their union would not justify this result; the document and checker retain multiplicity.

The nonbacktracking root count, its minimum length `N3`, and its geometric tail are correct under `5 xi_(2p)<1` with genuinely distinct period-two bonds.

Restoring `q_i` independently **conditional on the full even slice path and static labels** is legitimate: they are different slabs' original private integrations. This gives `E[prod z_i | path]=prod(K_-/K_+)` and `E[prod |z_i|^p | path]<=R_p^(pN2)`. Averaging the actual correlated path and actual static trace weights preserves the claim. No independence of slice fields is assumed. The sampling variance statement is explicitly conditional on independent samples and does not supply a mixing theorem.

## Required source repair, now present

The unqualified phrase “same actual source, independent of erased private bits and seam labels” was insufficient to identify the enhanced-law source ratio with the original single-projector Wilson ratio. A source can be globally center even but fail invariance under independent center moves at each slice. Redistributing a center projector past it then changes the observable.

An exact finite control is

`T=[[3/4,1/4],[1/4,3/4]]`, `C(x)=-x`, `W(x0,x1)=1+x0 x1/2`.

With `lambda_+=1`, `lambda_-=1/2`, a length-two trace with one projector has weighted odd/even ratio

`(lambda_-^2+(1/2)lambda_+lambda_-)/(lambda_+^2+(1/2)lambda_+lambda_-)=2/5`.

Replacing both steps by `T P_±` while keeping the literal source yields `lambda_-^2/lambda_+^2=1/4`. The source is positive and globally center even. This is a projector-algebra countercontrol, not a claimed actual Wilson configuration.

The revised SB3 correctly separates two conclusions:

1. Holder bounds `|E_nu W X/E_nu W|` for any admissible measurable `W` on the **specified augmented law**.
2. Original one-seam source interpretation additionally requires projector-compatible invariance/covariance, or an explicit complete transformation ledger. One sufficient condition is invariance under each retained slice's `C0,C3` moves together with the private-bit condition; sources containing erased center bits must remain inside the integrals.

The revision also adds `p'=infinity` at `p=1`. No further mathematical correction was found in the revised source passages.

## Execution and limits

Executed the revised `sb_checks.py` with `OPENBLAS_NUM_THREADS=1`, exit code 0; independent output is `SB-REPLAY.json`. It includes the exact `2/5` versus `1/4` source countercontrol. The moment bound `xi4<161/1000`, resulting fixed-bare geometry certificate and series tails are accepted at the stated inherited-lemma scope. They are not Monte Carlo measurements of a `64^4` system, do not establish the source norm hypothesis for all physical sources, and do not implement a physical RG step.

Review and replay add **zero** ETD cycles. PS1–PS3 remain the only three research returns of this workstream.
