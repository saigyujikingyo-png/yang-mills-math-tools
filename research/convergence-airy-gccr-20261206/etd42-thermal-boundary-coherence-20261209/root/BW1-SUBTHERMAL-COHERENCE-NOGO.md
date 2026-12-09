# BW1 — original Wilson charge coherence cannot be subthermal

Status: **PROVED-DRAFT, CONDITIONAL on ETD39-R1/R4 and their explicitly inherited full-window SD5/RP hypotheses**. This is an obstruction to a specified dephasing/band approximation, not to Yang–Mills mass generation. Baseline `e1a424c19cc205fcf4473c560eec08178b52f046`.

## 1. Actual operator and retained information

Use the original unpinned untwisted finite spatial SU(2) Wilson transfer, with all original magnetic faces, normalized per-edge kinetic coefficients `c_n=I_(n+1)(beta)/I_1(beta)`, full Gauss physical Hilbert space, and beta>=1. For the lower theorem use the dyadic periods admitted by ETD39/SD5. Let

`V=K^(1/2) M`, `G=V V*`, `A=V* V`, `lambda=||G||=||A||`.

Choose one actual spatial switch vertex x of a fixed partition of the original edges. Write `Q_m` for its partial-left gauge isotypic projection, m the doubled SU(2) spin, and `N=sum_(m>=0) m Q_m`. These central projectors commute with full Gauss and the global electric center actions. They keep all multiplicities. N is not the physical Hamiltonian.

A phase average is the completely positive unital map

`Phi_mu(T)=integral exp(i t N) T exp(-i t N) dmu(t)`

for a probability measure on the circle. It acts on entire physical blocks as

`Q_m Phi_mu(T) Q_n = mu_hat(n-m) Q_m T Q_n`.

Thus it preserves every diagonal charge block exactly. It is not a change of Wilson integration measure and is not assumed to preserve the Perron normalization. The norm comparison below measures that loss.

## 2. Two inherited inputs, with different statuses

For every finite set S of boundary labels, ETD39-R4 gives

`||Q_S G Q_S||/lambda <= min(1,C_2 (D_S/beta^(3/2))^(1/5))`,

where `D_S=sum_(m in S)(m+1)^2`. C_2 is volume independent. This is the full-window input, hence carries SD5's assumptions and draft status.

The upper-tail estimate needs only the actual ETD36 kinetic tilt, without reflection positivity. At the six original edges incident to x, each side's fused labels sum to at least m, so convexity of `Phi_beta(n)=n(n+2)/(4 beta+n+2)` gives

`sum_incident Phi_beta(n_e) >= 6 Phi_beta(m/3)`.

The exact tilt comparison implies the form bound

`V* 2^[6 Phi_beta(N/3)] V <= 2^9 lambda I`.

To see this without a physical-window assumption, first bound each finite positive representation sum by the tilted transfer, and then use its norm `<=2^9 lambda`. Monotone convergence gives the displayed form. Consequently

`||Q_[R,infinity) G Q_[R,infinity)||/lambda <= tau_beta(R)`,

`tau_beta(R)=min(1,2^[9-6 Phi_beta(R/3)])`.

The equality of the relevant nonzero operator norms follows from `QGQ=(QV)(QV)*`. No inverse vacuum and no independent representation distribution is used.

## 3. A whole-operator obstruction

Partition the nonnegative labels into intervals I_j of at most w consecutive integers; arbitrary integer shifts are allowed. For any R>=0, each bin either starts at or above R, or has all its labels below R+w. Therefore

`alpha_beta(w,R) := min(1,max{C_2 [w(R+w+1)^2/beta^(3/2)]^(1/5), tau_beta(R)})`

bounds `sup_j ||Q_Ij G Q_Ij||/lambda`. Empty bins are omitted. Orthogonal direct sums give

**`||sum_j Q_Ij G Q_Ij||/lambda <= alpha_beta(w,R)`.**

This loses coherence between bins, while preserving every label, every within-bin magnetic matrix element and every multiplicity. It is stronger than deleting low charge labels.

If `w=w(beta)=o(sqrt(beta))`, let `epsilon=w/sqrt(beta)`, and choose

`R=ceil(sqrt(beta) epsilon^(-1/4))`.

Since w>=1, R/(3 beta)->0. For n<=beta, `Phi_beta(n)>=n^2/(7 beta)`. Thus `tau_beta(R)<=512 exp[-(2 log 2)R^2/(21 beta)]->0`, while

`w(R+w+1)^2/beta^(3/2)=O(epsilon^(1/2))->0`.

Hence the entire pinched operator has vanishing actual Perron-relative norm. Constants can be improved by choosing R logarithmically; that optimization is not a separate result.

## 4. Positive band channels

Averaging all w shifted partitions gives the exact Fejer multiplier

`B_w(G)_(m,n)=(1-|m-n|/w)_+ G_(m,n)`.

Indeed the two integers share a bin for exactly `max(0,w-|m-n|)` of the w shifts. Convexity of operator norm yields the same alpha bound for B_w. This is a positive channel, unlike hard entry deletion.

More generally suppose a phase probability measure has `mu_hat(k)=0` for |k|>=w. In the above bins of length w, Phi_mu(G) has only the main and two adjacent block diagonals. Its diagonal blocks have norm at most alpha*lambda, since the phase average commutes with each Q_I and is norm contractive. Positivity bounds each off-diagonal block by the geometric mean of the two diagonal-block norms. The scalar tridiagonal matrix with three entries bounded by alpha has norm at most 3 alpha. Testing finite block vectors and passing to the limit proves

**`||Phi_mu(G)||/lambda <= min(1,3 alpha_beta(w,R))`.**

In particular every such subthermal-band positive phase average satisfies

**`w=o(sqrt(beta)) => ||Phi_mu(G)||/lambda -> 0`,**

and `||G-Phi_mu(G)||/lambda ->1` (lower bound by reverse triangle, upper bound <=1 for a difference of positive contractions). This includes the Jackson construction of BW2 when its bandwidth is subthermal.

## 5. Meaning and controls

The issue is not simply whether labels of size sqrt(beta) are present. An approximation that retains all such labels but confines their off-diagonal coherence to `o(sqrt(beta))` still loses the entire actual Perron scale under the stated inherited full-window hypotheses. This does not state that every arbitrary band matrix is impossible: the map must have the displayed physical phase-average structure, and we make no assertion about a separately optimized operator with different diagonal blocks.

The analogous argument has a U(1) version, with its different Peter–Weyl counting. This is a coherence admission condition, not a non-Abelian infrared discriminator. It says nothing by itself about the true normalized first excited eigenvalue or fixed physical-time contraction.

## Sources actually read for the return

- ETD39 full manuscript, R1–R4, pinned `8a5d803433479bc1efd0893db475fa0bc1575880`: actual uncertainty and its full-window dependency.
- ETD36 full `ETD36-KINETIC-TILT-SPATIAL-CUT.md`, R1–R3, retrieved at live baseline: actual positive tilt, all-label norm and moment comparison.
- John Watrous, *The Theory of Quantum Information*, author PDF chapter 4, Definition 4.4 and complete Proposition 4.6 proof, pp.204–205: https://cs.uwaterloo.ca/~watrous/TQI/TQI.4.pdf . Read the phase-average pinching construction, not an imported Wilson estimate. The infinite physical-space argument and the subthermal quantitative conclusion are proved above.

Exact coefficient identities and an actual continuous SU(2) one-face diagnostic are in the root checks. They test this new band mechanism; they do not re-count the earlier single-face spectral theorem or certify a four-dimensional spectrum.
