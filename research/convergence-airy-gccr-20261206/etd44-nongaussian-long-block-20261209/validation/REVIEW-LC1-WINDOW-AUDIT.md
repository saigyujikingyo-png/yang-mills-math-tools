# Cold review of LC1/LC0: actual high-charge returns and long blocks

Reviewer: `window_audit`, same model team. Date: 2026-12-09.
Files read in full: `long_block_compression/LC1-ACTUAL-LONG-BLOCK-RETURN-COMPRESSION.md` and `LC0-TIME-UNIFORM-JACKSON.md` as available during this review. ETD36 R1/R2 was separately independently audited in this agent's own packet.

**Verdict: PASS within the stated exact-operator scope. No required correction found.** This review counts zero ETD events and is not an external audit, Lean run, numerical stability theorem or target Wilson spectral computation.

## 1. Actual high-charge input

The step from the original kinetic-image tail to `||QGQ||<=delta lambda` is valid: `QGQ=(QV)(QV)*` and `V*QV=(QV)*(QV)` have equal operator norms. The inherited weighted comparison is on the full physical original Wilson operator before any low-energy window restriction. The projection commutes with Gauss and the electric center actions, but need not commute with G. No RP or ETD39 curvature input is being inserted silently.

The high-high estimate is sufficient for the return theorem. From `T^2<=T`, one gets `BB*+D^2<=D`, and hence `||B||^2<=delta`. This is an operator statement, not a bound inferred from an entrywise positive kernel.

## 2. Moment order and exact breakdown

The high-space span contains `D^j B` for `0<=j<m`. Its compression matches

\[
 B^*D^kB=B^*D_m^kB\quad(0\le k\le2m-1).
\]

For the last odd moment, place `D` between two copies of `D^(m-1)B`, both in the retained space. The next even moment is generally unmatched, so the claimed `2m` first Neumann coefficients and the later tail starting at `delta^(2m)` have the correct order.

The alternative full Krylov identity also holds: successively subtract the already retained low components and lower high powers from `T^j P` to isolate `D^(j-1)B`. This proves equality of the closed spans even when blocks are linearly dependent or the iteration breaks down. It gives `S_m^jP=T^jP` through j=m. Splitting an even moment in half and an odd moment around a middle T proves exact agreement `PT^kP=PS_m^kP` through `k=2m+1`.

No finite dimension or closed individual range is needed: the theorem explicitly takes the closure of the span and its orthogonal projection.

## 3. Complex contour and endpoint constants

On `|z|=R>1`, subtracting the Neumann series after the matched moments gives

\[
 \|F(z)-F_m(z)\|
 \le\frac{2\|B\|^2\delta^{2m}}{R^{2m}(R-\delta)}.
\]

Each Schur inverse is a compressed resolvent of a positive contraction and has norm at most `(R-1)^(-1)`. Cauchy's integral for the Nth power contributes the factor `R^(N+1)`, yielding exactly (3.9). At `R=1+1/N`, `R^(N+1)<=4`; therefore the coefficient `8||B||^2 N^2 delta^(2m)/(1-delta)` is justified. This avoids the false inference that positive resolvent order implies Loewner order of arbitrary powers.

The endpoint estimate is also correct. Since `0<=T^N<=T`, the high-high block is at most delta and the off-diagonal block has norm at most `sqrt(delta)`. The self-adjoint off-diagonal two-by-two operator has that same norm, with no factor two. Thus the endpoint price is `sqrt(delta)+delta` uniformly in N.

The advertised choice `delta=epsilon^2/16` and the lower bound on m make the endpoint price at most `5epsilon/16` and the middle price at most `epsilon/2`. The logarithmic-in-N excursion depth follows at fixed error, while the boundary cutoff itself has no further N dependence.

## 4. Exact data and normalized spectrum

For finite-rank P, the Gram construction has `H_ij=PT^(i+j)P` and `C_ij=PT^(i+j+1)P`, so the maximum required moment is `2m+1`. On the exact support of H, `U=W H^(dagger/2)` is an isometry and `U*P=H^(1/2)E0`; this verifies formula (5.2). Exact null directions must be removed, as the text states. If P only cuts boundary labels, the bulk blocks can be infinite-dimensional and no finite-matrix claim follows.

The ordered eigenvalue comparison `ell_j<=t_j` is legitimate: first compress T, take scalar powers of its ordered eigenvalues, then compress the power to P. It is not Loewner order of the powers. Combining this with the norm error gives the claimed normalized error without a spurious denominator loss. Explicitly, if `t<=ell0`, then `ell/ell0-t<=1-ell0`; if `t>=ell0`, the same follows from `ell<=ell0`. The lower difference uses `ell/ell0>=ell>=t-epsilon`.

Unknown Perron normalization, the conditioning of the actual short-moment Gram matrices, their integration cost and their spatial size remain unpaid computational inputs. The text correctly names these costs. No uniform nonvacuum contraction can be read off from the compression theorem itself.

## 5. LC0 check

The inherited bounds on `C^k T^(1/2)` and the endpoint factorization of `T^N` pay `C^2 T^N`, `CT^NC`, and their adjoints uniformly in N. Their sum gives the stated bounded double commutator. The even Jackson average then has the factor one-half from the symmetric second difference; together with its second moment this yields the displayed `C_J beta/w^2` constant. Unbounded charge generators are handled by the stated bounded-form closure.

This acts once on the completed long operator. It does not identify the filtered long operator with a power of the filtered short operator. LC0 is properly recorded as a direct inherited corollary, with zero separate event credit.

## Scope

The actual model retains original magnetic factors, return phases, multiplicities and source coverage. The theorem may also apply to gapless controls, which is why it is a temporal-return compression result rather than a non-Abelian dynamical estimate. The original four-dimensional fixed-physical-time nonvacuum contraction and its spatial extension remain open.
