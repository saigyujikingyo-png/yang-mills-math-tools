# SE1 — actual Wilson strip enlargement with an integer interval certificate

Status: **PROVED-DRAFT + EXACT-FINITE-CERTIFICATE**, conditional only on the inherited GR1/MT1 Wilson-kernel identities with their stated scope. New calculation, not the earlier area4 replay. Base `5cf5d30cb3be4117c765938f6e792a708ee44cdf`, 2026-12-07.

## Trigger and retrieved mechanism
The existing CI2 transfer has 16 states (cross2×2). Doubling one transverse length produces 256 states and makes exact huge-integer powers expensive. Floating eigenvalues would leave the small odd/even trace ratio uncertified and could silently lose the common normalization between the two temporal twists.

Read Kastening, arXiv:cond-mat/0209544v1, equations(1)–(8),(12)–(18), for explicit twist insertion and parity projectors (the source solves a **2D** Ising model; no such solution is imported for our3D graph). Read Rump, *Fast interval matrix multiplication*, Numerical Algorithms61(2012), §1 equations(1.1)–(1.5), for the inclusion principle. Return: an elementary **nonnegative integer interval** product with a shared rescaling for both twists, avoiding floating acceptance altogether.

## Geometry and transfer
Let the ORIGINAL Wilson lattice have `(N0,N1,N2,N3)=(2,4,n,n)`, all n even. The transverse Ising reference graph in GR1 has `(N0,N1,N3)=(2,4,n)`. A direction3 section contains A=8 spins. Keep every positive-direction period2 bond as a separate edge; in direction0, k=1 changes only the wrap bond in each pair.

For u,v in `{−1,+1}^A`, `c_k(u)` counts the2A satisfied transverse bonds, and `m(u,v)` the A matching longitudinal spins. With rational x≥exp(2β), define

`T_k(u,v)=x^{c_k(u)+m(u,v)−3A}`.

The omitted scalar is common to both k and to all boundary conditions. Let C flip every section spin. Set

`P=Σ_k tr(T_k^n)`, `W=Σ_k tr(T_k^n C)`, `r_I=(P−W)/(P+W)`.

This is the full temporally projected reference ratio; no k sector is dropped. GR1 and MT1 give the actual Wilson statements

`|K_-(A,B)|≤r_I K_+(A,B)`, `|T_-^N2(A,B)|≤r_I^N2 T_+^N2(A,B)`

and, for the prescribed periodic common law, `0≤b≤r_I^N2`. Each static background uses the same uniform bound and remains in the actual weighted sum. The pointwise kernel statement also survives multiplication by any common nonnegative **endpoint** weight and integration; identifying this with an unprojected source observable requires the original projector/source commutation conditions. An arbitrary insertion depending on private slab spins is not covered.

## Integer inclusion proof
Use S=2^27. Represent both temporal-twist matrices by intervals `[L_k/S,U_k/S]` times a **common positive scalar** Q. Initial endpoints are exact floors/ceilings of rational entries. Each dot product has at most256 terms with entries≤S, hence is below `256 S²=2^62<2^63`; signed int64 multiplication and summation cannot overflow.

For nonnegative matrices, `L_A L_B≤AB≤U_A U_B` entrywise. Choose one positive integer d from the maximum over **both** upper products so that division by d leaves upper entries≤S. Round lower quotients down and upper quotients up. The new common scalar is `Q_A Q_B d/S`; it cancels in the final ratio. Binary powering preserves inclusion. Never renormalize k=0 and k=1 independently.

If P∈[P_L,P_U] and W∈[W_L,W_U], monotonicity of `(P−W)/(P+W)` gives

`r_I≤(P_U−W_L)/(P_U+W_L)`.

All final powers and the comparison with1/40000 use `Fraction`/arbitrary-size integers. Displayed decimals are not acceptance tests.

## New finite results

| β | x | `(N0,N1,N2,N3)` | certified r upper | certified b upper (rounded display) |
|---|---|---|---|---|
| .3 |183/100 |2×4×10×10 |99437441/296889587 |1.77644e−5 |
| .5 |68/25 |2×4×98×98 |12962283/14490230 |1.80888e−5 |
| .75 |9/2 |2×4×920×920 |66783219/67568336 |2.13893e−5 |

At β=.5,n=96 the upper certificate remains2.81196e−5 and does not pass. This is failure of that sufficient certificate, not failure of the Wilson target. The previous area4 values used n=16 at .5 and n=46 at .75; doubling cross area has an enormous geometry price. No minimality claim is made for n=920.

Three exact-arithmetic regressions compare the entire final rational ratio with independently formed huge-integer powers:2×2,n6;2×2,n16;2×3,n4. All exact ratios lie in the new integer intervals. The last geometry is a checker only, not an even-lattice Wilson promotion. Executable and full integer trace enclosures: `strip_interval.py`, `SE1-CHECKS.json`.

## What this paid and did not pay
This pays a larger **finite actual Wilson** anisotropic envelope with the temporal neutral projection and actual exterior weights. It supplies no physical RG output and no claim about an isotropic thermodynamic threshold, original-time neutral excitations, or the continuum. The next obstruction is quantitative: increasing transverse area destroys the apparent cheap longitudinal amplification. SE2 tests that scaling analytically rather than running ever longer strips.
