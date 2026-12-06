# H1 audit: exact tetrahedral frustration, a weighted coercivity lemma, and the missing relative-gap step

2026-12-06. Independent review of the Gemini Neon report received in this conversation. Some formulas and cutoffs were lost in the pasted report. The constructions below state their own conventions explicitly. They are not a claim to have received or executed Neon's original programs.

## Verdict

The local sign obstruction is real and can be promoted to an independently checked fact: a normalized SU(2) tetrahedral spin-network face operator has a negative four-cycle, invariant under diagonal rephasing of basis states. Several reported numerical values were independently reconstructed, including their missing cutoffs.

The inference from this obstruction to improved physical Perron-normalized gap is not valid without another estimate. Absolute suppression relative to an entrywise positive shadow does not control the excited/vacuum ratio. A four-by-four exact counterexample, with a unique-top-eigenvalue perturbation, demonstrates this failure. A useful repaired statement is a Perron-weighted signed-energy identity and a quantitative negative-walk congestion bound. Their weights and constants make the actual missing uniformity explicit.

H1 is therefore a viable local algebraic input and a candidate omitted-space tool. It is not presently an established independent mass-gap mechanism, and its positive shadow is not the U(1) Wilson theory.

## 1. Exact SU(2) tetrahedral reconstruction

### Conventions and derivation

Orient the six K4 edges as `(01,12,02,03,13,23)`. At vertices 0,1,2,3 order the incident representations as `(01,02,03)`, `(01,12,13)`, `(12,02,23)`, `(03,13,23)` respectively. Use standard real unit-normalized Wigner 3j invariant tensors and epsilon-dual orientation at each target vertex. A normalized spin-network function carries a factor `sqrt(2j_e+1)` on every edge.

Fix the three spoke spins `(03,13,23)`. The face operator is

    h_012 = Tr(U01 U12 U02^-1)/2.

It changes each of the three triangle spins by plus or minus 1/2. The exact script does not input Neon's three-6j formula. Instead it tensors the old invariant at every vertex with the fundamental loop invariant, decomposes each changed edge using Clebsch-Gordan coefficients, and contracts with the new unit invariant. If `V_v` is this local overlap, the coefficient is

    (1/2) product_(changed e) sqrt[d_(j_e) * 2 / d_(J_e)]
          product_(affected v) V_v.

The triangle loop function in these conventions equals the fundamental character, so the prefactor is exactly 1/2. In particular the vacuum-to-fundamental matrix element is 1/2. The script checks every included forward/reverse entry as an exact Hermitian identity and every 3j tensor's unit norm.

This is the standard Peter-Weyl/intertwiner method; a directly applicable primary source is Burgio et al., *The basis of the physical Hilbert space of lattice gauge theories*, Sections 3-4, https://arxiv.org/html/hep-lat/9906036v1 .

### A concrete negative four-cycle

For spoke spins `(1/2,1/2,1)`, the following triangle-spin states form a cycle:

    (0,1/2,1/2)
       -> (1/2,0,1)
       -> (1,1/2,1/2)
       -> (1/2,1,1)
       -> (0,1/2,1/2).

Its four matrix elements, in the declared phase convention, are

    -1/4, sqrt(3)/12, sqrt(6)/36, sqrt(2)/4,

whose product is exactly `-1/1152`. Rephasing any basis state cancels between its two incident cycle factors. This proves a genuine obstruction to making all these entries nonnegative by diagonal phase changes. Since all four states lie below spin 1, this witness is not a truncation artifact.

For spoke spins `(1,1,1)`, a second witness is

    (0,1,1) -> (1/2,1/2,1/2) -> (1,1,1)
       -> (1/2,1/2,3/2) -> (0,1,1),

with edge entries `sqrt(2)/6, sqrt(6)/9, sqrt(3)/18, -1/6` and product `-1/972`.

### Exact cycle counts

All triangle spins are cut off at `j_max=2`; spoke spins are fixed as below. Each undirected simple four-cycle is counted once, modulo starting point and reversal.

| Spoke spins | Retained states | Nonzero undirected edges | Positive four-cycles | Negative four-cycles |
|---|---:|---:|---:|---:|
| `(0,0,0)` | 5 | 4 | 0 | 0 |
| `(1/2,1/2,1)` | 13 | 24 | 13 | 14 |
| `(1,1,1)` | 19 | 39 | 27 | 30 |

Counting both orientations gives exactly Neon's `26/28` and `54/60`. The factor-of-two difference is a counting convention, not a discrepancy.

### Reconstructed floating diagnostics and their cutoffs

At `j_max=2`, the minimum entry of the finite matrix exponential `exp(4 W)` is

| Spoke spins | Minimum entry |
|---|---:|
| `(1,1,1)` | `-3.0082831597528674` |
| `(1,1,2)` | `-3.5016746271489922` |

These reproduce the reported negative entries.

The reported `9.25%` magnetic top-eigenvalue suppression instead uses `j_max=2.5`: there are 26 triangle states in the `(1,1,1)` spoke sector, and

    1-lambda_max(W)/lambda_max(abs(W)) = 0.09247424814866612.

Including the diagonal Wilson electric factors, the finite transfer and shadow are

    T = K^(1/2) exp(beta W) K^(1/2),
    T_abs = K^(1/2) exp(beta abs(W)) K^(1/2).

The fixed spokes contribute the same electric scalar to both and cancel from the ratio. Independent replay gives

| beta | lambda0(T)/lambda0(T_abs) |
|---:|---:|
| 1 | `0.998462298472088` |
| 2.3 | `0.9547682925421948` |
| 4 | `0.8002773524008188` |

This matches Neon's reported values after rounding. These are floating diagnostics of a finite magnetic-exponential truncation. They do not enclose the infinite representation tail or paths leaving and returning to the retained magnetic space.

## 2. Correct Wielandt statement and an explicit quantitative repair

Let W be a finite real symmetric matrix with zero diagonal. Let `B=abs(W)` be entrywise absolute value, assume B is irreducible, and write

    B h = r h, h_i>0, sum_i h_i^2=1,
    r=rho(B), sigma_ij=sign(W_ij),
    mu_i=h_i^2, c_ij=B_ij h_i h_j.

For every real or complex vector f, direct expansion gives the exact identity

    r ||h f||^2 - <h f,W h f>
       = sum_(unordered edges ij) c_ij |f_i-sigma_ij f_j|^2.       (H1-E)

The row sum identity used here is `sum_j c_ij=r mu_i`. Thus

    delta_+ := r-lambda_max(W)
       = inf_(f!=0) E_sigma(f) / sum_i mu_i |f_i|^2.              (H1-V)

This is a signed Laplacian in the **shadow's Perron measure**, not in the physical transfer's ground measure. Its energy vanishes exactly when the connected signed graph is balanced. Applying the same argument to -W gives

    delta_- := r+lambda_min(W),
    rho(W)=r-min(delta_+,delta_-).

Therefore a negative cycle gives `lambda_max(W)<r`, but does not alone give `rho(W)<r`. The all-negative triangle has eigenvalues `-2,1,1`, while its unsigned triangle has eigenvalues `2,-1,-1`; both spectral radii equal 2. This is the antibalanced equality case. A negative even cycle is negative for both sigma and -sigma and excludes both equality cases. The independently verified tetrahedral negative four-cycles therefore are sufficient for strict finite-matrix spectral-radius suppression on their connected components.

For the real signed graph distinction between balance and antibalance, see Atay and Liu, *Cheeger constants, structural balance, and spectral clustering analysis for signed graphs*, Sections 1-2 and Theorem 4.1: https://arxiv.org/html/1411.3530v4 .

### A computable negative-walk lower bound

For every vertex i, choose a closed walk Gamma_i rooted at i whose signature product is -1. Let `m_i(e)` be the number of traversals of undirected edge e and define

    R_i = sum_e m_i(e)/c_e,
    Xi = max_e sum_i mu_i R_i m_i(e).

Telescoping the signed differences around Gamma_i gives `2 f_i` up to a unit phase. Weighted Cauchy-Schwarz gives

    4 |f_i|^2 <= R_i sum_e m_i(e)c_e|f_u-sigma_e f_v|^2.

Multiplying by mu_i and summing proves

    delta_+ >= 4/Xi.                                           (H1-C)

If all chosen negative walks have even length, the same walks apply to -sigma, hence also `delta_->=4/Xi` and `rho(W)<=r-4/Xi`. A path to one negative even cycle, the cycle itself, and the return path supplies such a walk at every vertex in a finite connected component.

This is a concrete quantitative lemma, not merely a renamed spectral criterion. It also exposes the missing estimates: small conductances, concentration of the Perron weight, long access paths and edge congestion can destroy uniformity. A raw count or unweighted density of negative four-cycles cannot bound Xi. For example, attach a frustrated subgraph with edge weights epsilon to a dominant balanced component. Its negative cycles persist while `delta_+` tends to zero with epsilon.

One may instead use a signed Cheeger constant in the same Perron weights, combining internal frustration with escape through the boundary of each candidate subset. Lange, Liu, Peyerimhoff and Post prove the relevant weighted signed/magnetic Cheeger bounds in Theorem 4.1: https://arxiv.org/html/1502.06299v3 . The weighted obstruction is the appropriate object; a cycle count alone omits both conductance and almost-balanced traps.

## 3. Exponentials, electric weights, and a strict counterexample to the relative-gap inference

For beta>0, symmetry gives

    ||exp(beta W)|| / ||exp(beta B)|| = exp(-beta delta_+).       (H1-X)

Termwise expansion also gives the entrywise domination

    abs(exp(beta W)) <= exp(beta B).

For any positive diagonal K, it follows that

    lambda0[K^(1/2)exp(beta W)K^(1/2)]
       <= lambda0[K^(1/2)exp(beta B)K^(1/2)].                    (H1-K)

A negative cycle and irreducibility make this finite-matrix comparison strict. However, the factor `exp(-beta delta_+)` does not in general survive noncommuting K. A safe crude estimate has the additional condition-number factor `k_max/k_min`, which is useless if the retained electric minimum tends to zero. No Loewner order between W and B, or between their exponentials, follows merely from entrywise domination.

### Exact four-cycle counterexample

Take

    W = [[ 0, 1, 0,-1],
         [ 1, 0, 1, 0],
         [ 0, 1, 0, 1],
         [-1, 0, 1, 0]],   B=abs(W).

Its negative cycle is unavoidable and `W^2=2I`. The exact spectra are

    spectrum(W)={sqrt(2),sqrt(2),-sqrt(2),-sqrt(2)},
    spectrum(B)={2,0,0,-2}.

Thus the absolute top eigenvalue is suppressed by

    lambda0(exp(beta W))/lambda0(exp(beta B))
      = exp[-beta(2-sqrt(2))] < 1,

while the normalized excited ratio is

    rho(exp(beta W))=1,
    rho(exp(beta B))=exp(-2 beta)<1.

Absolute suppression is arbitrarily strong as beta grows, and the true relative gap is zero.

This is not confined to a degenerate-top loophole. Choose `K_epsilon=diag(1,1,1,1-epsilon)` for `0<epsilon<1`. The true top eigenvalue is unique: use the isospectral rank-one perturbation `A^(1/2)K_epsilon A^(1/2)` with `A=exp(beta W)`; one top direction remains unchanged and the other is strictly lowered. By continuity the true normalized ratio tends to 1 as epsilon tends to zero, whereas the shadow's ratio tends to `exp(-2 beta)`.

At beta=1, epsilon=0.001, the diagnostic values are

    absolute top ratio = 0.5568070952640988,
    rho_true = 0.999500015712529,
    rho_shadow = 0.13536912271040813.

These matrices are an algebraic counterexample to the generic implication. They are not asserted to be a Wilson lattice counterexample. They show exactly which additional physical input H1 must supply.

A separate K localization control, `K=diag(1,10^-6,10^-6,10^-6)`, gives an absolute ratio about `0.91478056`, exceeding `exp[-(2-sqrt(2))]` about `0.55666791`. This demonstrates the noncommuting-K limitation of applying (H1-X) directly to (H1-K).

## 4. Full tetrahedron first diagnostic: all spokes and all four faces mixed

A second program constructs the complete finite K4 spin-network basis with all six spins cut off, includes all four triangular Wilson faces, and checks every retained multiplication entry for Hermiticity before converting to floats. No fixed-spoke invariant sector is imposed.

The loop basis at the identity has phases `(1,-1,1,1)` for faces `(012,013,023,123)` in the declared vertex convention; these are included so that every physical face trace equals +1 at the identity. Omitting these phases changes the model.

The calculation uses `K^(1/2) exp(beta Pi_N W Pi_N) K^(1/2)`, not `Pi_N exp(beta W) Pi_N`. It therefore remains an uncontrolled finite magnetic cutoff diagnostic. There is no claim of an infinite-spin or continuum certificate.

| j_max | dimension | beta | rho_true | rho_abs | lambda0_true/lambda0_abs |
|---:|---:|---:|---:|---:|---:|
| 1 | 47 | 1 | 0.0150571572 | 0.0150724905 | 0.9999796083 |
| 1 | 47 | 4 | 0.0065856642 | 0.0062608346 | 0.9506762526 |
| 1 | 47 | 8 | 0.0001261208 | 0.0001065691 | 0.8449768264 |
| 1 | 47 | 16 | 3.00143e-8 | 2.04966e-8 | 0.6828928636 |
| 2 | 570 | 1 | 0.0156473736 | 0.0156670939 | 0.9999762711 |
| 2 | 570 | 4 | 0.0260094881 | 0.0329785486 | 0.7834884966 |
| 2 | 570 | 8 | 0.0039086055 | 0.0023547169 | 0.3243863953 |
| 2 | 570 | 16 | 4.45810e-5 | 6.83918e-6 | 0.0634441521 |

Within these truncations the ordering of the normalized gaps is not fixed: at j_max=2, beta=4 the signed system has the larger gap, while at beta=8 and 16 it has the smaller gap despite greater absolute suppression. The strong cutoff dependence at high beta prevents interpreting this as a verdict on the full SU(2) theory. It is a useful early warning that absolute suppression and relative coercivity must be measured separately.

## 5. Scope corrections needed before adopting H1

1. **Graph/basis obstruction, not a dimension theorem.** K4 is planar and the tetrahedral boundary is a two-dimensional cell complex. The comparison with the theta graph tests independent vertex contractions and the chosen intertwiner basis. It does not prove that every two-dimensional lattice is sign-free, or that a three-dimensional spatial cell is necessary for frustration. Diagonal-rephasing obstruction is weaker than obstruction under all unitary basis changes.
2. **The absolute shadow is not U(1).** Entrywise `abs(W_SU2)` retains SU(2) dimensions, fusion constraints and intertwiner content. U(1) does have a nonnegative fundamental flux-shift representation, but it is a different operator and Hilbert space. The comparison should be called a positive shadow, not an identified Abelian theory.
3. **Scalar signs do not defeat the paired CP construction.** The already audited two-terminal matrix coefficient cone can preserve positivity while individual recoupling coordinates have either sign. H1's negative cycles do not contradict that result or rule out other matrix-positive formulations.
4. **Fixed-face spokes are not a superselection sector for the full four-face tetrahedron.** Other faces change them. The full diagnostic above removes that restriction, but still needs rigorous infinite tails before being used as a certificate.
5. **Bare magnetic comparison is not the omitted physical block.** A spin-label selection O need not commute with W or the complete transfer. In particular `O exp(W) O != exp(O W O)`; leaving/returning paths have to be included. The shadow Perron vector h used in (H1-E) also differs from the actual Wilson ground amplitude.
6. **Absolute bounds do not bound Schur cross terms by subtraction.** To reach GCCR one needs estimates on the actual physical `O P^b O`, its coupling to the retained space, and the common vacuum normalization. The signed-energy lemma is an input to this task, not its completion.

The precise next acceptance target is a quantitative, physically weighted frustration/escape estimate that survives the relevant spin cutoff, controls the actual K-weighted compressed transfer including return paths, and improves excitations relative to the same physical Perron root. The report's proposed absolute suppression does not yet provide those estimates.

## 6. Reproduction, evidence levels and runtime

The following files are self-contained together in one directory. Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5 and SciPy 1.17.0 were used. Run from that directory, or prefix each filename with its directory path:

```sh
python -I -B tetrahedral_fusion_audit.py
python -I -B tetrahedral_single_face_diagnostic.py
python -I -B tetrahedral_full_spectrum_diagnostic.py
python -I -B signed_shadow_controls.py
```

- `TETRAHEDRAL-FUSION-CHECKS.json`: exact 3j/CG algebra, exact cycle products and counts. About 0.22 seconds inside the recorded run.
- `TETRAHEDRAL-SINGLE-FACE-DIAGNOSTICS.json`: floating exponential/eigenvalue reproduction of the report's finite-sector data. Runtime is recorded in the JSON.
- `TETRAHEDRAL-FULL-SPECTRUM.json`: floating full-K4 finite-cutoff diagnostics, about 10.1 seconds total in this run. No tail certificate.
- `SIGNED-SHADOW-CONTROLS.json`: exact symbolic matrix spectra and energy identity, plus explicitly labelled floating perturbation diagnostics. The command completed in about 0.43 seconds.

The direct tensor formula and the signed-energy/congestion proofs are analytic. Exact scripts check their stated finite instances; they are not a Lean formalization. The numerical diagnostics use standard double precision, not interval arithmetic. No external model or researcher was messaged for this review.
