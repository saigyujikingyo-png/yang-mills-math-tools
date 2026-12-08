# ETD28 — erasing a complete X-band blocks retained-plaquette 23 detectors

Date: 2026-12-08. Status of the general statements below: **PROVED-DRAFT**.
The four lattice checks use exact F2 arithmetic: **EXACT-FINITE-CERTIFICATE**
for the stated finite linear systems. No continuum or probability conclusion
is included.

## 1. Geometry and question

Use the geometry of [ETD27](../ETD27-SIGNED-GRAM-MULTIBAND-ORBIT.md):
`X` consists of direction-2 seam links with `x2=N2-1`, indexed transversely by
`y=(x0,x1)` and longitudinally by `t=x3`. In particular, **t is x3 here**.
All four directions are periodic. The argument works for all `N_i>=3` and in
particular for the repository's `N_i>=4`; no evenness assumption is needed.

Let `Lambda` be this cubical four-torus. Let

\[
\varnothing\ne T\subseteq\{0,\ldots,N_3-1\}
\]

be the internal longitudinal slices whose X-links have been integrated out.
Erase the edges

\[
 E_{\rm del}=\{(x;2):x_2=N_2-1,\;x_3\in T,\;
                x_0,x_1\text{ arbitrary}\}.
\]

Retain only original Wilson plaquettes whose four edges avoid `E_del`.
These are the two-cells of the cubical subcomplex `K` consisting of all cells
none of whose edges was erased. Chains and cochains below have coefficients
in F2. A proposed detector is a closed retained-plaquette chain
`z in C_2(K;F2)` representing the ambient fundamental class `[T_23]`.
Faces of all six orientations are allowed. Thus the question already permits
02/12 faces, 03/13 faces, arbitrary folds, disconnected pieces, and changes
of the transverse position y.

## 2. ETD28-ERASURE-23-COCYCLE

**Theorem.** If at least one full transverse slice of X-links has been erased,
no closed two-chain supported on retained original plaquettes can have a
nonzero 23 component in ambient homology. In particular, no such chain is
homologous in `Lambda` to the fundamental 23 torus.

**Proof.** Choose one `t0 in T`. For a positively indexed plaquette `p=(x;mu,nu)`,
define the two-cochain

\[
 \omega_{23}(p)=
 \mathbf 1\{(\mu,\nu)=(2,3),\ x_2=N_2-1,\ x_3=t_0\}.
 \tag{2.1}
\]

The two conditions on base coordinates select one 23 plaquette at each
transverse y. There are three facts to check.

1. **The cochain is closed.** A three-cell not using both directions 2 and 3
   has no 23 face, so its boundary pairs to zero. For a three-cell with
   directions `(a,2,3)`, where `a=0` or `a=1`, its two 23 faces have the same
   base coordinates x2 and x3, differing only in xa. They have equal values
   under (2.1) and cancel over F2. Its other four faces have value zero.
   Therefore `delta omega_23=0` on every three-cell, including periodic ones.

2. **It detects the ambient 23 class.** Fix any y. The standard 23 torus at
   that y contains exactly one face with the base coordinates selected in
   (2.1). Hence
   \[
     \langle\omega_{23},T_{23}\rangle=1.
   \]
   The other five coordinate two-tori have no 23 faces, and pair to zero.

3. **Its entire support was erased from the retained plaquettes.** Each
   selected face has a lower direction-2 edge with `x2=N2-1,x3=t0`.
   This is an erased edge, so no face in the support of `omega_23` belongs
   to K. Thus its restriction to `C_2(K;F2)` is identically zero.

Suppose a retained closed chain z were homologous to `T_23` in the full
four-torus. There would be a three-chain c in the full torus with
`z+T_23=partial c`. Closure gives

\[
0=\langle\delta\omega_{23},c\rangle
 =\langle\omega_{23},z+T_{23}\rangle=0+1,
\]

a contradiction. More generally, pairing with omega_23 is precisely the
23 coordinate of an ambient two-dimensional homology class, so every class
represented by a retained cycle has that coordinate zero. QED.

This is a cohomological obstruction to *all* retained-face deformations,
not a restriction to coordinate planes or a failure of one chosen detour.
Adding 02 or 12 plaquettes changes the chain but cannot change its pairing
with the closed cochain when its ambient homology class is held fixed.

## 3. Exact ambient image for pure X-erasure

**Corollary: ETD28-ERASURE-H2-IMAGE.** If `T` is nonempty and is a proper
subset of the longitudinal slices, and the only erased edges are those
specified above, then

\[
 \operatorname{im}\bigl(H_2(K;\mathbb F_2)
                 \longrightarrow H_2(\Lambda;\mathbb F_2)\bigr)
 =\operatorname{span}\{[T_{01}],[T_{02}],[T_{03}],[T_{12}],[T_{13}]\}.
 \tag{3.1}
\]

The image has dimension exactly five.

**Proof.** The theorem proves containment in the displayed five-dimensional
subspace. The 01, 03 and 13 coordinate tori use no direction-2 edge at all,
and hence survive. Choose `t_out notin T`. The 02 and 12 coordinate tori
at `x3=t_out` survive as well. These five tori have the five independent
ambient coordinate classes. QED.

The conclusion concerns the **image in ambient homology**. It is not a
claim that `H_2(K)` itself has dimension five; erasure can introduce other
cycles that are null-homologous in the full torus.

For an interval band with retained endpoints l and u, a lattice width
`u-l>=2` supplies at least one internal integer slice and therefore suffices.
A single erased full slice already proves the obstruction. For several
fully integrated X-bands, take the union of their internal slices; the same
proof applies. Additional erasures cannot restore the missing class.

If no full slice is erased, the theorem's hypothesis is absent. For example,
erasing X-links at one fixed transverse y alone leaves a complete standard
23 torus at any other y. The full-cross-section hypothesis is essential.

## 4. What this proves about detector measurability

This rules out a specific repair of the old plane detector: one cannot find
a homologous closed fundamental 23 surface made entirely of original
plaquettes whose constituent links were all retained, even by taking a
transverse detour. Therefore a detector whose construction requires such
a surface has lost that construction after complete X-band integration.

It does **not** prove that the remaining variables carry no statistical
information about m. In particular it does not exclude:

- endpoint holonomies and relative boundary transport;
- nonlinear or nonlocal functions of retained links;
- conditional reconstructions using the actual integrated kernels;
- observables built from composite loops crossing the erased region whose
  boundary links survive;
- a detector using an observation coarser or different from the retained
  original-plaquette complex.

Nor does the theorem establish invariance under ETD27's `T_i` by itself.
Gauge invariance, retained-variable measurability, and invariance under the
band-flip group are separate checks. The theorem removes the direct
retained-plaquette topological-surface candidate; it leaves the full
orbit-quotient detector question **OPEN**.

## 5. Exact finite validation

Run from the snapshot/repository root:

```sh
python3 research/convergence-airy-gccr-20261206/etd28-signed-quotient-20261208/erasure_topology_checks.py
```

Fresh execution in this session: **exit 0**, status **PASS**. No external
packages, random samples, floating point arithmetic, or physical tail
assumptions are used.

For every geometry the code performs two different finite tasks:

1. It checks the six coordinate two-cochains on every three-cell, and their
   identity pairing with the six standard coordinate two-tori.
2. It forms the exact column matrix
   \[
    M=\begin{bmatrix}\partial_2|_{C_2(K)}\\
      \omega_{01}\\\omega_{02}\\\omega_{03}\\
      \omega_{12}\\\omega_{13}\\\omega_{23}\end{bmatrix}.
   \]
   A retained cycle with a specified ambient class h exists precisely when
   `(0,h)` lies in the column span of M. Integer bitsets perform exact F2
   elimination. The difference between augmented rank and boundary rank
   gives the dimension of the ambient homology image.

| Periods `(N0,N1,N2,N3)` | Erased t slices | Erased edges | Retained faces | Boundary rank | Augmented rank | Ambient image dimension | Class 23 survives? |
|---|---|---:|---:|---:|---:|---:|---|
| `(4,4,4,4)` | `{1}` | 16 | 1472 | 749 | 754 | 5 | No |
| `(4,4,5,4)` | `{1,2}` | 32 | 1808 | 925 | 930 | 5 | No |
| `(4,6,4,5)` | `{1,2,3}` | 72 | 2640 | 1365 | 1370 | 5 | No |
| `(6,4,4,6)` | `{2,3}` | 48 | 3288 | 1677 | 1682 | 5 | No |

All five other coordinate classes survive in every case. There are 6,528
three-cell checks, each checking all six cocycles simultaneously.

For each of the four geometries, a negative control instead erases the same
t-slices at **only one transverse y**. In all four controls, the ambient
image has dimension six and the 23 class survives. Thus the implementation
distinguishes full transverse erasure from a puncture that a surface can
avoid.

The finite checks corroborate the general chain proof; they are not used
to infer the theorem for untested lattice sizes.
