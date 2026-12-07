# MM2 — isotropy removes a common frame, not its hidden relative memory

Gate: P1-PHYSICAL-HANDLE-CHANNEL. Status: PROVED-DRAFT; finite check EXACT-FINITE-CERTIFICATE.

## Causal trigger and primary operation

MM1 left a precise possible escape: deterministic group actions may fail to descend even when their isotropic random laws do descend. MM2-TRIGGER.md was written before reading Aniello–Kossakowski–Marmo–Ventriglia, *Brownian motion on Lie groups and open quantum systems*, arXiv:1002.3507, section 4, Eqs. (4.18)–(4.19), Proposition 4.4. Their semigroup conclusion requires a probability convolution semigroup and a fixed representation. Averaging over a static representation parameter is a different operation. The v1 PDF route failed; the versionless PDF was accessible. The conditional projection/memory distinction was also reopened in Chorin–Hald–Kupferman, arXiv:math/0101022, Eqs. (2.9)–(2.13).

## 1. Exact common-frame reduction

Let g have a central heat law, independent of specified A,B. A common update acts as

    Y1 -> A g A^-1 Y1,    Y2 -> B g B^-1 Y2.

Set h=A g A^-1 and R=B A^-1. Conditionally on A,B, h has the original heat law. The joint update is exactly

    (Y1,Y2) -> (h Y1, R h R^-1 Y2).

Thus a single marginal does not need the hidden frame; the joint law needs only the relative frame R. If the heat noise is source-tilted and no longer central conditionally, even the first reduction needs its conditional density price. No Haar or independent distribution of R follows from this identity.

For fixed R this is a genuine subgroup heat semigroup on G^2, with generator

    L_R = (1/2) sum_a (X_1,a + sum_b Ad(R)_(b,a) X_2,b)^2.

This is an exact kernel representation retaining the relative transporter, rather than a free independent-noise replacement.

## 2. Static averaging creates memory: exact all-spin witness

For the diagnostic choose R once with Haar law and keep it fixed throughout a trajectory. On equal SU(2) representation factors V_d tensor V_d, the positive Casimir C_R is a conjugate of the diagonal Casimir. Its spin-l projectors P_l,R, 0<=l<=d-1, have ranks 2l+1, and the heat eigenvalues are exp[-2l(l+1)t]. Schur orthogonality on the second factor gives

    E_R exp(-t C_R/2) = a_d(t) I,
    a_d(t) = d^-2 sum_(l=0)^(d-1) (2l+1) exp[-2l(l+1)t].

This is an exact statement for each representation, not a cutoff. In particular

    a_d(t) -> 1/d^2  as t->infinity.

For two successive intervals with the SAME R, the average kernel is a_d(2t)I. Redrawing R independently between intervals instead gives a_d(t)^2 I. Their difference is strictly positive for t>0,d>1:

    a_d(2t)-a_d(t)^2
      = Var_{p_l=(2l+1)/d^2}(exp[-2l(l+1)t]) > 0.

The source-free hidden-frame example therefore has a surviving mode even though every separately averaged step is a strict contraction. A constant fraction in a hidden invariant cannot be removed by multiplying one-step averaged contraction factors.

For d=2, x=exp(-4t),

    a_2(t)=(1+3x)/4,
    a_2(2t)-a_2(t)^2=3(1-x)^2/16.

At t=log(2)/4 the actual two-step coefficient is 7/16; the reset coefficient is 25/64, differing by 3/64. At long time the actual coefficient tends to 1/4; repeated resetting tends to zero. This block is odd under a center flip of the first visible factor. Hence the missed memory can lie precisely in a center-odd channel.

`check_mm2.py` integrates this fundamental block exactly using the four Pauli frames, which are sufficient for its one-factor Haar twirl; that discrete quadrature is NOT claimed to integrate arbitrary spins or the full Wilson model. The general formula is proved analytically.

For U(1), conjugation is trivial and L_R is independent of R. The frame-induced semigroup defect is zero. This is a nonabelian hidden-memory effect, not evidence that the Abelian model has a gap; its shared-noise difference character remains conserved.

## 3. General positive memory defect

Let P be an orthogonal conditional projection and K a selfadjoint contraction on the same full probability law. Then

    P K^2 P - (P K P)^2 = P K (I-P) K P >= 0.

The quadratic form is exactly ||(I-P)K P f||^2. Dropping and redrawing hidden variables between two steps removes a positive return term. This identity holds without any representation cutoff. It requires selfadjointness in the law used for P: a bare Haar heat kernel need not be reversible for a Wilson/source tilt. In the fixed-frame calibration the law is Haar on the visible coordinates times the prescribed frame law, so the requirement is satisfied.

## Return

Retain R, or bound the full memory reinjection under its actual conditional law. Shared holonomies cannot be replaced by independent frames merely because their individual heat marginals are central. A constructive next route is to make R itself evolve by a paid conditional smoothing operation. The new obstacle is quantitative: how much frame evolution is needed to remove the hidden invariant, and how much of the visible rate is lost to the Schur memory term?
