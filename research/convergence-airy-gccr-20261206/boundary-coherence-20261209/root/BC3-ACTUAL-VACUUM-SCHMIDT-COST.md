# BC3 — the repaired actual vacuum has a growing two-path Schmidt cost

2026-12-09. **PROVED-DRAFT.** One return: actual complete-vacuum
approximation cost after the explicit BC1 trial, not a new general
Gauss decomposition. It complements IR3's original4D full-window lower
bound; that stronger geometry does not assume this heat-kernel shape.

## Correct tensor product

Split the four original square edges into the two length-two paths with
common endpoints. Integrating each path's internal gauge vertex maps its
Hilbert space isometrically to L2(SU2). The remaining physical wavefunction
is v(UV^(-1)). Neither endpoint is artificially pinned. This is an
embedding into the actual left/right edge tensor product, not a
factorization of the gauge-invariant physical Hilbert space itself.

Schur orthogonality says E^n_ab(U)=sqrt(d_n)D^n_ab(U) is an orthonormal
Peter--Weyl basis. Hence

    chi_n(UV^(-1))=(1/d_n)sum_(a,b=1)^d_n
                         E^n_ab(U) conjugate(E^n_ab(V)).

For v=sum a_n chi_n, the exact squared Schmidt values are therefore

    |a_n|²/d_n², each repeated d_n² times.               (BC3.1)

This is the representation-dimension mechanism of Donnelly's sectionII,
derived directly for an original-edge partition; his auxiliary link
splitting is not assumed to be our physical geometry.

## Exact heat-trial spectrum and optimal rank

For BC1's v_(beta,s), put u=2s/beta and
Z=sum_(n>=0)d_n²e^(-u C_n). The squared Schmidt values are

    e^(-u C_n)/Z, repeated d_n² times.                   (BC3.2)

They decrease withn. Keeping all n<=J uses rank
D_J=(J+1)(J+2)(2J+3)/6 and retains the exact probability

    Z^(-1) sum_(n<=J)d_n²e^(-u C_n).

The maximum squared overlap of any rank-R unit vector with the trial is
the sum of its R largest squared Schmidt values. A partial final
degenerate level can be retained, so this describes the optimum exactly.
In particular every rank-R vector has squared overlap at mostR/Z.

Poisson summation or elementary dominated Gaussian Riemann sums gives

    Z~sqrt(pi)/[4(2s)^(3/2)] beta^(3/2).                 (BC3.3)

If J/sqrt(beta)->z>0, the retained fraction tends to

    H_s(z)= int_0^z t²e^(-2s t²)dt /
            int_0^infty t²e^(-2s t²)dt.                 (BC3.4)

For each fixed0<epsilon<1 let z_epsilon satisfy H_s(z_epsilon)=1-epsilon.
The optimal rank for squared fidelity1-epsilon obeys

    R_epsilon(v_(beta,s))/beta^(3/2)
       -> z_epsilon³/3.                                (BC3.5)

Partial final levels change the rank by O(beta), negligible on this scale.
Thus a character cutoff of order sqrt(beta) carries order beta^(3/2)
two-path Schmidt rank. A small physical low-energy dimension is compatible
with this large boundary-state representation cost.

## Transfer to the actual Gram vacuum

BC1 proves ||v_(beta,sqrt2)-Omega_beta^G||->0. For every normalized rank-R
trialphi, uniformly inR andphi,

    ||<phi,v>|²-|<phi,Omega^G>|²|
      <=2||v-Omega^G||.

It follows that for every fixed nontrivial fidelity threshold,

    R_epsilon(Omega_beta^G)=Theta_epsilon(beta^(3/2)).   (BC3.6)

In particular R=o(beta^(3/2)) loses all vacuum overlap, even though the
complete physical second ratio stays near0.02944. This is a result about
the actual kinetic-Gram vacuum, not merely a chosen heat ansatz.

## Entropy and Abelian control

The heat trial has the exact entanglement entropy

    S=log Z+u E(C_n)
     =(3/2)log beta+log[sqrt(pi)/(4(2s)^(3/2))]+3/2+o(1).

This entropy asymptotic is claimed only for the explicit heat trial;
L2 convergence alone does not justify the same entropy asymptotic for
the actual vacuum, since entropy is not uniformly continuous here.

For U1, each Fourier representation has dimension1, with chargesn inZ.
The analogous trial has Z~sqrt(pi beta/(2s)), rankTheta(sqrt(beta)) and
entropy(1/2)log beta+O(1). The distinction is an actual non-Abelian
representation multiplicity cost. Both fixed graphs have a spectral
reserve; this entanglement difference is not a confinement proof.

## Primary read and limits

Donnelly, arXiv:1109.0036v2, sectionII, equations(14),(19),(24),(27),(32),
was read for the maximally mixed boundary-representation factors and
entropy decomposition. General Schur/Peter--Weyl facts are credited,
not counted. The new return is the explicit growing approximation cost
of the constructed AND actual BC1 vacuum. Original4D all-window rank
bounds are proved separately in IR3; no spatial-area extrapolation of
the square is asserted here.
