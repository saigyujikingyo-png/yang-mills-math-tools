# SC6 — crossed Wilson interfaces can lose the Perron mode under narrow charge cuts

**PROVED-DRAFT; actual continuous Wilson countercontrol.** This is one new obstacle–retrieval–return event after concurrent intake of ETD37-BOUNDARY-CHARGE-SPECTRAL-GLUING. The exact adjacent-square graph, its path representation basis, and identification of the cut charge are inherited from that packet and ETD36. They count zero. The new return is a full interacting, true-Perron obstruction to sub-sqrt(beta) partial-charge deletion, together with a complete operator limit explaining why low-energy compression can nevertheless remain finite-dimensional. No target-lattice or refinement-uniform gap is claimed.

## 1. Exact graph, complete operator, and the actual spatial cut

Take two filled squares sharing one edge. There are seven links, six vertices, two spatial plaquettes, and three paths between the two common vertices, of lengths 3, 3, and 1. Write their holonomies A, B, C, with the same endpoint orientation, and define U=A C^(-1), V=B C^(-1). Integrating the bivalent Gauss variables and fixing a tree identifies the complete physical Hilbert space isometrically with

    H_phys=L2(SU2 × SU2)^simultaneous-conjugation.

The isometry follows from Haar invariance under each change from path links to the path holonomy and tree variables. It is not an independence assertion about the interacting measure. The two magnetic plaquette functions are exactly Re U and Re V. Every temporal and magnetic coupling equals beta.

Use the same normalized temporal density and shifted magnetic half factor as SC5:

    p_beta(g)=exp[beta(Re g−1)]/z_beta,
    z_beta=exp(−beta) F0(beta),
    m_beta(g)=exp[−beta(1−Re g)/2],
    M(U,V)=m_beta(U)m_beta(V).

Let K_U and K_V be the normalized one-link central convolutions in the respective coordinates, and let

    (D f)(U,V)=∫p_beta(g) f(Ug,Vg) dg.

The exact reduced kinetic operator and transfer are

    K_theta=K_U^3 K_V^3 D,
    A_theta=M G K_theta M on H_phys,                         (6.1)

where G is simultaneous conjugation averaging. The three factors in K_theta commute. Centrality of p_beta implies that D acts by c_l=I_(l+1)(beta)/I_1(beta)>0 on diagonal right-spin l. Thus 0<K_theta≤I and, in the complete physical path basis (n,m,l), its eigenvalues are c_n^3 c_m^3 c_l, with the usual triangle and parity fusion rule. This is the inherited exact path reduction, written here to fix all orientations and normalizations.

Equivalently, on the unprojected two-holonomy space, K_theta is the Markov operator obtained from independent a,b,g with laws p_beta^(*3), p_beta^(*3), p_beta by

    (U,V) ↦ (a U g, b V g).

Its continuous strictly positive integral kernel is

    k_theta((U,V),(U',V'))
      =∫p_beta(g) p_beta^(*3)(U^(-1)U'g)
                     p_beta^(*3)(V^(-1)V'g) dg.              (6.2)

To obtain this displayed form from the transition law, solve a=U'g^(-1)U^(-1), use centrality to cycle the factors in p_beta^(*3), and then replace g by g^(-1). Symmetry and positivity also follow from the commuting positive operator construction in (6.1).

The raw operator M K_theta M has a simple strictly positive Perron vector. It commutes with G, so uniqueness puts that vector in H_phys. Consequently its Perron root equals the true physical root lambda_beta=lambda0(A_theta). This graph has no nontrivial electric winding sector. It is a separate filled cell complex, not a claim that faces may be removed from the target torus without cost.

For the actual cut in incoming ETD37, the left block contains the first length-3 path together with C, and the right block is the second length-3 path. At each of the two mixed vertices the transmitted highest weight is m, the representation on the right path. Hence the full partial-charge cutoff at both vertices is exactly

    P_J=I_U ⊗ P_(m≤J)^(V) on H_phys.                        (6.3)

It retains every U representation and every allowed fusion multiplicity; it is not a full finite-rank truncation. It commutes with K_theta and G, but generally not with the second magnetic plaquette.

## 2. A weighted projection bound for the actual retained transfer

Let d_J=Σ_(n=0)^J(n+1)^2=(J+1)(J+2)(2J+3)/6. Peter–Weyl orthogonality gives an orthonormal basis sqrt(n+1) D^n_ab(g) of the cutoff space. Its exact diagonal addition formula is

    Σ_(n≤J,a,b) (n+1)|D^n_ab(g)|²=d_J,

because D^n(g) is unitary. Therefore

    ||P_(m≤J) m_beta||_HS²
      =tr[P_(m≤J) m_beta² P_(m≤J)]
      =d_J ∫m_beta(g)² dg=d_J z_beta.                       (6.4)

This is the compact-group weighted concentration/projection identity retrieved from Alagic–Russell, specialized and proved explicitly here. It does not claim that a multiplication operator alone is Hilbert–Schmidt.

Define the positive retained transfer

    A_(theta,J)=M G K_theta P_J M.

The commutation and 0≤K_theta≤I imply

    0≤A_(theta,J)≤A_theta,
    ||A_(theta,J)||
      =||K_theta^(1/2) P_J M|_(H_phys)||²
      ≤||P_J M||²
      ≤||P_(m≤J) m_beta||²
      ≤d_J z_beta.                                         (6.5)

The penultimate step uses the exact tensor form M=m_beta⊗m_beta and ||m_beta||_infinity=1 on the raw space; restricting the domain to H_phys can only decrease the norm. Every original magnetic factor remains in A_(theta,J). Equation (6.5) is an all-source operator inequality, not a test on finitely many selected characters.

## 3. An explicit beta-uniform lower bound for the true Perron root

A normalization lower bound is needed before (6.5) says anything about the physical operator. The following cap trial supplies one directly, without importing the limit in Section 5.

Set a=1/2, r=a/sqrt(beta), and let C_r be the conjugation-invariant geodesic ball theta(g)≤r. For beta≥1,

    mu(C_r)≥c_H r³,              c_H=8/(3 pi³),
    z_beta≤C_z beta^(-3/2),      C_z=pi^(5/2)/2^(5/2).       (6.6)

For the first estimate use probability Haar density (2/pi)sin²(theta) and sin(theta)≥2theta/pi on [0,pi/2]. For the second use 1−cos(theta)≥2theta²/pi², sin(theta)≤theta, and extend the resulting Gaussian integral to infinity. Also, for theta(g)≤t/sqrt(beta),

    p_beta(g)≥C_z^(-1) beta^(3/2) exp(−t²/2),              (6.7)

by 1−cos(theta)≤theta²/2.

If theta(h)≤3r, write the three-fold convolution and restrict its first two integration variables to C_r. The remaining increment has angle at most 5r by the bi-invariant triangle inequality. Using (6.6)–(6.7) gives

    p_beta^(*3)(h)≥c_3 beta^(3/2),
    c_3=c_H² a^6 C_z^(-3) exp(−27a²/2).                    (6.8)

For U,V,U',V',g∈C_r, the two arguments in (6.2) have angle at most 3r. Restricting that integral to C_r gives

    k_theta((U,V),(U',V'))
      ≥c_H a³ C_z^(-1) exp(−a²/2) c_3² beta³.             (6.9)

At either endpoint, M(U,V)≥exp(−a²/2). Test the full physical operator against the normalized invariant indicator

    f=1_(C_r × C_r)/mu(C_r).

Its L2 norm is one. The product-cap measure in the resulting Rayleigh quotient cancels the beta³ in (6.9), yielding

    lambda_beta≥c_*:=c_H^7 a^21 C_z^(-7) exp(−57a²/2)>0,
                       beta≥1.                            (6.10)

The numerical constant is deliberately crude. Its purpose is to pay the true Perron denominator uniformly, not to certify a useful finite-beta gap. All restrictions above are inside a positive integral and hence are legitimate lower bounds; no favorable exterior is substituted for the actual operator.

## 4. Sub-sqrt(beta) charge deletion removes asymptotically all Perron weight

The exact Haar normalization has the asymptotic

    z_beta~sqrt(2/pi) beta^(-3/2),                           (6.11)

proved in SC5 from its continuous integral. Combining (6.5) and (6.10), for any integer J=J(beta)≥0 with J=o(sqrt(beta)),

    ||A_(theta,J)||/lambda_beta
      ≤d_J z_beta/c_* →0.                                  (6.12)

Let Omega_beta be the actual normalized physical Perron vector and let

    w_beta=K_theta^(1/2) M Omega_beta /sqrt(lambda_beta).

Then ||w_beta||=1, and (6.12) implies the stronger directly interpretable statement

    ||P_J w_beta||²
      =<Omega_beta,A_(theta,J)Omega_beta>/lambda_beta →0.     (6.13)

Thus the actual kinetic-image representation law of the Perron mode escapes every sub-sqrt(beta) cutoff. Positivity also gives

    1−||A_(theta,J)||/lambda_beta
      ≤||A_theta−A_(theta,J)||/lambda_beta≤1,

so the omitted positive tail tends to its maximal relative norm one. This is not merely a failure of a sufficient upper bound. It is an actual interacting obstruction at the crossed interface specified in (6.3).

## 5. Nevertheless the complete low-energy spectrum has a finite limit

To distinguish this obstruction from a physical slow-mode claim, we now control every mode of A_theta in the large-beta (weak bare coupling) limit at this fixed graph.

Use the exact two-coordinate exponential chart and zero-extension isometry of SC5:

    U=exp(x_1/sqrt(beta)), V=exp(x_2/sqrt(beta)),
    J_beta(x_1,x_2)=j_beta(x_1) j_beta(x_2).

The independent increments a,b,g in (6.2) have rescaled local limits N(0,3I_3), N(0,3I_3), N(0,I_3). The derivative of the exact transition map is addition. Consequently the limiting joint increment has covariance

    Sigma=[[4,1],[1,4]] ⊗ I_3.                             (6.14)

This covariance alone is not a norm theorem. To obtain a density limit, express (6.2) as an expectation over g. The rescaled p_beta law converges in total variation and is tight; beta^(-3/2)p_beta^(*3) is uniformly bounded and converges uniformly on compact charts, by SC5's final-convolution argument. On each fixed compact set, the group product Taylor expansion is uniform. On its complement the common bounded density controls the expectation by its small probability. It follows, uniformly for x,y in compact sets, that

    beta^(-3) k_theta(exp(x/sqrt(beta)),exp(y/sqrt(beta)))
       →(2pi²)² phi_Sigma(y−x).                            (6.15)

Here exp is applied to the two coordinates, and phi_Sigma is the normalized six-dimensional Gaussian density. The normalization in (6.15) is fixed by the Haar Jacobian, not by fitting low eigenvalues.

Globally, probability convolution and (6.2) give

    ||k_theta||_infinity≤||p_beta^(*3)||_infinity²≤C beta³.

Meanwhile sqrt(J_beta(x)J_beta(y))≤(2pi²)^(-2)beta^(-3), and the four magnetic half factors obey the same Gaussian majorant as in SC5. Thus the full chart kernel is bounded everywhere by

    C exp[−(|x|²+|y|²)/pi²],                              (6.16)

also on the remote chart and after zero extension. This bound is square integrable on R12. The transformed full raw operator therefore converges in Hilbert–Schmidt norm to

    A_(infinity,theta)(x,y)
       =phi_Sigma(y−x) exp[−(|x|²+|y|²)/4].                 (6.17)

The chart intertwines simultaneous conjugation with simultaneous SO(3) rotations exactly. Projecting by this fixed norm-one action preserves operator convergence. Equations (6.15)–(6.17) consequently control the entire physical operator, including arbitrary beta-dependent normalized sources and rare high modes.

The orthogonal change x_−=(x_1−x_2)/sqrt(2), x_+=(x_1+x_2)/sqrt(2) diagonalizes Sigma into variances 3 and 5, without changing the magnetic quadratic form or simultaneous rotation action. Therefore (6.17) is C_(infinity,3)⊗C_(infinity,5). Define

    rho_L=(L+2−sqrt(L²+4L))/2.

SC5's complete Hermite calculation gives the unnormalized physical singlet spectrum

    (rho_3 rho_5)^(3/2)
          rho_3^(2k_3+ell) rho_5^(2k_5+ell),
          k_3,k_5,ell=0,1,2,... .                          (6.18)

Each pair of angular momenta must agree and has a unique singlet. Since rho_3>rho_5, norm convergence and the exact Perron invariance imply

    lambda_beta→(rho_3 rho_5)^(3/2)>0,
    lambda1(A_theta)/lambda_beta→rho_3²
            =[(5−sqrt(21))/2]²=0.0435607626... .            (6.19)

At every fixed normalized spectral threshold different from rho_3^(2k_3+ell) rho_5^(2k_5+ell), the number of actual physical eigenvalues above that threshold is eventually a fixed finite number. These are (6.18) divided by its Perron factor (rho_3 rho_5)^(3/2). For a physical energy window [0,E] and a fixed time step a_time, use threshold exp(−a_time E); no varying-time conclusion is supplied here. The distinction in this graph is exact: **a finite low-energy dimension can coexist with loss of the Perron mode under every J=o(sqrt(beta)) raw partial-charge cutoff.** Low-energy basis vectors may spread over increasingly many raw representation labels.

The angular ell in (6.18) describes rotations of the two coupled normal coordinates. It is not the incoming spatial cut's raw path label m in (6.3). Replacing one with the other would erase the obstruction.

## 6. Controls and remaining dynamical task

For U(1), the same exact graph has p_beta(theta)=exp[beta(cos(theta)−1)]/z_beta, z_beta~(2pi beta)^(-1/2), and Fourier cutoff dimension 2J+1. Equations (6.4)–(6.13) give the analogous sub-sqrt(beta) obstruction. The coupled Gaussian normal variances are again 3 and 5, but conjugation is trivial, so the normalized spectrum is rho_3^n rho_5^m and its first ratio is rho_3. The obstruction is thus not a specifically non-Abelian confinement signal.

Without magnetic factors, the actual physical theta kinetic operator has a nonconstant character mode with eigenvalue c_1^4→1; the no-go above is not inferred from that free slow mode. The positive magnetic concentration, weighted Fourier projection, and true Perron normalization are all required for the retained-transfer statement. The global Hilbert–Schmidt majorant rules out hidden high-mode exceptions on this finite graph.

This filled two-square graph has no torus winding sectors. Adding a free noncontractible spectator immediately restores slow electric or neutral modes, depending on the source. Neither (6.19) nor the finite low-energy count is uniform under growing graph size, shrinking time step, spatial gluing, or source renormalization. The target remains to control full interacting residuals and all physical sectors at the target physical scale. SC6 rules out using fixed raw interface charges as a universal substitute for that task.

## 7. Primary proof read and exact novelty boundary

G. Alagic and A. Russell, *Uncertainty Principles for Compact Groups*, arXiv:math/0608702v2, primary PDF https://arxiv.org/pdf/math/0608702 . Actually read Proposition 2.2.1 and its Schur/Peter–Weyl proof (PDF p.3), then the complete Theorem 3.1.1 proof and operator-norm corollary (PDF pp.4–5; extracted lines 194–480). Its proof averages the multiplication operator over translations inside the Hilbert–Schmidt trace. Our finite spectral projection permits the shorter explicit constant-diagonal proof (6.4). SciSpace discovery located this paper; the abstract alone was not accepted as proof.

The inherited theta reduction, original graph, cut-charge identification, fusion rules and polynomial charge halo count zero. The new event is the actual all-source cutoff bound with true Perron payment and the resulting escape of Perron kinetic-image mass. The coupled Hilbert–Schmidt limit is included to resolve the closely linked low-energy-versus-charge distinction; it is not counted as an extra event. SC5's Haar/local-limit and Mehler proofs are reused explicitly.
