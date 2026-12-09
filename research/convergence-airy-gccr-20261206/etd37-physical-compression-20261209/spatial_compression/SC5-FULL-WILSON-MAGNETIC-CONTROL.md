# SC5 — magnetic compression of a complete continuous two-square transfer

**PROVED-DRAFT; fixed-graph continuous Wilson control; novelty narrowed after concurrent intake.** Incoming ETD37-BOUNDARY-CHARGE-SPECTRAL-GLUING R6 at `20f6f7c` already proves the exact figure-eight reduction, angular-singlet fusion, and several finite-beta certificates. Those facts and Section 1 below count zero. The new return retained here is the full Hilbert–Schmidt beta→infinity limit including all rare/high modes, its complete limiting singlet spectrum, and the beta-independent transmitted angular-charge tail in Sections 2–4. This is not an estimate for the refining cubic target lattice. It retains the exact magnetic exponentials, continuous Haar integration, complete Gauss space and true Perron. No finite-spin spectrum or free approximation is substituted for the operator.

## 1. Exact graph and transfer reduction

Take two filled square loops sharing exactly one vertex and no edge; there are eight spatial links, seven vertices and two spatial plaquettes. This is a separate finite cell complex. It is not obtained by deleting plaquettes from the target torus and asserting an equality. More generally each loop may have a fixed length L≥3; below both lengths are equal and the actual square case is L=4. All temporal Wilson couplings and both magnetic plaquette couplings equal beta>0.

Normalize each one-link temporal convolution to the probability density

    p_beta(U)=exp[beta(Re U−1)]/z_beta,
    z_beta=exp(−beta) F0(beta),  F0(beta)=2 I1(beta)/beta.

Let K_beta be this convolution and let p_beta^(*L) denote its L-fold group convolution. Average every bivalent gauge vertex exactly. A path-holonomy matrix coefficient of highest weight n has the same label n on each of its L edges, and K therefore acts by c_n(beta)^L. This proves that the remaining kinetic operator on each loop holonomy is K_beta^L, with no effective-coupling approximation. Haar invariance proves the path-holonomy identification is an isometry. The only remaining gauge action is simultaneous conjugation of the two loop holonomies U,V.

After the harmless common magnetic scalar shift, set

    m_beta(U)=exp[−beta(1−Re U)/2],
    C_(beta,L)=m_beta K_beta^L m_beta.

The exact physical transfer is

    A_beta=G_diag (C_(beta,L)⊗C_(beta,L)) G_diag
             on L2(SU2²)^diag-conj.                    (5.1)

Both original magnetic factors are present. Each C has a strictly positive continuous kernel, hence a simple positive Perron vector; conjugation invariance makes that vector radial. The tensor product Perron vector is already in the physical space, so the physical Perron root is exactly λ0(C)^2. There is no division by a selected class mass. The filled two-disk complex has no nontrivial electric center sectors; this control does not cover the electric sectors of a torus.

## 2. A full Hilbert–Schmidt limit, including rare modes

Identify U with a unit quaternion and write U=exp(x/sqrt(beta)), |x|<pi sqrt(beta), where exp(x)=cos|x|+x sin|x|/|x|. Probability Haar has the exact Jacobian

    j_beta(x)=(2 pi²)^(-1) beta^(-3/2)
                 [sin(|x|/sqrt(beta))/(|x|/sqrt(beta))]^2.  (5.2)

The map f↦sqrt(j_beta) f(exp(x/sqrt(beta))), extended by zero outside the ball, is an isometry into L2(R3). Let C_hat denote the resulting operator, zero on the orthogonal complement of its image.

First,

    z_beta ~ sqrt(2/pi) beta^(-3/2),
    j_beta(x) p_beta(exp(x/sqrt(beta)))
           → (2pi)^(-3/2) exp(−|x|²/2).                (5.3)

Here and below the beta limit is beta→infinity at fixed L. These claims follow directly from the Haar integral. The inequality 1−cos t≥2t²/pi² on [0,pi], sin t≤t and a lower normalization bound from 0≤t≤beta^(-1/2) give a common integrable upper density C exp(−2|x|²/pi²). Taylor expansion on each fixed ball and dominated convergence prove both normalization and total-variation convergence of the rescaled one-increment density.

For completeness the fixed-L convolution density, not just its law, has the local limit

    beta^(-3/2) p_beta^(*L)(exp(z/sqrt(beta)))
      → 2pi² (2pi L)^(-3/2) exp(−|z|²/(2L)),          (5.4)

uniformly on each compact z-set. To prove it, take L−1 independent p_beta increments. Their rescaled exponential coordinates converge jointly to independent standard Gaussian vectors by (5.3), and the product coordinate converges to their sum because the smooth group product has derivative x+y at the identity. Tightness permits restriction to a fixed compact coordinate set; the probability of the complement tends uniformly to zero as that set grows. Write the final convolution as the expectation of p_beta(W^(-1)exp(z/sqrt(beta))) over that product W. The function beta^(-3/2)p_beta is uniformly bounded, converges locally uniformly to 2pi² times the standard Gaussian, and the local product expansion is uniform on compact sets. This proves (5.4), including along arbitrary convergent sequences z_beta. This is a fixed-number-of-increments argument, not a continuum central-limit assertion with growing L.

Probability convolution gives the global bound

    ||p_beta^(*L)||_infinity≤||p_beta||_infinity≤C beta^(3/2). (5.5)

Combining (5.2), (5.5) and the exact magnetic factors gives

    |C_hat_(beta,L)(x,y)|
       ≤C exp[−(|x|²+|y|²)/pi²].                    (5.6)

The bound holds on the entire growing chart, including its remote antipodal part; the zero extension also obeys it. Locally, (5.4) and m_beta(exp(x/sqrt(beta)))→exp(−|x|²/4) yield the limiting kernel

    C_(infinity,L)(x,y)=(2pi L)^(-3/2)
       exp[−|x−y|²/(2L)−(|x|²+|y|²)/4].             (5.7)

The square of (5.6) is integrable on R6. Dominated convergence therefore proves

    ||C_hat_(beta,L)−C_(infinity,L)||_HS→0.            (5.8)

Thus the convergence controls the full operator norm and every omitted mode, including a hypothetical beta-dependent rare angular source. Ordinary weak convergence would not suffice. The squared-kernel domination is the essential extra step.

Conjugation in the exponential chart is exactly the ordinary SO(3) action x↦R x, and the chart ball and Jacobian are rotation invariant. The embeddings therefore intertwine G_diag exactly. Tensor products and projection by this fixed norm-one projector preserve norm convergence, so the **entire physical transfer (5.1)** converges in norm to the simultaneous-rotation-singlet part of C_infinity,L⊗C_infinity,L. This conclusion is not restricted to any preselected source family.

## 3. Complete limiting spectrum and the true Perron

Define

    rho_L=[L+2−sqrt(L²+4L)]/2∈(0,1).                 (5.9)

The one-dimensional factor of (5.7) has eigenvalues rho_L^(n+1/2), n≥0. A direct proof avoids guessing a few low modes. Write its kernel as (2pi L)^(-1/2)exp[−a(x²+y²)+bxy], with a=(L+2)/(4L), b=1/L, gamma=sqrt(4a²−b²), d=a+gamma/2. Gaussian integration of

    f_t(y)=exp[−gamma y²/2+2t sqrt(gamma)y−t²]

gives exactly C f_t=sqrt(rho_L) f_(rho_L t). Comparing its entire power series in t proves the eigenvalue formula on all Hermite functions; their completeness gives the full spectrum. The identities used are b/(2d)=rho_L and (2Ld)^(-1/2)=sqrt(rho_L).

In three dimensions, angular momentum ell and radial index k≥0 give the eigenvalue

    rho_L^(3/2+2k+ell),   ell=0,1,2,... .             (5.10)

Indeed the degree-N oscillator eigenspace decomposes into harmonic homogeneous polynomials of degrees N,N−2,..., since every homogeneous polynomial is a sum of r^(2k) times a harmonic one. Each SO(3) irrep ell occurs once for N=2k+ell. In the two-loop physical singlet space, two such irreps couple to zero exactly when their ell values agree, with one singlet per pair. Therefore the normalized complete physical limiting spectrum is

    rho_L^[2(k1+k2+ell)],   k1,k2,ell≥0,             (5.11)

and the unnormalized physical Perron root is rho_L^3. In particular

    λ1(A_beta)/λ0(A_beta)→rho_L²,
    λ0(A_beta)→rho_L³.                               (5.12)

For the square L=4, rho_4=3−2sqrt(2), and the centered full physical norm tends to

    (3−2sqrt(2))² = 0.0294372515... .                 (5.13)

The three states at the first excited level are one radial excitation on either loop and the paired ell=1 singlet. The entire level n=k1+k2+ell has multiplicity (n+1)(n+2)/2. Thus at any fixed normalized spectral threshold theta∈(0,1) different from a value rho_L^(2n), the number of actual physical eigenvalues above theta λ0 is eventually constant and finite; its limit is the count of triples satisfying rho_L^[2(k1+k2+ell)]>theta. This is a true low-energy dimension result for this fixed graph, with the original Perron and all high modes accounted for.

## 4. Interface charges no longer pay sqrt(beta)

Separate the two loop link sets at their shared vertex. Their partial Gauss actions are conjugations of U and V. Highest weight q=2ell is transmitted across the interface; odd q do not occur. Magnetic multiplication by Re U and Re V is invariant under these partial actions, so this charge is conserved by (5.1), and the exact magnetic off-block residual for the charge cutoff is zero.

Let Π_J keep every radial mode and ell≤J, so it is an infinite-rank physical projection. Because the rescaling intertwines rotations, Π_J is the same angular projector at every beta. Applying norm convergence to its complement gives

    ||A_beta(1−Π_J)||/λ0(A_beta)
       →rho_L^[2(J+1)].                              (5.14)

This is a bound on **all** channels ell>J at once. For any fixed desired δ>0, choose J with rho_L^[2(J+1)]<δ. Then some finite beta_0(J,δ) makes the actual charge-tail norm at most δ for all beta≥beta_0. The charge cutoff is independent of beta at that fixed tolerance, unlike the sufficient generic kinetic cutoff. No quantitative beta_0, uniform estimate for a shrinking tolerance over N propagation steps, or uniform growing-graph estimate is supplied.

The raw edge-spin content can still grow with beta. Equation (5.14) compresses the transmitted conjugation charge and (5.11) compresses actual low-energy modes; it does not claim that all individual Peter–Weyl labels are bounded.

## 5. Necessary controls and boundary of the result

**Free control.** Remove the magnetic factors on this graph. A single-loop character has kinetic eigenvalue c_1(beta)^L→1, so the physical centered norm tends to one. In a channel ell≥J+1 the smallest allowed raw representation is n=ell on each loop, and the high-charge physical norm is c_(J+1)(beta)^(2L)→1. Thus the beta-independent contraction in (5.14) uses the actual magnetic action; it is not latent in the kinetic estimate alone.

**U(1) control.** On the same two-loop cell complex, conjugation is trivial. The one-dimensional chart proof gives the same one-dimensional Mehler factor, and the normalized full physical spectrum is rho_L^(n1+n2). Its first nontrivial ratio tends to rho_L, also strictly below one. The partial conjugation interface carries only charge zero. This finite-graph contraction is therefore not a non-Abelian confinement criterion. SU(2)'s squared ratio comes from its exact Gauss-singlet selection rule.

**Rare and electric sectors.** The global majorant (5.6) prevents missing a rare high-mode norm on this graph. It does not remove global toron or winding sectors on a torus: the graph has none. Adding a free noncontractible spectator loop restores modes whose ratio tends to one, despite leaving the local two-square result intact. This explains why local magnetic compression alone cannot establish the target's source-complete physical mass gap.

**Refinement.** L, the number of faces and the spatial graph are fixed throughout. The proof gives no control uniform in L≈a^(-1), in spatial volume, or after gluing many such cells. Those are precisely the dynamical prices still needed by SC4 on the target lattice.

## 6. Primary proof retrieval and inherited mechanisms

F. Tronarp and T. Karvonen, *Orthonormal Expansions for Translation-Invariant Kernels*, arXiv:2206.08648v4, §5, PDF pp.17–19: the Gaussian–Hermite convolution calculation, its completed square and the resulting full basis expansion were actually read (extracted lines 1789–1919; Mercer comparison 2103–2188). Primary PDF: https://arxiv.org/pdf/2206.08648 . The specific transfer normalization and eigenvalue parameter (5.9) are derived here by the generating-function integral.

J. Teuwen, *On the integral kernels of derivatives of the Ornstein–Uhlenbeck semigroup*, arXiv:1509.05702v2, §2, PDF pp.2–3, equations (5)–(12), was read for the complete Hermite basis and tensor product eigenvalue structure: https://arxiv.org/pdf/1509.05702 . No derivative-kernel theorem is used.

The original Haar Jacobian, local Wilson normalization and compact-group convolution limit are proved directly in §2. The existing JR1 conditional-domino work already supplies the general warning about rare normalized sources and the Hilbert–Schmidt proof pattern; that warning and pattern count zero. Incoming ETD37 R6's exact graph reduction, angular fusion and finite certificates also count zero. The retained new return is the full interacting Wilson operator limit, complete limiting singlet spectrum and actual beta-independent interface-charge conclusion. SC6 separately shows why this angular-charge conclusion cannot be exported to the original crossed theta interface. SciSpace discovery also returned unrelated unvetted mass-gap claims; none is used as evidence.
