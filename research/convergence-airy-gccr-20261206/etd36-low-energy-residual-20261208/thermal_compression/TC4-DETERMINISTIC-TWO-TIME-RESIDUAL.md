# TC4 — Two actual physical circumferences certify the complete residual

Status: PROVED-DRAFT. Deterministic theorem on the original untwisted finite-volume SU(2) Wilson transfer. It removes the sampling-law premise from acceptance, while retaining difficult actual kernel and trace integrals as explicit inputs. No growing four-dimensional lattice certificate has been evaluated.

## 1. Arbitrary nodes, actual integrated features

Use TC3's N=2m, midpoint features phi_x, and center-averaged rank-one operators X_x. Choose ANY finite configurations x_i and nonnegative weights w_i with sum_i w_i=1. They may be selected adaptively, be correlated, come from a biased chain, or be deterministic. Define

    C_w = sum_i w_i X_xi,
    C = A^N / Z,       Z=Tr A^N,
    Z2=Tr A^(2N),
    h_i=A^N(x_i,x_i)>0,       j_i=A^(2N)(x_i,x_i)>0,
    G_chi,ij = sqrt(w_i w_j) <phi_xi,Q_chi phi_xj>.

All eight center blocks are retained, including neutral excitations. As in TC3, the nonzero spectrum of C_w is the union of the finite positive Gram spectra. This uses the true integrated A, not a conditional local kernel.

## 2. Exact discrepancy identity

The complete infinite-dimensional residual has the scalar formula

    R := ||C_w−C||_HS²
       = sum_chi Tr(G_chi²)
          − 2 sum_i w_i j_i/(Z h_i) + Z2/Z².             (TC4.1)

Every term is finite and uses only the physical circumferences N and 2N. The actual Perron root cancels. No tail dimension or omitted-sector constant is hidden.

Proof. Expand the squared Hilbert–Schmidt norm:

    Tr C_w² − 2 Tr(C_w C) + Tr C².

The first term is the sum of the squared finite block spectra. For the cross term, C commutes with every center transformation, so

    Tr(X_x C)=<phi_x,C phi_x>
       = A^(2N)(x,x)/(Z A^N(x,x)),

by three-factor composition A^m A^N A^m=A^(2N). Finally Tr C²=Z2/Z². These are equalities under the same original Haar/Gauss law. Equivalently, (TC4.1) is a mean-embedding discrepancy in the Hilbert space of Hilbert–Schmidt operators, with kernel

    k_HS(x,y)=Tr(X_x X_y)
       =(1/8) sum_g |<phi_x,U_g phi_y>|².

Its positive definiteness follows from the feature map X_x. No characteristic-kernel hypothesis is needed: the quantity being certified is exactly the operator discrepancy we require. Unlike an unbiased statistical U-estimator, (TC4.1) includes the diagonal node terms and is nonnegative exactly.

## 3. Deterministic full physical gap acceptance

Suppose rigorous integration and finite matrix arithmetic prove R<=R_+, R_+>=0, and let epsilon=sqrt(R_+) with an outward-rounded upper enclosure. Let ell be a lower bound on the largest neutral eigenvalue of the TRUE finite G_0, and v an upper bound on the largest of its second eigenvalue and all nonneutral leading eigenvalues. Then

    q_phys(Na) <= min(1,(v+epsilon)/(ell−epsilon))          (TC4.2)

provided ell>epsilon. This is deterministic, since ||C_w−C||op<=sqrt R and min–max controls the entire original physical spectrum. A numerical negative upper bound on R is inconsistent with (TC4.1) and must be rejected; it cannot be silently clipped to zero.

The measured quantities in this gate are the two traces Z,Z2, the point diagonals h_i,j_i, and finite center-twisted endpoint kernel entries A^N(x_i,gx_j). Their common positive normalization must be retained. The thermal purity Z2/Z² enters as part of a residual, but is NOT required to be close to one. It may be far from one when several physical low modes are represented by C_w.

This improves the old full-trace certificate in a different direction: that certificate encloses traces and purity using a full representation core. Here the two trace inputs combine with actual physical midpoint sections to enclose an operator with potentially far smaller rank. Neither result supplies the difficult uniform physical separation by itself.

## 4. Paid kernel and arithmetic errors

For any fixed sector, suppose a Hermitian approximate Gram block differs entrywise from the true one by at most zeta sqrt(w_i w_j). Then its operator error is at most zeta, because for a vector a,

    |a* (Ghat−G) a| <= zeta (sum_i sqrt(w_i)|a_i|)²
                     <= zeta ||a||².

If ellhat and vhat are certified bounds for these approximate matrices, (TC4.2) holds with total epsilon=sqrt(R_+)+zeta. The R_+ computation must enclose the TRUE terms of (TC4.1), including any approximation error in the finite squared-trace term. The same data error must not be silently omitted there. Positivity of an approximate pointwise kernel is not asserted to imply positivity of its operator; Hermitian interval spectral bounds suffice.

A useful way to pay zeta is a proved pointwise relative kernel enclosure kappa A^N<=Ahat_N<=A^N, 0<kappa<=1, valid for all node pairs, their center images and diagonals. Before the center sum, the normalized positive overlaps then differ by at most kappa^(−1)−1, since the true normalized overlap is in[0,1]. Averaging eight signed terms gives the same absolute bound for each character block. This is an adapter to the inherited positive-polynomial Wilson kernel enclosures, not a new approximation theorem. All continuous group integration and truncation errors must be included in kappa.

Because acceptance is deterministic for every choice of nodes and weights, data-dependent stopping and point selection do not consume a probability budget. Using unvalidated Monte Carlo estimates for Z,Z2 or endpoint kernels would restore statistical uncertainty; it would no longer be this deterministic certificate.

## 5. Existence, limits, and the next physical input

TC3 proves that for every n there exists an equal-weight configuration list with R<=1/n (or arbitrarily close to that bound). This supplies an existence and discovery mechanism, with the actual law. TC4 supplies independent deterministic verification of a proposed list. It does not promise an efficient search or efficient exact integration. In particular, the number of sites inside each kernel integral still grows under refinement.

If a physical-volume heat budget and a real spectral margin were known, a finite node budget could suffice uniformly in lattice spacing. The spectral margin is precisely the dynamic input to be proved or certified. The next control checks that a finite heat budget alone is compatible with a massless infinite-volume theory, so it has not encoded that conclusion in advance.

## Primary proof read and trigger

Trigger recorded 2026-12-09 00:09:43 UTC before retrieval. Read Arthur Gretton et al., *A Kernel Two-Sample Test*, JMLR13,723–773(2012), section2.2: Lemmas3,4,6 and their complete proofs, printed pp.726–729, including the distinction between nonnegative mean discrepancy and an unbiased U-estimator. Original publisher PDF: https://www.jmlr.org/papers/volume13/gretton12a/gretton12a.pdf . The source's hypothesis tests and independent-sample asymptotics are not imported. The Wilson two-circumference identity, complete physical normalization, center blocks, arbitrary-node deterministic acceptance and certified-error contract are proved above.
