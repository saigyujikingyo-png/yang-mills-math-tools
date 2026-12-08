# PT6 — pay null-set pin evaluation with fractional kinetic smoothing

**PROVED-DRAFT.** Trigger recorded at 2026-12-08 23:24:45 UTC, before retrieval. This responds to the newly received pinned-transfer report at `5f0f9b7c`, after PT2 was found fully inherited and removed from the event count. The raw restricted trace tail in that report's R6 is inherited here. The new return transports PT3's Gauss-admissible operator tail through actual pin evaluation with an explicit cost depending on the number of pinned links, and identifies a precise failure of unpinned finite-band closure.

## 1. Freeze the original object and normalization

Use probability Haar on the original finite cubic spatial SU2 graph. Remove the common scalar F0(beta)^E from the kinetic transfer, so its one-edge Peter–Weyl multipliers are c_n=I_(n+1)(beta)/I_1(beta), c_0=1. Let G be the exact Gauss projection, P_J the full all-edge highest-weight cutoff, and Q_J=1-P_J. The original transfer is

    A=S G K S,  S=sqrt(B),

with the actual spatial Wilson weight B, fixed static magnetic twist and all center sectors. Let W be the legal pinned link set, m=|W|, and i:X_pin->X set precisely those links to the group identity. Pinning must preserve the relevant center actions; the cut-skeleton contract of concurrent R6 supplies this. Write B_pin=B composed with i and B_max,pin=sup B_pin.

The actual pinned kernel is A_pin(z,z')=A(i(z),i(z')). Its finite feature approximation A_pin,J restricts S G K P_J S in the same way. Both are continuous positive definite kernels. All normalizations are the same as in A. The Perron denominator in the conclusion is the actual pinned Perron root, not an independently rescaled background.

For each fixed theta in (0,1], set

    H_theta = sum_(n>=0) (n+1)^2 c_n^theta.

The sum is finite. It is the one-link diagonal of the fractional kinetic kernel, not a conditional probability normalization. No pointwise positivity of K^theta for nonintegral theta is assumed or needed.

## 2. A bounded restriction map after smoothing

Bare evaluation R_W on W=I is not a bounded map from original Haar L2. Instead define first on finite Peter–Weyl sums

    S_theta = R_W K^(theta/2).

For one pinned edge, evaluation after K^(theta/2) has squared norm

    sum_(n,a,b) c_n^theta |sqrt(n+1) D_ab^n(I)|^2
      =sum_n (n+1)^2 c_n^theta=H_theta.

For an unpinned edge, K^(theta/2) has norm one. Tensorization therefore extends S_theta to a bounded map from original Haar L2 to pinned Haar L2 and gives the exact unprojected norm

    ||S_theta||^2=H_theta^m.                             (6.1)

Equivalently, S_theta S_theta* is the kernel obtained by restricting K^theta to the pins. It equals H_theta^m times the tensor convolution K^theta on the unpinned links. Its norm is H_theta^m because all Fourier multipliers lie in [0,1] and the constant vector attains one on the remaining edges. This is an operator calculation, not a pointwise kernel positivity inference.

The power series converges uniformly: |chi_n(g)|<=n+1 and H_theta<infinity. Hence all kernels and their pinned restrictions are genuine continuous kernels. The source theorem's RKHS restriction argument gives the legitimate functional framework; the exact norm and factorization here are calculated directly.

## 3. Actual Gauss tail survives at a paid price

On the original full Haar space, PT3 gives ||G Q_J K||<=t_J. Since G,Q_J,K commute,

    0<=G Q_J K^(1-theta)<=t_J^(1-theta) I.

Define the positive bounded operator D_theta=G Q_J K^(1-theta). The exact actual pinned remainder factors as

    A_pin-A_pin,J
      =S_pin S_theta D_theta S_theta* S_pin,
      S_pin=M_sqrt(B_pin).                            (6.2)

This follows from the finite Fourier sums and their uniform kernel limits, or from the corresponding feature sum. In particular no application of bare evaluation to an arbitrary L2 representative occurs. From (6.1)–(6.2),

    0<=A_pin-A_pin,J,
    ||A_pin-A_pin,J||
       <=delta_pin,J(theta)
       :=B_max,pin t_J^(1-theta) H_theta^m.            (6.3)

One may optimize over theta in (0,1]. Restricting the intermediate positive kernel inequality

    G Q_J K <= t_J^(1-theta) G K^theta

can give a smaller geometry-specific budget than (6.3); (6.3) deliberately bounds G K^theta by the unprojected fractional kinetic kernel. Gauge invariance can therefore improve this price. In particular pinning a forest can be a harmless gauge fixing; no assertion of sharpness on the physical space is made.

All factors commute with the legal center actions before or after restriction. The finite pinned feature Gram and every charged block are therefore retained. If its neutral Ritz lower bound is ell_0>0, and U is an upper bound on the maximum of the finite neutral second eigenvalue and every finite charged top eigenvalue, min–max gives the actual pinned all-physical ratio

    q_pin <=min(1,(U+delta_pin,J(theta))/ell_0).         (6.4)

The same statement using the global finite second eigenvalue is valid without labeling its finite top vector as a positive Perron state. The untruncated pinned kernel has the true positive neutral Perron state. Equation (6.4) is the inherited eigenvalue adapter with the new paid tail (6.3); min–max itself receives no novelty credit. Concurrent R2/R3 supply any separately proved original-versus-pinned physical-time matching error.

## 4. Computable constants and the actual refinement price

The positive Bessel series gives

    c_(n+1)/c_n <=beta/[2(n+2)].

For a_n=(n+1)^2 c_n^theta,

    a_(n+1)/a_n
      <=[(n+2)/(n+1)]^2 [beta/(2(n+2))]^theta.          (6.5)

The right side decreases to zero, so a finite sum plus a geometric upper tail evaluates H_theta with rigorous enclosures for computable beta and rational theta. This also proves the uniform convergence needed above. Positive rational root enclosures handle c_n^theta. As theta decreases to zero, H_theta diverges by monotone convergence. Thus theta=0 is forbidden when a link is actually evaluated; replacing H_theta by one would erase precisely the missing cost.

For a desired relative operator error epsilon with pinned Perron lower bound ell_0, (6.3) requires

    (1-theta)|log t_J|
      >=log(B_max,pin/ell_0)+m log H_theta+log(1/epsilon). (6.6)

This records both magnetic normalization and null-set evaluation prices. It makes no assertion that m, beta, ell_0, theta or J can be held fixed under refinement. Relative high-spin error sufficient for fixed physical time must also pay the time-step amplification in the chosen spectral adapter.

There is an explicit optimized version which loses only a polynomial in the logarithm of the physical tail at fixed pin geometry. The inherited Bessel Turan inequality gives c_(n+1)/c_n<=c_1, hence c_n<=q^n with q=c_1<1. Therefore

    H_theta <=(1+q^theta)/(1-q^theta)^3
            <=2/[theta^3(1-q)^3].                    (6.8)

For the last inequality, concavity places x^theta below its tangent at x=1, so 1-q^theta>=theta(1-q). Put T=-log t_J. If m>0 and T>3m, choose theta=3m/T in (6.3), obtaining

    delta_pin,J
      <=B_max,pin t_J [2/(1-q)^3]^m
                          [e T/(3m)]^(3m).           (6.9)

Thus the actual Gauss tail is retained with a completely explicit null-set price. This bound does not replace t_J by its fractional power at a fixed theta; theta is chosen after the known finite J,m,beta. If T<=3m use (6.3) at any admissible theta, including theta=1. When m=0 no pin evaluation occurs and the original B_max t_J bound applies directly. Root identified the useful optimization in (6.9), which is jointly credited and adds no extra event.

For fixed beta and graph, log c_n=-n log n+O_beta(n). PT3's two-endpoint expression consequently has

    log t_J=-3(J+1)log(J+1)+O_beta(J+1).

For any fixed theta<2/3, (6.3) decays faster in large J than the inherited raw unprojected omitted trace, whose leading logarithm is -(J+1)log(J+1)+O_beta(J+1). The optimized (6.9) preserves the leading -3(J+1)log(J+1) exponent at fixed m, since its added logarithmic price is only O_m(log T). In addition (6.3) pays H_theta only on m pinned edges, rather than the full kinetic trace on all E links. These are fixed-geometry comparisons of sufficient bounds; neither is a uniform weak-coupling spectral gap.

## 5. Why PT5's finite-band property cannot be copied to the pinned Gram

Suppose the pinned set W contains a simple contractible cycle C of length ell, avoiding center-wrap links. For every highest weight n, the normalized physical spin network

    phi_n(U)=chi_n(U_C)

has Haar L2 norm one, is neutral, and is a K eigenvector with eigenvalue c_n^ell. After all edges of C are pinned,

    phi_n(i(z))=n+1.

The pinned feature Gram therefore has the exact matrix entry between the constant and this arbitrarily high representation

    <feature_0,feature_n>_pin
      =(n+1)c_n^(ell/2) integral B_pin(z) dz >0.        (6.7)

The same conclusion holds with any strictly positive magnetic polynomial B_R in place of B. Thus pin evaluation itself couples the low constant feature to every spin. No finite J+4R band for this pinned feature Gram follows from the unpinned multiplication-degree lemma. This is an actual continuous, gauge-invariant, center-neutral obstruction when the stated pin cycle exists. If a given legal skeleton has no such cycle, (6.7) is not asserted for that skeleton; the paid restriction estimate (6.3) still applies.

On a single four-edge plaquette control with all four edges pinned, the free physical kinetic tail becomes the scalar sum_(n>J)(n+1)^2 c_n^4, whereas its unpinned operator norm is c_(J+1)^4. Their ratio is at least (J+2)^2 and is unbounded with J. Multiplication by the actual pinned one-plaquette Wilson weight e^beta multiplies both costs by the same scalar. This gives a concrete continuous control of the amplification, not a full target-lattice spectrum calculation.

## Source and provenance

N. Aronszajn, *Theory of Reproducing Kernels*, Transactions of the AMS68(1950)337–404, DOI10.1090/S0002-9947-1950-0051437-7, §5 restriction theorem and its complete orthogonal-complement/minimum-norm proof on printed pp.351–352. The publisher PDF open failed. The complete primary-article facsimile at https://pages.stat.wisc.edu/~wahba/stat860public/pdf2/aronszajn.pdf was downloaded, and those two pages were rendered and visually read. Indexed proof text was also read. No theorem from an abstract was treated as a proof.

The sharper m=|W| rather than E price was independently identified by root during this chain and is jointly credited. PT3 supplies the physical kinetic tail; concurrent R6 supplies the exact legal pinned feature contract; the earlier positive sandwich/finite magnetic Gram is inherited. This is one new null-set-restriction event, not separate events for the operator factorization, implementation, asymptotics or obstruction.

