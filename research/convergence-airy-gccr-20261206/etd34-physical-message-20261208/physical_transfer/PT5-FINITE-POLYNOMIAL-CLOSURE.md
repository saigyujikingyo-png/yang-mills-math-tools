# PT5 — finite magnetic closure with a paid actual Schur residual

**PROVED-DRAFT; constructive fixed-geometry completeness for computable input, no practical-complexity claim.** The positive Wilson polynomial itself is inherited from ETD12/ETD33 at zero novelty credit. The earlier sector-weight THERMAL-TRACE-CERTIFICATE.md §6–7 and COLLAR-LEMMA.md also already supply finite magnetic core/halo computation and fixed-box completeness; these general mechanisms receive zero new credit. The distinct return here is the full off-block residual Gram C_R*C_R, its one-sided continuous-Wilson allowance, and its use in PT4's finite-inertia acceptance test. This unpinned degree closure is not asserted for a kernel-restricted pinned feature Gram; PT6 states the required new restriction price and a precise obstruction.

Let P_s be the spatial plaquette set. For the same static magnetic twist signs tau_p and original beta, define

    B_R(U)=product_{p in P_s} [e^(-beta) sum_{j=0}^R {beta(1+tau_p Re U_p)}^j/j!].

Put rho_R=Pr{Pois(2 beta)>R}, kappa_R=(1-rho_R)^|P_s|, epsilon_R=1-kappa_R. Then the inherited positive envelope gives

    kappa_R B<=B_R<=B,
    0<=B-B_R<=epsilon_R B_* ,   B_*=e^(beta |P_s|).

No plaquette or twist was removed. For rational beta, B_R after removal of the common exponential has rational quaternion-polynomial coefficients.

## All generated modes are finite and explicit

Each original spatial link belongs to four spatial plaquettes. Its polynomial degree in B_R is therefore at most4R. Multiplication by B_R maps the full tensor Peter–Weyl space P_J into P_(J+4R). B_R is gauge invariant and center even, so the same statement holds sector by sector in the physical Gauss space. In PT4 notation define

    M_R=K_P^(1/2) P B_R P K_P^(1/2),
    C_R=Q K^(1/2) B_R K_P^(1/2)P.

The second expression has range inside (P_(J+4R)-P_J)G H. It is exactly a finite rectangular matrix, not an infinite residual silently truncated. Its coefficients, as well as M_R, are compact-group polynomial moments and finitely many positive Bessel multipliers.

## One-sided full-operator acceptance test

With t_J from PT3 and tau=B_* t_J, the exact matrices satisfy

    M<=M_R+epsilon_R B_* K_P,
    (C-C_R)*(C-C_R)<=t_J epsilon_R² B_*² K_P.

For any theta>0 set

    Gamma_R=(1+theta) C_R*C_R
             +(1+1/theta)t_J epsilon_R² B_*² K_P.

The quadratic vector inequality ||v+w||²<=(1+theta)||v||²+(1+1/theta)||w||² shows C*C<=Gamma_R. Hence for x>tau,

    F_actual(x)<=F_cert(x)
      :=M_R+epsilon_R B_* K_P+Gamma_R/(x-tau).

Take any certified neutral Rayleigh lower bound L_R for M_R. If x<L_R and F_cert(x)-xP has at most one positive direction across the entire physical finite space, then

    ||(A/lambda_0)^N|_{Omega^perp}|| <= (x/L_R)^N<1.

One may implement the inertia condition separately in all center sectors. No pointwise positivity of the finite character kernel is assumed. No class or sector mass is divided by a possibly tiny number. The only denominator x-tau is explicitly required positive.

The tail inequality follows from E=Q K^(1/2)(B-B_R)K_P^(1/2) and QKQ<=t_JQ. This method avoids subtracting independently approximated B² and B moments to claim a positive variance; C_R*C_R is a genuine finite positive Gram and the approximation error is added in Loewner order.

## Exact compact-group integration

Identify each SU2 variable with a unit quaternion u in S³. Odd coordinate monomials integrate to zero. If alpha_j=2 a_j and A=sum a_j, probability Haar gives

    integral u_0^(2a_0)...u_3^(2a_3) du
      = product_j [(2a_j)!/(4^a_j a_j!)]/(A+1)!.

This follows by evaluating the Gaussian weighted monomial on R4 in Cartesian and polar coordinates. For rational beta, the finite polynomial entries after removal of their common exponential can be computed exactly in rational/algebraic arithmetic, using an algebraic spin-network basis or exact gauge averaging of full Peter–Weyl coefficients. All intertwiner channels are retained. If beta is positive computable input supplied by arbitrarily sharp certified enclosures, all finite coefficients and Bessel/exponential factors admit arbitrarily sharp rational enclosures; the positive power series have a geometric tail majorant once the term ratio is below1. A certificate must carry those enclosures through an actual definite/inertia computation; floating eigenvalues are diagnostics only.

## Fixed-geometry termination theorem

For every fixed finite beta>0 and fixed original spatial lattice/twist, there exist finite J,R,theta,x for which the above strict finite acceptance inequalities hold for some q<1. When beta is rational or positive computable input with certified arbitrarily sharp enclosures, an exhaustive finite-certificate search with increasing arithmetic precision terminates. An arbitrary noncomputable real beta yields the existence statement, not an executable interval-termination statement. Indeed PT1 gives lambda_1<lambda_0. Choose rational x strictly between them. As J increases, tau=B_*t_J tends to0; compactness of H gives ||Q H P||->0 and P H P converges to H in norm. Choose R large enough after each J that ||B-B_R||_infinity and the positive residual allowance tend to0; choose rational theta tending to0 slowly enough that epsilon_R²/theta->0. Then F_cert approaches the low compression in operator norm, its second eigenvalue is eventually below x, and a neutral Rayleigh lower bound on a finite rational/algebraic trial vector eventually exceeds x. Strict finite inequalities can be decided with rational interval refinement for the stated computable input.

This is an existence/termination argument for a finite certificate, not an executed certificate for a growing four-dimensional physical lattice. It provides neither a uniform cutoff nor a useful running-time estimate. The matrix size before Gauss reduction is [sum_{n=0}^J(n+1)^2]^E; the residual uses J+4R. At fixed physical time, preserving q_star<1 requires resolving a relative one-step gap O(1/N). The positive finite-volume gap and the existence of a finite certificate do not establish that this margin survives a->0 or spatial extension.

## Source scope

Folland, *How to Integrate a Polynomial over a Sphere*, Amer. Math. Monthly108(2001)446–448, DOI10.1080/00029890.2001.11919774. The actual theorem and Cartesian/polar Gaussian proof on printed pp.446–447 were read from the article transcription at https://studylib.net/doc/10539914/how-to-integrate-a-polynomial-over-a-sphere; publisher metadata was checked. This is a reproduction of the primary article text, not a primary-host PDF inspection. The S³ formula is independently derived above and checked exactly. ETD12's Wilson/Poisson positive envelope, ETD33's full-marginal comparison and PT4's Feshbach mechanism are inherited inputs; they are not additional cycles.
