# SC3 — the actual relative odd channel also retains an almost common bit

**PROVED-DRAFT** for the exact equal-thirds truncated-prefix bridge; no claim about a physical transfer operator. This is a new fallback test after SC2, not a recount of the earlier synthetic RC2 counterexample.

## Source return

`SC3-TRIGGER.md` predates the search. Witsenhausen's original 1975 paper was available only as an abstract; Gács–Körner's scanned PDF had no extracted text. Neither unread proof is claimed. We instead read Beigi–Etesami–Gohari, *Deterministic Randomness Extraction from Generalized and Distributed Santha–Vazirani Sources*, [ECCC TR14-179, 20 December 2014](https://eccc.weizmann.ac.il/report/2014/179/download/), §3.1, Definition 11, Theorem 13 and its full alternate proof, printed pp13–15. The used mechanism is to test maximal correlation with balanced, highly agreeing decisions. Its finite-alphabet extraction theorem is not transplanted; the compact-space test below is proved directly.

## SC3.1 two retained endpoint decisions

The trial functions below are eligible **character-equivariant functions on the full target**, which is the domain of RC2's odd operator. They are not scalar functions on each separate center quotient. On choosing quotient sections they become signed sections; changing a section multiplies a test and the corresponding odd orbit kernel by the same character, leaving the full pairing invariant. Thus passing through RC3's quotient cannot delete these tests for free.

Choose one anchor face \(p_j\) in each selected stack. Let

\[
 A(x)=\prod_{j=1}^K\operatorname{sign}\operatorname{Re}x_{p_j},
 \qquad B(y)=\prod_{j=1}^K\operatorname{sign}\operatorname{Re}y_{p_j}.
\tag{SC3.1}
\]

Null equators may be assigned arbitrarily. Positive heat smoothing makes them null for the bridge marginals. Both tests transform by the required total-parity character, have square one and mean zero. The latter follows from simultaneous center flip of one stack at both endpoints, under which the full bridge is invariant. No independence across stacks is used.

In the SC1 augmentation denote the evaluation-side endpoint center label by \(a\). For each anchor, \(x_{p_j}=(-1)^{a_j}X'_j\). The endpoint increment \(X'_j\), like the middle increment \(V_j=y_{p_j}^{-1}x_{p_j}\), satisfies SC1.3. For \(u=v=s=1/(48\beta)\), the SC2 calculation with radius \(\pi/4\) gives

\[
 \Pr(d(X'_j,I)>\pi/4\mid U,a,b),
 \Pr(d(V_j,I)>\pi/4\mid U,a,b)
 \le p'_\beta:=2000\beta^2e^{-11\beta},\quad\beta\ge1.
\tag{SC3.2}
\]

The actual exponent before relaxation is \(3\pi^2/2-2>11\). For the endpoint increment one simply integrates the middle and right segments first; the normalizer remains \(f_\beta^G(q)\).

If both distances are less than \(\pi/4\), then \((-1)^{a_j}y_{p_j}=X'_jV_j^{-1}\) has distance less than \(\pi/2\) from I. Thus both endpoint signs equal \((-1)^{a_j}\). A union bound yields

\[
 \Pr_\pi(A(X)\ne B(Y))\le2Kp'_\beta,
 \qquad E_\pi[A(X)B(Y)]\ge1-4Kp'_\beta.
\tag{SC3.3}
\]

Since the tests are unit, centered and in the required character subspaces, the actual conditional-expectation operator of RC2 satisfies

\[
 \boxed{\rho_\chi\ge1-8000K\beta^2e^{-11\beta}.}
\tag{SC3.4}
\]

This lower bound uses the **same** source-weighted marginals and bridge denominator as RC2. It does not use the Haar odd spectrum or assert that these tests are physical observables. They are legal tests of the auxiliary operator norm being proposed as an upper bound.

## SC3.2 the prescribed evaluation factor does not supply a hidden gain

Write \(a_*(x)=f_-(x)/f(x)\). In the positive augmentation, conditional on X, the evaluation-side orbit label has posterior proportional to its heat factor, hence
\(a_*(X)=E[(-1)^{\sum a_j}\mid X]\). A union bound on the **K endpoint** events alone gives

\[
 E_{\mu_X}|a_*(X)-A(X)|\le2Kp'_\beta,
 \qquad \|a_*\|_{L^2(\mu_X)}\ge(1-2Kp'_\beta)_+.
\tag{SC3.5}
\]

The first inequality is conditional Jensen applied to the ±1 label. For the second, pair \(a_*\) with the unit test A and use Cauchy–Schwarz. Thus neither the generic odd operator norm nor the prescribed evaluation-side L² factor gives a fixed gain in this regime. The source/carrier signed factor cannot be replaced by an arbitrary unit odd test if one wants its cancellation.

## Scaling and boundary of the no-go

At fixed physical geometry \(K=O(a^{-2})\) and stipulated \(\beta=(11/(3\pi^2)+o(1))\log(1/a)\), one has \(Kp'_\beta\to0\): \(11\cdot11/(3\pi^2)>2\). Consequently \(\rho_\chi\to1\) and \(\|a_*\|_2\to1\). This is compatible with \(b^G=0\), because its particular source factor can be orthogonal or sign-cancelled. The conclusion concerns this bare auxiliary bridge, not a no-go for coarse physical channels, anisotropic reallocations, or SU(2) confinement.

## New remaining obstacle

The two generic repairs—absolute stack survival and an odd conditional norm—both discard decisive source-specific signed information. The next return must preserve the actual signed carrier factor and control its interaction with the recovered center decision, including every external/source weight. Erasing the common label without carrying its conditional signed mass would manufacture contraction by discarding the target itself.
