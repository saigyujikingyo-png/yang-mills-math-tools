# A finite observation certificate with a physical-loss remainder

The finite cell-label construction in the accompanying signed note controls the unresolved source variance by the actual Wilson loss. This note converts that estimate into a finite matrix criterion for the original physical transfer. The conversion keeps the spectral-top rate and does not require a global Taylor tail. The finite collective matrix still has to be bounded in the target theory.

## 1. Abstract setting and the exact spectral-top comparison

Let \(\mathcal H\) be the centered physical source Hilbert space, \(0\preceq P\preceq I\) its self-adjoint transfer, and \(D=I-P\). Let \(Q:\mathcal H\to\mathcal K\) be a contraction into a finite observation space. Suppose the following is proved on every source in \(\mathcal H\), with \(C\ge0\):
\[
 \|w\|^2-\|Qw\|^2\le C\langle w,Dw\rangle,
 \qquad\text{equivalently}\quad I-Q^*Q\preceq CD.
 \tag{1}
\]
There is no assumption here that \(Q\) is a projection or that \(P\) preserves its finite range.

Write \(\rho=\|P\|_{\mathcal H}\). For an integer \(s\ge1\) set
\[
 K_s=QP^sQ^*,\qquad r_s=\|K_s\|.
\]
The operator \(K_s\) is positive, and
\[
 \boxed{\rho^s[1-C(1-\rho)]_+\le r_s\le\rho^s.}
 \tag{2}
\]

For the proof, the two positive products \(QP^{s/2}(QP^{s/2})^*\) and its reversed product have the same norm. Therefore
\[
 r_s=\|P^{s/2}Q^*QP^{s/2}\|.
\]
Sandwich (1) by \(P^{s/2}\):
\[
 P^{s/2}Q^*QP^{s/2}
 \succeq P^s[I-C(I-P)].
\]
The spectral supremum of a bounded positive self-adjoint operator belongs to its spectrum. Functional calculus, or approximate vectors at that spectral point, gives the lower bound in (2) whenever its bracket is positive. Otherwise positivity gives zero. The upper bound uses \(Q^*Q\preceq I\). This proof works without a top eigenvector and hence is not restricted to compact \(P\).

The bound is sharp given only (1): on a one-dimensional centered space take \(P=\rho\) and \(Q=\sqrt{1-C(1-\rho)}\) when the bracket is nonnegative. This is realized by a reversible binary chain and a noisy binary observation, as checked below.

## 2. A simple gap bound and the sharper finite test

Let a rigorous finite matrix enclosure establish \(r_s\le r_*<1\). Then
\[
 \boxed{1-\rho\ge\frac{1-r_*}{s+C}.}
 \tag{3}
\]
Indeed if \(d=1-\rho\) were smaller than the right-hand side, then \(sd<1\) and \(Cd<1\). Bernoulli's inequality in (2) would give
\[
 r_s\ge(1-sd)(1-Cd)\ge1-(s+C)d>r_*,
\]
a contradiction. If the right-hand side is zero the statement is immediate.

For a sharper result, for any candidate \(x\in(0,1)\) such that
\[
 \boxed{x^s[1-C(1-x)]>r_*}
 \tag{4}
\]
one has \(\rho<x\). The function in (4) is strictly increasing wherever its bracket is nonnegative, because both nonnegative factors are increasing. Thus one may use the unique crossing of \(x^s[1-C(1-x)]_+=r_*\), or certify a rational test value without solving a transcendental equation. At \(r_*=0\), (2) instead says \(\rho=0\) or \(\rho\le1-1/C\); when \(C\le1\) it forces \(\rho=0\).

If \(P=e^{-aH_{\rm phys}}\), equations (3)–(4) give
\[
 \operatorname{gap}H_{\rm phys}
 \ge \frac{-\log\rho}{a}
 \ge\frac{1-r_*}{as+aC}.
 \tag{5}
\]
Here the first expression is the spectral gap when the transfer is the exponential on the entire centered physical sector. The physical statement assumes that representation; (2)–(4) remain purely bounded-operator statements even for a contraction with a nontrivial kernel.

For a fixed physical lag \(as\to h>0\), a uniform \(r_*<1\) and bounded \(aC\) give a common positive physical lower bound. If \(aC\to0\), the sharper test (4) gives
\[
 \liminf\operatorname{gap}H_{\rm phys}\ge-\log(r_*)/h
 \quad(0<r_*<1).
 \tag{6}
\]
To prove (6), fix \(m<-\log(r_*)/h\) and substitute \(x=e^{-am}\) into (4). Its left-hand side tends to \(e^{-hm}>r_*\). This proves the lower bound for each such \(m\).

The input \(r_*<1\) must be uniform in the expanding volumes and refining cutoffs where the physical conclusion is desired. A finite-box sign alone does not provide that uniformity.

## 3. The actual finite label matrix and its gauge projection

Let \(X_0\) have the stationary Wilson slice law \(\pi\), and let \(B\) be a finite label of an auxiliary stationary path window centered at \(X_0\), as in the signed proof. Its conditional law given \(X_0=x\) is denoted \(\mu_x(db)\), and its marginal is \(\nu\). Labels of zero probability are omitted. Define
\[
 (Qw)(b)=\mathbb E[w(X_0)\mid B=b],
 \qquad w\in\mathcal H.
 \tag{7}
\]
Conditional expectation is a contraction, and its variance defect is exactly the left-hand side of (1). Inner products and covariances use the sesquilinear convention for complex functions.

The labels are raw and need not be gauge invariant. Let \(E_G\) average the time-independent spatial gauge group on the slice and let \(E_0=E_G-|1\rangle\langle1|\). On centered gauge-invariant \(\mathcal H\),
\[
 Q^*f=E_0u_f,\qquad u_f(x)=\int f(b)\mu_x(db).
 \tag{8}
\]
The gauge projection in (8) cannot be dropped. The raw Wilson Perron transfer commutes with \(E_G\) and preserves constants; its restriction to \(\mathcal H\) is \(P\).

The following replica construction realizes \(K_s\) by finite probabilities:

1. Draw a stationary pair \((X,Y)\) separated by \(s\) steps of the normalized raw transfer.
2. Draw an independent Haar spatial gauge \(g\).
3. Independently conditional on \(X,Y,g\), draw \(B\sim\mu_X\) and \(B'\sim\mu_{gY}\).

Let \(J_s(b,b')\) be this joint label probability. Then for any label functions \(f,h\),
\[
 \operatorname{Cov}(f(B),h(B'))
 =\langle u_f,P_{\rm raw}^s E_Gu_h\rangle
       -\overline{\mathbb E f}\,(\mathbb E h)
 =\langle f,K_sh\rangle_{L^2(\nu)} .
 \tag{9}
\]
The last equality follows from the commutation, the self-adjointness of the projections and (8). Thus \(J_s-\nu\nu^T\) is PSD after the natural probability weighting, despite the asymmetric-looking one-endpoint gauge randomization.

Consequently the finite positive-matrix condition
\[
 \boxed{J_s-\nu\nu^T\preceq r_*\,\operatorname{diag}(\nu)}
 \tag{10}
\]
is exactly \(K_s\preceq r_*I\). It can be enclosed using finite joint probabilities and label masses, or by a full Gram enclosure in an orthonormal label basis. Statistical estimates with unknown bias or unenclosed rare-label masses do not constitute (10). The number of labels can be very large.

The labels in the two replicas must be independently generated conditional on the actual endpoint slices. Two windows attached to one ordinary path generally have a different joint law, even if they overlap only partly. For an iid binary path, take \(B_0=(X_0,X_1)\) and \(B_1=(X_1,X_2)\). The true centered \(P\) is zero and hence \(QPQ^*=0\), while the second coordinate of \(B_0\) and the first coordinate of \(B_1\) are perfectly correlated. Substituting that ordinary-window table into (10) would manufacture a false obstruction.

## 4. Consequences for the finite source extension

Set \(\mathcal R=\operatorname{ran}Q^*\) and \(\mathcal O=\ker Q=\mathcal R^\perp\). The range is finite-dimensional. For \(e\in\mathcal O\), (1) yields
\[
 \langle e,D_{\mathcal O\mathcal O}e\rangle\ge C^{-1}\|e\|^2
 \tag{11}
\]
when \(C>0\). If \(\mathcal O\ne0\), the contraction \(D\preceq I\) implies \(C\ge1\); thus
\[
 0\preceq P_{\mathcal O\mathcal O}\preceq(1-C^{-1})I.
\]
If \(C=0\), \(Q\) is isometric and \(\mathcal O=0\).

For \(C\ge1\), the physical-loss harmonic lift from the preceding packet now uses this volume-independent omitted floor:
\[
 L=D_{\mathcal O\mathcal O}^{-1}P_{\mathcal O\mathcal R},
 \quad Jr=r+Lr,\quad w=Jr+e .
\]
It satisfies
\[
 d(w)=d(Jr)+\langle e,D_{\mathcal O\mathcal O}e\rangle,
 \qquad \|e\|^2\le C\,d(w).
 \tag{12}
\]
This is the completion of the same actual \(I-P\), not a new physical transfer. The inverse may be expanded in powers of \(P_{\mathcal O\mathcal O}\). A truncation after power \(n\) leaves a lift error bounded by
\[
 C(1-C^{-1})^{n+1}\|P_{\mathcal O\mathcal R}\|.
 \tag{13}
\]
Equation (12) removes physical-loss cross terms. It does not remove response cross terms; the signed certificate must still retain their costs. The finite label construction supplies (1) without the global positive-kernel trace factor that grew exponentially in volume. It replaces that analytic cost with a potentially enormous finite observation space and a still-unproved collective contraction.

## 5. The exact shape compression of a gauge-invariant symmetric source

There is also a useful, separate source constraint. Use the actual hidden pair \(S=X+Y\), the gauge-invariant \(W_+=(w(X)+w(Y))/2\), and \(Z_t=tS+B_t\). Let \(L=[S]\) be the full signal orbit label. Joint gauge invariance implies
\[
 \mathbb E[W_+\mid S]=a(L)
\]
for some measurable orbit function \(a\). This follows from equivariance of conditional expectation; a compact-group average supplies an invariant version. Conditional independence of \(Z_t\) and \(W_+\) given \(S\) then gives
\[
 \mathbb E[W_+\mid Z_t]=\mathbb E[a(L)\mid Z_t].
 \tag{14}
\]
In particular the source gradient and Hessian of this predictor are unchanged by replacing \(W_+\) with \(a(L)\).

Write \(\epsilon_{\rm shape}=\mathbb E\operatorname{Var}(W_+\mid S)\). Orthogonality of conditional expectation yields at every precision
\[
 V_+(t)=\epsilon_{\rm shape}
              +\mathbb E\operatorname{Var}(a(L)\mid Z_t).
 \tag{15}
\]
At the actual Wilson terminal seam \(V_+(\beta)=d(w)/2\), hence
\[
 \boxed{0\le\epsilon_{\rm shape}\le d(w)/2.}
 \tag{16}
\]
Thus the symmetric source has an exact invariant-shape approximation with a remainder priced by the physical loss, with no cutoff or volume factor. The unresolved dynamics is in the shape predictor; this does not prove its contraction.

For a feature depending only on \(S,Z_t\), the conditional response to \(W_+\) equals that to \(a(L)\). For terminal auxiliary features that also depend on the internal hidden pair, this identity need not hold. Their remainder must be kept and estimated using (16) and an appropriate feature covariance bound. A dense feature can still have a volume-dependent covariance norm.

For positive observation precision, equation (14) also constrains the actual posterior gradient:
\[
 c(z)=\operatorname{Cov}_{L\mid z}\big(a(L),m_L(z)\big),
 \qquad m_L(z)=\mathbb E[S\mid L,z].
 \tag{17}
\]
For every vector \(u\), Cauchy–Schwarz gives
\[
 |u^*c(z)|^2
 \le \operatorname{Var}(a(L)\mid z)\,
            u^*\operatorname{Cov}(m_L(z)\mid z)u.
 \tag{18}
\]
An arbitrary horizontal probe at one shape is therefore not automatically a realizable gradient of a physical source. The accompanying orbit note uses this exact constraint and the first-order Ward identity to refine the near-stabilizer analysis.

## 6. What has and has not been obtained

The signed note's finite observation theorem is an actual Wilson input for (1), not a mass-gap assumption. The new finite matrix condition (10) remains the collective dynamics to prove or enclose uniformly. It is a different input from finitely many ordinary source moments: it tests every retained label combination and includes the physical-source gauge projection and replica coupling.

In a matched continuum construction, uniform (1) and (10) with \(as\to h>0\), \(r_*<1\) and bounded \(aC\) give the stated physical lower rate. The vacuum phase, continuum existence, and spectral coverage remain separate project obligations.

The finite rational controls test (2) sharply, (3), (10), gauge projection, the replica-versus-overlap distinction and shape-variance splitting. The loss completion in (12) is the algebraic identity inherited from the preceding packet; this round does not add a separate numerical test of it. None of the controls estimates \(J_s\) in the production Wilson theory.
