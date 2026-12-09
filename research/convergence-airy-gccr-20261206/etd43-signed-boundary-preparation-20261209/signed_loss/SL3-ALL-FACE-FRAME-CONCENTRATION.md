# SL3 — Even an all-face relative frame can concentrate while the actual signed source stays soft

2026-12-09. **PROVED-DRAFT.** This attacks a specific proposed repair
to SL2: use every original filled face, rather than four local anchors.
It retains the same complete actual planar Wilson law, source, Gauss
projection and ordered cold limit. It does not assert a target4D
counterexample or an isotropic beta~log L limit.

## 1. Extensive, after-observation relative alignment

Let M=L^2. Root every original face holonomy by a fixed original tree.
For two independent actual stationary replicas, define

\[
 \Gamma^{\rm all}_{\beta,L}
 =\frac1M\min_{O\in SO(3),n\in S^2}
 \sum_{p=1}^{M}
 |\operatorname{Ad}U_p\,O\operatorname{Ad}V_p^{-1}O^T n-n|^2.
 \tag{1}
\]

All M original faces occur, including the entire support of the soft
mode. A common relative alignment O may be selected after both complete
configurations are observed. No noncofacial or independent-face
assumption is imposed.

Use the genuine normalized first physical eigenbranch f_beta,L and its
difference lift F_beta,L from SL2. Then

\[
 \boxed{
 \limsup_{\beta\to\infty}
 \int_{\{\beta\Gamma^{\rm all}_{\beta,L}\le8/\sqrt6\}}
 |F_{\beta,L}|^2\,d\pi_{\beta,L}^{\otimes2}
 \le \min\left\{1,\frac{\sqrt{5040}}L,\,
           6\sqrt{10}\,e^{-L^2/8192}\right\}.}
 \tag{2}
\]

For each L the beta limit is taken first. Meanwhile the actual signed
loss has exactly SL2's cold limit

\[
 \lim_{\beta\to\infty}[L_{N_L}(F_{\beta,L})
                   +E_{N_L}(F_{\beta,L})]
 =1-e^{-4N_L\omega_L}.
 \tag{3}
\]

Thus when N_L=o(L), the all-face frame is good with source-weighted
probability tending to one at a fixed positive thermal threshold, while
the full signed source loss tends to zero. Finite actual beta_L
diagonal choices follow exactly as in SL2, with the paid spectral
error <=1/(L N_L). This is stronger than merely locating a local
well-conditioned patch.

## 2. Exact correlated Gaussian matrix reduction

The inherited actual cold stationary covariance is
Sigma=√(C(C+4I)^(-1)). Write the complete curvature fields as M by3
matrices X,Y. Their three color columns are independent N(0,Sigma);
the two replicas are independent. Spatial coordinates are correlated
according to the full Sigma.

Put

\[
 c_L=\frac{\operatorname{Tr}\Sigma}{M},\qquad
 Q_L=\frac{\operatorname{Tr}\Sigma^2}{M^2}.
\]

By SL2's spectral comparison and Tr C=4M,

\[
 m:=1/\sqrt6\le c_L\le1,\qquad Q_L\le1/M.
 \tag{4}
\]

Define

\[
 S_X=X^TX/M,\quad S_Y=Y^TY/M,\quad H=X^TY/M,
\]
\[
 \eta=\|S_X-c_LI\|_{\rm op}
       +\|S_Y-c_LI\|_{\rm op}+2\|H\|_{\rm op}.
 \tag{5}
\]

The covariance-type matrix of the residuals x_p-Oy_p is

\[
 S(O)=S_X+O S_YO^T-HO^T-OH^T.
\]

Hence ||S(O)-2c_LI||<=eta simultaneously for every O. For every unit n,

\[
 |\operatorname{Tr}[(I-nn^T)S(O)]-4c_L|\le2\eta.
\]

This uniform deterministic estimate already includes the minimization
over O and n. The exact adjoint differential gives

\[
 \beta\Gamma^{\rm all}_{\beta,L}\longrightarrow
 \mathcal G_L:=4\min_{O,n}
       \operatorname{Tr}[(I-nn^T)S(O)],
\]
\[
 \boxed{|\mathcal G_L-16c_L|\le8\eta.}
 \tag{6}
\]

In particular, if eta<c_L then G_L>8c_L>=8m. No net of an increasing
dimensional configuration space is necessary; the retained matrices
are only3 by3, but contain all M correlated faces.

## 3. A direct second-moment proof with all spatial correlations paid

Wick's formula, or differentiating the exact Gaussian determinant
moment generating function, gives

\[
 \mathbb E\|S_X-c_LI\|_F^2
 =\mathbb E\|S_Y-c_LI\|_F^2=12Q_L,\qquad
 \mathbb E\|H\|_F^2=9Q_L.
 \tag{7}
\]

For example each diagonal sample entry has variance2Q_L, each
off-diagonal entry has varianceQ_L, and each cross-replica entry has
varianceQ_L. The trace Tr Sigma^2 retains every spatial correlation.

Cauchy–Schwarz with weights1,1,2 gives

\[
 \eta^2\le4\left(
 \|S_X-c_LI\|_F^2+\|S_Y-c_LI\|_F^2+2\|H\|_F^2\right).
\]

Therefore E eta^2<=168Q_L<=168/M. From (4) and (6),

\[
 \Pr(\mathcal G_L\le8m)
 \le\Pr(\eta\ge c_L)\le1008/M.
 \tag{8}
\]

Because E|J_2 f_L|^4=5, without any source/frame independence,

\[
 \mathbb E[1_{\{\mathcal G_L\le8m\}}|J_2f_L|^2]
 \le\sqrt{5040/M}.
 \tag{9}
\]

## 4. An exponential bound from the original quadratic-form mechanism

For z standard Gaussian and 0<=Sigma<=I, direct diagonalization of
the Gaussian determinant moment generating function proves, for t>0,

\[
 \Pr\!\left(
 |z^T\Sigma z-\operatorname{Tr}\Sigma|
 >2\sqrt{\operatorname{Tr}\Sigma^2\,t}+2\|\Sigma\|t
 \right)\le2e^{-t}.
 \tag{10}
\]

For completeness: write eigenvalues lambda_i>=0. The centered positive
log-mgf is
sum_i[-log(1-2s lambda_i)-2s lambda_i]/2, bounded by
s^2 Tr Sigma^2/(1-2s||Sigma||). The negative log-mgf is at most
s^2 Tr Sigma^2 by log(1+u)>=u-u^2/2. Chernoff optimization gives the
upper deviation2√(Tr Sigma^2 t)+2||Sigma||t and the smaller lower
deviation2√(Tr Sigma^2 t). Their union proves (10).

Apply (10) to:
3 diagonal forms and6 polarized forms for S_X;
the same9 for S_Y; and18 polarized forms for the9 entries of H.
For instance X_a^T Y_b is half the difference of the two quadratic
forms of (X_a+Y_b)/√2 and (X_a-Y_b)/√2, each N(0,Sigma). These forms
need not be mutually independent: the union bound does not require it.
There are36 forms, giving failure at most72e^{-t}.

Off that failure event, every entry of S_X-c_LI, S_Y-c_LI and H has
absolute value at most

\[
 d_t=2\sqrt{t/M}+2t/M.
\]

Their operator norms are at most3d_t, so eta<=12d_t. Choose t=M/4096.
Then

\[
 \eta\le24(1/64+1/4096)=195/512<1/\sqrt6\le c_L;
\]

the strict comparison is exactly 6·195^2<512^2. It follows that

\[
 \Pr(\mathcal G_L\le8/\sqrt6)\le72e^{-M/4096}.
\]

Using the same fourth source moment gives the actual cold-source bound

\[
 \mathbb E[1_{\{\mathcal G_L\le8/\sqrt6\}}|J_2f_L|^2]
 \le6\sqrt{10}\,e^{-M/8192}.
 \tag{11}
\]

Finally apply SL2's exact Haar eigenwavefunction L2 convergence.
The extensive frame is continuous and homogeneous of degree2 in the
cold variables, and is nonzero almost surely by the local four-face
bound. Its positive level sets have Gaussian measure zero. Thus bounded
indicator/source-weight convergence transfers (9),(11) to the original
Wilson limits and proves (2).

## 5. What this rules out, and what it leaves open

The new return rules out an attempted repair that obtains a signed
physical reserve merely by averaging relative-frame nondegeneracy over
the entire original spatial set. The actual soft collective source is
present in those same fields and in their true source-weighted measure.
No absent face, independently neutral source prior, ignored root
alignment or raw gauge coordinate explains the failure.

This does not prove that an actual Gram-based transport with paid
collective divergence, temporal action, boundary phases and source
derivatives fails. The matrices S_X,S_Y,H summarize only a particular
unsigned spatial frame. The nonperturbative gate requires a genuine
dynamical comparison to the complete source loss.

All limits and controls of SL2 remain: planar full-magnetic geometry,
cold limit at fixed L before L grows, actual finite-beta diagonal
sequences with uncomputed thresholds, no target winding sectors,
no uniform beta~log L error, and no four-dimensional mass-gap claim.
The local frames can be genuinely non-Abelian while the full physical
infrared cost remains soft.

## 6. Trigger and source record

SL3 was triggered after the completed SL2 local-frame return exposed
the plausible whole-geometry repair. Before deriving (2), retrieved
and read Hsu–Kakade–Zhang, arXiv:1110.2842v1, complete Theorem1 proof
and Lemma1 proof printed pp.3–5, plus AppendixA.2 Proposition1 proof
printed p.8. The scalar Gaussian determinant mechanism, including the
trace-square correlation budget, is distilled in (10). The proof here
adds the original full covariance, uniform O/n minimization, physical
source weight and actual Wilson cold-limit admission.

The whole SL3 concentration/soft-source return is at most one candidate
event. Its second-moment and exponential variants, all numerical sizes,
checks, the inherited soft spectrum, and review each count0. Final
novelty count is subject to concurrent parent deduplication.

