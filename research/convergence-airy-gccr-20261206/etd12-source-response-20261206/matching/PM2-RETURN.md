# PM2 return — centered fluctuation budget, mean and source retained
Status: PROVED-DRAFT conditional interface; no physical Wilson input claimed.
Primary mechanism: Freedman (1975), pp. 100–101, Lemma 1.3/Corollary 1.4: conditional exponential supermartingale from bounded differences and predictable quadratic variation. The following finite version is independently proved here.

## PM2.1
For each sector s=0,1 and retained skeleton Q, let mu_s,Q be the actual conditional fine law used by the proposed exact integration, and R_s the log remainder. Write m_s(Q)=E[R_s|Q,s] and the *Doob* decomposition
  R_s-m_s = sum_j X_s,j,
  E[X_s,j|F_(j-1),Q,s]=0.
Suppose |X_s,j|<=c, sum_j E[X_s,j^2|F_(j-1),Q,s]<=V_s(Q) almost surely, with deterministic conditional bound V_s(Q). Then
  0 <= log E[exp R_s|Q,s]-m_s(Q) <= k_s(Q),
  k_s(Q) = ((exp c-1-c)/c^2) V_s(Q).
At c=0 use coefficient 1/2. Proof: for |x|<=c, exp x<=1+x+B(c)x^2, B(c)=(exp c-1-c)/c^2, by the power series and |x|^n<=c^(n-2)x^2. Conditional expectation and iteration of the exponential compensated supermartingale give the upper bound. Jensen gives the lower bound. No independence assumption is used.

Consequently, if theta_s=log E exp R_s-m_s,
  m_1-m_0-k_0 <= log(E_1 exp R_1/E_0 exp R_0) <= m_1-m_0+k_1.
Thus the *conditional mean difference remains paid explicitly*; there is no centering trick that removes sector free energy.

## PM2.2 — common-weight affinity transfer
Let z_s^0(Q) be the exact reference coarse weights including each endpoint source, and z_s(Q)=z_s^0(Q) E_mu_s,Q exp R_s. Define zbar_s=z_s^0 exp(m_s). These sector-dependent mean factors are retained, including any common Q-dependent vacuum term.
If k_s(Q)<=k uniformly, then pointwise zbar_s<=z_s<=exp(k) zbar_s. Therefore the normalized two-sector affinity
 A(z)=2 integral sqrt(z_0 z_1)/(integral z_0+integral z_1)
obeys A(z)>=exp(-k) A(zbar), and |log(Z_1/Z_0)-log(Zbar_1/Zbar_0)|<=k.
This holds for arbitrary endpoint multipliers measurable in Q: their magnitude is irrelevant because the conditional fine laws are unchanged and the bounds are pointwise in Q. If a source depends on eliminated links, it changes mu_s,Q and every centering/variance premise must be proved again. No use of an unweighted skeleton law is permitted.

## Quantitative gain over an absolute budget
If h_j>=H+gamma*j, |X_j|<=a/h_j and conditional variance <=v/h_j^2, then use c=a/H and
 k <= B(a/H) v (H^-2 + (gamma H)^-1).
This is cutoff-uniform although sum_j a/h_j diverges. The gain is quadratic fluctuation control after exact mean bookkeeping, not a renamed absolute remainder estimate. Stronger local effects with nonzero conditional means are still in m_s and must satisfy PM1's actual connected-response interface.

## Adversarial finding and next obstacle
Raw local summands minus their one-site means need not be martingale differences under sequential integration; the correct Doob increment includes the conditional expectation of all future terms. It can therefore be as large as a full connected component. In particular, at a perfectly correlated binary reference X_1=...=X_N, the first Doob increment of sum X_i has size N. A local O(1) bound cannot be substituted. PM3 must produce a real conditional factorization/variance bound on a legitimate Wilson integration step, rather than assume this input on the full model.
