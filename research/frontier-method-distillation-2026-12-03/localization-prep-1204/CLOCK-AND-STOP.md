# PRE-03 — Anisotropic localization clocks and source-weighted stopped exceptional paths

2026-12-04. Preparatory transfer of actual techniques from OpenAI family 227, [high-temperature SK observation section](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-spectral-gap-throughout-the-high-temperature-Sherrington-Kirkpatrick-phase-September-24-2026/build/sections/observation.tex) and [critical SK proof overview](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Critical-mixing-in-the-Sherrington-Kirkpatrick-model-September-25-2026/build/sections/proof-overview.tex), plus Chen–Eldan and Bauerschmidt–Bodineau–Dagallier. Not a transplant of their matrix/ferromagnetic assumptions. No new uniform Wilson estimate.

## 1. Change observation order without changing terminal physical spectrum

For the fixed actual original pair with S=X+Y in R^(4n), replace the scalar observation by
    dY_t=C_t^(1/2) S dt+dB_t,
    Bprec_t=int_0^t C_r dr, z_t=int_0^t C_r^(1/2) dY_r,
where C_t is a bounded predictable positive semidefinite matrix chosen by an observation-only rule, B Brownian independent of hidden original path, and require at all times 0<=Bprec_t<=beta I and at a deterministic terminal time T, Bprec_T=beta I almost surely. For adaptive C use weak existence by a reference Brownian law and its likelihood; bounded S, C and T suffice for the exponential martingale. Specify an actual legal controller before use. In the isotropic case C=I,T=beta.

The likelihood of a hidden signal along the entire observed history, relative to the reference noise law, is exp(S·z_t-S^T Bprec_t S/2). At terminal time it depends only on z_T with deterministic Bprec_T. Given fixed hidden S, z_T=beta S+M_T with M continuous martingale under its conditional observation law, bracket beta I at T. By the exponential-martingale characteristic function (bounded bracket), M_T has exactly N(0,beta I). Thus this adaptive experiment ends at precisely the original seam experiment, and the terminal posterior given history depends only on z_T. Extra independently generated auxiliaries conditional on the hidden path retain the PRE-01 fixed-terminal sufficiency property. Do not confuse a chosen precision schedule with arbitrary resetting of the posterior.

At intermediate time the posterior pair has interaction
    X^T(beta I-Bprec_t)Y
and symmetric one-arm weights phi(x) exp(z_t·x-x^T Bprec_t x/2). Because beta I-Bprec_t>=0, the exponential bilinear kernel is positive definite by the tensor-power expansion. The terminal conditional pair still factors exactly. But the intermediate magnetic/electric kernel can be nonlocal across links; the simple local product decomposition from COL-22 is not automatically available then. Gauge equivariance requires C transform under simultaneous local orthogonal gauge action on observation histories; a block-scalar per-link precision schedule is safe, arbitrary fixed spatial Fourier projectors generally are not. For adaptive non-scalar Bprec the Ward identity acts jointly on z,Bprec; do not project its z gradient to the old isotropic horizontal space for free.

The variance identity becomes -V'=E[c_t* C_t c_t]. This is a valid change in the representation of the very same physical d=V(T), not a change of the spectrum. It permits a multiscale sequence of spectral caps based on the genuine source-independent posterior geometry, with the constraint that all remaining directions must eventually receive their full beta precision. Critical SK's cap proof uses GOE-specific edge dimensions, root equations and radial deficit; none of these hypotheses holds automatically for gauge Wilson. Need actual gauge-equivariant residual covariance estimates. The advantage is a lawful control problem for the *proof cost*, not a way to reduce the true d by changing the experiment.

## 2. Stopped variance with physical loss as a small additive error

Use the original isotropic clock for the following concrete contract. Normalize centered w, d=V(beta), ell<=d from PRE-01. Write v_t=Var_t(w), E_t^loc=E[Var(w|H)|Z_t], so E E_t^loc=ell. Take tau<=beta a bounded stopping time and good event G={tau=beta and terminal test succeeds}; B=G^c measurable at tau (include failed terminal tests at beta). For a uniform theorem prefer a stopping rule chosen before w, as in the SK proof.

Suppose, BEFORE stopping, one proves actual directional inequality
    ||c_t||² <= k(t) v_t + h(t) E_t^loc,       t<tau
with deterministic nonnegative integrable k,h and no omitted source-dependent error. Since U(t)=E v_(t∧tau), optional stopping and nonnegativity give U'>=-k U-h d. Let K_t=int_0^t k. Then
    U(beta)>=e^-K_beta [1-d int_0^beta e^K_s h(s) ds].
On G the variance contribution is at most d; on B, v_tau<=N_tau=E_tau |w|². Define Q^w as observation law with actual initial hidden pair/path reweighted by |w(X)|² (normalized). Its density on stopped history is N_tau. Therefore
    U(beta)<=d+Q^w(B).
Rearrange:
    d >= [e^-K_beta-Q^w(B)]_+ /
         [1+e^-K_beta int_0^beta e^K_s h(s)ds].
This is the exact stopped contract. E.g. Q^w(B)<=theta e^-K_beta with theta<1 gives a common fraction. **The physical target is d~a**, so the weighted bad probability must be small at the same scale. A constant small failure probability, which suffices in the original high-temperature SK application, does not suffice here.

The SK public proof first establishes a directional covariance bound with heat-bath energy correction, plus a separately proved bound on the mean under f² tilt. Its stopping, root-stability and terminal-gap mechanisms have different roles. Here the local auxiliary variance already has the exact original physical price; the genuine missing estimates are the source-directional bound and the tilted exceptional probability, not the stopped Gronwall algebra.

## 3. Actual tilted observation entropy and a uniform band readout of bad paths

Let a_t=E_t[|w|² S]/N_t-E_t S (where N_t>0). Bayes differentiation dN_t=N_t a_t·dI_t. On the stopped history,
    KL(Q^w||Q)=0.5 E^w int_0^tau ||a_t||² dt.
For finite n bounded S gives bounded a_t and valid density/exponential martingale; w L² is enough via the nonnegative posterior density, strict likelihood. This is exactly the public SK square-reweighted mechanism. Data processing for B gives binary relative entropy; if p=Q(B), q=Q^w(B), then
    q log(q/p)+(1-q)log((1-q)/(1-p)) <= KL(Q^w||Q),
    q <= [KL+log2]/log(1/p) (0<p<1).
Keep the sharper binary inversion when useful. For p=0, q=0. Do not infer q=O(a) from ordinary exponentially small p without the quantitative entropy/relative bound; trivial ||a||<=4sqrt(n) yields only KL<=8n beta.

A separate source-uniform bound uses the actual physical ground-state kernel. For integer s>=1 and any unit w in H_phys<=E0, w=P^s g with ||g||<=exp(as E0). Cauchy yields a.e.
    |w(x)|²<=e^(2asE0) p_(2s)(x,x)
where p_s is the symmetric physical Markov kernel relative to pi on the orbit space. Use the same actual P; finite-volume positive compact transfer gives the requisite kernel at sufficiently large s. Hence
    sup_(unit low band) Q^w(B)
       <= e^(2asE0) E_Q[p_(2s)(X,X) 1_B].
Equivalently use trace of P^s M_{Q(B|X)} P^s. The insertion on the right weights the original X marginal by a genuine physical heat diagonal; conditional observation continuation is STILL the original vacuum one, not automatically the same as a full finite thermal circle. A crude bound is e^(2asE0) Tr P^(2s), potentially huge and useless. A localized heat-insertion estimate could pay exceptional paths uniformly without testing every low-band w. No such estimate has been derived, and no assumption of a uniform heat trace or mass gap is made.

## Preparation decision

The original goal int K_w<=log(1/a)-beta/4+C is kept. The anisotropic clock, directional stopped contract, and source-weighted bad path estimates are additional ways to attempt it or weaker sufficient conditions for the same physical stage. They are not automatically implied by the finite positive price of individual links. No Lean or independent analytical cold audit in this preparatory round.

## 4. Exact deterministic precision-step identities (Polchinski / spectral-cap interface)

For the same fixed hidden pair law mu and deterministic precision B with 0<=B<=beta I, write
    Phi_B(z)=log integral exp(z·S-S^T B S/2) dmu,
    f_B(z)=E_{B,z}w,  v_B(z)=Var_{B,z}w,  C_B(z)=Hess Phi_B(z).
These are exact original-pair quantities; C_B=Cov_{B,z}(S). For a deterministic positive definite increment D with B+D<=beta I, Gaussian integration gives
    exp(Phi_B(z))= E_{G~N(0,D)} exp(Phi_(B+D)(z+G)).
The true conditional law of the next observation increment g at parent (B,z) is
    dnu(g)=exp(Phi_(B+D)(z+g)-Phi_B(z)) dN(0,D)(g).
It is normalized by the identity. Let U=z+g. Then the exact covariance and mixed-response step identities, differentiating after changing the integration variable to U, are
    C_B(z)=D^-1 Cov_nu(U) D^-1-D^-1,
    grad f_B(z)=D^-1 Cov_nu(f_(B+D)(U),U),
    v_B(z)=E_nu v_(B+D)(U)+Var_nu(f_(B+D)(U)).
The second equality is in column convention for a scalar source. If D is singular, the first two identities in this form apply only on its range, using the inverse on that range; retain other directions separately. These equations are finite Gaussian algebra, with no new measure approximation. They are the precise mechanism behind the backward curvature recursion in the RG/Polchinski literature and the critical SK cap method.

If one has independently proved a uniform child covariance upper C_(B+D)(u)<=L with D^-1-L positive definite, Brascamp–Lieb (strongly log-concave transition nu) gives
    C_B(z)<= D^-1 (D^-1-L)^-1 D^-1-D^-1.
Do not assume such a global child bound in the original Wilson posterior. One can instead seek controlled errors on selected caps and source-square-reweighted exceptional paths. A mere high-probability pointwise Hessian upper does not automatically give this BL inequality. The exact identities above can be used with true source-weighted covariance estimates instead. This is a lawful tool to transport a *proved* local-to-collective estimate across scales, not a completed initialization or closure.
