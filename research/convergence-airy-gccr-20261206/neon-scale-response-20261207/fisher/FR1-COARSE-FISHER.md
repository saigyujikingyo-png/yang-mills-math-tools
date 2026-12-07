# FR1: an actual-law Fisher budget is a covariance-and-support budget

Date 2026-12-07. Baseline f9e888a. PROVED-DRAFT finite measure statement; no Wilson RG entry or physical gap claimed.

## Trigger and primary return

Neon asks whether a fixed physical coarse spacing permits a universal fundamental coupling threshold beta_F=.5–1. The unspecified observed sigma-field and scalar normalization prevent that inference. After the prewritten FR1 trigger, SciSpace discovery was followed by primary reading of Pollard arXiv:1107.3797v2, Theorem 7 and the beginning of its proof (§5), and Crooks PRL99 100602, equations (1)–(7), author PDF https://threeplusone.com/pubs/Crooks2007c.pdf. Pollard proves conditional score projection under quadratic-mean differentiability; Crooks identifies the equilibrium covariance metric and emphasizes path dependence. The finite bounded version below is derived directly.

## FR1.1: finite positive coarse action with a fixed observation

On a common positive base measure dnu, including the actual center-even background and the SAME source, let

  p_t(dx)=Z_t^-1 exp(V_0(x)+sum_r a_r(t) phi_r(x)) dnu(x),
  |phi_r|<=1, a_r C1, t in [0,1].

The observation is a fixed measurable map or a fixed Markov kernel Y|x independent of t. Finite/countable interactions require the stated differentiable absolute envelope; all finite Wilson cases are immediate. Put

  G^Y_rs(t)=Cov_t(E_t[phi_r|Y],E_t[phi_s|Y]).

Differentiating the pushed-forward density gives score E_t[sum dot a_r phi_r|Y] minus its overall mean. Hence

  I_Y(t)=dot a(t)^T G^Y(t) dot a(t),
  L_Y=(1/2) integral_0^1 sqrt(I_Y(t)) dt.

The factor 1/2 is fixed here: sqrt(p_t^Y) has unit L2 norm and speed sqrt(I_Y)/2. Therefore its endpoint normalized Hellinger affinity h_Y obeys arccos(h_Y)<=L_Y, and h_Y>=cos L_Y when L_Y<pi/2. This refers to the CHOSEN path. A midpoint information spike alone does not determine its integral, and endpoint similarity alone does not bound an arbitrary chosen path.

For any vector v, Var(sum v_r E[phi_r|Y])<=Var(sum v_r phi_r)<=||v||_1² (range bound). Thus

  L_Y <= (1/2) integral ||dot a||_1.

For a simultaneous sign flip of M terms a_r(t)=(1-2t) beta c_r, r in S, the guaranteed bound is beta sum|c_r|. If an ACTUAL source/observation covariance bound G^Y(t)<=chi I is separately proved throughout the path, then

  L_Y <= beta sqrt(chi sum c_r²),
  beta < pi / [2 sqrt(chi sum c_r²)]

is sufficient. It includes every center-sensitive term varied by the path, not just elementary plaquettes. If constants chi(t) are available, replace sqrt(chi) by integral sqrt(chi(t)). No claim that chi<=1 or that an arbitrary center-even background enforces it.

For a coarse elementary stack with A faces and |c_r|=1, this is beta sqrt(A chi). To pass beta=.5 at A=16 requires chi<pi²/16 (~.61685); at beta=1 requires chi<pi²/64 (~.15421). At A=36 those requirements are pi²/36 (~.27416) and pi²/144 (~.06854). These are exact required sufficient-budget inputs, not measured susceptibilities. Fixed coarse spacing removes the bare a^-2 count at a fixed physical box; it does not remove the growth of A when the physical box is enlarged.

## FR1.2: keep the partition-function prior

Let z_0^Y,z_1^Y be unnormalized endpoint densities, Z_i their masses. The actual joint-class affinity is

  A_Y=2 int sqrt(z_0^Y z_1^Y)/(Z_0+Z_1)
     =sech((1/2)log(Z_1/Z_0)) h_Y.

Thus small normalized Fisher length is only one factor. If |log(Z_1/Z_0)|<=D is paid, A_Y>=sech(D/2) cos L_Y. A common t-dependent scalar has no normalized score and can change D arbitrarily; it cannot be removed from the class prior. Even L_Y=0 does not force b=(Z_0-Z_1)/(Z_0+Z_1) small.

For the special symmetric endpoint pair z_±=w exp(±F), |F|<=K, a stronger direct bound is available: the full-observation joint affinity is Z_0 / int w cosh(F)>=sech K; any fixed observation can only increase it. This finite positivity statement works for U(1) as well and does not imply a physical gap.

## FR1.3: exact sharp elementary controls

One centered binary degree sigma=±1, p_t proportional to exp[(1-2t)beta sigma], has I(t)=4beta² sech²[(1-2t)beta], and

  L=arcsin(tanh beta)=arccos(sech beta)<pi/2

at every finite beta despite I(1/2)=4beta² tending to infinity. For M independent bits, the same simultaneous path has L=sqrt(M) arcsin(tanh beta), while endpoint normalized affinity is sech(beta)^M. Its exact path threshold is

  beta < artanh(sin(pi/(2sqrt(M))))  (M>1).

At M=16 this is about .40320; it is an elementary product model illustrating support dependence, not a surrogate for Wilson plaquette independence. A t-dependent scalar yields L=0 with arbitrarily imbalanced endpoint masses, furnishing an exact prior countercontrol.

## Threshold audit

The live repository's original CB3A general tree threshold is .0100441104. The later CB-Z2.1 closed-surface count gives .07063912144656 from 7.59(1-exp(-2beta))<1. They have different assumptions, and the latter is not a critical beta. CB-Z2.2 already contains an exact worst-background pure-Z2 envelope. Its asymptotic .44068679 ceiling is conditional on Tomar and equal-sided growing tori; it is not an unconditional universal ceiling on every actual SU2 law or on a small coarse box. None of the Fisher identities here bypasses that theorem's background obstruction.

## Returned obstacle

The usable quantity is the full actual observed covariance matrix G^Y along the coarse path, plus the partition prior. Absorbing center-even terms into a base measure does not bound that covariance. FR2 attacks whether a background-uniform covariance gain can follow from the algebra alone.
