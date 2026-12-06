# Actual collective parity entropy and its physical interface

Status: internally reviewed finite/conditional integration. This is an
integration of PE1–PE3 into inherited LF1/EB3, not an eleventh ETD cycle.

A newer concurrent ETD09 packet was received during publication. The
[reconciliation](CONCURRENT-ETD09-INTEGRATION.md) keeps the following
same-skeleton theorem and additionally combines its interval bound with
a fully priced skeleton-changing affinity reference. Its R9 source-smoothing
alternative has different hypotheses; H_m is needed for EB3, not asserted
as mandatory for every possible route.

## 1. Freeze the current joint law

Fix a static background and the actual endpoints A,B of the marked bridge.
Let eta include all genuine LF1 exterior/skeleton data and its existing
labels. LF1 supplies positive layer weights Z_j(0|eta), Z_j(1|eta).
Write

$$
 F_j=\log\frac{Z_j(0\mid\eta)}{Z_j(1\mid\eta)},\quad
 b_j=\tanh(F_j/2),\quad
 B_\eta=\prod_{j=1}^M b_j,\quad \tau(s)=\prod_j s_j.
$$

The extended allocation law, before pushing to canonical parity, is

$$
 \nu_{A,B}(d\eta,ds,du)
 =\mu^{\rm actual}_{A,B}(d\eta)
 \prod_j\frac{1+s_jb_j(\eta)}2\,
 L^{\rm actual}_{A,B}(du\mid\eta,s).
 \tag{CMN1}
$$

The last conditional law can contain all the real interiors; it is not
replaced by an independent proxy. Conditional sign factorization is the
existing LF1 theorem; the b_j need not be independent under the skeleton.

## 2. Collective reference and exact improvement

Replace only the conditional sign law by

$$
 p_\eta^*(s)=\frac{p_\eta(s)}{1+\tau(s)B_\eta}.
$$

This keeps the actual skeleton, the actual interior laws given signs and
the actual sign law within each total parity. Each parity now has mass
one half. Its exact relative-entropy cost is

$$
 D(\nu^*_{A,B}\Vert\nu_{A,B})
 =\mathbb E_{\mu^{\rm actual}_{A,B}}
 C_M(F),\qquad
 C_M(F)=-\frac12\log\left(1-\prod_j\tanh^2(F_j/2)\right).
 \tag{CMN2}
$$

It is optimal among references with the same skeleton marginal and fair
parity at each skeleton. It is not necessarily optimal among all global
balanced references: sign cancellation between skeletons may lower the
global optimum. Canonical pushforward gives a no-larger cost by data
processing, not automatically equality after forgetting allocation data.

Because the product of squared biases is no larger than any factor,

$$
 C_M(F)\le\min_j\log\cosh(F_j/2).
$$

For eight layers each with b_j=1/2, the collective cost is at most
1/131070, whereas a single-layer cost is at least 1/8. This finite
calibration demonstrates an improvement; it does not estimate Wilson F_j.

## 3. Complete same-condition residuals

Suppose a proved comparison, under these very same endpoints/skeleton/
labels, supplies

$$
 |F_j-\widehat F_j|\le\kappa_j.
$$

All integrated sign-dependent scalar prefactors belong in this inequality.
The previous CI1 conditional residual interface supplies such a kappa only
when its own hypotheses have been paid.

PE3 proves both

$$
 C_I(F)\le C_I(\widehat F)+\frac12\max_{j\in I}\kappa_j
 \tag{CMN3}
$$

and the sharper exact rectangle maximum

$$
 \widehat C_I^{\rm box}
 =-\frac12\log\left[
 1-\prod_{j\in I}
 \tanh^2\left(\frac{|\widehat F_j|+\kappa_j}{2}\right)
 \right]\ge C_I(F).
 \tag{CMN4}
$$

The proof of CMN3 is the global bound sum_j |partial_j C_I|≤1/2;
it is not a sum of layer errors. In CMN3 one may choose the cheapest
nonempty subset from at most M residual-threshold prefixes. In CMN4
all finitely certified layers may be included, since adding a factor in
[0,1] can only improve the bound. The construction may depend on the
skeleton but not on the private signs. An uncertified fiber needs an
explicit fallback cost; it cannot simply be discarded.

Define any such actual-skeleton upper price

$$
 \mathcal D(A,B)=
 \mathbb E_{\mu^{\rm actual}_{A,B}}\widehat C(\eta).
$$

The expectation is never under an approximate RG skeleton merely because
the formula uses approximate layer weights.

## 4. The correct outer law and retained spectral obligations

Let Q=P_+^n be the actual even Perron Markov coarse step. The current EB3
gate uses the actual thermal-row endpoint law

$$
 \varpi_m(dA,dB)=\pi_{{\rm therm},m}(dA)\,Q(A,dB).
$$

The exact remaining targets are

$$
 H_m=\operatorname{Tr}Q^m\le H_*<\infty,\qquad
 K_m=\mathbb E_{\varpi_m}\mathcal D(A,B)\le K_*<\infty,
 \tag{CMN5}
$$

uniformly in refinement at fixed physical n a and m. A stationary-pair,
bare Wilson, independent-layer, or reflected-Q² average is not CMN5.
Static backgrounds must be treated separately with uniform bounds unless
a genuine joint transfer operator and its Perron law have been constructed.

As already repaired in the prior packet, orbit-average the endpoint price
before defining a physical invariant bad set when the construction is not
equivariant. The average preserves its thermal mean and its upper-bound
role for the invariant sign bias. With d0>H_*K_*, eta0=e^(-2d0)/2 and
zeta0=1-H_*K_*/d0, the inherited SK2/EB3 implication is

$$
 \|P^n P_{0+}P_{3-}\|
 \le1-\left[
 \eta_0^{-1}+
 \frac{(\sqrt m+\eta_0^{-1/2})^2}{\zeta_0}
 \right]^{-1}<1.
 \tag{CMN6}
$$

This remains a CONDITIONAL charged-sector conclusion. We have not proved
CMN5, its background-uniform version, the neutral-sector estimates,
spatial growth, or continuum matching needed for the full mass gap.

## 5. Two ways to pay the new expectation

PE2 makes the singular bad tail explicit. Put
A_loss=−log(prod b_j²), with A_loss=infinity when a factor is zero. Then

$$
 \mathbb E C_M
 =\frac12\int_0^\infty
 \frac{\Pr(A_{\rm loss}\le t)}{e^t-1}\,dt.
 \tag{CMN7}
$$

A positive mean A_loss does not suffice. The useful target is its actual
lower tail under varpi_m times the actual skeleton, especially near zero.
For example Pr(A_loss≤t)≤c t^alpha near zero, alpha>0, gives a finite price
when the displayed bound is uniform.

A second sufficient condition reveals a physical scale tradeoff. Let
Y_j indicate a certified layer with |b_j|≤r<1. If an actual skeleton
filtration proves Pr(Y_j=1|past)≥p, then

$$
 \mathbb E C_M
 \le-\frac12\log(1-r^{pM})
       +\beta N_0N_1\,e^{-pM/8}.
 \tag{CMN8}
$$

The bad-event cap beta N0N1 comes from the real top-boundary sign flip,
which changes only N0N1 temporal plaquettes. No independence of Y_j is
assumed, but the conditional success estimate is an unpaid strong input.
If pM beats log(beta N0N1), the extensive cap may be harmless. It has not
been shown that the original Wilson conditional law realizes that scaling.

## 6. Where the other seven returns feed this target

- G1 supplies a priced exchange only after the actual cycle and its
  residual bonds have been accounted for.
- G2 prevents a false deterministic elimination of all rank-two
  constructions; actual beta-weighted complement moments remain necessary.
- G3 can price kappa through a complete aligned-sector residual d:
  |E d| plus the curvature-controlled tilted variance integral. Its scalar
  anchor cannot be removed.
- NT1–NT3 supply a recovered-class reference and a witness-relative
  source price. They do not already balance parity. If the outer marginal
  changes to a class-balanced tilt, both its KL and the recovery cost
  averaged under that changed marginal must be retained.
- NR10 supplies an actual conditional-noise bound and demonstrates the
  missing quantitative continuum exponent. It does not declare the
  observed global event impossible.

The next attack is therefore a real bound on CMN5 via a source-relative
CMN4/CMN7 input, accompanied by the independent H_m budget. Generic entropy,
decoding or geometric identities alone also apply in U(1); a successful
SU(2) physical input must identify where the weak-coupling U(1) control fails.
