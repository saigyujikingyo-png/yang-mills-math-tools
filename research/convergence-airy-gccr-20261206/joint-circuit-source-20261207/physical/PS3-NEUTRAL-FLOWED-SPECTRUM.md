# PS3 — Spatially flowed neutral energy has finite susceptibility and spectrum down to zero

Status: **PROVED-DRAFT** (specified free Maxwell theory); exact integral identities plus high-precision diagnostics. Gate: `P2-PHYSICAL-SPECTRUM`. This is a new neutral composite spectral control, not a recount of the repository's earlier linear soft-mode observation clock.

## Trigger, source and distinction from prior work

PS2 gives a legal repair: flow only within a physical spatial slice. The remaining tempting shortcut is to use bounded fluctuations of the resulting gauge-invariant local energy, together with normalized coarse overlap, as evidence of a positive neutral spectral gap. The earlier H4 audit already refuted this for a *linear normalized magnetic mode*. Here compute the entire zero-spatial-momentum spectral measure of a neutral quadratic energy channel and its finite-volume normalized two-photon source.

Read Sakai–Sasaki, *Glueball spectroscopy in lattice QCD using gradient flow*, arXiv:2211.15176v2, §II A–B Eqs. (2)–(4), pp.3–4, for the separation between four-dimensional and spatial flow; its numerical glueball results are not imported. Reuse Lüscher–Weisz §3.2 only for the linear heat propagator already read in PS2. SciSpace discovery returned this original paper and additional unrelated mass-gap claims; only the retrieved original flow papers are used. The following Maxwell calculation is derived directly.

Primary: https://arxiv.org/pdf/2211.15176v2 .

## PS3.1 — exact covariance and neutral spectral density

Use free Maxwell vacuum in infinite spatial volume, coupling convention in which the transverse vector-potential covariance is `e^2 P_T(k)/(2|k|)`. Magnetic harmonic modes vanish under curl; no interacting compact-U(1) assertion is made. Let `tau>0` be a fixed **spatial** flow depth and

`B_tau(s,k)=exp(-tau |k|^2) B(s,k)`.

For `s>=0`,

`C_ij(s,k)=E B_tau,i(s,k) B_tau,j(0,-k)`

` = (e^2 |k|/2) exp(-2tau |k|^2-|k|s) P_T,ij(k)`.

Define the centered local magnetic energy

`O_tau(s,x)=(1/2)[|B_tau(s,x)|^2-E|B_tau(s,x)|^2]`.

It is gauge invariant and even under `B -> -B`. Wick contraction and `Tr(P_T^2)=2` give the spatially integrated connected correlator

`G_tau(s)=int_R3 dx E[O_tau(s,x) O_tau(0,0)]`

` = e^4/(8pi^2) int_0^infty dk k^4 exp(-4tau k^2-2ks)`.

Indeed Wick gives one half the sum of squares of `C_ij`; Parseval then yields one half of the trace of its squared Fourier matrix. Radial measure is `k^2 dk/(2pi^2)`. On putting `E=2k`, the **positive spectral measure** is exactly

`d rho_tau(E) = [e^4/(256pi^2)] E^4 exp(-tau E^2) dE`, `E>0`.

Thus every interval `(0,epsilon)` has positive spectral weight. Positive spatial flow has suppressed high energies while leaving the lower spectral edge at zero, even in this neutral scalar composite channel.

## PS3.2 — finite susceptibility, explicit long-time tail

At equal physical time,

`G_tau(0)=3 e^4/(2048 pi^(3/2) tau^(5/2)) < infinity`.

Since the equal-time position-space energy covariance is one half a sum of real squares, it is nonnegative. Its spatial covariance convolution operator therefore has norm bounded by its `L1` norm `G_tau(0)`. In particular the zero-spatial-momentum susceptibility is finite. The full space-time susceptibility is also finite:

`int_R ds G_tau(|s|)=e^4/(256pi^2 tau^2)`.

This is an un-tilted exact Gaussian statement. It does not supply a uniform bound over arbitrary quadratic or spatially modulated tilts.

Scale `u=2sk` in the exact integral. Dominated convergence gives

`G_tau(s) ~ 3 e^4/(32pi^2) s^(-5)` as `s -> infinity`.

There can consequently be no bound `G_tau(s)<=C exp(-m s)` with `m>0` and fixed finite `C`. This is stronger than a mere small-mode covariance diagnostic: the specified gauge-invariant even channel explicitly violates exponential decay while all displayed integrated susceptibilities remain finite.

## PS3.3 — finite-volume unit-source witness

On a spatial torus of side `L`, choose a nonzero real transverse magnetic Fourier mode with `|k|=2pi/L`; omit the harmonic `k=0` mode. Let its equal-time variance after spatial flow be `v>0` and let

`w_k=(B_tau(k)^2-v)/(sqrt(2) v)`.

This is a centered unit-variance gauge-invariant, charge-conjugation-even source. Gaussian contraction at fixed physical separation `ell` yields

`E[w_k(ell) w_k(0)]=exp(-2 |k| ell)=exp(-4pi ell/L) ->1`.

Spatial smoothing cancels out of this normalized source. Hence the operator norm on a centered space that contains these neutral sources cannot have a volume-uniform strict contraction in the free control. This witness is a spatial Fourier observable, not a claim that one compactly supported test is an energy eigenvector; the all-source gate includes its finite-volume normalized state. In infinite volume one can use wave packets with momenta tending to zero.

For a transverse massive Gaussian control with `omega(k)=sqrt(k^2+m^2)`, the same calculation instead gives a spectral threshold at `2m` and

`G_tau,m(s) <= exp(-2ms) G_tau,m(0)`.

The integrand becomes `e^4 k^6 exp(-4tau k^2-2omega(k)s)/(8pi^2 omega(k)^2)`. Thus the test accepts an explicit positive mass and refuses to manufacture one from smearing.

## Return to the actual Wilson gates

These results prescribe three independent obligations for a proposed coarse observable:

1. Record its actual pushforward, source pullback, class masses and eliminated sigma-field (PS1).
2. For a transfer/spectral application preserve the physical-time observable algebra, or pay an explicit time-nonlocal comparison (PS2).
3. Prove uniform contraction for all required **normalized** neutral/charged sources, including the omitted low-energy subspace; bounded coarse energy covariance does not do this (PS3).

AC-Haar circuit scalar progress can be combined with such an observable only after these obligations are separately paid. No claim is made that the actual interacting SU(2) spectrum resembles the free Maxwell control, or that the finite Wilson flow inverse stays uniformly bounded in the continuum limit. The actual non-Abelian spectral and physical matching gates remain **OPEN**.
