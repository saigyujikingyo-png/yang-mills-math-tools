# Zero-count rigorous continuous-Haar verification of TC3--TC4

This folder belongs to the independent task signed_profile36. It adds
no ETD event. It cold-reviews TC1--TC5 and executes a rigorous interval
certificate for a fully specified continuous SU(2) gauge model. It does
not evaluate the four-dimensional Wilson kernel or prove its mass gap.

## 1. The actual continuous gauge-cycle control

Use a spatial cycle of four links, with Gauss projection at all four
vertices and the normalized continuous Wilson kinetic convolution on
each link. There are no spatial plaquettes in this graph. After Gauss
projection the complete physical space consists of class functions of
the holonomy, with orthonormal SU(2) characters

    chi_n(theta)=sin((n+1)theta)/sin(theta), n>=0,
    dHaar_class(theta)=(2/pi)sin^2(theta)dtheta.

No discrete subgroup or representation truncation defines the model.
For beta>0 put c_n=I_(n+1)(beta)/I_1(beta). The actual normalized
one-step physical transfer has eigenvalue c_n^4, with one physical
character state per n. Accordingly there is NO additional(n+1)^2
degeneracy in this gauge-invariant trace. The vacuum n=0 has eigenvalue1.
There is one electric center involution, acting by(-1)^n; this is not
the eight-sector spatial torus of the original four-dimensional task.

For an even N=2m, let p=4N and choose holonomy nodes
theta_1=pi/3, theta_2=2pi/3 with weights1/2,1/2. They are a full center
pair. Their character values are exactly

    chi_n(pi/3)=1,1,0,-1,-1,0,...,
    chi_n(2pi/3)=(-1)^n chi_n(pi/3).

Thus define the convergent, actual continuous-Haar spectral sums

    h=sum_n chi_n^2 c_n^p,       j=sum_n chi_n^2 c_n^(2p),
    Z=sum_n c_n^p,              Z2=sum_n c_n^(2p).

The center-averaged empirical feature covariance has one nonzero
eigenvalue in each parity sector:

    gamma_even=sum_(n even) chi_n^2 c_n^p/h,
    gamma_odd =sum_(n odd)  chi_n^2 c_n^p/h.

Its second neutral eigenvalue is zero, but the actual higher neutral
states have not been deleted: their full residual is paid below. TC4
gives

    R=gamma_even^2+gamma_odd^2-2j/(Z h)+Z2/Z^2,
    q_physical <= (gamma_odd+sqrt(R))/(gamma_even-sqrt(R))

when the denominator is positive. The original full Gauss space and
every n>=0 are included.

## 2. Rigorous Bessel intervals, without floating Bessel calls

All arithmetic used for acceptance consists of Python Fraction,
integer factorial, integer square root, and directed rounding to the
fixed grid10^(-90). Each operation is rounded outward. Floating-point
conversion is used only for explicitly labeled display midpoints.

For integer nu>=1 the positive series is

    I_nu(beta)=sum_(k>=0) (beta/2)^(2k+nu)/(k!(k+nu)!).

After term k, the next-term ratio is

    r_k=(beta/2)^2/((k+1)(k+nu+1)).

These ratios decrease. Once r_k<1, the entire omitted positive tail
is at most t_(k+1)/(1-r_k). The code bounds t_(k+1) from above by its
outward interval and stops only when this remainder is below10^(-75).
This is a target for the series remainder; accumulated rounding width
is separately retained in the interval, not assumed to equal that target.
The lower partial sum and upper partial sum plus geometric remainder
therefore enclose the exact Bessel value. Every value and stopping ratio
is preserved in SU2-INTERVALS.json.

The representation tail is independent of a floating special function.
Termwise comparison of the I_(n+1) and I_1 positive series gives

    c_n <= (beta/2)^n/(n+1)! =: a_n.

Indeed the kth coefficient ratio, after removing(beta/2)^n, is
(k+1)!/(k+n+1)!<=1/(n+1)!. For a cutoff M with beta/2<M+3, the
remaining a_n ratios are at most(beta/2)/(M+3). Hence

    sum_(n>M) c_n^p
      <= a_(M+1)^p/[1-((beta/2)/(M+3))^p].

Since chi_n(pi/3)^2<=1, this pays all h and j tails as well. Using the
whole tail bound for each parity separately is conservative and legal.
The reported cutoffs range from32 to88, and every higher character is
covered by this analytic tail. All retained n>=2 are also interval-checked
to have c_n<c_1, and the decreasing tail bound lies below c_1. Therefore
the independently stated exact nonvacuum norm is rigorously c_1^p;
an unverified all-order Bessel monotonicity claim is not needed.

## 3. Independent direct Hilbert--Schmidt residual

The code does not merely substitute into TC4's formula. In the full
character basis its center-averaged covariance entries are

    (C_w)_(nm)=1_(n=m mod2) chi_n chi_m c_n^(p/2)c_m^(p/2)/h,
    C_(nm)=1_(n=m)c_n^p/Z.

It independently sums the nonnegative squared matrix entries up to M:

    sum_(n<=M) [chi_n^2 c_n^p/h-c_n^p/Z]^2
      +2 sum_(n<m<=M,n=m mod2) chi_n^2 chi_m^2 c_n^p c_m^p/h^2.

Let T_p and T_2p be the analytic representation-tail upper bounds.
The omitted trace mass of C_w is at most eta=T_p/h. Its squared-norm
mass outside the retained matrix square is at most2eta, since each
parity block is rank one with total trace at most1. By
(a-b)^2<=2a^2+2b^2, a safe omitted residual bound is

    4 T_p/h + 2 T_2p/Z^2.

Lower endpoint denominators are used when enclosing this expression.
The direct positive-sum interval and the two-circumference interval
intersect in all tests. Their intersection supplies the final R box.
A negative residual upper endpoint is rejected. Clamping a negative
LOWER endpoint to zero uses the proved squared-norm nonnegativity and
does not repair an inconsistent upper bound. Square roots are enclosed
by integer-square comparisons on the same decimal grid.

## 4. Results and exact interpretation

The main requested comparison keeps N=2, hence p=8:

| beta | two-node certificate, approximate display | actual full norm, approximate display | result |
|---|---:|---:|---|
|1|0.000011078821613|0.000011078813275|certified below1|
|4|0.035456467780|0.035160635819|certified below1|
|8|0.231895454609|0.202921983991|certified below1|
|16|0.881127302478|0.461294466831|certified below1|
|32|3.842615194262|0.683245944059|not certified by these two nodes|

The table is for reading; the exact rational decimal interval endpoints
used for acceptance are in SU2-INTERVALS.json. At beta32 the two-node
gate fails while the independently enclosed full norm is below1. This
is a failure of this finite representation to certify the short-time
norm, not evidence of a gapless rotor.

Two explicitly longer-time sensitivity controls also pass:
beta16,N4 gives an upper certificate about0.24478647; beta32,N8 gives
about0.25198213. The latter full norm is about0.21792560. Changing N
changes physical block time; these are not presented as the same-time
refinement sequence or as a four-dimensional weak-coupling estimate.

The final replay performs253 rigorous Bessel enclosures using13,393
retained positive terms, seven physical block tests, and385 finite
representation-order comparisons in addition to analytic infinite tails.
These counts are numerical verification operations, not ETD events or
independent four-dimensional configurations.

## 5. Reproduction, review and limits

```bash
python research/convergence-airy-gccr-20261206/etd36-low-energy-residual-20261208/thermal_checks/rigorous_su2_intervals.py > research/convergence-airy-gccr-20261206/etd36-low-energy-residual-20261208/thermal_checks/rigorous_su2_intervals.log 2>&1
```

The final command exited0. The script is the complete executable;
SU2-INTERVALS.json contains the actual full intervals and inputs;
the .log file is actual stdout. SHA256SUMS covers the frozen artifacts.

REVIEW-TC1-TC5.md gives the cold proof checks, including the exact TC5
Mehler prefactor, real mode count, shell bound, continuum coefficient,
zero-mode convention and ordered spatial limit. These reviews remain
same-model. Optional sixteen-state controls, additional matrix-log
numerics and Gaussian quadrature were not implemented; none is claimed.
The source theorems are the root TC1--TC5 files, whose mathematical
identities are checked directly here. No new external-paper claim or
new primary-source research event is asserted by this verification.

The actual original four-dimensional Wilson thermal kernel, full spatial
interactions, rigorous kernel integration at refinement scale and uniform
nonvacuum spectral margin are still not supplied by this tiny continuous
control. No Lean or external independent model review is claimed.
