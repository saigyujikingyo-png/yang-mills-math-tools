# TS3 — Paid exterior odds and all-spin staple harmonics

Base 46e71df7fa4911b84a6ff346eccd738662285e98. PROVED-DRAFT exact assembly; original common-law smallness remains OPEN.

## Trigger and primary reading

TS2 identifies exact orthogonal-staple local balance, but two obstacles remain: the rest of a global twist sheet carries C_m(R), and vanishing average fundamental alignment kills only one half-integer representation. TS3-TRIGGER.json was saved first. We then read Lüscher–Weisz, hep-lat/0108014v1, §§3.2–3.3, Eqs. (3.6)–(3.9), and §3.4. The important operation is conditional sublattice integration with the boundary-dependent Z_sub kept, followed by the original outer expectation. Their hierarchical identity is exact; the conjectural confinement behavior of thin sublattices in §3.4 is not imported as a theorem. This is a new read of those passages, not a new count for earlier retrieval of the abstract.

## TS3.1 Exact exterior/local odds join

Use the eleven-face pair with a chosen shared-face sign as in TS2. Suppose the actual two sectors have exactly

    Z_m^global=int W(R) C_m(R) Z_m^pair(R) dR,           (1)

where W>=0 is the common prescribed exterior source, C_m>0 contains every remaining action/label factor, and dR is the original retained Haar/label law. No source or outside marked plaquette is discarded. Set

    S=Z4(kappa)Z4(h1)Z4(h2),  Z_m^pair=S[E+(-1)^m O],
    A=(C_0+C_1)/2,  d=(C_0-C_1)/(C_0+C_1),  p=O/E.

With the explicitly normalized common carrier

    dQ= W A S E dR / int W A S E dR,

one has the exact scalar identity

    b_global = [E_Q d+E_Q p]/[1+E_Q(dp)].                (2)

It is NOT in general E_Q p. The denominator is strictly positive because |d|,|p|<1. At each fixed R the same identity is the usual odds addition (d+p)/(1+dp); the actual integrated class-even law is the further tilt (1+dp)Q, so the two descriptions agree.

Consequences: exact orthogonal local staples p=0 leave b_global=E_Q d. Even if E_Q d=E_Q p=0, their correlation affects the mass denominator (and any robustness budget). A safe quantitative certificate is

    |b_global| <= (|E_Q d|+|E_Q p|)/(1-E_Q|dp|),         (3)

when its denominator is positive. The estimate can be sharpened by retaining the signed numerator of (2). These expectations must be evaluated under Q, not a product Haar or equally weighted boundary law.

For a common positive internal source W_R(u,v), define M_m(R)=E_pair,m W_R. Equation (1) remains exact with C_m replaced by C_m M_m and W moved outside only if it is genuinely exterior-measurable. This is a paid source adapter, not automatic source invariance: M_0/M_1 is a new actual scalar.

For the coherent frozen exterior and a complete twist sheet of A_sheet plaquettes containing the shared face, all other marked faces have trace 1. Their ratio is C_1/C_0=exp[-2 beta(A_sheet-1)], hence d=tanh[beta(A_sheet-1)]. Orthogonal local cancellation would not eliminate that exterior price. No claim is made about the probability of this boundary.

## TS3.2 A finite, all-spin actual-moment target

For moments it is useful to normalize the positive pre-even carrier

    dLambda = W A S dR / int W A S dR.

Put q_d(R)=c_d(kappa)c_d(h1)c_d(h2) and define

    M_d=E_Lambda[q_d U_(d-1)(c)],
    N_d=E_Lambda[d q_d U_(d-1)(c)].

Then, exactly,

    b_global = [sum_(d odd) d N_d + sum_(d even) d M_d]
               /[sum_(d odd) d M_d + sum_(d even) d N_d]. (4)

For either truncated numerator n_D or denominator e_D, the absolute all-spin remainder is <=delta_D(kappa) from TS2, if kappa is fixed; for varying kappa use E_Lambda delta_D(kappa). Thus, if e_D>delta,

    |b_global| <= (|n_D|+delta)/(e_D-delta).              (5)

There is no independence hypothesis on the outside links: M_d,N_d are genuine weighted moments. This gives a computable finite list plus an explicit infinite tail, and preserves a denominator that may be much smaller than its trivial-character term. It is conditional on obtaining those actual moments, not a proof of their smallness.

The tail is uniform over all staple magnitudes and angles. Its cutoff must grow with beta; no fixed low-spin width is claimed in the continuum limit. Actual source/marked outside moments N_d are as necessary as angular moments M_d.

## TS3.3 Exact obstruction to dipole-only closure

A positive angular-carrier control, not claimed to be the Wilson exterior law, already defeats a bound based only on E c=0. Take d=0, fixed kappa=1,h1=h2=5, and let Lambda put weights 1/3 at c=1 and 2/3 at c=-1/2. Then E c=0 and M_2=0, but

    E U_(d-1)(c)=[d+2 U_(d-1)(-1/2)]/3.

For even d>=4, U_(d-1)(-1/2) is one of {-1,0,1}, so this is >=(d-2)/3>0. All q_d are positive; hence the numerator of (4) is strictly positive despite the exact vanishing of its fundamental term. Rational Bessel/all-spin intervals certify b>0.0016 (value approximately 0.00167215204185048), above the 1/40000 budget despite the exactly zero fundamental moment. The example can be smoothed and made strictly positive in angle while preserving the zero first moment by a symmetric small adjustment; the strict bias survives.

A second useful calibration takes the SAME mean-zero weights directly under Q (the class-even carrier) at kappa=1,h1=h2=5. The resulting bias is (p(1)-2p(1/2))/3, which the exact intervals show is negative and bounded away from zero. This distinguishes the pre-even and class-even moment measures. Neither carrier is asserted typical or realized by original Wilson boundary sampling.

## Remaining actual gate

A valid next attack must supply the source- and label-correct weighted moments M_d,N_d, or an explicit symmetry/mixing mechanism that bounds their combination (4), after integrating a genuinely larger transverse region. Local orthogonality, ordinary dipole decorrelation, and normalized conditional mixing each omit a different part of the scalar. This chain closes only a finite original-law reduction and its adversarial checks. It does not solve physical P1/P2/P3, prove an SU(2)/U(1) phase difference, or control all spectral sectors.
