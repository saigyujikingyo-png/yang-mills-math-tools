# HS source-law and sidefield failure tickets

All tickets concern P1-POSITIVE-HEAT-NETWORK at frozen `7de8affd7c2d737a21c5365babd26f9e0e21b5d0`. Physical mass gap OPEN.

## HS-RAW-TO-COVARIANT — retained source must not be silently changed

- Failed inference: positivity, gauge invariance and global center neutrality imply the same long-circuit bound as a source-free ring.
- Existing obstruction, retained without recounting: 11/86 raw-source bias versus 1/256 source-free ring.
- New repair: an originally specified corrected local source on S has |b|<=product of complement biases; its four-cycle bias is 1/96. This is a different family when the original raw source crosses the marked seam.
- Source returned: GKSW background-defect covariance and dressing.
- Status: original all-source implication **REFUTED**, source-compatible sufficient theorem **PROVED-DRAFT**; required physical source coverage **OPEN**.

## HS-EVEN-POTENTIAL-SHARP — arbitrary even potentials do not yield free heat convolution

- Failed estimate: a shared-link chain with arbitrarily large even transverse fields can use the stronger free-series spectral bound without controlling those fields.
- New exact replacement: parity-cone contraction keeps every even factor and gives product q_i, independent of potential amplitude.
- Sharp control: even pinning exp[M(Re g)^2] approaches a two-antipode chain and saturates product tanh(b_i). This is a limit of genuine SU2 integrals, not a substitute law used in the proof.
- Status: stronger uniform free-series inference **REFUTED** in this class; exact positive product bound **PROVED-DRAFT**; genuinely private physical buffer **OPEN**.

## HS-FILTER-TO-CLASS — normalized forgetting does not balance class masses

- Failed inference: positive filter contraction through a thin actual Wilson chain removes its local center defect.
- Original conditional model: all external links I in a 4D private direction-2 chain produce four center-odd side staples, V=e^(4 beta Re g). The exact full-mode Perron calculation gives lim b_n=<f_odd,K f_odd>/<f_even,K f_even> >0. The global sheet's exterior class scalar is still retained and cannot be ignored.
- New repair: odds-injection recurrence p_i<=q_i(p_(i-1)+eta)/(1+p_(i-1)eta); target actual jointly weighted odd injection and the complementary class scalar, not all transverse oscillation.
- Exact finite calibration: full-SU2 two-local-field ring, beta=h=1, 32 complementary bonds, b>0.0554, omitted kernel tail <6.0272e-20.
- Status: automatic filtering-to-class implication **REFUTED**; nonlinear budget and Perron quotient **PROVED-DRAFT**; actual physical average/rate **OPEN**.
