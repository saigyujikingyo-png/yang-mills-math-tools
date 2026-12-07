# TS1–TS3 handoff

Three new genuine ETD events completed at frozen base46e71df7fa4911b84a6ff346eccd738662285e98. Triggers precede source lookups; EVENT-LEDGER.json and SOURCES.json document actual scopes. Existing full-slice SF1/ETD16/HS2 results were inspected and deliberately not recounted.

## Main mathematical return

The smallest transverse extension is two parallel private U2 links separated along direction1, with all eleven incident original Wilson faces retained. At fixed exterior it is exactly

    int exp[a·u+b·v+(-1)^m beta u·Ov]du dv, |a|,|b|<=5beta.

One-neighbour integration produces `exp(a·u) Z4(|b+beta Oᵀu|)`, not an even or Haar field. Both-link integration yields the full-spin angular kernel `Σ_d d c_d(beta)c_d(|a|)c_d(|b|)(-1)^{m(d-1)}U_(d-1)(c)`, with transported angle `c=a·Ob/(|a||b|)`. Orthogonal staples balance locally. Coherent original exterior has the certified local biases0.470584854267667... atbeta1 and0.997801622969814... atbeta4; high-beta ratio is `(7/3)^(3/2)e^(-2beta)(1+O(1/beta))`.

The outside mark scalar is explicit: with d the outside class odds and p the local pair bias, the actual joined result is `(E_Q d+E_Q p)/(1+E_Q dp)`, whereQ contains both Bessel normalizers and actual pair even mass. Arbitrary internal source inserts its two true conditional expectations into the outside scalars. A local face flip cannot stand for an entire global twist sheet.

Actual exterior control reduces to two weighted harmonic families M_d,N_d, not just a staple dipole. A positive angular-carrier countercontrol has exactEc=0 butb>0.0016. The all-d tail is bounded uniformly in the field magnitudes/angles byTS2 Eq4, allowing a finite moment certificate while retaining the actual mass denominator. No original-Wilson moment smallness is proved.

## Checks and review

- checks.py:107 exact rational assertions, complete Bessel/representation tails; displayed decimal intervals are rounded outward.
- geometry_checks.py:1203 exact rational assertions, actual4^4 face incidence/action under24 nonabelian rational retained boundaries and16 pair choices, both marks.
- diagnostics.py:independent80-digit positive1D Haar quadrature, explicitly numerical diagnostic, confirms finite values and saddleprefactor trend.
- reviews/REVIEW-MM.md: separate-task cold review of rootMM1–MM3, PASS, with3 byte-identical check replays. This addszeroevents.

Own proofs remain PROVED-DRAFT pending root cold review. No external Fable/Neon execution, production Monte Carlo or Lean. PhysicalP1/P2/P3 and continuum mass gap OPEN. The angular control is not a nonabelian phase discriminator: U1 has analogous conditional convolution/center parity.
