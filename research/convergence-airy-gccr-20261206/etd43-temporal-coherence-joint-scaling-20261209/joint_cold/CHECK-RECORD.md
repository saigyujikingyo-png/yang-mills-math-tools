# JC1–JC3 execution record

Executed in this directory on2026-12-09:

```bash
python checks.py --output checks.json > checks.stdout.log 2> checks.stderr.log
```

Process exited0. Standard error is empty. Standard output reports PASS.
No generated value was substituted for a proof. This program is deterministic;
the root may perform a frozen replay, whose status belongs in the root ledger.

## Exact finite algebra

SymPy rational arithmetic verifies first transported score cancellation,
the full second score, the centered normalization constraint, the Hermite
orthogonality identities and the geometric complete-tail generating function.
In particular:

| Quantity | Exact result |
|---|---:|
| E f |0|
| E f² |1/4|
| E(g+f²/2) |0|
| E H |0|
| E H² |2721/10240|
| E H4² |120|
| E(H4/24)² |5/24|

These are exact polynomial identities under explicitly listed chi-square
moments. They are not a Lean-verified theorem about the Wilson model.

## Independent continuous Haar diagnostics

The program integrates the original radial Haar density, normalized by its
Bessel expression. It does not substitute the asymptotic score polynomials
into those numerical integrals.

| beta | beta²(1-plain affinity) | beta²(1-calibrated affinity) | beta⁴(1-transport affinity) |
|---:|---:|---:|---:|
|4|0.0212244522765|0.0225158214298|0.0183578371363|
|16|0.0309055153868|0.0268207374492|0.0319503642377|
|64|0.0312155146472|0.0262651591301|0.0329120655775|
|256|0.0312440601807|0.0260988919993|0.0331385834942|
|Proved limit|1/32=0.03125|5/192=0.0260416666667|2721/81920=0.03321533203125|

Seven triples were evaluated in total. Twenty radial inverse CDFs have a
maximum residual approximately5.26e-50. Their derivatives were also checked
against independent centered finite differences, with maximum relative
error below5.15e-16. Twenty-four independent Haar character integrals agree
with the Bessel character coefficients to approximately3.63e-71 absolute
error at70 decimal working precision.

These residuals are numerical observations, not certified error bars.

## Infinite-representation controls and joint geometry

576 evaluations satisfy the proved Bessel inequalities. Fifteen
finite-character heat comparisons include the analytic infinite-tail
formula from JC3. At beta128, the resulting complete sup-norm upper-bound
formulas evaluate to approximately0.021964,0.008027,0.002418 for
t=0.5,1,2 respectively. The mathematical inequality is exact; its decimal
evaluation is not outward-rounded interval arithmetic.

Four original-seed product examples use beta=log L. At L=256 the exact
radial integrals give negative log fidelity approximately116.1116 for the
plain Gaussian comparison and2.97545 after the cubic transport. At L=65536
these become approximately2.13223e6 and17679.97. The exact CDF transport's
fidelity is identically one by a change-of-variables proof; no numerical
vacuum has been inserted into that assertion.

No full four-dimensional spectrum, interaction Gibbs sample, external
independent model, or Lean kernel was run.
