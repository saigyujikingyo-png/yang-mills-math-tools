# DC02 gate: odd electric-center flux does not force dense local recoupling frustration

2026-12-06. Follow-up audit of the proposed bridge from spatial odd-center sectors to H1 high-frustration recoupling sectors. The statements below distinguish an exact kinematic counterexample from the still-open dynamical cost of that state.

## 1. Verdict

The implication

    nontrivial electric-center character
       => every state/layer is in a high local frustration sector
       => a positive density of the previously counted negative four-cycles

is false at its first substantive step. A single noncontractible fundamental Wilson loop is a nonzero, gauge-invariant, center-odd state with only two nontrivial incident representations at each occupied vertex and no local intertwiner multiplicity. Its occupied-vertex density in an L^3 periodic lattice is L^-2.

This does not say that the state is a low-energy mode or is invariant under magnetic multiplication. Those are precisely dynamical questions that cannot be replaced by the center-parity argument. The counterexample invalidates a proposed universal label-space inclusion, not the Yang--Mills mass-gap claim or every possible quantitative H1 mechanism.

## 2. Explicit periodic 2^3 construction

Use the standard three-dimensional periodic lattice with sites `x in (Z/LZ)^3` and independent positive-direction links `U_i(x)`. There are `3 L^3` such links. At L=2, positive links in opposite locations connect the same pair of vertices but are **independent parallel bonds**. They must not be identified as inverse variables; doing that would collapse the noncontractible two-link cycle into a backtrack and change the lattice.

At transverse coordinates `(x_2,x_3)=(0,0)`, define

    H_x(U)=U_1(0,0,0) U_1(1,0,0) ... U_1(L-1,0,0),
    Phi_x(U)=chi_(1/2)(H_x(U))=Tr(H_x(U)).

For L=2 this uses exactly the two independent links

    U_1(0,0,0), U_1(1,0,0).

All other 22 links carry spin zero. Under a periodic local gauge transformation, the product H_x transforms by conjugation at its base point, so Phi_x is gauge invariant.

Let C_x multiply by -I all positive x-direction links crossing the cut `x_1=L-1`. Every spatial Wilson plaquette contains zero or two such links, including on the L=2 lattice. Thus this is the genuine global Z2 center symmetry, not a local gauge transformation. The winding loop meets the cut once, so

    Phi_x(C_x U)=-Phi_x(U),
    Phi_x(C_y U)=Phi_x(U),
    Phi_x(C_z U)=Phi_x(U).

Its electric-center character is therefore `(-,+,+)`. The general flux-sector construction is standard; a primary reference is G. 't Hooft, *A property of electric and magnetic flux in non-Abelian gauge theories*, Nuclear Physics B 153 (1979), 141-160, https://doi.org/10.1016/0550-3213(79)90595-9 . The finite-lattice transformation above is checked directly and does not require a conclusion from that paper.

### Haar normalization and physical-source interpretation

The product of independent Haar SU(2) link matrices is Haar. Character orthogonality gives exactly

    integral |Phi_x|^2 dHaar = 1,
    integral Phi_x dHaar = 0.

At each occupied vertex the six incident representations are

    (1/2,1/2,0,0,0,0),

whose singlet multiplicity is one. Any valid trivalent resolution carries only spin 0 and 1/2 and has vertices of type `(1/2,1/2,0)` or `(0,0,0)`. There is no forced `(1/2,1/2,1)` junction or higher local multiplicity.

For a finite positive Wilson transfer with unique normalized positive Perron vector psi_0, center symmetry makes psi_0 center-even. Consequently

    w_x = Phi_x/psi_0

is a unit centered source in `L2(pi)`, `pi=psi_0^2 dHaar`, and is center-odd. This transports the counterexample into the actual physical Perron Hilbert space. It does not assert that w_x is an eigenfunction of the full normalized transfer.

The bare electric operator does satisfy the exact identity

    K Phi_x = [I_2(beta)/I_1(beta)]^L Phi_x,

because L links carry the fundamental representation. Magnetic multiplication generates additional states, so this electric eigenvalue cannot be used as the full transfer's excitation energy.

## 3. What this rules out about frustration density

For general L, the loop has L occupied vertices out of L^3. Thus its nontrivial-representation density is exactly L^-2, and its high-multiplicity-junction density is zero. A bounded-radius neighborhood of the line occupies only order L sites, with a radius-dependent constant. Center parity alone cannot force volume-filling local frustration.

The previously reproduced tetrahedral negative-four-cycle sectors had spoke spins `(1/2,1/2,1)` or `(1,1,1)`. A half-integer winding flux does not force either pattern. As an additional local illustration, the fixed-spoke sector `(1/2,1/2,0)` reduces, after suppressing trivial/bivalent edges, to a two-terminal theta network with the paired positive recoupling structure already audited. Direct exact enumeration through `j_max=3` gives 12 states, 16 undirected edges, 5 positive four-cycles and zero negative four-cycles. The zero-spoke reduction, rather than the finite enumeration alone, explains why this is not the earlier frustrated sector.

Care is needed with definitions: a simple basis state can still be adjacent, under magnetic multiplication, to states participating in frustrated loops. The counterexample concerns a claim that its **own local representation labels** or every transfer layer must already lie in the high-frustration class. It does not preclude a genuinely dynamical statement that evolution forces sufficiently weighted access to that class.

## 4. A corrected acceptance target

Let Q_- be the projector onto a specified nontrivial electric-center sector, and O a proposed high-frustration projector commuting with Q_-. There is a nonzero low-complexity component

    (I-O) Q_-.

It contains the winding-loop state for any O defined by the claimed mandatory high local labels. A proof must control this component and its coupling to O, rather than declare it empty.

One concrete conditional criterion is a **dissipation plus observability** estimate. Work in the Haar physical Hilbert space with

    P_0=T/ell_0,

unitarily equivalent to the true Perron Markov transfer. On the odd-center sector, suppose the original dynamics yields

    I-P_0^2 >= delta O,

and, for the required coarse physical time b,

    sum_(k=0)^(b-1) ||O P_0^k v||^2 >= kappa ||v||^2
    for every v in ran(Q_-).

Then the exact telescoping identity

    ||v||^2-||P_0^b v||^2
      =sum_(k=0)^(b-1) <P_0^k v,(I-P_0^2)P_0^k v>

implies

    ||P_0^b Q_-||^2 <= 1-delta kappa.

This criterion includes the low-complexity winding-loop input and does not assume that every intermediate state is high-frustration. It is not yet proved for Wilson theory: delta, kappa, the source norm and their lattice-spacing/volume dependence must be established from the dynamics. In a signed representation basis the sum is a Hilbert-norm observability quantity, not an already justified classical probability of visiting a label set.

Alternatively, retain the low-frustration odd subspace explicitly in the GCCR Schur block and estimate its diagonal transfer and cross terms relative to the same physical Perron root. Neither a negative-cycle count nor absolute suppression against a positive shadow pays that retained block automatically.

## 5. Magnetic normalization: the new formula can agree with the existing code

Let

    h_p=Re Tr(U_p)/2,
    W_h=sum_p h_p,
    W_true=sum_p Re Tr(U_p)=2 W_h.

Then the proposed convention

    T=exp(beta W_true/4) K exp(beta W_true/4)

equals `M K M` with `M=exp(beta W_h/2)` and has the same nonzero spectrum as

    K^(1/2) exp(beta W_h) K^(1/2).

This is the normalization used by the existing tetrahedral diagnostic programs, whose variable W is W_h. There is no extra factor of two to insert into those exponentials. If W_true were instead defined as the sum of half-traces, the proposed `/4` convention would change the magnetic coupling and would need correction. The definition must be pinned before comparing data.

## 6. Exact j_max=4--6 dimensions and realistic computation scope

The complete K4 basis has one invariant tensor per admissible trivalent vertex. With doubled spins `(a,b,c,x,y,z)` on `(01,12,02,03,13,23)`, its dimension is the exact count of all labels obeying

    (a,c,x), (a,b,y), (b,c,z), (x,y,z) admissible,
    every label between 0 and N=2 j_max.

The script counts the intersection of the two allowed z-fusion intervals without constructing matrices.

| j_max | Complete K4 dimension | One dense float64 matrix | Numeric CSR storage upper bound, 64-bit indices |
|---:|---:|---:|---:|
| 1 | 47 | 17,672 bytes | 24,448 bytes |
| 2 | 570 | 2,599,200 bytes | 296,408 bytes |
| 3 | 3,418 | 93,461,792 bytes | 1,777,368 bytes |
| 4 | 13,691 | 1,499,547,848 bytes | 7,119,328 bytes |
| 5 | 42,393 | 14,377,331,592 bytes | 22,044,368 bytes |
| 6 | 109,900 | 96,624,080,000 bytes | 57,148,008 bytes |

The sparse bound uses at most four faces times eight fundamental fusion moves per row. It accounts only for numeric values and indices, not symbolic objects, construction overhead or eigensolver workspaces. Dense exponential/eigenvector methods require several dense arrays, not just the single array shown. A sensible larger diagnostic must therefore use sparse/matrix-free propagation and carefully controlled numerical residuals.

No large matrix or j_max=4--6 eigensolve was executed for this follow-up. Exact dimension counts and center-parity checks ran in the supplied standard-library script. The earlier 47- and 570-dimensional numerical runs remain labelled as uncontrolled finite magnetic cutoffs.

A raw calculation of

    exp(beta Pi_N W_h Pi_N)

omits paths that leave and return to the spin cutoff and is not the compression of the full magnetic exponential. Even a numerically accurate eigenvalue of that finite matrix cannot trigger a no-go conclusion for the full H1 physical mechanism. To make a rigorous comparison one needs a bound on the electric tail, the omitted magnetic paths, and the vacuum/first-excitation enclosures for the same full operator. Finite-cutoff worsening of a relative gap is a diagnostic of the proposed mechanism, not a theorem about the continuum theory.

## 7. A scale-count consistency check for fixed-factor blocking

This is a check on the claimed RG bookkeeping, not a nonperturbative RG proof. Suppose each blocking step enlarges lengths by a fixed factor s>1 and the ultraviolet coupling follows

    mu dg/dmu=-b_0 g^3+O(g^5), b_0>0.

Writing u=g^-2 gives

    d u/d log(mu)=2b_0+O(1/u).

Already to move from g_UV tending to zero to a fixed, still perturbatively small reference coupling requires

    k=(u_UV-u_ref)/(2b_0 log s)+O(log u_UV)
      =Theta(g_UV^-2).

Thus `k=O(log(1/g_UV^2))` cannot count all fixed-factor physical blocking steps to a fixed infrared/reference scale under the same asymptotic-freedom premise. It may count some other algorithmic depth, or use step sizes whose physical factors grow; in that case that definition and the total accumulated logarithmic scale must be supplied. No extrapolation of the one-loop equation through strong coupling is needed for this mismatch: the fixed perturbative reference scale already costs order g_UV^-2 steps.

A primary source for the ultraviolet beta-function behavior is Gross and Wilczek, *Ultraviolet Behavior of Non-Abelian Gauge Theories*, Phys. Rev. Lett. 30 (1973), 1343, https://doi.org/10.1103/PhysRevLett.30.1343 .

## 8. Executed checks and limits

Run from this directory:

```sh
python -I -B odd_flux_and_cutoff_checks.py > DC02-ODD-FLUX-CHECKS.json
```

Only the Python standard library is required. The recorded run took 0.020 seconds. It verifies the genuine center action on every plaquette of the periodic L=2,3,4,5 lattices; the winding-loop characters; the six incident spins and exact singlet multiplicity at each vertex; and the complete K4 dimension counts through j_max=6. Every reported character, multiplicity and dimension is computed with exact integers; the runtime is a floating-point wall-clock measurement.

The separate optional local-sector calibration uses the existing exact 3j/CG reconstruction and requires SymPy:

```sh
python -I -B dc02_minimal_local_sector.py > DC02-MINIMAL-LOCAL-SECTOR.json
```

Its spin cutoff is j_max=3 and its arithmetic is exact symbolic arithmetic. It supplements the global center-parity construction; the latter has no spin-truncation uncertainty.

The Haar norm, Perron-source transport, normalization identity, observability implication and scale-count argument are analytic statements with the explicit hypotheses above. The program does not simulate the Wilson measure, establish a low-energy eigenmode, or assert invariance of the simple line under the magnetic transfer.
