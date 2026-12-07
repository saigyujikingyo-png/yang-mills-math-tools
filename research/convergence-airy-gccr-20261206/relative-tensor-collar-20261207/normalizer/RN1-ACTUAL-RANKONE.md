# RN1: an actual Wilson conditional with large common Fisher correction

Base cd345b45b030d20de2c8f64762bc9dc0a29a729c; 2026-12-07. Status PROVED-DRAFT (exact finite conditional), physical mass gap OPEN.

## Trigger and actual reading
ROT-FISHER bounds an absolute correction q=E_ref(G_beta(M)-1). Does integrating the actual shape, rather than testing a frozen bad tensor, force this correction to be small? Read Carlsson, Integrals over SU(N), arXiv:0802.3409v1, Section2 equations(1)-(6): normalized Haar generating functions and positive Bessel series; and DLMF10.32.2. Mechanism: perform the same finite Haar integral in its two lawful orders, retaining the normalizer. The source theorem is an integration tool, not a YM gap theorem.

## Exact model and scope
For beta>=0, take two SU2 variables x,y with probability Haar, one active reoriented Wilson pair exp(beta Re(x^-1 B y)), B=i sigma3. This is one active conditional plaquette/pair of an anisotropic Wilson model, with all other interactions set to zero. It is not a claim that this two-spin law is the unconditional isotropic4D marginal or that its beta-limit is the physical continuum. Sources are1 unless stated.

Put x=g,y=gC, C=c0+vec c. This triangular product-Haar change is exact. Then the exponent is -beta n(g).vec c, where n(g)=Ad_(g^-1)e3 is uniform on S2 under Haar. The ROT-FISHER tensor is rankone M=e3 (vec c)^T, up to the stated transpose convention; its norm is r=|vec c|.

Integrating g gives

G_beta(r)=sinh(beta r)/(beta r), with G_beta(0)=1.

Integrating C first instead is the original single SU2 heat-bath integral Z4(beta)=2I1(beta)/beta. Consequently

E_(C Haar) G_beta(r)=Z4(beta),
q_ref=Z4(beta)-1,
dmu_shape(C)=G_beta(r)dC/Z4(beta).

All of these are exact full-Haar identities. The opposite sign of the active pair sends M to -M, and G_beta(-M)=G_beta(M) for this rankone tensor. Both actual sector masses and shape marginals are identical, so r_sector=1 and the relative class free energy is0 at every beta, even while q_ref grows exponentially. This local sign is removable on the open pair; it is not a global magnetic twist.

## Actual shape concentration, rather than a worst frozen background
The S3 geodesic cap of radius (1+beta)^(-1/2) yields

Z4(beta)>=exp(beta-1/2)/(6pi(1+beta)^(3/2)).

For any fixed0<=r0<1, G_beta(r)<=exp(beta r), hence

mu_shape(r<=r0)<=6pi exp(1/2)(1+beta)^(3/2) exp[-beta(1-r0)].

Thus the actual shape concentrates at r=1; it does not spend most of its mass at a small Fisher tensor. Also

E_mu_shape G_beta-1=E_Haar G_beta^2/Z4(beta)-1>=Z4(beta)-1.

An absolute correction under the tilted law is at least as bad. This rules out an automatic implication from exact shape integration to a small absolute correction, within this actual admissible finite model. It does not rule out a particular useful reference in the physical theory.

## Source control and return to the gate
Any retained positive W(C) common to both signs preserves the pointwise equality of the G factors and therefore exact equality of the two source masses. A source involving g can break that cancellation and must remain inside the g integral. Replacing the two equal large corrections by two separate absolute errors loses a cancellation already available before any expansion.

RN1 returns a precise no-go for the absolute-correction shortcut and an exact relative calibration. The next obstacle is frame dependence: this open pair can be made B=I by an exact endpoint frame change, after which the common-rotation correction is identically1. RN2 will determine which such frame changes are legitimate with sources and what survives on closed loops.
