"""Independent checks for the finite-circle and continuum spectral calculations."""

import math
import unittest
from fractions import Fraction

import numpy as np
from scipy.integrate import quad
from sympy import Matrix

from scalar.matched_analysis import midpoint_moments, thermal_ratio
from scalar.layer_residual import first_failure, green
from scalar.local_scale import localization_bound, sinc, triangular_probability
from scalar.plaquette_surface import (
    character_tail, flux_quotient, missing_flux_multiplicities, overlap_at_eight,
    simultaneous_flux_faces, surface_topology,
)
from scalar.strong_layers import check_coverings, fused_component_sizes, vacuum_overlap_bound
from scalar.ward_blocks import block_mass, trace_example, trace_example_partial, weighted_term, wilson_free_energy
from scalar.ward_pair import calibrated_ratio, rank_determinant


class PhysicalBlocks(unittest.TestCase):
    def test_strong_plaquette_layers_and_holonomy_marginals(self):
        for length in (4, 6):
            layers = check_coverings(length)
            self.assertEqual([len(layer) for layer in layers], [3 * length**3 // 4] * 4)
            self.assertEqual(sum(fused_component_sizes(layers, 0, 1)), 2 * len(layers[0]))
            for right in range(4):
                retained = {edge for (_, axes), face in layers[right].items()
                            if axes == (0, 1) for edge in face}
                for left in range(4):
                    if left != right:
                        self.assertTrue(all(set(face) - retained for face in layers[left].values()))
        self.assertAlmostEqual(vacuum_overlap_bound(8, 8), float(Fraction(4, 5)**64))

    def test_surface_genus_and_character_tail(self):
        length = 4
        layers = check_coverings(length)
        for first in range(4):
            for second in range(first + 1, 4):
                self.assertEqual(surface_topology(layers, first, second, length), (64, 192, 96, 17))
        partial = sum(Fraction(1, d**32) for d in range(2, 31))
        self.assertGreater(character_tail(4), partial + Fraction(1, 30**31 * 31))
        self.assertLess(overlap_at_eight(8), Fraction(62, 10**39))

    def test_missing_flux_rayleigh_difference(self):
        volume = 64
        exponent = volume // 2
        casimir_tail = Fraction(1, 2**(exponent - 2)) * (1 + Fraction(2, exponent - 3))
        error = 4 * character_tail(4) + Fraction(3 * volume, 4) * casimir_tail
        self.assertLess(error, Fraction(5, 10**8))
        z = 1 + Fraction(1, 2**320)
        m1 = 3 * (z - 1) / z
        norm = (2 - 1 / z) / 4
        average = m1 / 4
        bulk = m1 / 8
        on_edge = bulk + (2 - 8 * norm) / 8
        raw = 2 * (1 - norm) / norm - 4 * (on_edge / norm - average)
        raw -= (3 * volume - 4) * (bulk / norm - average)
        closed = 6 - (4 * (z - 1) + Fraction(3 * volume, 4) * m1) / (2 * z - 1)
        self.assertEqual(raw, closed)

    def test_missing_flux_classes_and_cylinder_integral(self):
        layers = check_coverings(4)
        for i in range(4):
            for j in range(i + 1, 4):
                self.assertEqual(missing_flux_multiplicities(layers, i, j), (0, {1: 32, 2: 32}))
        # Integrate two cut boundary holonomies with the normalized SU(2) Haar weight.
        x, quadrature = np.polynomial.legendre.leggauss(64)
        theta = math.pi * (x + 1) / 2
        haar, loop = quadrature * np.sin(theta)**2, np.cos(theta)
        chars = np.outer(2 * loop, 2 * loop)
        cylinder = 1 + (1 / 8)**4 * chars
        complement = 1 + 2**(-32) * (1 / 8)**92 * chars
        value = np.sum(cylinder * complement * np.outer(haar * loop, haar * loop))
        self.assertAlmostEqual(value, 1 / (4 * 8**4), places=14)

    def test_positive_density_independent_missing_fluxes(self):
        for dimension in range(1, 17):
            exact = sum((d**2 - 1) * d for d in range(1, 2 * dimension, 2))
            self.assertEqual(exact, 2 * dimension**2 * (dimension**2 - 1))
        for length in (4, 8):
            layers = check_coverings(length)
            added = simultaneous_flux_faces(length)
            rank, counts = flux_quotient(layers, 0, 1, added)
            self.assertEqual(rank, 3 * length**3 // 2 - 1 + len(added))
            self.assertEqual(len(added), length**3 // 8)
            self.assertEqual(counts[0], 0)
            vertices = []
            for root, _ in added:
                x, y, z = root
                vertices.extend((x, (y + dy) % length, (z + dz) % length)
                                for dy in (0, 1) for dz in (0, 1))
            self.assertEqual(len(set(vertices)), len(vertices))

    def test_causal_volume_and_localization_constants(self):
        ball = 4 * math.pi / 3
        prefactor = ball**2 / (2 * math.pi)**3
        self.assertAlmostEqual((4 / 3) * prefactor * 8 * (2 * math.pi), 128 / 27)
        for scale in (0.25, 0.5, 1.0, 2.0):
            averaged, _ = quad(lambda t: (1 + t)**3, 0, scale)
            du = 0.25
            expected = 3 * prefactor * averaged / scale**2 * (du / sinc(scale * du / 2))**2
            self.assertAlmostEqual(localization_bound(du, scale), expected)
        self.assertLess(localization_bound(0.75), 0.5)
        self.assertEqual(localization_bound(2 * math.pi), 1.0)

    def test_compact_massless_triangular_probe(self):
        # Independently integrate to finite frequency, bounding the discarded tail.
        end = 80 * math.pi
        norm, _ = quad(lambda p: p * sinc(p / 2)**4, 0, end,
                       points=np.arange(2 * math.pi, end, 2 * math.pi))
        self.assertLess(norm, 4 * math.log(2))
        self.assertLess(4 * math.log(2) - norm, 8 / end**2)
        for du in (0.01, 0.1, 0.5, 1.0):
            leading = du**2 / (32 * math.log(2))
            actual = triangular_probability(du)
            self.assertLessEqual(actual, leading)
            self.assertGreaterEqual(actual, leading * (1 - (du / 4)**2 / 6)**4)
            self.assertLess(actual, localization_bound(du))

    def test_one_transition_on_periodic_ring(self):
        for period in (8,12,16):
            for x in (Fraction(1,2),Fraction(3,4),Fraction(7,8)):
                c=[x**n+x**(period-n) for n in range(period//2+1)]
                d=[v-w for v,w in zip(c,c[1:])]
                for n in range(len(d)-1):
                    self.assertEqual(d[n+1]/d[n],thermal_ratio(period,n,x))
                y=x+1/x-2
                self.assertEqual(list(midpoint_moments(d)),[d[-1]*y**i for i in range(3)])

    def test_exact_thermal_trace_multiple_spins(self):
        lam=np.array([1.,.87,.39,.14])
        obs=np.array([[[.3,1.,0.,-.25],[1.,.1,.41,.15],[0.,.41,-.3,.19],[-.25,.15,.19,.4]],
                      [[0.,-.1,.39,.5],[-.1,.5,-.23,.2],[.39,-.23,.3,.7],[.5,.2,.7,-.2]]])
        period=8
        z=np.sum(lam**period)
        c=np.array([[np.trace(np.diag(lam**(period-n))@v@np.diag(lam**n)@w)/z
                    for v in obs for w in obs] for n in range(5)])
        d=c[:-1]-c[1:]
        moments=midpoint_moments(d.T).reshape(2,2,3)
        direct=np.zeros_like(moments)
        for i in range(len(lam)):
            for j in range(i+1,len(lam)):
                x=lam[j]/lam[i]
                mass=lam[i]**period*x**3*(1-x)**2/z
                y=x+1/x-2
                pair=np.outer(obs[:,i,j],obs[:,i,j])
                for k in range(3):
                    direct[:,:,k]+=mass*y**k*pair
        np.testing.assert_allclose(direct,moments,atol=4e-15)

    def test_circle_kinematic_ceilings(self):
        for period in (8,12):
            for n in range(1,period//2-1):
                values=[thermal_ratio(period,n,x) for x in np.linspace(0,1,301)]
                self.assertTrue(np.all(np.diff(values)>0))
        self.assertEqual(thermal_ratio(8,1,Fraction(1,2)),Fraction(14,31))
        self.assertEqual(thermal_ratio(8,2,Fraction(1,2)),Fraction(2,7))

    def test_positive_kernel_and_ward_majorant(self):
        for k in (0.,.5,1.7):
            for h in (.3,1.):
                slope=math.sinh(k*h)/(k*h) if k else 1.
                for s in (1.,1.4,3.1):
                    w=math.sqrt(k*k+s)
                    total=sum(weighted_term(j,w,k,h) for j in range(1,1500))
                    self.assertAlmostEqual(total,1/block_mass(s,k,h),places=11)
                    self.assertGreaterEqual(float(block_mass(s,k,h)),s*slope-1e-14)
                self.assertAlmostEqual(block_mass(1e-15,k,h)/1e-15,slope,places=12)

    def test_boosted_stress_tensor(self):
        eta=np.diag([1.,-1.,-1.,-1.])
        for k,s in ((.6,.01),(1.3,2.),(.02,3.)):
            omega=math.sqrt(k*k+s)
            boost=np.eye(4)
            boost[0,0]=boost[3,3]=omega/math.sqrt(s)
            boost[0,3]=boost[3,0]=k/math.sqrt(s)
            unit=np.diag([0.,-1/3,-1/3,-1/3])
            tensor=boost@unit@boost.T
            np.testing.assert_allclose(np.trace(eta@tensor),1.,atol=1e-14)
            self.assertAlmostEqual(tensor[0,0],-k*k/(3*s),places=10)
            shear=np.diag([0.,1.,-2.,1.])
            boosted=boost@shear@boost.T
            self.assertAlmostEqual(np.trace(eta@boosted),0.,places=11)
            self.assertGreaterEqual(tensor[0,0]**2+boosted[0,0]**2,k**4/(9*s**2)-1e-10)

    def test_little_group_on_nonzero_null_cone(self):
        eta=np.diag([1.,-1.,-1.,-1.])
        p=np.array([1.,0.,0.,1.])
        # Impose two null rotations and a transverse rotation on symmetric contravariant tensors.
        def boost(axis):
            m=np.zeros((4,4)); m[0,axis]=m[axis,0]=1.
            return m
        def rotation(i,j):
            m=np.zeros((4,4)); m[i,j]=1.; m[j,i]=-1.
            return m
        generators=(rotation(1,2),boost(1)-rotation(1,3),boost(2)-rotation(2,3))
        for g in generators:
            np.testing.assert_allclose(g@p,0)
        cols=[]
        for i in range(4):
            for j in range(i,4):
                b=np.zeros((4,4)); b[i,j]=b[j,i]=1.
                cols.append(np.concatenate([*( (g@b+b@g.T).ravel() for g in generators), b@eta@p]))
        linear=np.array(cols).T
        self.assertEqual(Matrix(linear.astype(int)).rank(),9)
        remaining=np.array([p[i]*p[j] for i in range(4) for j in range(i,4)])
        np.testing.assert_allclose(linear@remaining,0)
        self.assertEqual(p@eta@p,0)

    def test_gapless_trace_by_quadrature(self):
        for k in (0.,1.,1.7):
            for t in (.5,1.,4.):
                expected=trace_example(t,k)
                for r in range(3):
                    actual=quad(lambda x:(x*(2*k+x))**(2-r)*math.exp(-(x+k)*t),0,np.inf)[0]
                    self.assertAlmostEqual(actual,expected[r],places=9)
        zero=trace_example_partial(1.,1.,.5,0.,256)
        self.assertLess(zero,trace_example(1.,1.)[1]/(math.sinh(.5)/.5))
        self.assertGreater(trace_example_partial(1.,1.,.5,.25,256),20*zero)

    def test_massive_mixture_ward_ratio_is_monotone(self):
        s=np.array([.21,3.,9.])
        k=1.4
        omega=np.sqrt(k*k+s)
        weights=np.array([1e-8,1.,.3])/(2*omega)
        ratios=[]
        for t in np.linspace(1,220,100):
            w=weights*np.exp(-t*(omega-min(omega)))
            ratios.append(np.sum(w/s)/np.sum(w))
        self.assertTrue(np.all(np.diff(ratios)>=-1e-12))
        self.assertAlmostEqual(ratios[-1],1/min(s),places=10)

    def test_discrete_hamiltonian_closes_zero_momentum_difference(self):
        energies=np.array([0.,.43,1.2])
        h=np.diag(energies)
        a=np.array([[.2,.7,-.3],[.7,-.2,.5],[-.3,.5,.4]])
        r=-.2
        u=.8*h+r*a
        period=12
        def corr(x,y,n):
            left,right=(np.diag(np.exp(-t*energies)) for t in (n,period-n))
            return np.trace(left@x@right@y)
        for n in (1,2,3,4):
            d=lambda x,y:corr(x,y,n)-corr(x,y,n+1)
            self.assertAlmostEqual(d(h,a),0,places=14)
            self.assertAlmostEqual(d(a,u)/d(a,a),r,places=13)
            self.assertAlmostEqual(d(a,a)*d(u,u)-d(a,u)**2,0,places=14)
        zero=np.array([[v,r*v,r*r*v] for v in np.linspace(1,2,8)])
        np.testing.assert_allclose(rank_determinant(zero),0,atol=2e-15)
        # Nonzero spread and proportional data make each Fieller interval degenerate.
        ref=zero[:,:2].copy()
        signal=np.column_stack((zero[:,0],2*r*zero[:,0]))
        ref[:,1]+=1e-5*np.sin(zero[:,0])
        signal[:,1]+=1e-5*np.cos(zero[:,0])
        value,low,high=calibrated_ratio(ref,signal,1.)
        self.assertLessEqual(low,value)
        self.assertLessEqual(value,high)
        self.assertAlmostEqual(value,.75,places=3)

    def test_finite_wilson_light_cone_and_horizon_distortion(self):
        k=2*math.pi/3
        for b in (2,3,4,8,32):
            a=1/b
            ka=wilson_free_energy(k,a)
            for s in (.01,.5,2.):
                w=wilson_free_energy(k,a,s)
                lhs=2*(math.cosh(w)-math.cosh(ka))
                y=math.cosh(a*ka)
                cheb=np.polynomial.chebyshev.Chebyshev.basis(b)
                self.assertAlmostEqual(lhs,2*(cheb(y+a*a*s/2)-cheb(y)),places=9)
                self.assertGreaterEqual(lhs,s*math.sinh(ka)/(b*math.sinh(a*ka))-1e-12)
            for j in (1,7,32):
                ratio=weighted_term(j,ka,k,1.)/weighted_term(j,ka,ka,1.)
                self.assertGreaterEqual(ratio,1-1e-13)
                self.assertLessEqual(ratio,math.exp((j-1)*(k-ka))*(1+1e-13))
        a=1/256
        self.assertAlmostEqual((k-wilson_free_energy(k,a))/(a*a*k**3),1/12,places=5)

    def test_all_time_origins_have_balanced_linear_terms(self):
        for b in (2,3,4,7):
            for slabs in (4,5,6):
                T=2*b*slabs
                for offset in range(2*b):
                    marginals=[]
                    for n in range(1,slabs+1):
                        counts=np.zeros(T,dtype=int)
                        for t in range(T):
                            s=(t+n*b)%T
                            first,second=(t-offset)%T,(s-offset)%T
                            if first%b and first//(2*b)!=second//(2*b):
                                counts[t]+=1
                                counts[s]+=1
                        marginals.append(counts)
                    for other in marginals[1:]:
                        np.testing.assert_array_equal(other*marginals[0].sum(),marginals[0]*other.sum())

    def test_dirichlet_positive_error_kernel(self):
        for size,rate in ((5,.17),(12,.4),(19,.71)):
            matrix=2*math.cosh(rate)*np.eye(size-1)-np.eye(size-1,k=1)-np.eye(size-1,k=-1)
            kernel=np.array([[green(size,n,j,rate) for j in range(1,size)] for n in range(1,size)])
            np.testing.assert_allclose(matrix@kernel,np.eye(size-1),atol=4e-14)
            self.assertTrue(np.all(kernel>0))
            self.assertLessEqual(np.max(kernel.sum(axis=1)),1/(2*(math.cosh(rate)-1)))

    def test_first_negative_physical_layer(self):
        for d,raw,mixed in [(Fraction(1),15,10),(Fraction(1,4),52,34),(Fraction(1,16),196,130)]:
            self.assertEqual(first_failure(d,"trace")[0],raw)
            self.assertEqual(first_failure(d,"mixed")[0],mixed)


if __name__=="__main__":
    unittest.main()
