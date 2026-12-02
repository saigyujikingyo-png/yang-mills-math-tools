"""Independent checks of temporal-link integration, twists, and scalar propagation."""

import csv
import unittest
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, product
from math import acos, cos, exp, pi, sin
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh, eigh_tridiagonal, expm
from scipy.special import eval_chebyt, i0e, ive, mathieu_b

from scalar import box_modes, colour, flat_interface, interface, positive_time, rotor, seam, vacuum
from scalar import periodic_matrix, periodic_sample


def multiply(x, y):
    scalar = x[0]*y[0] - x[1:] @ y[1:]
    vector = x[0]*y[1:] + y[0]*x[1:] + np.cross(x[1:], y[1:])
    return np.r_[scalar, vector]


def adjoint(x):
    return x * np.array([1, -1, -1, -1])


class ColourAndSeam(unittest.TestCase):
    def test_wilson_star_by_character_quadrature(self):
        for field in (0.7, 2.6, 15.6):
            weight = lambda t: exp(field*(cos(t)-1))
            norm = quad(lambda t: weight(t)*sin(t)**2, 0, pi)[0]
            for n in (0, 1, 2, 3, 4):
                moment = quad(lambda t: weight(t)*sin(t)*sin((n+1)*t), 0, pi)[0]
                lo, hi = colour.character_ratio(n, Q(str(field)))
                self.assertAlmostEqual(moment/((n+1)*norm), float((lo+hi)/2), places=12)

    def test_cycle_with_noncommuting_boundary_holonomies(self):
        rng = np.random.default_rng(4281)
        axes = np.eye(4)
        for length in (4, 6):
            links = rng.normal(size=(2, length, 4))
            links /= np.linalg.norm(links, axis=2, keepdims=True)
            x, y = links
            # Each vertex appears twice, so the four coordinate axes integrate
            # its quadratic moments exactly. The trace performs the cyclic sum.
            matrices = []
            for left, right in zip(x, y):
                matrices.append(np.array([[reduce(multiply, (left, b, adjoint(right), adjoint(a)))[0]
                                           for b in axes] for a in axes])/4)
            integral = np.trace(reduce(np.matmul, matrices))
            answer = float(colour.fundamental_cycle(length))*reduce(multiply,x)[0]*reduce(multiply,y)[0]
            self.assertAlmostEqual(integral, answer, places=12)

    def test_seam_moments_and_full_spectral_bound(self):
        # The 24 Hurwitz units have the Haar moments on S^3 through degree four.
        vertices = np.vstack((np.eye(4), -np.eye(4), np.array(list(product((-.5,.5),repeat=4)))))
        left, right = np.array([.6,.8,0,0]), np.array([0,0,.8,.6])
        values = np.array([reduce(multiply,(left, a, adjoint(right), adjoint(b)))[0]
                           for a in vertices for b in vertices])
        self.assertAlmostEqual(np.mean(values**2), .25)
        self.assertAlmostEqual(np.mean(values**4), .125)
        values = seam.seam_certificate()
        self.assertGreaterEqual(values["scalar_variance_min"], Q("0.225959"))
        self.assertGreaterEqual(values["scalar_rate_min"], Q("4.623091"))
        self.assertLessEqual(values["scalar_rate_max"], Q("6.730017"))

    def test_seam_sturm_comparison(self):
        for diagonal, off in [([0,6],[-.5]),([6.046143,5.165940,7],[-.5,-1]),([2,2,2],[1,1])]:
            M = np.diag(diagonal)+np.diag(off,1)+np.diag(off,-1)
            lo, hi = seam.lowest_bracket(map(lambda x: Q(str(x)),diagonal),
                                         map(lambda x: Q(str(x)),off))
            self.assertAlmostEqual(np.linalg.eigvalsh(M)[0], float((lo+hi)/2), places=12)


class FullInterface(unittest.TestCase):
    def test_cycle_incidence_from_primitive_shapes(self):
        # Per unit volume: three squares, six rectangles and 16 hexagons per
        # cube, and six unordered pairs of faces for each of three shared edges.
        densities = (3, 6+16, 3*6)
        shapes = tuple((density*n_vertices, density*n_edges//3) for density,n_vertices,n_edges
                       in zip(densities, (4,6,6), (4,6,7)))
        self.assertEqual(interface.local_counts(), shapes)

    def test_tree_tail_and_iterated_rate(self):
        from math import comb
        z = Q(1,100)
        truncated = sum(Q(6*comb(5*n+5,n-1), n)*z**n for n in range(8,26))
        self.assertGreaterEqual(interface.tree_tail(z), truncated)
        for beta, upper in ((Q(1,100),Q("0.000000189471")), (Q(1,32),Q("0.004154041288")),
                            (Q(1,25),Q("0.060422401891"))):
            rate, prefactor, row, _, _ = interface.time_contraction(beta,beta)
            self.assertLessEqual(rate, upper)
            self.assertLess(12*beta+2*row+2*row/rate, 1)
            self.assertEqual(prefactor*(1-12*beta), 1)
        with self.assertRaises(ValueError):
            interface.time_contraction(Q(1,20),Q(1,20))
        small = Q(1,1000)
        row = interface.interface_row(small)[0]
        self.assertTrue(Q(1,4) <= row/small**4 < Q("0.251"))


class FlatInterface(unittest.TestCase):
    def test_green_integral_by_continuous_time_walk(self):
        # Laplace-transforming 1/D(k) gives three independent random walks.
        value = quad(lambda t: i0e(2*t)**3, 0, np.inf, epsabs=2e-11)[0]
        lo, hi = flat_interface.green_enclosure()
        self.assertTrue(float(lo) < value < float(hi))
        self.assertAlmostEqual(value, .25273100986, places=9)
        self.assertGreaterEqual(flat_interface.twist_witness(12,hi)[-1], Q(".004651"))

    def test_half_period_twists_with_order_four_rotation(self):
        # A finite quaternion-group rotor allows independent dense matrix traces.
        elements = np.vstack((np.eye(4), -np.eye(4)))
        left = lambda h: np.array([[float(np.array_equal(a, multiply(h,b)))
                                   for b in elements] for a in elements])
        S = np.exp(2.8*(elements @ elements.T))
        H = np.linalg.matrix_power(S, 3)
        T = H @ H
        centre = left(-elements[0])
        rotation = left(elements[3])
        np.testing.assert_allclose(rotation @ rotation, centre)
        even = (np.eye(8)+centre)/2
        rotors = np.array([[multiply(multiply(q, e), adjoint(q))[1:] for e in np.eye(4)[1:]]
                           for q in elements]).transpose(0,2,1)
        for projection, twist, observables in (
                (np.eye(8), centre, elements.T),
                (even, rotation, rotors[:,:2,:].reshape(8,6).T/np.sqrt(2))):
            Z = np.trace(projection @ T)
            weights = [np.diag(row) for row in observables]
            np.testing.assert_allclose(sum(M @ M for M in weights), np.eye(8), atol=1e-14)
            d = sum(np.trace(projection @ M @ H @ M @ H) for M in weights)/Z
            ratio = np.trace(projection @ twist @ T)/Z
            self.assertGreater(d, 0)
            self.assertLessEqual(ratio**2 + d**2, 1+1e-14)
            self.assertGreaterEqual(-2*np.log(ratio), d**2-1e-14)
            self.assertAlmostEqual(np.trace(projection @ twist @ H @ twist.T @ H)/Z, 1)


class VacuumResponse(unittest.TestCase):
    def test_one_square_transfer_against_symmetric_finite_differences(self):
        beta, theta, size = 4.2, .84, 12
        n = np.arange(size)
        K = ive(n+1,beta)/ive(1,beta)
        K = K**4
        P = (np.eye(size,k=1)+np.eye(size,k=-1))/2
        chars = np.sin((n+1)*theta)/sin(theta)
        def observable(s):
            M = expm(s*P/2)
            h = M @ eigh((M*K) @ M)[1][:,-1]
            return (chars*K @ P @ h)/(chars*K @ h)
        delta = .001
        fm2, fm, f0, fp, fp2 = [observable(i*delta) for i in range(-2,3)]
        d1 = (fm2-8*fm+8*fp-fp2)/(12*delta)
        d2 = (-fm2+16*fm-30*f0+16*fp-fp2)/(12*delta**2)
        e1 = K[1]*chars[1]/2
        e2 = (1+K[2]*chars[2])/4
        e3 = (2*K[1]*chars[1]+K[3]*chars[3])/8
        a = K[1]
        factor = (K[2]-a**2)/((1-a)**2*(1-K[2]))
        analytic_second = factor*(e3-e2*e1)+(e3-3*e2*e1+2*e1**3)/(1-a)**2
        self.assertAlmostEqual(d1, (e2-e1**2)/(1-a), places=9)
        self.assertAlmostEqual(d2, analytic_second, places=7)

    def test_full_cubic_derivatives_against_global_potential(self):
        length = 4
        unit = np.eye(3,dtype=int)
        edges = [(x,i) for x in product(range(length),repeat=3) for i in range(3)]
        index = {e:i for i,e in enumerate(edges)}
        rows = []
        for x in product(range(length),repeat=3):
            for i,j in combinations(range(3),2):
                row = np.zeros(len(edges))
                xi, xj = tuple((x+unit[i])%length), tuple((x+unit[j])%length)
                for e, sign in [((x,i),1),((xi,j),1),((xj,i),-1),((x,j),-1)]:
                    row[index[e]] = sign
                rows.append(row)
        D = np.array(rows)
        incidence = D @ D.T
        ix, jx = np.nonzero(np.triu(abs(incidence)==1,1))
        def potentials(angles):
            phi = D @ angles
            p = np.cos(phi)
            outer = np.cos(phi[ix]-incidence[ix,jx]*phi[jx])/4
            U2 = -sum(p*p-.25)/144 + 2*sum(outer/108-(p[ix]*p[jx]-outer)/468)
            return np.array([sum(p)/6, U2])
        for c,s in ((Q(3,5),Q(4,5)), (Q(0),Q(1))):
            expected = vacuum.one_link_witness(length,c,s)
            self.assertEqual(expected, vacuum.one_link_witness(5,c,s))
            angles = np.zeros(len(edges))
            angles[0] = acos(float(c))
            direction = -float(s)*D[0]
            step = 2e-5
            # This directional derivative uses both complete volume sums.
            observed = (potentials(angles+step*direction)-potentials(angles-step*direction))/(2*step)
            np.testing.assert_allclose(observed, list(map(float,expected)), atol=1e-8)
        self.assertEqual(vacuum.one_link_witness(4), (Q(56,75),-Q(22,675)))

    def test_large_time_coupling_channels(self):
        beta = 1e5
        A, B = ive([2,3],beta)/ive(1,beta)
        result = np.array(vacuum.log_weight_channels(A,B))/beta**2
        np.testing.assert_allclose(result, [-1/144,1/108,-1/468], rtol=3e-4)


class NonlinearSquare(unittest.TestCase):
    def test_full_gap_with_mathieu_functions(self):
        for coupling in (1,16,64,256,1024):
            (lo,hi), var, weight = rotor.square_certificate(coupling)
            exact = (mathieu_b(4,-coupling)-mathieu_b(2,-coupling))/2
            self.assertTrue(float(lo) <= exact <= float(hi))
            self.assertLess(hi-lo,Q(1,10**7))
            self.assertGreater(var[0],0)
            self.assertGreater(weight, Q(".96"))
        with self.assertRaises(ValueError):
            rotor.square_certificate(256,cutoff=5)

    def test_true_variance_and_first_weight_from_radial_grid(self):
        # Dirichlet theta coordinate, independent of the electric-basis recurrence.
        coupling = 64
        def radial(intervals):
            step = pi/intervals
            p = np.cos(step*np.arange(1,intervals))
            energies, vec = eigh_tridiagonal(4/step**2-2-coupling*p,
                                             np.full(intervals-2,-2/step**2),
                                             select="i", select_range=(0,1))
            probe = p*vec[:,0]
            probe -= (probe @ vec[:,0])*vec[:,0]
            variance = probe @ probe
            return np.array([energies[1]-energies[0],variance,(vec[:,1] @ probe)**2/variance])
        # Central second differences have leading O(h^2) discretization error.
        energy, variance, weight = (4*radial(1800)-radial(900))/3
        gap, (vmin, vmax), wmin = rotor.square_certificate(coupling)
        self.assertAlmostEqual(energy,float(sum(gap)/2),delta=1e-7)
        self.assertAlmostEqual(variance,float((vmin+vmax)/2),delta=1e-8)
        self.assertAlmostEqual(weight,float(wmin),delta=1e-8)


def cube_incidence(n):
    sites = list(product(range(n+1),repeat=3))
    at = {x:j for j,x in enumerate(sites)}
    def move(x, direction):
        return tuple(v + int(i==direction) for i,v in enumerate(x))
    edges = [(x,i) for x in sites for i in range(3) if x[i]<n]
    ix = {e:j for j,e in enumerate(edges)}
    gradient = np.zeros((len(edges),len(sites)))
    for e,j in ix.items():
        x,i = e
        gradient[j,at[x]] = -1
        gradient[j,at[move(x,i)]] = 1
    faces = []
    for x in sites:
        for i,j in combinations(range(3),2):
            if x[i]<n and x[j]<n:
                faces.append([(ix[(x,i)],1),(ix[(move(x,i),j)],1),
                              (ix[(move(x,j),i)],-1),(ix[(x,j)],-1)])
    curl = np.zeros((len(faces),len(edges)))
    for k,face in enumerate(faces):
        for e,direction in face:
            curl[k,e] = direction
    return gradient,curl,faces


class CubicScalar(unittest.TestCase):
    def test_curl_and_transverse_modes_by_dense_svd(self):
        for n in (1,2,3,4):
            gradient,curl,_ = cube_incidence(n)
            np.testing.assert_array_equal(curl @ gradient,0)
            raw = np.linalg.svd(curl,compute_uv=False)
            positive = raw[raw>1e-8]
            freq, weights = box_modes.box_spectrum(n)
            mult = np.rint(weights/freq**2).astype(int)
            np.testing.assert_allclose(np.sort(positive),np.sort(np.repeat(freq,mult)),atol=2e-12)
            gap, weight = box_modes.lowest_shell(n)
            self.assertAlmostEqual(gap,2*min(positive))
            low = np.isclose(positive,min(positive))
            self.assertAlmostEqual(weight,np.sum(positive[low]**2)/np.sum(positive**2))
            self.assertAlmostEqual(sum(weights),4*len(curl))

    def test_nonlinear_magnetic_hessian(self):
        rng = np.random.default_rng(2391)
        for n in (1,2):
            _,curl,faces = cube_incidence(n)
            source = rng.normal(size=(curl.shape[1],3))
            radius = np.linalg.norm(source,axis=1)
            def deficit(t):
                edges = np.column_stack((np.cos(t*radius),source*(np.sin(t*radius)/radius)[:,None]))
                return sum(1-reduce(multiply,[edges[e] if sign==1 else adjoint(edges[e])
                                              for e,sign in face])[0] for face in faces)
            step = .0003
            observed = (deficit(step)+deficit(-step))/step**2
            self.assertAlmostEqual(observed,np.sum((curl @ source)**2),delta=3e-4)

    def test_gauge_fixed_kinetic_metric_matches_horizontal_projection(self):
        gradient,curl,_ = cube_incidence(2)
        # Incremental spanning tree, chosen without using Fourier information.
        tree = []
        for j in range(len(gradient)):
            if np.linalg.matrix_rank(gradient[tree+[j],1:])>len(tree):
                tree.append(j)
        chords = [j for j in range(len(gradient)) if j not in tree]
        C = np.zeros((len(chords),len(gradient)))
        C[:,chords] = np.eye(len(chords))
        C[:,tree] = -gradient[chords,1:] @ np.linalg.inv(gradient[tree,1:])
        reduced = curl[:,chords]
        np.testing.assert_allclose(reduced @ C,curl,atol=1e-12)
        kinetic = np.linalg.cholesky(C @ C.T)
        true = np.linalg.svd(curl,compute_uv=False)
        gauge_fixed = np.linalg.svd(reduced @ kinetic,compute_uv=False)
        np.testing.assert_allclose(gauge_fixed,true[true>1e-9],atol=1e-12)

    def test_two_orders_of_time_and_volume_limits(self):
        phi = box_modes.scaling_sum(.5,25)
        self.assertAlmostEqual(phi,box_modes.scaling_sum(.5,18),places=12)
        discrepancies = []
        for n in (8,16,32):
            f,w = box_modes.box_spectrum(n)
            corr, slope = box_modes.correlation_and_slope((n+1)/2,f,w)
            self.assertGreaterEqual(slope,box_modes.lowest_shell(n)[0])
            discrepancies.append(abs((n+1)**5*corr-phi))
        self.assertTrue(discrepancies[2] < discrepancies[1] < discrepancies[0])
        self.assertLess(discrepancies[2],.01)
        for order in (36,48):
            f,w = box_modes.continuum_quadrature(order)
            t = 24
            corr, slope = box_modes.correlation_and_slope(t,f,w)
            self.assertAlmostEqual(16*pi**2*t**5*corr,1,delta=.003)
            self.assertAlmostEqual(t*slope,5,delta=.006)


class PhysicalTimeMoments(unittest.TestCase):
    def test_constant_phase_means_and_operator_mixing(self):
        z = np.array([1.,.8,.3,.1])
        probes = np.array([[2.,-3.],[1.,.2],[-.7,.8],[.2,1.]])
        mixing = np.array([[2.,1.],[-.4,3.]])
        q, degree = .8, 2
        def blocks(probes):
            moments = [probes.T @ (z[:,None]**(1+n)*probes) for n in range(2*degree+4)]
            delta = [x-y for x,y in zip(moments,moments[1:])]
            return np.block([[q*delta[i+j]-delta[i+j+1] for j in range(degree+1)]
                             for i in range(degree+1)])
        left = blocks(probes)
        self.assertGreaterEqual(np.linalg.eigvalsh(left)[0],-5e-13)
        tensor_mix = np.kron(np.eye(degree+1),mixing)
        np.testing.assert_allclose(blocks(probes @ mixing), tensor_mix.T @ left @ tensor_mix,atol=1e-12)
        probes[0] = [4.,13.]
        np.testing.assert_allclose(blocks(probes),left,atol=2e-13)
        probes[1] = [1.,0.]
        z[1] = .95
        self.assertLess(np.linalg.eigvalsh(blocks(probes))[0],-.005)

    def test_rational_chebyshev_witness_against_direct_spectrum(self):
        for q,d_target in [(Q(1,2),9),(Q(3,4),18),(Q(9,10),38),(Q(99,100),180)]:
            degree,margin = positive_time.infinite_box_witness(q)
            self.assertEqual(degree,d_target)
            self.assertGreater(margin,0)
            f,w = box_modes.continuum_quadrature(48)
            z = np.exp(-2*f)
            polynomial = eval_chebyt(degree,2*z/float(q)-1)
            direct = np.dot(w, z*(1-z)*(z-float(q))*polynomial**2)/sum(w)
            self.assertGreater(direct,float(margin))
        q, n = Q(1,2), 35
        degree,margin = positive_time.fixed_box_witness(q,n)
        f,w = box_modes.box_spectrum(n)
        z = np.exp(-2*f)
        p = eval_chebyt(degree,2*z/float(q)-1)
        self.assertGreater(np.dot(w,z*(1-z)*(z-float(q))*p**2)/sum(w),float(margin))

    def test_markov_residual_as_conditional_square(self):
        equilibrium = np.array([.2,.3,.5])
        rates = np.array([[0.,.13,.09],[.13,0.,.08],[.09,.08,0.]])
        generator = rates/equilibrium[:,None]
        np.fill_diagonal(generator,-np.sum(generator,axis=1))
        step = expm(.65*generator)
        f = np.array([1.,-3.,2.])
        moments = [np.dot(equilibrium*f, np.linalg.matrix_power(step,j) @ f) for j in range(3)]
        numer = np.dot(equilibrium,(f-step @ f)**2)
        denom = .5*np.sum(equilibrium[:,None]*step*(f[:,None]-f[None,:])**2)
        self.assertAlmostEqual(denom,moments[0]-moments[1])
        self.assertAlmostEqual(numer,moments[0]-2*moments[1]+moments[2])
        self.assertGreater(numer/denom,1-np.sort(np.linalg.eigvals(step))[-2])


class PeriodicDifferences(unittest.TestCase):
    def test_thermal_wrap_bound_and_slow_transition(self):
        T = 16
        v = np.exp(-np.array([0.,.08,.91,1.2]))
        rng = np.random.default_rng(1917)
        vectors = rng.normal(size=(2,4,4))
        operators = vectors+vectors.transpose(0,2,1)
        def correlation(n):
            return np.array([[np.trace((A*v**n) @ B @ np.diag(v**(T-n))) for B in operators]
                             for A in operators])/sum(v**T)
        for n in (0,1,3,5):
            now,one,two = [correlation(i) for i in (n,n+1,n+2)]
            D,following = now-one,one-two
            bound = (T-2*n-3)/(T-2*n-1)
            self.assertGreater(np.linalg.eigvalsh(following)[0],0)
            self.assertGreater(np.linalg.eigvalsh(bound*D-following)[0],0)
        # An arbitrarily small transition can nevertheless give a factor <1.
        omega, n = .0001, 2
        h = (T-1)/2-n
        self.assertAlmostEqual(np.sinh((h-1)*omega)/np.sinh(h*omega),(h-1)/h,places=7)

    def test_thermal_upper_bound_for_slow_transition_weight(self):
        x = np.array([.11,.35,.58,.76,.88,.99])
        strengths = np.array([.4,.6,1.,.3,.1,.02])
        def differences(n):
            return strengths*(1-x)*(x**n-x**(16-n-1))
        D1,D4 = differences(1),differences(4)
        for r in (.5,.8,.95):
            exact = sum(D1[x>=r])/sum(D1)
            response = r**3*(1-r**7)/(1-r**13)
            self.assertLessEqual(exact,sum(D4)/sum(D1)/response)
    def test_batch_files_reproduce_reported_ratios_and_intervals(self):
        root = Path(__file__).parent/"scalar"/"periodic"
        seeds = set()
        for path,expected in [(root,32*32),(root/"replication",12*48),(root/"conditional",12*36)]:
            with (path/"chains.csv").open() as f:
                rows = list(csv.DictReader(f))
            with (path/"summary.csv").open() as f:
                archived = list(csv.DictReader(f))
            self.assertEqual(len(rows),expected)
            these = {r["seed"] for r in rows}
            self.assertFalse(seeds & these)
            seeds |= these
            current = periodic_sample.summarize(rows)
            self.assertEqual(len(current),len(archived))
            for got,saved in zip(current,archived):
                for name in ("d_n","d_lo","d_hi","ratio","ratio_lo","ratio_hi","contrast_lo","contrast_hi"):
                    np.testing.assert_allclose(got[name],float(saved[name]),rtol=1e-10,atol=1e-13,equal_nan=True)
            if path.name=="conditional":
                report = periodic_matrix.matrix_report(rows)
                ratio,bounds = periodic_matrix.slow_fraction(rows)
                self.assertLess(ratio[2],.025)
                self.assertLess(dict(bounds)[Q(4,5)],.058)
                for _,mean,half,low in report:
                    self.assertTrue(np.isfinite(low))
                    for signs in product((-1,1),repeat=3):
                        sub = np.array([[signs[0],signs[1]],[signs[1],signs[2]]])
                        self.assertLessEqual(low,np.linalg.eigvalsh(mean+sub*half)[0]+1e-15)


if __name__ == "__main__":
    unittest.main()
