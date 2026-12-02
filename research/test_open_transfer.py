import unittest

import numpy as np

from scalar.midpoint_projection import estimate
from scalar.open_gram_analysis import PAIRS
from scalar.open_gram_leakage import bounds_for_capture
from scalar.open_transfer import verify


class OpenTransferTests(unittest.TestCase):
    def test_doubling_leakage_and_tensor_products(self):
        results=verify()
        self.assertGreater(results[-1][1],4.)
        self.assertAlmostEqual(results[-1][2],results[0][2])

    def test_three_slices_on_a_known_markov_chain(self):
        rng=np.random.default_rng(188)
        # Exact conditional Gaussian model, with a fourth hidden middle coordinate.
        loading=rng.normal(size=(3,4))/4
        K=loading@loading.T
        V=K+np.eye(3)
        U=np.eye(3)
        C=loading[:,:3]
        def vec(matrix):
            return [matrix[i,j] for i,j in PAIRS]
        sample=np.r_[np.zeros(6),vec(K),[0,0,K[1,1]],np.zeros(3),vec(V),vec(U),C.ravel()]
        replicate=np.tile(sample,(8,1))
        result,_=estimate(replicate)
        self.assertAlmostEqual(result[2],loading[1,3]**2/V[1,1])
        legacy=estimate(replicate,conditional_side=False)[0]
        np.testing.assert_allclose(legacy[:3],result[:3])
        self.assertTrue(np.isnan(legacy[3]))

    def test_quadratic_interval_contains_all_draws(self):
        rng=np.random.default_rng(869)
        a=rng.normal(size=(3,3))
        a=a@a.T+np.eye(3)
        width=np.full((3,3),.08)
        v=rng.normal(size=3)
        w=np.full(3,.13)
        lo,hi=bounds_for_capture(a,width,v,w)
        for _ in range(100):
            shift=rng.uniform(-1,1,(3,3))*width
            m=a+(shift+shift.T)/2
            y=v+rng.uniform(-1,1,3)*w
            result=y@np.linalg.solve(m,y)
            self.assertLessEqual(lo,result)
            self.assertLessEqual(result,hi)
