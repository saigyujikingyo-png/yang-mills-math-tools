"""Independent finite-state checks for the reflected Wilson bridge estimators."""

import unittest
from itertools import product

import numpy as np

from scalar.bridge_analysis import check_form, matrix
from scalar.bridge_contrast import witness
from scalar.bridge_projection import angle_bound
from scalar.finite_column_patches import projection_check,wall_fraction


class BridgeTests(unittest.TestCase):
    def test_two_clones_from_a_common_state(self):
        pi=np.array([.2,.3,.5])
        # Stationary circulating probability flux makes the update nonreversible.
        flux=np.outer(pi,pi)+.02*np.array([[0,1,-1],[-1,0,1],[1,-1,0]])
        kernel=flux/pi[:,None]
        f=np.array([-1.,.1,.9])
        variance=pi@(f-pi@f)**2
        previous=0.
        for m in (1,2,4):
            km=np.linalg.matrix_power(kernel,m)
            clones=sum(.5*pi[i]*km[i,j]*km[i,k]*(f[j]-f[k])**2
                       for i,j,k in product(range(3),repeat=3))
            self.assertAlmostEqual(clones,variance-pi@(km@f-pi@f)**2)
            self.assertLessEqual(previous,clones+1e-14)
            self.assertLessEqual(clones,variance)
            previous=clones

    def test_reflected_conditional_norm_and_point_overlap(self):
        kernel=np.array([[.73,.27],[.27,.73]])
        period,k,h=8,1,1
        value=np.array([.4,-1.3])
        joint=np.zeros((2,2))
        forward=np.zeros_like(joint)
        direct=u=0.
        correlations=np.zeros(period)
        for path in product(range(2),repeat=period):
            w=np.prod([kernel[path[j],path[(j+1)%period]] for j in range(period)])
            a=value[path[k]]-value[path[k+h]]
            rev=value[path[-k]]-value[path[-k-h]]
            i,j=path[0],path[period//2]
            joint[i,j]+=w
            forward[i,j]+=w*a
            direct+=w*value[i]*a
            u+=w*a*rev
            correlations+=w*value[i]*value[np.array(path)]
        self.assertAlmostEqual(u,(forward**2/joint).sum())
        self.assertAlmostEqual(u,correlations[2*k]-2*correlations[2*k+h]+correlations[2*k+2*h])
        self.assertAlmostEqual(direct,correlations[k]-correlations[k+h])
        true_norm=np.sum(forward.sum(axis=1)**2/joint.sum(axis=1))
        self.assertLess(true_norm,u)
        self.assertLessEqual(direct**2,correlations[0]*true_norm)

    def test_sharp_angle_projection(self):
        for kappa in (.1,.5,.9,1.):
            for r2 in (.01,.4,.85,1.):
                witness=np.array([1.,0.])
                f=np.sqrt([r2,1-r2])
                if r2>1-kappa:
                    v=np.array([np.sqrt(kappa),-np.sqrt(1-kappa)])
                else:
                    v=np.array([f[1],-f[0]])
                self.assertGreaterEqual((v@witness)**2+1e-14,kappa)
                self.assertAlmostEqual((v@f)**2,angle_bound(kappa,r2))

    def test_simultaneous_form_lower_bound(self):
        rng=np.random.default_rng(62)
        s=np.tile([1.,.3,-.04,.7,.1,.55],(16,1))
        b=.55*s+rng.uniform(-.007,.007,size=s.shape)
        lower=check_form(b,s,36)
        self.assertLess(lower,np.linalg.eigvalsh(matrix(b.mean(axis=0)-.25*s.mean(axis=0))/
                                     np.sqrt(np.outer([1,.7,.55],[1,.7,.55])))[0])
        self.assertGreater(lower,0.)

    def test_linear_witness_with_a_conservative_norm(self):
        rng=np.random.default_rng(919)
        for _ in range(60):
            axes,_=np.linalg.qr(rng.normal(size=(4,4)))
            form=axes@np.diag(rng.uniform(size=4))@axes.T
            f,g=rng.normal(size=(2,4))
            true_eta=(f@form@f)/(f@f)
            upper=(1+rng.random())*(f@f)
            score=witness(f@g,upper,g@g,g@form@g,scale=.9,alpha=.35,eta=true_eta)
            self.assertLessEqual(score,1e-13)

    def test_periodic_wall_geometry_and_group_projection(self):
        self.assertAlmostEqual(float(wall_fraction(8,4)),.47265625)
        self.assertLess(projection_check(),5e-14)

    def test_wall_offsets_preserve_zero_and_axial_modes(self):
        rng=np.random.default_rng(669)
        spacing=3
        left,right=rng.normal(size=(2,3,spacing))
        actual=np.mean([np.mean([left[i,o[i]] for i in range(3)])*
                        np.mean([right[i,o[i]] for i in range(3)])
                        for o in product(range(spacing),repeat=3)])
        centered_left=left-left.mean(axis=1,keepdims=True)
        centered_right=right-right.mean(axis=1,keepdims=True)
        axial=(centered_left*centered_right).sum()/(9*spacing)
        self.assertAlmostEqual(actual,left.mean()*right.mean()+axial)
        a,b=np.fft.fft(left,axis=1)/spacing,np.fft.fft(right,axis=1)/spacing
        self.assertAlmostEqual(axial,(a[:,1:]*b[:,1:].conj()).sum().real/9)


if __name__=="__main__":
    unittest.main()
