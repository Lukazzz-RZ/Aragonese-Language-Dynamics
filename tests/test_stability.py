import unittest
import numpy as np
from language_dynamics.stability import local_equilibrium, local_slope, saddle_node_threshold, count_invasion_operator

class StabilityTests(unittest.TestCase):
    def test_equilibrium_residual(self):
        r,s=np.meshgrid([0,.001,.01],[0,.002,.01,.03])
        k=.005
        x=local_equilibrium(r,s,k)
        np.testing.assert_allclose((r+s*x)*(1-x)-k*x,0,atol=1e-14)
        self.assertTrue(((x>=0)&(x<=1)).all())
        self.assertTrue((local_slope(x,r,s,k)<=1e-14).all())

    def test_threshold(self):
        self.assertAlmostEqual(float(local_equilibrium(0,.004,.005)),0)
        self.assertAlmostEqual(float(local_equilibrium(0,.01,.005)),.5)
        self.assertAlmostEqual(saddle_node_threshold(2,.005),.02)

    def test_invasion_operator(self):
        L=np.array([[-.2,.1],[.2,-.1]])
        A=count_invasion_operator(L,np.array([.01,.02]),np.array([.02,.03]),.26,.015)
        np.testing.assert_allclose(A-L,np.diag([-.0024,-.0098]))

if __name__=="__main__":
    unittest.main()
