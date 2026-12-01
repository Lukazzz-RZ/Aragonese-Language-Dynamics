import unittest
from pathlib import Path
import numpy as np
from language_dynamics.model import (mobility_generator, regional_rhs, age_rhs,
    rk4_step, integrate, sis_rhs, load_data, regional_setup, age_setup)


class ModelTests(unittest.TestCase):
    def test_migration_conservation(self):
        L=mobility_generator([[0,.3],[.2,0]])
        np.testing.assert_allclose(L.sum(axis=0),0)
        y=np.array([[10.,20.],[3.,5.]])
        dy=regional_rhs(y,0,0,0,.1,.2,L)
        self.assertAlmostEqual(dy.sum(),0)

    def test_local_demographic_balance(self):
        y=np.array([[10.,20.],[3.,5.]])
        b=np.array([.01,.02])
        d=np.array([.03,.01])
        dy=regional_rhs(y,b,d,.26,.1,.2,np.zeros((2,2)))
        np.testing.assert_allclose(dy.sum(axis=0),(b-d)*y.sum(axis=0))

    def test_age_balance_and_mobility(self):
        y=np.ones((2,3,2))*10
        b=np.array([.02,.03])
        d=np.array([.05,.02])
        L=mobility_generator([[0,.3],[.2,0]])
        dy=age_rhs(y,b,d,.26,0,.015,L)
        expected=(b*y[:,1].sum(axis=0)-d*y[:,2].sum(axis=0)).sum()
        self.assertAlmostEqual(dy.sum(),expected)
        legacy=age_rhs(y,b,d,.26,0,.015,L,legacy_mobility=True)
        np.testing.assert_allclose((dy-legacy)[:,1],np.stack((L@y[0,1],L@y[1,1])))
        np.testing.assert_allclose((dy-legacy)[:,[0,2]],0)

    def test_sis_equilibrium(self):
        self.assertAlmostEqual(sis_rhs(80,100,.05,1),0)
        self.assertEqual(sis_rhs(0,100,.05,1),0)

    def test_rk4_order(self):
        errors=[]
        for h in (.2,.1,.05):
            _,y=integrate(lambda y:y,np.array([1.]),1,h)
            errors.append(abs(y[-1,0]-np.e))
        self.assertGreater(errors[0]/errors[1],14)
        self.assertGreater(errors[1]/errors[2],14)

    def test_data_and_reservoir(self):
        data=load_data(Path("data"))
        for setup in (regional_setup,age_setup):
            y,rhs=setup(data)
            _,z=integrate(rhs,y,2,.1)
            self.assertTrue(np.isfinite(z).all())
            self.assertTrue((z>=-1e-8).all())
            np.testing.assert_allclose(z[-1,...,-1],y[...,-1])

if __name__=="__main__":
    unittest.main()
