# -*- coding: utf-8 -*-

import os
try:
    import unittest2 as unittest
except ImportError:
    import unittest
import mgis.behaviour as mgis_bv


class InitialEstimateTest(unittest.TestCase):
    def setUp(self):
        lib = os.environ['MGIS_TEST_BEHAVIOURS_LIBRARY']
        h = mgis_bv.Hypothesis.Tridimensional
        self.b = mgis_bv.load(lib, 'Gurson', h)

    def test_options(self):
        self.assertIn(self.b.usesFinalStateAsInitialEstimate, [True, False])
        o = mgis_bv.BehaviourIntegrationOptions()
        self.assertIsNone(o.use_final_state_as_initial_estimate)
        for use in [True, False, None]:
            o.use_final_state_as_initial_estimate = use
            self.assertEqual(o.use_final_state_as_initial_estimate, use)

    def test_behaviour_data(self):
        d = mgis_bv.BehaviourData(self.b)
        d.s0.external_state_variables[:] = 293.15
        d.s1.external_state_variables[:] = 293.15
        d.s1.gradients[0] = 1.e-3
        d.dt = 180
        o = mgis_bv.BehaviourIntegrationOptions()
        self.assertEqual(mgis_bv.integrate(d, self.b, o), 1)
        reference = d.s1.thermodynamic_forces[0]
        o.use_final_state_as_initial_estimate = True
        for data in [d, mgis_bv.make_view(d)]:
            self.assertEqual(mgis_bv.integrate(data, self.b, o), 1)
            self.assertTrue(
                abs(d.s1.thermodynamic_forces[0] - reference)
                < 1.e-10 * abs(reference),
                'the results depend on the initial estimate')


if __name__ == '__main__':
    unittest.main()
