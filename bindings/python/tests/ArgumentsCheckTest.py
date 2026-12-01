# -*- coding: utf-8 -*-

import os
import array
import decimal
import fractions
import numpy

try:
    import unittest2 as unittest
except ImportError:
    import unittest
import mgis.behaviour as mgis_bv


class ArgumentsCheckTest(unittest.TestCase):
    def __load(self, name, h=mgis_bv.Hypothesis.Tridimensional):
        lib = os.environ['MGIS_TEST_BEHAVIOURS_LIBRARY']
        return mgis_bv.load(lib, name, h)

    def test_behaviour_data_layout(self):
        d = mgis_bv.BehaviourData(self.__load('Elasticity'))
        gurson = self.__load('Gurson')
        self.assertRaises(RuntimeError, mgis_bv.integrate, d, gurson)
        self.assertRaises(RuntimeError, mgis_bv.integrate_debug, d, gurson)
        v = mgis_bv.make_view(d)
        self.assertRaises(RuntimeError, mgis_bv.integrate, v, gurson)
        # same behaviour, another modelling hypothesis
        d = mgis_bv.BehaviourData(
            self.__load('Norton', mgis_bv.Hypothesis.PlaneStrain))
        self.assertRaises(RuntimeError, mgis_bv.integrate, d,
                          self.__load('Norton'))
        # the same behaviour loaded twice
        d = mgis_bv.BehaviourData(self.__load('Norton'))
        mgis_bv.setExternalStateVariable(d.s0, 'Temperature', 293.15)
        mgis_bv.setExternalStateVariable(d.s1, 'Temperature', 293.15)
        d.dt = 1
        self.assertEqual(mgis_bv.integrate(d, self.__load('Norton')), 1)

    def test_external_array_not_reallocated(self):
        # the object exporting the buffer can't be resized while it is used
        b = self.__load('Norton')
        n = 4
        extra = [0.] * 1000
        m = mgis_bv.MaterialDataManager(b, n)
        T = array.array('d', [293.15] * n)
        mgis_bv.setExternalStateVariable(
            m.s1, 'Temperature', T,
            mgis_bv.MaterialStateManagerStorageMode.ExternalStorage)
        self.assertRaises(BufferError, T.extend, extra)
        # the buffer is released once the manager no longer uses it
        mgis_bv.setExternalStateVariable(m.s1, 'Temperature', 293.15)
        T.extend(extra)
        vs = array.array('d', [0.] * n)
        m.useExternalArrayOfSpeedOfSounds(vs)
        self.assertRaises(BufferError, vs.extend, extra)
        i = mgis_bv.MaterialDataManagerInitializer()
        K = array.array('d', [0.] * (n * 36))
        i.bindTangentOperator(K)
        m = mgis_bv.MaterialDataManager(b, n, i)
        del i
        self.assertRaises(BufferError, K.extend, extra)

    def test_external_array_released(self):
        b = self.__load('Norton')
        n = 4
        extra = [0.] * 1000
        # an array bound twice, or replaced, is not kept
        i = mgis_bv.MaterialStateManagerInitializer()
        g = array.array('d', [0.] * (n * 6))
        i.bindGradients(g)
        i.bindGradients(array.array('d', [0.] * (n * 6)))
        g.extend(extra)
        m = mgis_bv.MaterialDataManager(b, n)
        K = array.array('d', [0.] * (n * m.K_stride))
        m.useExternalArrayOfTangentOperatorBlocks(K)
        self.assertRaises(BufferError, K.extend, extra)
        m.releaseArrayOfTangentOperatorBlocks()
        K.extend(extra)

    def test_arrays_of_a_state_manager(self):
        b = self.__load('Norton')
        n = 4
        s = mgis_bv.MaterialStateManager(b, n)
        self.assertFalse(s.isExternalStateVariableDefined('Temperature'))
        # without storage mode, the values are copied
        mgis_bv.setExternalStateVariable(s, 'Temperature',
                                         numpy.full(n, 293.15))
        self.assertFalse(s.isExternalStateVariableUniform('Temperature'))
        s.unsetExternalStateVariable('Temperature')
        self.assertFalse(s.isExternalStateVariableDefined('Temperature'))
        # unaligned array
        a = numpy.frombuffer(bytearray(8 * n + 1), dtype=numpy.float64,
                             offset=1)
        self.assertRaises(
            RuntimeError, mgis_bv.setExternalStateVariable, s, 'Temperature',
            a, mgis_bv.MaterialStateManagerStorageMode.ExternalStorage)
        # the size of the arrays would overflow
        self.assertRaises(RuntimeError, mgis_bv.MaterialStateManager, b,
                          2**64 // 6 + 1)
        # a number without floating point value
        self.assertRaises(TypeError, mgis_bv.setExternalStateVariable, s,
                          'Temperature', 1j)

    def test_size_of_a_function(self):
        try:
            import mgis.function as mgis_fct
        except ImportError:
            self.skipTest("MGIS built without enable-mgis-function")
        # the number of values would overflow
        self.assertRaises(RuntimeError, mgis_fct.BasicFunction, 2**61 + 1, 8)

    def test_scalars_of_a_state(self):
        d = mgis_bv.BehaviourData(self.__load('Norton'))
        for v in (numpy.float32(293.), numpy.int32(293), numpy.array(293.),
                  decimal.Decimal(293), fractions.Fraction(293)):
            for k in ('Temperature', 0):
                d.s1.external_state_variables[0] = 0
                mgis_bv.setExternalStateVariable(d.s1, k, v)
                self.assertEqual(d.s1.external_state_variables[0], 293)

    def test_none_as_self(self):
        m = mgis_bv.MaterialDataManager
        for f in (m.allocateArrayOfTangentOperatorBlocks,
                  m.releaseArrayOfTangentOperatorBlocks,
                  m.allocateArrayOfSpeedOfSounds,
                  m.releaseArrayOfSpeedOfSounds):
            self.assertRaises(TypeError, f, None)
        self.assertRaises(TypeError, m.setThreadSafe, None, True)

    def test_empty_array_in_initializers(self):
        e = numpy.zeros(0)
        i = mgis_bv.MaterialDataManagerInitializer()
        self.assertRaises(RuntimeError, i.bindTangentOperator, e)
        self.assertRaises(RuntimeError, i.bindSpeedOfSound, e)
        i = mgis_bv.MaterialStateManagerInitializer()
        self.assertRaises(RuntimeError, i.bindGradients, e)
        self.assertRaises(RuntimeError, i.bindThermodynamicForces, e)
        self.assertRaises(RuntimeError, i.bindInternalStateVariables, e)
        self.assertRaises(RuntimeError, i.bindStoredEnergies, e)
        self.assertRaises(RuntimeError, i.bindDissipatedEnergies, e)


if __name__ == '__main__':
    unittest.main()
