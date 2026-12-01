#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
MFrontNonlinearMaterial class

@author: Jeremy Bleyer, Ecole des Ponts ParisTech,
Laboratoire Navier (ENPC,IFSTTAR,CNRS UMR 8205)
@email: jeremy.bleyer@enpc.f
"""
from .. import behaviour as mgis_bv
from .gradient_flux import Var
from .utils import compute_on_quadrature
import dolfin
import subprocess
import os
import numbers

mgis_hypothesis = {
    "plane_strain": mgis_bv.Hypothesis.PlaneStrain,
    "plane_stress": mgis_bv.Hypothesis.PlaneStress,
    "3d": mgis_bv.Hypothesis.Tridimensional,
    "axisymmetric": mgis_bv.Hypothesis.Axisymmetrical
}


class MFrontNonlinearMaterial:
    """
    This class handles the loading of a MFront behaviour through MGIS.
    """
    def __init__(self,
                 path,
                 name,
                 hypothesis="3d",
                 material_properties={},
                 parameters={},
                 rotation_matrix=None):
        """
        Parameters
        -----------

        path : str
            path to the 'libMaterial.so' library containing MFront material laws
        name : str
            name of the MFront behaviour
        hypothesis : {"plane_strain", "plane_stress", "3d", "axisymmetric"}
            modelling hypothesis
        material_properties : dict
            a dictionary of material properties. The dictionary keys must match
            the material property names declared in the MFront behaviour. Values
            can be constants or functions.
        parameters : dict
            a dictionary of parameters. The dictionary keys must match the parameter
            names declared in the MFront behaviour. Values must be constants.
        rotation_matrix : Numpy array, list of list, UFL matrix
            a 3D rotation matrix R whose columns are the material axes
            expressed in the global frame, as the matrix of the
            @RotationMatrix keyword of MTest and of the rotation functions of
            MGIS: the components in the material frame of a vector v and of a
            second order tensor A given in the global frame are R^T.v and
            R^T.A.R. The components of R are passed row by row to MGIS. The
            matrix can be spatially variable (either UFL matrix or function of
            Tensor type)
        """
        self.path = path
        self.name = name
        # Defining the modelling hypothesis
        self.hypothesis = mgis_hypothesis[hypothesis]
        self.material_properties = material_properties
        self.rotation_matrix = rotation_matrix
        # Loading the behaviour
        try:
            self.load_behaviour()
        except RuntimeError:
            install_path = os.path.dirname(os.path.dirname(path)) or "."
            print("Behaviour '{}' has not been found in '{}'.".format(
                self.name, self.path))
            print("Attempting to compile '{}.mfront' in '{}'...".format(
                self.name, install_path))
            subprocess.run([
                "mfront", "--obuild", "--interface=generic",
                self.name + ".mfront"
            ], cwd=install_path, check=True)
            self.load_behaviour()
        self.parameters = {}
        self.update_parameters(parameters)

    def load_behaviour(self):
        self.is_finite_strain = mgis_bv.isStandardFiniteStrainBehaviour(
            self.path, self.name)
        if self.is_finite_strain:
            # finite strain options
            bopts = mgis_bv.FiniteStrainBehaviourOptions()
            bopts.stress_measure = mgis_bv.FiniteStrainBehaviourOptionsStressMeasure.PK1
            bopts.tangent_operator = mgis_bv.FiniteStrainBehaviourOptionsTangentOperator.DPK1_DF
            self.behaviour = mgis_bv.load(bopts, self.path, self.name,
                                          self.hypothesis)
        else:
            self.behaviour = mgis_bv.load(self.path, self.name,
                                          self.hypothesis)

    def set_data_manager(self, degree, ngauss, mesh):
        # Setting the material data manager
        self.data_manager = mgis_bv.MaterialDataManager(self.behaviour, ngauss)
        self.update_material_properties(degree, mesh)

    def update_parameters(self, parameters):
        for (key, value) in parameters.items():
            if key in self.behaviour.iparams:
                self.behaviour.setIntegerParameter(key, value)
            elif key in self.behaviour.usparams:
                self.behaviour.setUnsignedShortParameter(key, value)
            else:
                self.behaviour.setParameter(key, value)
            self.parameters[key] = value

    def update_material_properties(self,
                                   degree,
                                   mesh,
                                   material_properties=None):
        if material_properties is not None:
            self.material_properties = material_properties
        for s in [self.data_manager.s0, self.data_manager.s1]:
            for (key, value) in self.material_properties.items():
                if isinstance(value, numbers.Real):
                    mgis_bv.setMaterialProperty(s, key, value)
                else:
                    values = compute_on_quadrature(
                        value, mesh, degree).vector().get_local()
                    mgis_bv.setMaterialProperty(
                        s, key, values,
                        mgis_bv.MaterialStateManagerStorageMode.LocalStorage)

    def update_external_state_variables(self, degree, mesh,
                                        external_state_variables):
        s = self.data_manager.s1
        for (key, value) in external_state_variables.items():
            if isinstance(value, numbers.Real):
                mgis_bv.setExternalStateVariable(s, key, value)
            elif isinstance(value, dolfin.Constant):
                mgis_bv.setExternalStateVariable(s, key, float(value))
            else:
                if isinstance(value, Var):
                    value.update()
                    values = value.function.vector().get_local()
                else:
                    values = compute_on_quadrature(
                        value, mesh, degree).vector().get_local()
                mgis_bv.setExternalStateVariable(
                    s, key, values,
                    mgis_bv.MaterialStateManagerStorageMode.LocalStorage)

    def get_parameter(self, name):
        """
        Returns the value of a parameter given to this material (at
        construction or by `update_parameters`), or its default value
        otherwise.

        Note that the parameters are set in the behaviour library: they
        are shared by all the materials using the same behaviour and
        modelling hypothesis, so the value returned is the one given to
        this material, not the one given later to another material.
        """
        if name in self.parameters:
            return self.parameters[name]
        if name in self.behaviour.iparams:
            return self.behaviour.getIntegerParameterDefaultValue(name)
        if name in self.behaviour.usparams:
            return self.behaviour.getUnsignedShortParameterDefaultValue(name)
        return self.behaviour.getParameterDefaultValue(name)

    def get_parameter_names(self):
        return self.behaviour.params

    def get_material_property_names(self):
        return [svar.name for svar in self.behaviour.mps]

    def get_external_state_variable_names(self):
        return [svar.name for svar in self.behaviour.external_state_variables]

    def get_internal_state_variable_names(self):
        return [svar.name for svar in self.behaviour.internal_state_variables]

    def get_gradient_names(self):
        return [svar.name for svar in self.behaviour.gradients]

    def get_flux_names(self):
        return [svar.name for svar in self.behaviour.thermodynamic_forces]

    def get_material_property_sizes(self):
        return [
            mgis_bv.getVariableSize(svar, self.hypothesis)
            for svar in self.behaviour.mps
        ]

    def get_external_state_variable_sizes(self):
        return [
            mgis_bv.getVariableSize(svar, self.hypothesis)
            for svar in self.behaviour.external_state_variables
        ]

    def get_internal_state_variable_sizes(self):
        return [
            mgis_bv.getVariableSize(svar, self.hypothesis)
            for svar in self.behaviour.internal_state_variables
        ]

    def get_gradient_sizes(self):
        return [
            mgis_bv.getVariableSize(svar, self.hypothesis)
            for svar in self.behaviour.gradients
        ]

    def get_flux_sizes(self):
        return [
            mgis_bv.getVariableSize(svar, self.hypothesis)
            for svar in self.behaviour.thermodynamic_forces
        ]

    def get_tangent_block_names(self):
        return [(t[0].name, t[1].name)
                for t in self.behaviour.tangent_operator_blocks]

    def get_tangent_block_sizes(self):
        return [
            tuple([mgis_bv.getVariableSize(tt, self.hypothesis) for tt in t])
            for t in self.behaviour.tangent_operator_blocks
        ]
