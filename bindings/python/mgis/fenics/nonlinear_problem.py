#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
MFrontNonlinearProblem and MFrontOptimisation classes

@author: Jeremy Bleyer, Ecole des Ponts ParisTech,
Laboratoire Navier (ENPC,IFSTTAR,CNRS UMR 8205)
@email: jeremy.bleyer@enpc.f
"""
import numbers
from dolfin import *
from .utils import *
from .gradient_flux import *
from .. import behaviour as mgis_bv
try:
    from ufl_legacy import shape
except ImportError:
    from ufl import shape

SymGrad = {
    mgis_bv.Hypothesis.Tridimensional: lambda u: sym(grad(u)),
    mgis_bv.Hypothesis.PlaneStrain: lambda u: sym(grad(u)),
    mgis_bv.Hypothesis.PlaneStress: lambda u: sym(grad(u)),
    mgis_bv.Hypothesis.Axisymmetrical: lambda r, u: sym(axi_grad(r, u)),
}
Grad = {
    mgis_bv.Hypothesis.Tridimensional: lambda u: grad(u),
    mgis_bv.Hypothesis.PlaneStrain: lambda u: grad(u),
    mgis_bv.Hypothesis.PlaneStress: lambda u: grad(u),
    mgis_bv.Hypothesis.Axisymmetrical: lambda r, u: grad(u),
}
Id_Grad = {
    mgis_bv.Hypothesis.Tridimensional: lambda u: Identity(3) + grad(u),
    mgis_bv.Hypothesis.PlaneStrain: lambda u: Identity(3) + grad_3d(u),
    mgis_bv.Hypothesis.PlaneStress: lambda u: Identity(3) + grad_3d(u),
    mgis_bv.Hypothesis.Axisymmetrical:
    lambda r, u: Identity(3) + axi_grad(r, u),
}

predefined_gradients = {
    "Strain": SymGrad,
    "TemperatureGradient": Grad,
    "DeformationGradient": Id_Grad,
}

predefined_external_state_variables = {"Temperature": Constant(293.15)}


def list_predefined_gradients():
    print("'TFEL gradient name'   (Available hypotheses)")
    print("---------------------------------------------")
    for (g, value) in predefined_gradients.items():
        print("{:22} {}".format("'{}'".format(g),
                                tuple(str(v) for v in value.keys())))
    print("")


class AbstractNonlinearProblem:
    """
    This class handles the definition and resolution of a nonlinear problem associated with a `MFrontNonlinearMaterial`.
    """
    def __init__(self, u, material, quadrature_degree=2, bcs=None):
        self.u = u
        self.V = self.u.function_space()
        self.u_ = TestFunction(self.V)
        self.du = TrialFunction(self.V)
        self.mesh = self.V.mesh()
        self.material = material
        self.axisymmetric = (
            self.material.hypothesis == mgis_bv.Hypothesis.Axisymmetrical)
        self.integration_type = (
            mgis_bv.IntegrationType.IntegrationWithConsistentTangentOperator)

        self._before_update_constitutive_law_callbacks = []

        self.quadrature_degree = quadrature_degree

        cell = self.mesh.ufl_cell()
        W0e = get_quadrature_element(cell, self.quadrature_degree)
        # scalar quadrature space
        self.W0 = FunctionSpace(self.mesh, W0e)
        # compute Gauss points numbers
        self.ngauss = Function(self.W0).vector().local_size()
        # Set data manager
        self.material.set_data_manager(self.quadrature_degree, self.ngauss,
                                       self.mesh)
        # dummy function used for computing global quantity
        self._dummy_function = Function(self.W0)

        if self.material.hypothesis == mgis_bv.Hypothesis.Tridimensional:
            if self.u.geometric_dimension() != 3:
                warning(
                    "Conflicting geometric dimension and material hypothesis")
        else:
            if self.u.geometric_dimension() != 2:
                warning(
                    "Conflicting geometric dimension and material hypothesis")

        if bcs is None:
            self.bcs = []
        else:
            self.bcs = bcs
        self.dx = Measure(
            "dx",
            metadata={
                "quadrature_degree": self.quadrature_degree,
                "quadrature_scheme": "default",
            },
        )
        if self.axisymmetric:
            x = SpatialCoordinate(self.mesh)
            self._r = x[0]
            self.axi_coeff = 2 * pi * abs(x[0])
        else:
            self.axi_coeff = 1

        self._Fext = None
        self._init = True

        self.dt = 0

        if self.material.rotation_matrix is not None:
            if isinstance(self.material.rotation_matrix,
                          (list, tuple, np.ndarray)):
                self.rotation_values = np.asarray(
                    self.material.rotation_matrix).ravel()
            else:
                self.rotation_values = compute_on_quadrature(
                    self.material.rotation_matrix, self.mesh,
                    self.quadrature_degree)
                self.rotation_values = self.rotation_values.vector().get_local(
                )

        self.state_variables = {
            "internal":
            None,
            "external":
            dict.fromkeys(self.material.get_external_state_variable_names(),
                          None),
        }
        self.gradients = dict.fromkeys(self.material.get_gradient_names(),
                                       None)
        self.initialize_fluxes()
        self.initialize_internal_state_variables()

    def automatic_registration(self):
        """
        Performs automatic registration of predefined Gradients or external state variables.
        """
        for (name, value) in self.gradients.items():
            if value is None:
                case = predefined_gradients.get(name, None)
                if case is not None:
                    if self.u.ufl_element().family() == "Mixed":
                        error_msg = "Automatic registration cannot be used with mixed function spaces.\n"
                        error_msg += (
                            "Gradient '{}' must be registered explicitly.".
                            format(name))
                        raise NotImplementedError(error_msg)
                    else:
                        if self.axisymmetric:
                            var = (self._r, self.u)
                        else:
                            var = (self.u, )
                    expr = case[self.material.hypothesis](*var)
                    self.register_gradient(name, expr)
                    print("Automatic registration of '{}' as {}.\n".format(
                        name, str(expr)))
        for (name, value) in self.state_variables["external"].items():
            if name in predefined_external_state_variables and value is None:
                if self.u.name() == name:
                    self.register_external_state_variable(name, self.u)
                    print(
                        "Automatic registration of '{}' as an external state variable.\n"
                        .format(name))
                elif predefined_external_state_variables.get(name, None):
                    val = predefined_external_state_variables[name]
                    self.register_external_state_variable(name, val)
                    print(
                        "Automatic registration of '{}' as a Constant value = {}.\n"
                        .format(name, float(val)))

    def define_form(self):
        # residual form (internal forces)
        self.residual = (sum([
            inner(g.variation(self.u_), f.function)
            for (f, g) in zip(self.fluxes.values(), self.gradients.values())
        ]) * self.axi_coeff * self.dx)
        if self._Fext is not None:
            self.residual -= self._Fext
        self.compute_tangent_form()

    def compute_tangent_form(self):
        """Computes derivative of residual"""
        # derivatives of variable u
        self.tangent_form = derivative(self.residual, self.u, self.du)
        # derivatives of fluxes
        for f in self.fluxes.values():
            for (t, dg) in zip(f.tangent_blocks.values(), f.variables):
                tdg = t * dg.variation(self.du)
                if len(shape(t)) > 0 and shape(t)[0] == 1:
                    tdg = tdg[0]
                self.tangent_form += derivative(self.residual, f.function, tdg)
        # derivatives of internal state variables
        for s in self.state_variables["internal"].values():
            for (t, dg) in zip(s.tangent_blocks.values(), s.variables):
                tdg = t * dg.variation(self.du)
                if len(shape(t)) > 0 and shape(t)[0] == 1:
                    tdg = tdg[0]
                self.tangent_form += derivative(self.residual, s.function, tdg)

    def register_gradient(self, name, expression):
        """
        Register a MFront gradient with a UFL expression.

        Parameters
        ----------
        name : str
            Name of the MFront gradient to be registered.
        expression : UFL expression
            UFL expression corresponding to the gradient
        """
        pos = self.material.get_gradient_names().index(name)
        size = self.material.get_gradient_sizes()[pos]
        vtype = self.material.behaviour.gradients[pos].type
        if vtype == mgis_bv.VariableType.Tensor:
            symmetric = False
        elif vtype == mgis_bv.VariableType.Stensor:
            symmetric = True
        else:
            symmetric = None
        self.gradients.update({
            name:
            Gradient(
                self.u,
                expression,
                name,
                self.material.hypothesis,
                symmetric=symmetric,
            )
        })

    def register_external_state_variable(self, name, expression):
        """
        Register a MFront external state variable with a UFL expression.

        Parameters
        ----------
        name : str
            Name of the MFront external state variable to be registered.
        expression : UFL expression, `dolfin.Constant`, real number
            Expression corresponding to the external state variable
        """
        pos = self.material.get_external_state_variable_names().index(name)
        size = self.material.get_external_state_variable_sizes()[pos]
        vtype = self.material.behaviour.external_state_variables[pos].type
        if vtype != mgis_bv.VariableType.Scalar:
            raise NotImplementedError(
                "Only scalar external state variables are handled")
        if isinstance(expression, numbers.Real):
            expression = Constant(float(expression))
        self.state_variables["external"].update(
            {name: Var(self.u, expression, name, self.material.hypothesis)})

    def set_loading(self, Fext):
        """
        Adds external forces to residual form

        Parameters
        ----------
        Fext : UFL expression
            Action :math:`L(u)` of the external force linear form on the mechanical field
        """
        self._Fext = ufl.replace(Fext, {self.u: self.u_})

    def initialize_external_state_variables(self):
        for (s, size) in zip(
                self.material.get_external_state_variable_names(),
                self.material.get_external_state_variable_sizes(),
        ):
            state_var = self.state_variables["external"][s]
            if isinstance(state_var, Constant):
                mgis_bv.setExternalStateVariable(self.material.data_manager.s0,
                                                 s, float(state_var))
            else:
                if isinstance(state_var, Var):
                    state_var.initialize_function(self.mesh,
                                                  self.quadrature_degree)
                    values = state_var.function.vector().get_local()
                else:
                    values = (compute_on_quadrature(
                        state_var, self.mesh,
                        self.quadrature_degree).vector().get_local())
                mgis_bv.setExternalStateVariable(
                    self.material.data_manager.s0,
                    s,
                    values,
                    mgis_bv.MaterialStateManagerStorageMode.LocalStorage,
                )

    def initialize_gradients(self):
        buff = 0
        for (g, size) in zip(self.material.get_gradient_names(),
                             self.material.get_gradient_sizes()):
            gradient = self.gradients[g]
            try:
                gradient.initialize_function(self.mesh, self.quadrature_degree)
            except:
                raise ValueError(
                    "Gradient '{}' has not been registered.".format(g))
            grad_vals = gradient.function.vector().get_local()
            if gradient.shape > 0:
                grad_vals = grad_vals.reshape(
                    (self.material.data_manager.n, gradient.shape))
            else:
                grad_vals = grad_vals[:, np.newaxis]
            self.material.data_manager.s0.gradients[:, buff:buff +
                                                    size] = grad_vals
            buff += size
        if self.material.rotation_matrix is not None:
            # all the gradients are rotated at once, from the global frame to
            # the material frame, as in update_gradients
            mgis_bv.rotateGradients(
                self.material.data_manager.s0.gradients.reshape(-1),
                self.material.behaviour, self.rotation_values)

    def initialize_fluxes(self):
        fluxes = []
        for (f, size) in zip(self.material.get_flux_names(),
                             self.material.get_flux_sizes()):
            flux = Flux(f, size, self.material.hypothesis)
            flux.initialize_function(self.mesh, self.quadrature_degree)
            fluxes.append(flux)
        self.fluxes = dict(zip(self.material.get_flux_names(), fluxes))

    def initialize_internal_state_variables(self):
        state_variables = []
        for (s, size) in zip(
                self.material.get_internal_state_variable_names(),
                self.material.get_internal_state_variable_sizes(),
        ):
            state_variable = InternalStateVariable(s, size,
                                                   self.material.hypothesis)
            state_variable.initialize_function(self.mesh,
                                               self.quadrature_degree)
            state_variables.append(state_variable)
        self.state_variables["internal"] = dict(
            zip(self.material.get_internal_state_variable_names(),
                state_variables))

    def initialize_tangent_blocks(self):
        for (f, size) in zip(self.material.get_flux_names(),
                             self.material.get_flux_sizes()):
            flux_gradients = []
            for t in self.material.get_tangent_block_names():
                if t[0] == f:
                    try:
                        flux_gradients.append(self.gradients[t[1]])
                    except:
                        value = self.state_variables["external"].get(
                            t[1], None)
                        if value is not None and isinstance(value, Var):
                            flux_gradients.append(value)
                        else:
                            raise ValueError(
                                "'{}' could not be associated with a registered gradient or state variable."
                                .format(t[1]))
            self.fluxes[f].initialize_tangent_blocks(flux_gradients)

        for (s, size) in zip(
                self.material.get_internal_state_variable_names(),
                self.material.get_internal_state_variable_sizes(),
        ):
            state_var_gradients = []
            for t in self.material.get_tangent_block_names():
                if t[0] == s:
                    try:
                        state_var_gradients.append(self.gradients[t[1]])
                    except:
                        value = self.state_variables["external"].get(
                            t[1], None)
                        if value is not None and isinstance(value, Var):
                            state_var_gradients.append(value)
                        else:
                            raise ValueError(
                                "'{}' could not be associated with a registered gradient or state variable."
                                .format(t[1]))
            self.state_variables["internal"][s].initialize_tangent_blocks(
                state_var_gradients)

    def initialize(self):
        """
        Initializes the functions associated with gradients, fluxes, external
        and internal state variables objects and the corresponding tangent blocks.

        All gradients and external state variables must have been registered first.

        Automatic registration is performed at the beginning of the method call.

        This method has to be called once before calling `solve`.
        """
        self.automatic_registration()

        self.initialize_external_state_variables()
        self.initialize_gradients()
        self.initialize_tangent_blocks()

        self.define_form()

        self.block_names = self.material.get_tangent_block_names()
        self.block_shapes = self.material.get_tangent_block_sizes()
        self.flattened_block_shapes = [
            s[0] * s[1] if len(s) == 2 else s[0] for s in self.block_shapes
        ]

        self.update_constitutive_law()

        self._init = False

    def update_tangent_blocks(self):
        K = self.material.data_manager.K
        if self.material.rotation_matrix is not None:
            # all the blocks are rotated at once, out of place, so that
            # data_manager.K stays in the material frame
            gK = np.empty_like(K)
            mgis_bv.rotateTangentOperatorBlocks(gK.reshape(-1),
                                                self.material.behaviour,
                                                K.reshape(-1),
                                                self.rotation_values)
            K = gK
        buff = 0
        for (i, block) in enumerate(self.block_names):
            f, g = block
            try:
                t = self.fluxes[f].tangent_blocks[g]
            except KeyError:
                try:
                    t = self.state_variables["internal"][f].tangent_blocks[g]
                except KeyError:
                    raise KeyError(
                        "'{}' could not be found as a flux or an internal state variable."
                        .format(f))
            block_shape = self.flattened_block_shapes[i]
            tang_block_vals = K[:, buff:buff + block_shape].ravel()
            t.vector().set_local(tang_block_vals)
            t.vector().apply("insert")
            buff += block_shape

    def update_fluxes(self):
        thf = self.material.data_manager.s1.thermodynamic_forces
        if self.material.rotation_matrix is not None:
            # all the fluxes are rotated at once, out of place, so that the
            # state of the data manager stays in the material frame
            gthf = np.empty_like(thf)
            mgis_bv.rotateThermodynamicForces(gthf.reshape(-1),
                                              self.material.behaviour,
                                              thf.reshape(-1),
                                              self.rotation_values)
            thf = gthf
        buff = 0
        for (i, f) in enumerate(self.material.get_flux_names()):
            flux = self.fluxes[f]
            block_shape = self.material.get_flux_sizes()[i]
            flux_vals = thf[:, buff:buff + block_shape].ravel()
            flux.function.vector().set_local(flux_vals)
            flux.function.vector().apply("insert")
            buff += block_shape

    def update_gradients(self):
        buff = 0
        for (i, g) in enumerate(self.material.get_gradient_names()):
            gradient = self.gradients[g]
            gradient.update()
            block_shape = self.material.get_gradient_sizes()[i]
            grad_vals = gradient.function.vector().get_local()
            if gradient.shape > 0:
                grad_vals = grad_vals.reshape(
                    (self.material.data_manager.n, gradient.shape))
            else:
                grad_vals = grad_vals[:, np.newaxis]
            self.material.data_manager.s1.gradients[:, buff:buff +
                                                    block_shape] = grad_vals
            buff += block_shape
        if self.material.rotation_matrix is not None:
            # all the gradients are rotated at once, from the global frame to
            # the material frame
            mgis_bv.rotateGradients(
                self.material.data_manager.s1.gradients.reshape(-1),
                self.material.behaviour, self.rotation_values)

    def update_internal_state_variables(self):
        """Performs update of internal state variables"""
        buff = 0
        for (i, s) in enumerate(
                self.material.get_internal_state_variable_names()):
            state_var = self.state_variables["internal"][s].function
            block_shape = self.material.get_internal_state_variable_sizes()[i]
            state_var.vector().set_local(
                self.material.data_manager.s1.
                internal_state_variables[:, buff:buff + block_shape].flatten())
            state_var.vector().apply("insert")
            buff += block_shape

    def set_internal_state_variables(self):
        """Set initial value of internal state variables"""
        buff = 0
        for (i, s) in enumerate(
                self.material.get_internal_state_variable_names()):
            state_var = self.state_variables["internal"][s]
            state_var_vals = state_var.function.vector().get_local()
            if state_var.shape > 0:
                state_var_vals = state_var_vals.reshape(
                    (self.material.data_manager.n, state_var.shape))
            else:
                state_var_vals = state_var_vals[:, np.newaxis]
            block_shape = self.material.get_internal_state_variable_sizes()[i]
            self.material.data_manager.s0.internal_state_variables[:,
                                                                   buff:buff +
                                                                   block_shape] = state_var_vals
            buff += block_shape

    def add_before_update_constitutive_law_callback(self, c):
        """
        Add a callback which is called a the beginnig of the
        update_constitutive_law method
        """
        self._before_update_constitutive_law_callbacks.append(c)

    def update_constitutive_law(self):
        """Performs the consitutive law update"""
        for c in self._before_update_constitutive_law_callbacks:
            c()
        self.update_gradients()
        self.material.update_external_state_variables(
            self.quadrature_degree, self.mesh,
            self.state_variables["external"])
        # integrate the behaviour
        options = mgis_bv.BehaviourIntegrationOptions()
        options.integration_type = self.integration_type
        result = mgis_bv.integrate(
            self.material.data_manager,
            options,
            self.dt,
            0,
            self.material.data_manager.n,
        )
        if result.exit_status == -1:
            message = "behaviour integration failed"
            if result.error_message:
                message += ": " + result.error_message
            raise RuntimeError(message)
        # getting the stress and consistent tangent operator back to
        # the FEniCS world.
        self.update_fluxes()
        self.update_tangent_blocks()
        self.update_internal_state_variables()

    def get_state_variable(self,
                           name,
                           project_on=None,
                           as_tensor=False,
                           **kwargs):
        """
        Returns the function associated with an internal state variable

        Parameters
        ----------
        name : str
            Name of the internal state variable
        project_on : {None, (space, degree)}
            Either None or a tuple (space, degree) such as ("CG", 1), ("DG", 0), etc.
        kwargs : dict
            Optional keyword arguments for project operation: `solver_type` and `preconditioner_type`

        Returns
        -------
        `dolfin.Function`
            A function defined on the corresponding Quadrature function space if project_on=None (default).
            Otherwise a classical function belonging to the FunctionSpace (space, degree)

        """
        if project_on is None:
            return self.state_variables["internal"][name].function
        else:
            return self.state_variables["internal"][name].project_on(
                *project_on, as_tensor, **kwargs)

    def get_flux(self, name, project_on=None, as_tensor=False, **kwargs):
        """
        Returns the function associated with a flux

        Parameters
        ----------
        name : str
            Name of the flux
        project_on : {None, (space, degree)}
            Either None or a tuple (space, degree) such as ("CG", 1), ("DG", 0), etc.
        kwargs : dict
            Optional keyword arguments for project operation: `solver_type` and `preconditioner_type`


        Returns
        -------
        `dolfin.Function`
            A function defined on the corresponding Quadrature function space if project_on=None (default).
            Otherwise a classical function belonging to the FunctionSpace (space, degree)

        """
        if project_on is None:
            return self.fluxes[name].function
        else:
            return self.fluxes[name].project_on(*project_on, as_tensor,
                                                **kwargs)

    def get_gradient(self, name, project_on=None, as_tensor=False, **kwargs):
        """
        Returns the function associated with a gradient

        Parameters
        ----------
        name : str
            Name of the gradient
        project_on : {None, (space, degree)}
            Either None or a tuple (space, degree) such as ("CG", 1), ("DG", 0), etc.
        kwargs : dict
            Optional keyword arguments for project operation: `solver_type` and `preconditioner_type`


        Returns
        -------
        `dolfin.Function`
            A function defined on the corresponding Quadrature function space if project_on=None (default).
            Otherwise a classical function belonging to the FunctionSpace (space, degree)

        """
        if project_on is None:
            return self.gradients[name].function
        else:
            return self.gradients[name].project_on(*project_on, as_tensor,
                                                   **kwargs)

    def get_dissipated_energy(self):
        """Dissipated energy computed from MFront @DissipatedEnergy"""
        self._dummy_function.vector().set_local(
            self.material.data_manager.s1.dissipated_energies)
        self._dummy_function.vector().apply("insert")
        return assemble(self._dummy_function * self.dx)

    def get_stored_energy(self):
        """Stored energy computed from MFront @InternalEnergy"""
        self._dummy_function.vector().set_local(
            self.material.data_manager.s1.stored_energies)
        self._dummy_function.vector().apply("insert")
        return assemble(self._dummy_function * self.dx)

    def get_total_energy(self):
        """Total (stored + dissipated) energy"""
        return self.get_stored_energy() + self.get_dissipated_energy()


class MFrontNonlinearProblem(NonlinearProblem, AbstractNonlinearProblem):
    """
    This class handles the definition and resolution of a nonlinear problem
    associated with a `MFrontNonlinearMaterial`.
    """
    def __init__(self, u, material, quadrature_degree=2, bcs=None):
        """
        Parameters
        ----------
        u : `dolfin.Function`
            the unknown function
        material : `MFrontNonlinearMaterial`
            the nonlinear material instance associated with the project
        quadrature_degree : `int`, optional
            the quadrature degree used for performing the constitutive update integration. The default is 2.
        bcs : (list of) `dolfin.DirichletBC`, optional
            Dirichlet boundary conditions associated with the problem. The default is None.
        """
        NonlinearProblem.__init__(self)
        AbstractNonlinearProblem.__init__(self,
                                          u,
                                          material,
                                          quadrature_degree=quadrature_degree,
                                          bcs=bcs)
        self.solver = NewtonSolver()

    def form(self, A, P, b, x):
        # this function is called before calling F or J
        self.update_constitutive_law()
        if hasattr(self.solver, "update_pc"):
            self.solver.update_pc()
        assemble_system(self.tangent_form,
                        self.residual,
                        A_tensor=A,
                        b_tensor=b,
                        bcs=self.bcs,
                        x0=x)

    def F(self, b, x):
        pass

    def J(self, A, x):
        pass

    def solve(self, x):
        if self._init:
            self.initialize()
        solv_out = self.solver.solve(self, x)
        mgis_bv.update(self.material.data_manager)
        return solv_out


class MFrontOptimisationProblem(OptimisationProblem, AbstractNonlinearProblem):
    """
    This class handles the definition and resolution of a nonlinear optimization problem
    associated with a `MFrontNonlinearMaterial`.
    """
    def __init__(self, u, material, quadrature_degree=2, bcs=None):
        """
        Parameters
        ----------
        u : `dolfin.Function`
            the unknown function
        material : `MFrontNonlinearMaterial`
            the nonlinear material instance associated with the project
        quadrature_degree : `int`, optional
            the quadrature degree used for performing the constitutive update integration. The default is 2.
        bcs : (list of) `dolfin.DirichletBC`, optional
            Dirichlet boundary conditions associated with the problem. The default is None.
        """
        OptimisationProblem.__init__(self)
        AbstractNonlinearProblem.__init__(self,
                                          u,
                                          material,
                                          quadrature_degree=quadrature_degree,
                                          bcs=bcs)
        self.solver = PETScTAOSolver()
        self.solver.parameters["method"] = "tron"
        self.solver.parameters["line_search"] = "gpcg"

    def form(self, A, P, b, x):
        pass

    def f(self, x):
        """Objective function"""
        self.u.vector()[:] = x
        self.update_constitutive_law()
        return self.get_total_energy()

    def F(self, b, x):
        """Objective function gradient"""
        self.u.vector()[:] = x
        assemble(self.residual, b)
        if type(self.bcs) == list:
            for bc in self.bcs:
                bc.apply(b)
        else:
            self.bcs.apply(b)

    def J(self, A, x):
        """Objective function Hessian"""
        self.u.vector()[:] = x
        assemble(self.tangent_form, A)
        if type(self.bcs) == list:
            for bc in self.bcs:
                bc.apply(A)
        else:
            self.bcs.apply(A)

    def solve(self, x, lx, ux):
        """
        Solves the optimization problem

        .. math:: \\min_{lx \\leq x \\leq ux} f(x)

        Parameters
        ----------
        x : vector
            optimization variable
        lx : vector
            lower bound on variable
        ux : vector
            upper bound on variable

        """
        if self._init:
            self.initialize()
        solv_out = self.solver.solve(self, x, lx, ux)
        # the objective may have been evaluated last at another point
        # than the solution: the state is updated at the solution
        self.u.vector()[:] = x
        self.update_constitutive_law()
        mgis_bv.update(self.material.data_manager)
        return solv_out
