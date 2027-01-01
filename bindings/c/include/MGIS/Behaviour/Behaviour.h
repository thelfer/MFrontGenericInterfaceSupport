/*!
 * \file   bindings/c/include/MFront/Behaviour/Behaviour.h
 * \brief
 * \author Thomas Helfer
 * \date   24/06/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_BEHAVIOUR_BEHAVIOUR_H
#define LIB_MGIS_BEHAVIOUR_BEHAVIOUR_H

#ifdef __cplusplus
#include <cstddef>
#else /*  __cplusplus */
#include <stddef.h>
#endif /*  __cplusplus */

#include "MGIS/Config.h"
#include "MGIS/Status.h"
#include "MGIS/Behaviour/Variable.h"

#ifdef __cplusplus
#include "MGIS/Behaviour/Behaviour.hxx"
#endif /*  __cplusplus */

#ifdef __cplusplus
extern "C" {
#endif /*  __cplusplus */

#ifdef __cplusplus
using mgis_bv_FiniteStrainBehaviourOptions =
    mgis::behaviour::FiniteStrainBehaviourOptions;
#else
/*!
 * \brief an opaque structure which can only be accessed through the MGIS' API.
 */
typedef struct mgis_bv_FiniteStrainBehaviourOptions
    mgis_bv_FiniteStrainBehaviourOptions;
#endif

#ifdef __cplusplus
using mgis_bv_Behaviour = mgis::behaviour::Behaviour;
#else
/*!
 * \brief an opaque structure which can only be accessed through the MGIS' API.
 */
typedef struct mgis_bv_Behaviour mgis_bv_Behaviour;
#endif

typedef enum {
  MGIS_BV_ISOTROPIC = 0,
  MGIS_BV_ORTHOTROPIC = 1
} mgis_bv_BehaviourSymmetry;

typedef enum {
  MGIS_BV_GENERALBEHAVIOUR = 0,
  MGIS_BV_STANDARDSTRAINBASEDBEHAVIOUR = 1,
  MGIS_BV_STANDARDFINITESTRAINBEHAVIOUR = 2,
  MGIS_BV_COHESIVEZONEMODEL = 3
} mgis_bv_BehaviourType;

//! kinematic of the behaviour treated
typedef enum {
  MGIS_BV_UNDEFINEDKINEMATIC = 0,
  MGIS_BV_SMALLSTRAINKINEMATIC = 1,
  MGIS_BV_COHESIVEZONEKINEMATIC = 2,
  MGIS_BV_FINITESTRAINKINEMATIC_F_CAUCHY = 3,
  MGIS_BV_FINITESTRAINKINEMATIC_ETO_PK1 = 4
} mgis_bv_BehaviourKinematic;

//! available stress measures for finite strain behaviours
typedef enum {
  MGIS_BV_CAUCHY = 0,  //!< Cauchy stress
  MGIS_BV_PK2 = 1,     //!< Second Piola-Kirchhoff stress
  MGIS_BV_PK1 = 2      //!< First Piola-Kirchhoff stress
} mgis_bv_FiniteStrainBehavourStressMeasure;

//! available tangent operators for finite strain behaviours
typedef enum {
  MGIS_BV_DSIG_DF = 0, /*!< \brief derivative of the Cauchy stress with respect
                        *   to the deformation gradient */
  MGIS_BV_DS_DEGL = 1, /*!< \brief derivative of the second Piola-Kirchhoff
                        * stress with respect to the Green-Lagrange strain */
  MGIS_BV_DPK1_DF = 2, /*!< \brief derivative of the first Piola-Kirchhoff stress
                        *   with respect to the deformation gradient  */
  MGIS_BV_DTAU_DDF = 3 /*!< \brief derivative of the Kirchhoff stress
                        *   with respect to the spatial increment of the
                        * deformation gradient  */
} mgis_bv_FiniteStrainBehavourTangentOperator;

/*!
 * \brief allocate a new
 * `mgis_bv_FiniteStrainBehaviourOptions` object
 *
 * \param[in] o: finite strain behaviour options
 */
MGIS_C_EXPORT mgis_status mgis_bv_create_finite_strain_behaviour_options(
    mgis_bv_FiniteStrainBehaviourOptions**);
/*!
 * \brief set the stress measure option
 * \param[in] o: finite strain behaviour options
 * \param[in] s: stress measure
 */
MGIS_C_EXPORT mgis_status
mgis_bv_finite_strain_behaviour_options_set_stress_measure(
    mgis_bv_FiniteStrainBehaviourOptions* const,
    const mgis_bv_FiniteStrainBehavourStressMeasure);
/*!
 * \brief set the stress measure option
 * \param[in] o: finite strain behaviour options
 * \param[in] s: stress measure
 * s must be have the following values:
 * - `CauchyStress` (or `CAUCHY`)
 * - `SecondPiolaKirchhoffStress` (or `PK2` or `S`)
 * - `FirstPiolaKirchhoffStress` (or `PK1`)
 */
MGIS_C_EXPORT mgis_status
mgis_bv_finite_strain_behaviour_options_set_stress_measure_by_string(
    mgis_bv_FiniteStrainBehaviourOptions* const, const char* const);
/*!
 * \brief set the stress tangent operator
 * \param[in] o: finite strain behaviour options
 * \param[in] t: tangent operator
 */
MGIS_C_EXPORT mgis_status
mgis_bv_finite_strain_behaviour_options_set_tangent_operator(
    mgis_bv_FiniteStrainBehaviourOptions* const,
    const mgis_bv_FiniteStrainBehavourTangentOperator);
/*!
 * \brief set the stress tangent operator
 * \param[in] o: finite strain behaviour options
 * \param[in] t: tangent operator
 * t must be have the following values:
 * - `DSIG_DF` (or `DCAUCHY_DF`)
 * - `DS_DEGL`
 * - `DPK1_DF`
 * - `DTAU_DDF`
 */
MGIS_C_EXPORT mgis_status
mgis_bv_finite_strain_behaviour_options_set_tangent_operator_by_string(
    mgis_bv_FiniteStrainBehaviourOptions* const, const char* const);
/*!
 * \brief free the ressources associated with a
 * `mgis_bv_FiniteStrainBehaviourOptions` object
 *
 * \param[in] o: finite strain behaviour options
 */
MGIS_C_EXPORT mgis_status mgis_bv_free_finite_strain_behaviour_options(
    mgis_bv_FiniteStrainBehaviourOptions**);
/*!
 * \brief load a behaviour
 *
 * This function checks if the given behaviour is a standard finite strain
 * behaviour, i.e. is a finite strain behaviour using the standard finite strain
 * kinematic (called F-Cauchy although the stress measure can be chosen when
 * loading the behaviour)
 *
 * \param[out] r: boolean value
 * \param[in] l: library name
 * \param[in] b: behaviour name
 */
MGIS_C_EXPORT mgis_status mgis_bv_is_standard_finite_strain_behaviour(
    int*, const char* const, const char* const);
/*!
 * \brief load a behaviour
 *
 * \note This function fails for a finite strain behaviour: use
 * `mgis_bv_load_finite_strain_behaviour`.
 *
 * \param[out] ptr: behaviour
 * \param[in] l: library name
 * \param[in] b: behaviour name
 * \param[in] h: hypothesis
 */
MGIS_C_EXPORT mgis_status mgis_bv_load_behaviour(mgis_bv_Behaviour**,
                                                 const char* const,
                                                 const char* const,
                                                 const char* const);
/*!
 * \brief load a finite strain behaviour
 * \param[out] ptr: behaviour
 * \param[in] o: options
 * \param[in] l: library name
 * \param[in] b: behaviour name
 * \param[in] h: hypothesis
 */
MGIS_C_EXPORT mgis_status mgis_bv_load_finite_strain_behaviour(
    mgis_bv_Behaviour**,
    const mgis_bv_FiniteStrainBehaviourOptions* const,
    const char* const,
    const char* const,
    const char* const);
/*!
 * \brief retrieve the size of an array able to contain all the values of the
 * tangent operator
 * \param[out] s: size
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_tangent_operator_array_size(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the number of tangent operator blocks
 * \param[out] c: number of tangent operator blocks
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_number_of_tangent_operator_blocks(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief rotate gradients from the global frame to the material frame
 * \param[in,out] g: gradients
 * \param[in] b: behaviour
 * \param[in] r: rotation matrix
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_rotate_gradients_in_place(
    mgis_real* const, const mgis_bv_Behaviour* const, const mgis_real* const);
/*!
 * \brief rotate gradients from the global frame to the material frame
 * \param[out] mg: gradients in the material frame
 * \param[in] b: behaviour
 * \param[in] gg: gradients in the global frame
 * \param[in] r: rotation matrix
 * \param[in] s: number of gradients to be rotated
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_rotate_gradients_out_of_place(mgis_real* const,
                                                const mgis_bv_Behaviour* const,
                                                const mgis_real* const,
                                                const mgis_real* const);
/*!
 * \brief rotate gradients from the global frame to the material frame
 * \param[in,out] g: gradients
 * \param[in] b: behaviour
 * \param[in] r: rotation matrix
 * \param[in] s: number of gradients to be rotated
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_rotate_array_of_gradients_in_place(
    mgis_real* const,
    const mgis_bv_Behaviour* const,
    const mgis_real* const,
    const mgis_size_type);
/*!
 * \brief rotate gradients from the global frame to the material frame
 * \param[out] mg: gradients in the material frame
 * \param[in] b: behaviour
 * \param[in] gg: gradients in the global frame
 * \param[in] r: rotation matrix
 * \param[in] s: number of gradients to be rotated
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_rotate_array_of_gradients_out_of_place(
    mgis_real* const,
    const mgis_bv_Behaviour* const,
    const mgis_real* const,
    const mgis_real* const,
    const mgis_size_type);
/*!
 * \brief rotate thermodynamic forces from the material frame to the global
 * frame.
 * \param[in,out] tf: thermodynamic forces
 * \param[in] b: behaviour
 * \param[in] r: rotation matrix
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_rotate_thermodynamic_forces_in_place(
    mgis_real* const, const mgis_bv_Behaviour* const, const mgis_real* const);
/*!
 * \brief rotate thermodynamic forces from the material frame to the global
 * frame.
 * \param[out] gtf: thermodynamic forces in the global frame
 * \param[in] b: behaviour
 * \param[in] mtf: thermodynamic forces in the material frame
 * \param[in] r: rotation matrix
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_rotate_thermodynamic_forces_out_of_place(
    mgis_real* const,
    const mgis_bv_Behaviour* const,
    const mgis_real* const,
    const mgis_real* const);
/*!
 * \brief rotate thermodynamic forces from the material frame to the global
 * frame.
 * \param[in,out] tf: thermodynamic forces
 * \param[in] b: behaviour
 * \param[in] r: rotation matrix
 * \param[in] s: number of thermodynamic forces to be rotated
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_rotate_array_of_thermodynamic_forces_in_place(
    mgis_real* const,
    const mgis_bv_Behaviour* const,
    const mgis_real* const,
    const mgis_size_type);
/*!
 * \brief rotate thermodynamic forces from the material frame to the global
 * frame.
 * \param[out] gtf: thermodynamic forces in the global frame
 * \param[in] b: behaviour
 * \param[in] mtf: thermodynamic forces in the material frame
 * \param[in] r: rotation matrix
 * \param[in] s: number of thermodynamic forces to be rotated
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_rotate_array_of_thermodynamic_forces_out_of_place(
    mgis_real* const,
    const mgis_bv_Behaviour* const,
    const mgis_real* const,
    const mgis_real* const,
    const mgis_size_type);
/*!
 * \brief rotate tangent operator blocks from the material frame to the global
 * frame.
 * \param[in,out] to: tangent operator blocks
 * \param[in] b: behaviour
 * \param[in] r: rotation matrix
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_rotate_tangent_operator_blocks_in_place(
    mgis_real* const, const mgis_bv_Behaviour* const, const mgis_real* const);
/*!
 * \brief rotate tangent operator blocks from the material frame to the global
 * frame.
 * \param[out] gto: tangent operator blocks in the global frame
 * \param[in] b: behaviour
 * \param[in] mto: tangent operator blocks in the material frame
 * \param[in] r: rotation matrix
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_rotate_tangent_operator_blocks_out_of_place(
    mgis_real* const,
    const mgis_bv_Behaviour* const,
    const mgis_real* const,
    const mgis_real* const);
/*!
 * \brief rotate tangent operator blocks from the material frame to the global
 * frame.
 * \param[in,out] to: tangent operator blocks
 * \param[in] b: behaviour
 * \param[in] r: rotation matrix
 * \param[in] s: number of tangent operator blocks to be rotated
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_rotate_array_of_tangent_operator_blocks_in_place(
    mgis_real* const,
    const mgis_bv_Behaviour* const,
    const mgis_real* const,
    const mgis_size_type);
/*!
 * \brief rotate tangent operator blocks from the material frame to the global
 * frame.
 * \param[out] gto: tangent operator blocks in the global frame
 * \param[in] b: behaviour
 * \param[in] mto: tangent operator blocks in the material frame
 * \param[in] r: rotation matrix
 * \param[in] s: number of tangent operator blocks to be rotated
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_rotate_array_of_tangent_operator_blocks_out_of_place(
    mgis_real* const,
    const mgis_bv_Behaviour* const,
    const mgis_real* const,
    const mgis_real* const,
    const mgis_size_type);
/*!
 * \brief retrieve the library
 * \param[out] l: library
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_library(const char**, const mgis_bv_Behaviour* const);
/*!
 * \brief retrieve the source of the `MFront`'s file
 * \param[out] s: source
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_source(const char**, const mgis_bv_Behaviour* const);
/*!
 * \brief retrieve the author of the `MFront`'s file
 * \param[out] s: author
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_author(const char**, const mgis_bv_Behaviour* const);
/*!
 * \brief retrieve the date of the `MFront`'s file
 * \param[out] s: date
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_date(const char**, const mgis_bv_Behaviour* const);
/*!
 * \brief retrieve the validator of the `MFront`'s file
 * \param[out] s: validator
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_validator(const char**, const mgis_bv_Behaviour* const);
/*!
 * \brief retrieve the build identifier of the `MFront`'s file
 * \param[out] s: build identifier
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_build_id(const char**, const mgis_bv_Behaviour* const);
/*!
 * \brief retrieve the hypothesis
 * \param[out] h: hypothesis
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_hypothesis(const char**, const mgis_bv_Behaviour* const);
/*!
 * \brief retrieve the behaviour name
 * \param[out] b: behaviour name
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_behaviour_name(
    const char**, const mgis_bv_Behaviour* const);
/*!
 * \brief retrieve the function name
 * \param[out] b: function name
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_function_name(
    const char**, const mgis_bv_Behaviour* const);
/*!
 * \brief retrieve the `TFEL` version used to generate the behaviour
 * \param[out] v: version
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_tfel_version(
    const char**, const mgis_bv_Behaviour* const);
/*!
 * \brief retrieve the behaviour symmetry
 * \param[out] s: symmetry
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_behaviour_symmetry(
    mgis_bv_BehaviourSymmetry* const, const mgis_bv_Behaviour* const);
/*!
 * \brief retrieve the behaviour type
 * \param[out] t: behaviour type
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_behaviour_type(
    mgis_bv_BehaviourType* const, const mgis_bv_Behaviour* const);
/*!
 * \brief retrieve the behaviour kinematic
 * \param[out] k: behaviour kinematic
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_behaviour_kinematic(
    mgis_bv_BehaviourKinematic* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the size of an array able to contain the gradients' value
 * \param[out] s: size
 * \param[in]  b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_gradients_size(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the size of an array able to contain the
 * thermodynamic forces' value
 * \param[out] s: size
 * \param[in]  b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_thermodynamic_forces_size(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the number of material properties
 * \param[out] c: number of the material properties
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_number_of_material_properties(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the name of a material property
 * \param[out] c: material property name
 * \param[in] b: behaviour
 * \param[in] i: material property index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_material_property_name(
    const char**, const mgis_bv_Behaviour* const, const mgis_size_type);
/*!
 * \brief return the type of an material property
 * \param[out] t: material property type
 * \param[in] b: behaviour
 * \param[in] i: material property index
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_material_property_type(mgis_bv_VariableType* const,
                                             const mgis_bv_Behaviour* const,
                                             const mgis_size_type);
/*!
 * \brief return the size of an array able to contain all the internal state
 * variables
 * \param[out] s: size
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_internal_state_variables_size(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the number of internal state variables
 * \param[out] c: number of the internal state variables
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_number_of_internal_state_variables(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the name of an internal state variable
 * \param[out] c: internal state variable name
 * \param[in] b: behaviour
 * \param[in] i: internal state variable index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_internal_state_variable_name(
    const char**, const mgis_bv_Behaviour* const, const mgis_size_type);
/*!
 * \brief return the type of an internal state variable
 * \param[out] t: internal state variable type
 * \param[in] b: behaviour
 * \param[in] i: internal state variable index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_internal_state_variable_type(
    mgis_bv_VariableType* const,
    const mgis_bv_Behaviour* const,
    const mgis_size_type);
/*!
 * \brief return the type of an internal state variable
 * \param[out] t: internal state variable type
 * \param[in] b: behaviour
 * \param[in] n: internal state variable name
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_internal_state_variable_type_by_name(
    mgis_bv_VariableType* const,
    const mgis_bv_Behaviour* const,
    const char* const);
/*!
 * \brief return the offset of an internal state variable in the array of
 * the internal state variables
 * \param[out] o: internal state variable offset
 * \param[in]  b: behaviour
 * \param[in]  i: internal state variable index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_internal_state_variable_offset(
    mgis_size_type* const,
    const mgis_bv_Behaviour* const,
    const mgis_size_type);
/*!
 * \brief return the offset of an internal state variable in the array of
 * the internal state variables
 * \param[out] o: internal state variable offset
 * \param[in]  b: behaviour
 * \param[in]  n: internal state variable name
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_internal_state_variable_offset_by_name(
    mgis_size_type* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return the number of external state variables
 * \param[out] c: number of the external state variables
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_number_of_external_state_variables(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the name of an external state variable
 * \param[out] c: external state variable name
 * \param[in] b: behaviour
 * \param[in] i: external state variable index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_external_state_variable_name(
    const char**, const mgis_bv_Behaviour* const, const mgis_size_type);
/*!
 * \brief return the type of an external state variable
 * \param[out] t: external state variable type
 * \param[in] b: behaviour
 * \param[in] i: external state variable index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_external_state_variable_type(
    mgis_bv_VariableType* const,
    const mgis_bv_Behaviour* const,
    const mgis_size_type);
/*!
 * \brief return the type of an external state variable
 * \param[out] t: external state variable type
 * \param[in] b: behaviour
 * \param[in] n: external state variable name
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_external_state_variable_type_by_name(
    mgis_bv_VariableType* const,
    const mgis_bv_Behaviour* const,
    const char* const);
/*!
 * \brief return the offset of an external state variable in the array of
 * the external state variables
 * \param[out] o: external state variable offset
 * \param[in]  b: behaviour
 * \param[in]  i: external state variable index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_external_state_variable_offset(
    mgis_size_type* const,
    const mgis_bv_Behaviour* const,
    const mgis_size_type);
/*!
 * \brief return the offset of an external state variable in the array of
 * the external state variables
 * \param[out] o: external state variable offset
 * \param[in]  b: behaviour
 * \param[in]  n: external state variable name
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_external_state_variable_offset_by_name(
    mgis_size_type* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return the number of parameters
 * \param[out] c: number of the parameters
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_number_of_parameters(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the name of an parameter
 * \param[out] c: parameter name
 * \param[in] b: behaviour
 * \param[in] i: parameter index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_parameter_name(
    const char**, const mgis_bv_Behaviour* const, const mgis_size_type);
/*!
 * \brief set the value of a parameter
 * \param[in] b: behaviour description
 * \param[in] n: parameter name
 * \param[in] v: parameter value
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_set_parameter(
    const mgis_bv_Behaviour* const, const char* const, const double);
/*!
 * \brief return the number of integer parameters
 * \param[out] c: number of the integer parameters
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_number_of_integer_parameters(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the name of an integer parameter
 * \param[out] c: integer parameter name
 * \param[in] b: behaviour
 * \param[in] i: integer parameter index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_integer_parameter_name(
    const char**, const mgis_bv_Behaviour* const, const mgis_size_type);
/*!
 * \brief set the value of a parameter
 * \param[in] b: behaviour description
 * \param[in] n: parameter name
 * \param[in] v: parameter value
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_set_integer_parameter(
    const mgis_bv_Behaviour* const, const char* const, const int);
/*!
 * \brief return the number of unsigned short parameters
 * \param[out] c: number of the unsigned short parameters
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_number_of_unsigned_short_parameters(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the name of an unsigned short parameter
 * \param[out] c: unsigned short parameter name
 * \param[in] b: behaviour
 * \param[in] i: unsigned short parameter index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_unsigned_short_parameter_name(
    const char**, const mgis_bv_Behaviour* const, const mgis_size_type);
/*!
 * \brief set the value of a parameter
 * \param[in] b: behaviour description
 * \param[in] n: parameter name
 * \param[in] v: parameter value
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_set_unsigned_short_parameter(
    const mgis_bv_Behaviour* const, const char* const, const unsigned short);
/*!
 * \brief grant access to the default value of a parameter
 * \param[out] v: default value of the parameter
 * \param[in] b: behaviour description
 * \param[in] n: parameter name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_parameter_default_value(
    double* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief grant access to the default value of a parameter
 * \param[out] v: default value of the parameter
 * \param[in] b: behaviour description
 * \param[in] n: parameter name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_integer_parameter_default_value(
    int* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief grant access to the default value of a parameter
 * \param[out] v: default value of the parameter
 * \param[in] b: behaviour description
 * \param[in] n: parameter name
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_unsigned_short_parameter_default_value(
    unsigned short* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return true if the given variable has bounds
 * \param[out] r: returned value
 * \param[in] b: behaviour
 * \param[in] n: variable name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_has_bounds(
    int* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return true if the given variable has a lower bound
 * \param[out] r: returned value
 * \param[in] b: behaviour
 * \param[in] n: variable name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_has_lower_bound(
    int* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return true if the given variable has a upper bound
 * \param[out] r: returned value
 * \param[in] b: behaviour
 * \param[in] n: variable name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_has_upper_bound(
    int* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return the lower bound of the given variable
 * \param[out] v: returned value
 * \param[in] b: behaviour
 * \param[in] n: variable name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_lower_bound(
    long double* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return the upper bound of the given variable
 * \param[out] v: returned value
 * \param[in] b: behaviour
 * \param[in] n: variable name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_upper_bound(
    long double* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return true if the given variable has physical bounds
 * \param[out] r: returned value
 * \param[in] b: behaviour
 * \param[in] n: variable name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_has_physical_bounds(
    int* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return true if the given variable has a lower physical bound
 * \param[out] r: returned value
 * \param[in] b: behaviour
 * \param[in] n: variable name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_has_lower_physical_bound(
    int* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return true if the given variable has a upper physical bound
 * \param[out] r: returned value
 * \param[in] b: behaviour
 * \param[in] n: variable name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_has_upper_physical_bound(
    int* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return the lower physical bound of the given variable
 * \param[out] v: returned value
 * \param[in] b: behaviour
 * \param[in] n: variable name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_lower_physical_bound(
    long double* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return the upper physical bound of the given variable
 * \param[out] v: returned value
 * \param[in] b: behaviour
 * \param[in] n: variable name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_upper_physical_bound(
    long double* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return if the behaviour computes the stored energy
 * \param[out] v: returned value
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_computes_stored_energy(
    int* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return if the behaviour computes the dissipated energy
 * \param[out] v: returned value
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_computes_dissipated_energy(
    int* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return if the resolution of the implicit system by the behaviour can
 * start from the state variables at the end of the time step
 * \param[out] v: returned value
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_uses_final_state_as_initial_estimate(
    int* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the number of initialize functions
 * \param[out] c: number of the initialize functions
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_number_of_initialize_functions(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the name of an initialize function
 * \param[out] n: initialize function name
 * \param[in] b: behaviour
 * \param[in] i: initialize function index
 * \note the initialize functions are sorted by name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_initialize_function_name(
    const char**, const mgis_bv_Behaviour* const, const mgis_size_type);
/*!
 * \brief return the size of an array able to contain the inputs of an
 * initialize function
 * \param[out] s: size
 * \param[in] b: behaviour
 * \param[in] f: initialize function name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_initialize_function_inputs_size(
    mgis_size_type* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return the number of inputs of an initialize function
 * \param[out] c: number of the inputs
 * \param[in] b: behaviour
 * \param[in] f: initialize function name
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_number_of_initialize_function_inputs(
    mgis_size_type* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return the name of an input of an initialize function
 * \param[out] n: input name
 * \param[in] b: behaviour
 * \param[in] f: initialize function name
 * \param[in] i: input index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_initialize_function_input_name(
    const char**,
    const mgis_bv_Behaviour* const,
    const char* const,
    const mgis_size_type);
/*!
 * \brief return the type of an input of an initialize function
 * \param[out] t: input type
 * \param[in] b: behaviour
 * \param[in] f: initialize function name
 * \param[in] i: input index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_initialize_function_input_type(
    mgis_bv_VariableType* const,
    const mgis_bv_Behaviour* const,
    const char* const,
    const mgis_size_type);
/*!
 * \brief return the offset of an input of an initialize function in the
 * array of the inputs
 * \param[out] o: input offset
 * \param[in] b: behaviour
 * \param[in] f: initialize function name
 * \param[in] i: input index
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_initialize_function_input_offset(
    mgis_size_type* const,
    const mgis_bv_Behaviour* const,
    const char* const,
    const mgis_size_type);
/*!
 * \brief return the number of post-processings
 * \param[out] c: number of the post-processings
 * \param[in] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_number_of_post_processings(
    mgis_size_type* const, const mgis_bv_Behaviour* const);
/*!
 * \brief return the name of a post-processing
 * \param[out] n: post-processing name
 * \param[in] b: behaviour
 * \param[in] i: post-processing index
 * \note the post-processings are sorted by name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_post_processing_name(
    const char**, const mgis_bv_Behaviour* const, const mgis_size_type);
/*!
 * \brief return the size of an array able to contain the outputs of a
 * post-processing
 * \param[out] s: size
 * \param[in] b: behaviour
 * \param[in] p: post-processing name
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_post_processing_outputs_size(
    mgis_size_type* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return the number of outputs of a post-processing
 * \param[out] c: number of the outputs
 * \param[in] b: behaviour
 * \param[in] p: post-processing name
 */
MGIS_C_EXPORT mgis_status
mgis_bv_behaviour_get_number_of_post_processing_outputs(
    mgis_size_type* const, const mgis_bv_Behaviour* const, const char* const);
/*!
 * \brief return the name of an output of a post-processing
 * \param[out] n: output name
 * \param[in] b: behaviour
 * \param[in] p: post-processing name
 * \param[in] i: output index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_post_processing_output_name(
    const char**,
    const mgis_bv_Behaviour* const,
    const char* const,
    const mgis_size_type);
/*!
 * \brief return the type of an output of a post-processing
 * \param[out] t: output type
 * \param[in] b: behaviour
 * \param[in] p: post-processing name
 * \param[in] i: output index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_post_processing_output_type(
    mgis_bv_VariableType* const,
    const mgis_bv_Behaviour* const,
    const char* const,
    const mgis_size_type);
/*!
 * \brief return the offset of an output of a post-processing in the array of
 * the outputs
 * \param[out] o: output offset
 * \param[in] b: behaviour
 * \param[in] p: post-processing name
 * \param[in] i: output index
 */
MGIS_C_EXPORT mgis_status mgis_bv_behaviour_get_post_processing_output_offset(
    mgis_size_type* const,
    const mgis_bv_Behaviour* const,
    const char* const,
    const mgis_size_type);
/*!
 * \brief free the memory associated with the given behaviour.
 * \param[in,out] b: behaviour
 */
MGIS_C_EXPORT mgis_status mgis_bv_free_behaviour(mgis_bv_Behaviour**);

#ifdef __cplusplus
}  // end of extern "C"
#endif

#endif /* LIB_MGIS_BEHAVIOUR_BEHAVIOUR_H */
