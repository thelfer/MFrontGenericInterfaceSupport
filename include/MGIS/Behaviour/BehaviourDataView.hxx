/*!
 * \file   include/MGIS/Behaviour/BehaviourDataView.hxx
 * \brief
 * \author Thomas Helfer
 * \date   02/07/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_BEHAVIOUR_BEHAVIOURDATAVIEW_HXX
#define LIB_MGIS_BEHAVIOUR_BEHAVIOURDATAVIEW_HXX

#ifdef __cplusplus
#include <iosfwd>
#include "MGIS/Config.hxx"
#else
#include "MGIS/Config-c.h"
#endif /* __cplusplus */

#include "MGIS/Behaviour/StateView.hxx"

#ifdef __cplusplus
extern "C" {
#endif /* __cplusplus */

//! \brief a simple alias
typedef struct mgis_bv_BehaviourDataView mgis_bv_BehaviourDataView;

//! \brief view on the data associated with an integration point
struct mgis_bv_BehaviourDataView {
  /*!
   * \brief pointer to a buffer used to store error message
   *
   * \note This pointer can be nullptr.  If not null, the pointer must
   * point to a buffer which is at least 512 characters wide (longer
   * error message are truncated).  This caller must ensure
   * thread-safety (i.e. each thread shall have its own buffer).
   */
  char* error_message;
  //! \brief time increment
  mgis_real dt;
  /*!
   * \brief the stiffness matrix.
   *
   * On input, the first element of K (K[0]) must contain the type of type
   * of computation to be performed.
   *
   * If K[0] is greater than 500, the state variables at the end of the time
   * step contain an estimate of their values (see the `integrate` function).
   *
   * Let K0 be equal to:
   *
   * - K[0] - 1000 if K[0] is greater than 500
   * - K[0] otherwise.
   *
   * If K0 is greater than 50, the speed of sound is computed.
   *
   * Let Ke be equal to:
   *
   * - K0 - 100 if K0 is greater than 50
   * - K0 otherwise.
   *
   * If Ke is negative, only the prediction operator is computed and
   * no behaviour integration is performed.
   *
   * Ke has the following meaning:
   *
   * - if Ke is lower than -2.5, the tangent operator must be
   *   computed.
   * - if Ke is in [-2.5:-1.5]: the secant operator must be
   *   computed.
   * - if Ke is in [-1.5:-0.5]: the elastic operator must be
   *   computed.
   * - if Ke is in [-0.5:0.5]: the behaviour integration is
   *   performed, but no stiffness matrix.
   * - if Ke is in [0.5:1.5]: the elastic operator must be
   *   computed.
   * - if Ke is in [1.5:2.5]: the secant operator must be
   *   computed.
   * - if Ke is in [2.5:3.5]: the tangent operator must be
   *   computed.
   * - if Ke is greater than 3.5, the consistent tangent operator
   *   must be computed.
   *
   * Other values of K are meant to store behaviour's option. This
   * is currently only meaningful for finite strain behaviours.
   *
   * For finite strain behaviours, K[1] holds the choice of the stress
   * measure used:
   * - if K[1] < 0.5, the Cauchy stress is used
   * - if 0.5 < K[1] < 1.5, the second Piola-Kirchoff stress is used
   * - if 1.5 < K[1] < 2.5, the first Piola-Kirchoff stress is used
   *
   * For finite strain behaviours, K[2] holds the choice of the
   * consistent tangent operator returned by the behaviour:
   * - if K[2]<0.5, the derivative of the Cauchy stress with respect
   *   to the deformation gradient is returned
   * - if 0.5<K[2]<1.5, the derivative of the second Piola-Kirchoff
   *   stress with respect to the Green-Lagrange strain
   *   is returned
   * - if 1.5<K[2]<2.5, the derivative of the first Piola-Kirchoff
   *   stress with respect to the deformation gradient is returned
   * - if 2.5<K[2]<3.5, the derivative of the Kirchhoff stress with
   *   respect to the spatial increment of the deformation gradient
   *   is returned
   */
  mgis_real* K;
  /*!
   * \brief proposed time step increment increase factor
   *
   * The calling solver shall set a suitable value on input
   * depending on its policy **before** each call to integrate.
   *
   * For instance, if the solver want to limit the increase to 20% at most, it
   * shall set it to 1.2. But setting it to 1, the solver won't allow the
   * behaviour to request an increase of the time step.
   */
  mgis_real* rdt;
  //! \brief speed of sound (only computed if requested)
  mgis_real* speed_of_sound;
  //! \brief state at the beginning of the time step
  mgis_bv_InitialStateView s0;
  //! \brief state at the end of the time step
  mgis_bv_StateView s1;
};

#ifdef __cplusplus
}
#endif /* __cplusplus */

#ifdef __cplusplus

namespace mgis::behaviour {

  //! \brief a simple alias
  using BehaviourDataView = ::mgis_bv_BehaviourDataView;

  /*!
   * \brief print a detailled (verbose) description of the data associated
   * with an integration point using a markdown format
   * \param[in] os: ouptut stream
   * \param[in] d: behaviour
   * \param[in] d: behaviour data
   * \param[in] l: title level
   */
  MGIS_EXPORT void print_markdown(std::ostream&,
                                  const Behaviour&,
                                  const BehaviourDataView&,
                                  const mgis::size_type);

}  // end of namespace mgis::behaviour

#endif /* __cplusplus */

#endif /* LIB_MGIS_BEHAVIOUR_BEHAVIOURDATAVIEW_HXX */
