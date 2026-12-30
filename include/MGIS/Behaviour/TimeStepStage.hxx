/*!
 * \file   MGIS/Behaviour/TimeStepStage.hxx
 * \brief
 * \author Thomas Helfer
 * \date   24/01/2026
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_BEHAVIOUR_TIMESTEPSTAGE_HXX
#define LIB_MGIS_BEHAVIOUR_TIMESTEPSTAGE_HXX

namespace mgis::behaviour {

  /*!
   * \brief an enumeration describing either the beginning of the time step or
   * the end of the time step
   */
  enum struct TimeStepStage { BEGINNING_OF_TIME_STEP, END_OF_TIME_STEP };
  //! \brief variable associated with the beginning of the time step
  inline constexpr auto bts = TimeStepStage::BEGINNING_OF_TIME_STEP;
  //! \brief variable associated with the end of the time step
  inline constexpr auto ets = TimeStepStage::END_OF_TIME_STEP;

}  // end of namespace mgis::behaviour

#endif /* LIB_MGIS_BEHAVIOUR_TIMESTEPSTAGE_HXX */
