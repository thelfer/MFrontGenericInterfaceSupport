/*!
 * \file   bindings/julia/src/BehaviourDataView.cxx
 * \brief
 * \author Thomas Helfer
 * \date   19/05/2019
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <jlcxx/jlcxx.hpp>
#include "MGIS/Behaviour/BehaviourDataView.hxx"
#include "MGIS/Julia/JuliaUtilities.hxx"

void declareBehaviourDataView();

void declareBehaviourDataView(jlcxx::Module& m) {
  m.add_type<mgis::behaviour::BehaviourDataView>("BehaviourDataView");
}  // end of declareBehaviourDataView
