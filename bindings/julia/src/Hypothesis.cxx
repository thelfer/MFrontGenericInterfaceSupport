/*!
 * \file   bindings/julia/src/Hypothesis.cxx
 * \brief
 * \author Thomas Helfer
 * \date   14/05/2019
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <jlcxx/jlcxx.hpp>
#include "MGIS/Behaviour/Hypothesis.hxx"
#include "MGIS/Julia/JuliaUtilities.hxx"

void declareHypothesis(jlcxx::Module& m) {
  using mgis::behaviour::Hypothesis;

  mgis::behaviour::Hypothesis (*fromString)(const std::string&) =
      &mgis::behaviour::fromString;

  m.add_bits<Hypothesis>("Hypothesis");
  m.set_const("AXISYMMETRICALGENERALISEDPLANESTRAIN",
              Hypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN);
  m.set_const("AxisymmetricalGeneralisedPlaneStrain",
              Hypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN);
  m.set_const("AXISYMMETRICALGENERALISEDPLANESTRESS",
              Hypothesis::AXISYMMETRICALGENERALISEDPLANESTRESS);
  m.set_const("AxisymmetricalGeneralisedPlaneStress",
              Hypothesis::AXISYMMETRICALGENERALISEDPLANESTRESS);
  m.set_const("AXISYMMETRICAL", Hypothesis::AXISYMMETRICAL);
  m.set_const("Axisymmetrical", Hypothesis::AXISYMMETRICAL);
  m.set_const("PLANESTRESS", Hypothesis::PLANESTRESS);
  m.set_const("PlaneStress", Hypothesis::PLANESTRESS);
  m.set_const("PLANESTRAIN", Hypothesis::PLANESTRAIN);
  m.set_const("PlaneStrain", Hypothesis::PLANESTRAIN);
  m.set_const("GENERALISEDPLANESTRAIN", Hypothesis::GENERALISEDPLANESTRAIN);
  m.set_const("GeneralisedPlaneStrain", Hypothesis::GENERALISEDPLANESTRAIN);
  m.set_const("TRIDIMENSIONAL", Hypothesis::TRIDIMENSIONAL);
  m.set_const("Tridimensional", Hypothesis::TRIDIMENSIONAL);

  m.method("getSpaceDimension", &mgis::behaviour::getSpaceDimension);
  m.method("getStensorSize", &mgis::behaviour::getStensorSize);
  m.method("getTensorSize", &mgis::behaviour::getTensorSize);
  m.method("toString", &mgis::behaviour::toString);
  m.method("fromString", fromString);
}  // end of declareHypothesis
