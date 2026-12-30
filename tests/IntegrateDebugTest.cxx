/*!
 * \file   IntegrateTest.cxx
 * \brief
 * \author Thomas Helfer
 * \date   03/08/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <iostream>
#include "MGIS/Behaviour/State.hxx"
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MGIS/Behaviour/BehaviourData.hxx"
#include "MGIS/Behaviour/MaterialDataManager.hxx"
#include "MGIS/Behaviour/Integrate.hxx"
#include "MGIS/Behaviour/BehaviourIntegrationFailureAnalyser.hxx"

int main(const int argc, const char* const* argv) {
  using namespace mgis;
  using namespace mgis::behaviour;
  if (argc != 2) {
    std::cerr << "IntegrateTest: invalid number of arguments\n";
    std::exit(-1);
  }
  try {
    const auto b = load(argv[1], "NortonFailure", Hypothesis::TRIDIMENSIONAL);
    auto d = BehaviourData{b};
    const auto de = 5.e-5;
    d.dt = 180;
    // initialize the states
    setExternalStateVariable(d.s1, "Temperature", 293.15);
    // copy d.s1 in d.s0
    update(d);
    d.s1.gradients[0] = de;
    // integration
    d.K[0] = 0;
    d.rdt = 1;
    auto v = make_view(d);
    // the failure report is written in a known file
    debug::setBehaviourIntegrationFailureAnalysisFileNameGenerator(
        [](std::string_view, std::string_view, std::string_view) {
          return std::string{"IntegrateDebugTest-report.md"};
        });
    // checks that the integration failed and that the report was written
    auto check_failure_report = [](const int r) {
      if ((r == 0) || (r == 1)) {
        std::cerr << "integration did not fail: " << r << "\n";
        return false;
      }
      std::ifstream report("IntegrateDebugTest-report.md");
      std::ostringstream content;
      content << report.rdbuf();
      if (content.str().find("- behaviour: NortonFailure") ==
          std::string::npos) {
        std::cerr << "no integration failure report\n";
        return false;
      }
      return true;
    };
    std::remove("IntegrateDebugTest-report.md");
    if (!check_failure_report(integrate_debug(v, b))) {
      return EXIT_FAILURE;
    }
    // same check on a range of the integration points of a material data
    // manager
    auto m = MaterialDataManager{b, 2};
    setExternalStateVariable(m.s1, "Temperature", 293.15);
    update(m);
    m.s1.gradients[6] = de;
    std::remove("IntegrateDebugTest-report.md");
    if (!check_failure_report(integrate_debug(
            m, IntegrationType::INTEGRATION_NO_TANGENT_OPERATOR, 180, 1, 2))) {
      return EXIT_FAILURE;
    }
  } catch (std::exception& e) {
    std::cerr << e.what() << '\n';
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
