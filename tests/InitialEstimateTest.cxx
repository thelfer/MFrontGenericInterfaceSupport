/*!
 * \file   InitialEstimateTest.cxx
 * \brief  This file tests the `use_final_state_as_initial_estimate` option.
 * \author Tristan Chenaille
 * \date   01/01/2027
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <optional>
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MGIS/Behaviour/BehaviourData.hxx"
#include "MGIS/Behaviour/MaterialDataManager.hxx"
#include "MGIS/Behaviour/Integrate.hxx"

static bool status = true;

static void check(const bool b, const char* const msg) {
  if (!b) {
    std::cerr << "InitialEstimateTest: " << msg << '\n';
    status = false;
  }
}  // end of check

//! \brief value of the first component of `K` received by the behaviour
static mgis::real K0 = 0;

/*!
 * \brief check the operation requested to the behaviour, which is replaced by
 * a function saving the first component of `K`
 * \param[in] b: behaviour
 */
static void checkRequest(mgis::behaviour::Behaviour b) {
  using namespace mgis::behaviour;
  b.b = [](BehaviourDataView* const d) -> int {
    K0 = d->K[0];
    return 1;
  };
  for (const auto supported : {true, false}) {
    b.usesFinalStateAsInitialEstimate = supported;
    auto m = MaterialDataManager{b, 1};
    m.s1.external_state_variables["Temperature"] = 293.15;
    update(m);
    auto d = BehaviourData{b};
    auto v = make_view(d);
    auto o = BehaviourIntegrationOptions{};
    // by default, the final state is only used if it is handled by a material
    // data manager
    integrate(m, o, 1);
    check(K0 == (supported ? 1004 : 4), "invalid default request");
    integrate(m, IntegrationType::INTEGRATION_NO_TANGENT_OPERATOR, 1, 0, 1);
    check(K0 == (supported ? 1000 : 0), "invalid default request");
    integrate(v, b, o);
    check(K0 == 4, "invalid default request for a single integration point");
    integrate(m, IntegrationType::PREDICTION_TANGENT_OPERATOR, 1, 0, 1);
    check(K0 == (supported ? 997 : -3), "invalid request for a prediction");
    for (const auto c : {false, true}) {
      o.compute_speed_of_sound = c;
      m.s1.mass_density = mgis::real{1};
      const auto K0_ref = mgis::real{c ? 104. : 4.};
      o.use_final_state_as_initial_estimate = true;
      integrate(m, o, 1);
      check(K0 == K0_ref + (supported ? 1000 : 0), "invalid request");
      integrate(v, b, o);
      check(K0 == K0_ref + (supported ? 1000 : 0), "invalid request");
      o.use_final_state_as_initial_estimate = false;
      integrate(m, o, 1);
      check(K0 == K0_ref, "the final state shall not be used");
      integrate(v, b, o);
      check(K0 == K0_ref, "the final state shall not be used");
    }
  }
}  // end of checkRequest

/*!
 * \brief check that the results do not depend on the initial estimate
 * \param[in] b: behaviour
 */
static void checkResults(const mgis::behaviour::Behaviour& b) {
  using namespace mgis::behaviour;
  const auto integrate_twice = [&b](const std::optional<bool> use) {
    auto m = MaterialDataManager{b, 1};
    m.s1.external_state_variables["Temperature"] = 293.15;
    update(m);
    auto o = BehaviourIntegrationOptions{};
    o.use_final_state_as_initial_estimate = use;
    for (const auto e : {1.e-3, 1.02e-3}) {
      m.s1.gradients[0] = e;
      check(integrate(m, o, 180).exit_status == 1, "integration failure");
    }
    return std::vector<mgis::real>{m.s1.thermodynamic_forces.begin(),
                                   m.s1.thermodynamic_forces.end()};
  };
  const auto reference = integrate_twice(false);
  for (const auto& s : {integrate_twice({}), integrate_twice(true)}) {
    for (mgis::size_type i = 0; i != s.size(); ++i) {
      check(std::abs(s[i] - reference[i]) < 1.e-10 * std::abs(reference[0]),
            "the results depend on the initial estimate");
    }
  }
}  // end of checkResults

int main(const int argc, const char* const* argv) {
  using namespace mgis::behaviour;
  if (argc != 2) {
    std::cerr << "InitialEstimateTest: invalid number of arguments\n";
    std::exit(-1);
  }
  try {
    const auto b = load(argv[1], "Gurson", Hypothesis::TRIDIMENSIONAL);
    checkRequest(b);
    checkResults(b);
  } catch (std::exception& e) {
    std::cerr << e.what() << '\n';
    return EXIT_FAILURE;
  }
  return status ? EXIT_SUCCESS : EXIT_FAILURE;
}
