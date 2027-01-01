/*!
 * \file   InitialEstimateTest-c.c
 * \brief  This file tests the functions related to the use of the final state
 * as the initial estimate of the implicit system.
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

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "MGIS/Behaviour/BehaviourData.h"
#include "MGIS/Behaviour/Integrate.h"

int test_status = EXIT_SUCCESS;
mgis_bv_Behaviour* b = NULL;
mgis_bv_BehaviourData* d = NULL;
mgis_bv_BehaviourIntegrationOptions* o = NULL;

static void free_all(void) {
  mgis_bv_free_behaviour_integration_options(&o);
  mgis_bv_free_behaviour_data(&d);
  mgis_bv_free_behaviour(&b);
}  // end of free_all

static void check_status(const mgis_status s) {
  if (s.exit_status != MGIS_SUCCESS) {
    fprintf(stderr, "invalid function call: %s\n", s.msg);
    free_all();
    exit(EXIT_FAILURE);
  }
}  // end of check_status

static int check(const int c, const char* const e) {
  if (c == 0) {
    test_status = EXIT_FAILURE;
    fprintf(stderr, "%s\n", e);
  }
  return c;
}  // end of check

int main(const int argc, const char* const* argv) {
  mgis_bv_BehaviourDataView v;
  mgis_bv_State* s1;
  mgis_real* gradients;
  mgis_real* stress;
  mgis_real reference;
  int supported;
  int r;
  if (check(argc == 2, "expected two arguments") == 0) {
    return EXIT_FAILURE;
  }
  check_status(mgis_bv_load_behaviour(&b, argv[1], "Gurson", "Tridimensional"));
  check_status(
      mgis_bv_behaviour_uses_final_state_as_initial_estimate(&supported, b));
  check((supported == 0) || (supported == 1), "invalid returned value");
  check_status(mgis_bv_allocate_behaviour_data(&d, b));
  check_status(mgis_bv_behaviour_data_get_state_1(&s1, d));
  check_status(mgis_bv_state_set_scalar_external_state_variable_by_name(
      s1, "Temperature", 293.15));
  check_status(mgis_bv_update_behaviour_data(d));
  check_status(mgis_bv_behaviour_data_set_time_increment(d, 180));
  check_status(mgis_bv_state_get_gradient_by_name(&gradients, s1, "Strain"));
  check_status(
      mgis_bv_state_get_thermodynamic_force_by_name(&stress, s1, "Stress"));
  gradients[0] = 1.e-3;
  check_status(mgis_bv_create_behaviour_integration_options(&o));
  check_status(mgis_bv_behaviour_integration_options_set_initial_estimate_flag(
      o, MGIS_BV_INTEGRATION_WITHOUT_FINAL_STATE_AS_INITIAL_ESTIMATE));
  check_status(mgis_bv_integrate_with_options_2(&r, d, b, o));
  check(r == 1, "integration failed");
  reference = stress[0];
  check_status(mgis_bv_behaviour_integration_options_set_initial_estimate_flag(
      o, MGIS_BV_INTEGRATION_WITH_FINAL_STATE_AS_INITIAL_ESTIMATE));
  check_status(mgis_bv_make_behaviour_data_view(&v, d));
  check_status(mgis_bv_integrate_with_options(&r, &v, b, o));
  check(r == 1, "integration failed");
  check(fabs(stress[0] - reference) < 1.e-10 * fabs(reference),
        "the results depend on the initial estimate");
  free_all();
  return test_status;
}  // end of main
