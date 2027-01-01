/*!
 * \file   Integrate.cxx
 * \brief
 * \author th202608
 * \date   02/08/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <string>
#include <limits>
#include <algorithm>
#include "MGIS/Raise.hxx"
#include "MGIS/Behaviour/BehaviourDataView.h"
#include "MGIS/Behaviour/Behaviour.h"
#include "MGIS/Behaviour/Integrate.h"
#include "MGIS/Behaviour/Integrate.hxx"

extern "C" {

static mgis::behaviour::IntegrationType convertIntegrationType(
    const mgis_bv_IntegrationType i) {
  switch (i) {
    case MGIS_BV_PREDICTION_TANGENT_OPERATOR:
      return mgis::behaviour::IntegrationType::PREDICTION_TANGENT_OPERATOR;
    case MGIS_BV_PREDICTION_SECANT_OPERATOR:
      return mgis::behaviour::IntegrationType::PREDICTION_SECANT_OPERATOR;
    case MGIS_BV_PREDICTION_ELASTIC_OPERATOR:
      return mgis::behaviour::IntegrationType::PREDICTION_ELASTIC_OPERATOR;
    case MGIS_BV_INTEGRATION_NO_TANGENT_OPERATOR:
      return mgis::behaviour::IntegrationType::INTEGRATION_NO_TANGENT_OPERATOR;
    case MGIS_BV_INTEGRATION_ELASTIC_OPERATOR:
      return mgis::behaviour::IntegrationType::INTEGRATION_ELASTIC_OPERATOR;
    case MGIS_BV_INTEGRATION_SECANT_OPERATOR:
      return mgis::behaviour::IntegrationType::INTEGRATION_SECANT_OPERATOR;
    case MGIS_BV_INTEGRATION_TANGENT_OPERATOR:
      return mgis::behaviour::IntegrationType::INTEGRATION_TANGENT_OPERATOR;
    case MGIS_BV_INTEGRATION_CONSISTENT_TANGENT_OPERATOR:
      return mgis::behaviour::IntegrationType::
          INTEGRATION_CONSISTENT_TANGENT_OPERATOR;
    default:
      break;
  }
  mgis::raise("convertIntegrationType: invalid integration type");
}  // end of convertIntegrationType

static mgis_status reportBehaviourIntegrationFailure(
    const mgis::behaviour::MultiThreadedBehaviourIntegrationResult& r,
    const char* const what = "behaviour integration failed") {
  // report the error message of the first failing thread, if any
  for (const auto& ri : r.results) {
    if ((ri.exit_status == -1) && (!ri.error_message.empty())) {
      const auto msg = std::string{what} + ": " + ri.error_message;
      return mgis_report_failure(msg.c_str());
    }
  }
  return mgis_report_failure(what);
}  // end of reportBehaviourIntegrationFailure

static mgis_status reportBehaviourIntegrationFailureOnRange(
    const mgis::behaviour::BehaviourIntegrationResult& r,
    const char* const what = "behaviour integration failed") {
  if ((r.exit_status == -1) && (!r.error_message.empty())) {
    const auto msg = std::string{what} + ": " + r.error_message;
    return mgis_report_failure(msg.c_str());
  }
  return mgis_report_failure(what);
}  // end of reportBehaviourIntegrationFailureOnRange

/*!
 * \return the time step scaling factor proposed by the behaviour, i.e. the
 * minimum of the factors proposed on each thread
 * \param[in] r: results of the integration
 */
static mgis_real getTimeStepScalingFactor(
    const mgis::behaviour::MultiThreadedBehaviourIntegrationResult& r) {
  auto tsf = std::numeric_limits<mgis_real>::max();
  for (const auto& ri : r.results) {
    tsf = std::min(tsf, ri.time_step_increase_factor);
  }
  return tsf;
}  // end of getTimeStepScalingFactor

/*!
 * \brief clear the error message of a behaviour data before a call
 * \param[in,out] d: behaviour data
 */
static void clearErrorMessage(mgis_bv_BehaviourData& d) {
  if (d.error_message != nullptr) {
    d.error_message[0] = '\0';
  }
}  // end of clearErrorMessage

/*!
 * \return the status of a call on a behaviour data, completed by the error
 * message written by the behaviour, if any, in case of failure
 * \param[in] s: status of the call
 * \param[in] d: behaviour data
 */
static mgis_status addErrorMessage(const mgis_status s,
                                   const mgis_bv_BehaviourData& d) {
  if ((s.exit_status == MGIS_SUCCESS) || (d.error_message == nullptr) ||
      (d.error_message[0] == '\0')) {
    return s;
  }
  const auto msg = std::string{s.msg} + ": " + d.error_message;
  return mgis_report_failure(msg.c_str());
}  // end of addErrorMessage

mgis_status mgis_bv_create_behaviour_integration_options(
    mgis_bv_BehaviourIntegrationOptions** o) {
  *o = nullptr;
  try {
    *o = new mgis::behaviour::BehaviourIntegrationOptions();
    if (*o == nullptr) {
      return mgis_report_failure(
          "mgis_bv_behaviour_integration_options: "
          "memory allocation failed");
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_create_behaviour_integration_options

mgis_status mgis_bv_behaviour_integration_options_set_integration_type(
    mgis_bv_BehaviourIntegrationOptions* const o,
    const mgis_bv_IntegrationType s) {
  if (o == nullptr) {
    return mgis_report_failure("invalid argument");
  }
  try {
    o->integration_type = convertIntegrationType(s);
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_behaviour_integration_options_set_integration_type

mgis_status mgis_bv_behaviour_integration_options_set_speed_of_sound_flag(
    mgis_bv_BehaviourIntegrationOptions* const o,
    const mgis_bv_SpeedOfSoundFlag s) {
  if (o == nullptr) {
    return mgis_report_failure("invalid argument");
  }
  if (s == MGIS_BV_INTEGRATION_WITHOUT_SPEED_OF_SOUND) {
    o->compute_speed_of_sound = static_cast<bool>(
        mgis::behaviour::SpeedOfSoundFlag::INTEGRATION_WITHOUT_SPEED_OF_SOUND);
  } else if (s == MGIS_BV_INTEGRATION_WITH_SPEED_OF_SOUND) {
    o->compute_speed_of_sound = static_cast<bool>(
        mgis::behaviour::SpeedOfSoundFlag::INTEGRATION_WITH_SPEED_OF_SOUND);
  } else {
    return mgis_report_failure("invalid speed of sound flag");
  }
  return mgis_report_success();
}  // end of mgis_bv_behaviour_integration_options_set_speed_of_sound_flag

mgis_status mgis_bv_behaviour_integration_options_set_initial_estimate_flag(
    mgis_bv_BehaviourIntegrationOptions* const o,
    const mgis_bv_InitialEstimateFlag f) {
  if (o == nullptr) {
    return mgis_report_failure("invalid argument");
  }
  if (f == MGIS_BV_INTEGRATION_WITHOUT_FINAL_STATE_AS_INITIAL_ESTIMATE) {
    o->use_final_state_as_initial_estimate = false;
  } else if (f == MGIS_BV_INTEGRATION_WITH_FINAL_STATE_AS_INITIAL_ESTIMATE) {
    o->use_final_state_as_initial_estimate = true;
  } else {
    return mgis_report_failure("invalid initial estimate flag");
  }
  return mgis_report_success();
}  // end of mgis_bv_behaviour_integration_options_set_initial_estimate_flag

mgis_status mgis_bv_free_behaviour_integration_options(
    mgis_bv_BehaviourIntegrationOptions** o) {
  try {
    delete *o;
    *o = nullptr;
  } catch (...) {
    *o = nullptr;
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_free_behaviour_integration_options

mgis_status mgis_bv_integrate(int* const r,
                              mgis_bv_BehaviourDataView* const d,
                              const mgis_bv_Behaviour* const b) {
  if ((r == nullptr) || (d == nullptr) || (b == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = mgis::behaviour::integrate(*d, *b);
  if ((*r != 1) && (*r != 0)) {
    return mgis_report_failure("behaviour integration failed");
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate

mgis_status mgis_bv_integrate_with_options(
    int* const r,
    mgis_bv_BehaviourDataView* const d,
    const mgis_bv_Behaviour* const b,
    const mgis_bv_BehaviourIntegrationOptions* const o) {
  if ((r == nullptr) || (d == nullptr) || (b == nullptr) || (o == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = mgis::behaviour::integrate(*d, *b, *o);
  if ((*r != 1) && (*r != 0)) {
    return mgis_report_failure("behaviour integration failed");
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate_with_options

mgis_status mgis_bv_integrate_debug(int* const r,
                                    mgis_bv_BehaviourDataView* const d,
                                    const mgis_bv_Behaviour* const b) {
  if ((r == nullptr) || (d == nullptr) || (b == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  try {
    *r = mgis::behaviour::integrate_debug(*d, *b);
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  if ((*r != 1) && (*r != 0)) {
    return mgis_report_failure("behaviour integration failed");
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate

mgis_status mgis_bv_integrate_2(int* const r,
                                mgis_bv_BehaviourData* const d,
                                const mgis_bv_Behaviour* const b) {
  if (d == nullptr) {
    return mgis_report_failure("invalid argument");
  }
  clearErrorMessage(*d);
  auto v = mgis::behaviour::make_view(*d);
  return addErrorMessage(mgis_bv_integrate(r, &v, b), *d);
}  // end of mgis_bv_integrate_2

mgis_status mgis_bv_integrate_debug_2(int* const r,
                                      mgis_bv_BehaviourData* const d,
                                      const mgis_bv_Behaviour* const b) {
  if (d == nullptr) {
    return mgis_report_failure("invalid argument");
  }
  clearErrorMessage(*d);
  auto v = mgis::behaviour::make_view(*d);
  return addErrorMessage(mgis_bv_integrate_debug(r, &v, b), *d);
}  // end of mgis_bv_integrate_debug_2

mgis_status mgis_bv_integrate_with_options_2(
    int* const r,
    mgis_bv_BehaviourData* const d,
    const mgis_bv_Behaviour* const b,
    const mgis_bv_BehaviourIntegrationOptions* const o) {
  if (d == nullptr) {
    return mgis_report_failure("invalid argument");
  }
  clearErrorMessage(*d);
  auto v = mgis::behaviour::make_view(*d);
  return addErrorMessage(mgis_bv_integrate_with_options(r, &v, b, o), *d);
}  // end of mgis_bv_integrate_with_options_2

mgis_status mgis_bv_integrate_material_data_manager(
    int* const r,
    mgis_ThreadPool* const p,
    mgis_bv_MaterialDataManager* const m,
    const mgis_bv_IntegrationType i,
    const mgis_real dt) {
  if ((r == nullptr) || (p == nullptr) || (m == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    auto opts = mgis::behaviour::BehaviourIntegrationOptions{};
    opts.integration_type = convertIntegrationType(i);
    const auto res = mgis::behaviour::integrate(*p, *m, opts, dt);
    *r = res.exit_status;
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailure(res);
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate_material_data_manager

mgis_status mgis_bv_integrate_debug_material_data_manager(
    int* const r,
    mgis_ThreadPool* const p,
    mgis_bv_MaterialDataManager* const m,
    const mgis_bv_IntegrationType i,
    const mgis_real dt) {
  if ((r == nullptr) || (p == nullptr) || (m == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    auto opts = mgis::behaviour::BehaviourIntegrationOptions{};
    opts.integration_type = convertIntegrationType(i);
    const auto res = mgis::behaviour::integrate_debug(*p, *m, opts, dt);
    *r = res.exit_status;
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailure(res);
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate_debug_material_data_manager

mgis_status mgis_bv_integrate_material_data_manager_with_options(
    int* const r,
    mgis_ThreadPool* const p,
    mgis_bv_MaterialDataManager* const m,
    mgis_bv_BehaviourIntegrationOptions* const o,
    const mgis_real dt) {
  if ((r == nullptr) || (p == nullptr) || (m == nullptr) || (o == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    const auto res = mgis::behaviour::integrate(*p, *m, *o, dt);
    *r = res.exit_status;
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailure(res);
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate_material_data_manager_with_options

mgis_status mgis_bv_integrate_debug_material_data_manager_with_options(
    int* const r,
    mgis_ThreadPool* const p,
    mgis_bv_MaterialDataManager* const m,
    mgis_bv_BehaviourIntegrationOptions* const o,
    const mgis_real dt) {
  if ((r == nullptr) || (p == nullptr) || (m == nullptr) || (o == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    const auto res = mgis::behaviour::integrate_debug(*p, *m, *o, dt);
    *r = res.exit_status;
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailure(res);
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate_debug_material_data_manager_with_options

mgis_status mgis_bv_integrate_material_data_manager_with_options_2(
    int* const r,
    mgis_real* const tsf,
    mgis_ThreadPool* const p,
    mgis_bv_MaterialDataManager* const m,
    mgis_bv_BehaviourIntegrationOptions* const o,
    const mgis_real dt) {
  if ((r == nullptr) || (tsf == nullptr) || (p == nullptr) || (m == nullptr) ||
      (o == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    const auto res = mgis::behaviour::integrate(*p, *m, *o, dt);
    *r = res.exit_status;
    *tsf = getTimeStepScalingFactor(res);
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailure(res);
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate_material_data_manager_with_options_2

mgis_status mgis_bv_integrate_debug_material_data_manager_with_options_2(
    int* const r,
    mgis_real* const tsf,
    mgis_ThreadPool* const p,
    mgis_bv_MaterialDataManager* const m,
    mgis_bv_BehaviourIntegrationOptions* const o,
    const mgis_real dt) {
  if ((r == nullptr) || (tsf == nullptr) || (p == nullptr) || (m == nullptr) ||
      (o == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    const auto res = mgis::behaviour::integrate_debug(*p, *m, *o, dt);
    *r = res.exit_status;
    *tsf = getTimeStepScalingFactor(res);
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailure(res);
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate_debug_material_data_manager_with_options_2

mgis_status mgis_bv_integrate_material_data_manager_part(
    int* const r,
    mgis_bv_MaterialDataManager* const m,
    const mgis_bv_IntegrationType i,
    const mgis_real dt,
    const mgis_size_type b,
    const mgis_size_type e) {
  if ((r == nullptr) || (m == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    auto opts = mgis::behaviour::BehaviourIntegrationOptions{};
    opts.integration_type = convertIntegrationType(i);
    const auto res = mgis::behaviour::integrate(*m, opts, dt, b, e);
    *r = res.exit_status;
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailureOnRange(res);
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate_material_data_manager_part

mgis_status mgis_bv_integrate_debug_material_data_manager_part(
    int* const r,
    mgis_bv_MaterialDataManager* const m,
    const mgis_bv_IntegrationType i,
    const mgis_real dt,
    const mgis_size_type b,
    const mgis_size_type e) {
  if ((r == nullptr) || (m == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    auto opts = mgis::behaviour::BehaviourIntegrationOptions{};
    opts.integration_type = convertIntegrationType(i);
    const auto res = mgis::behaviour::integrate_debug(*m, opts, dt, b, e);
    *r = res.exit_status;
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailureOnRange(res);
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate_debug_material_data_manager_part

mgis_status mgis_bv_integrate_material_data_manager_part_2(
    int* const r,
    mgis_real* const tsf,
    mgis_bv_MaterialDataManager* const m,
    const mgis_bv_IntegrationType i,
    const mgis_real dt,
    const mgis_size_type b,
    const mgis_size_type e) {
  if ((r == nullptr) || (tsf == nullptr) || (m == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    auto opts = mgis::behaviour::BehaviourIntegrationOptions{};
    opts.integration_type = convertIntegrationType(i);
    const auto res = mgis::behaviour::integrate(*m, opts, dt, b, e);
    *r = res.exit_status;
    *tsf = res.time_step_increase_factor;
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailureOnRange(res);
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate_material_data_manager_part_2

mgis_status mgis_bv_integrate_debug_material_data_manager_part_2(
    int* const r,
    mgis_real* const tsf,
    mgis_bv_MaterialDataManager* const m,
    const mgis_bv_IntegrationType i,
    const mgis_real dt,
    const mgis_size_type b,
    const mgis_size_type e) {
  if ((r == nullptr) || (tsf == nullptr) || (m == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    auto opts = mgis::behaviour::BehaviourIntegrationOptions{};
    opts.integration_type = convertIntegrationType(i);
    const auto res = mgis::behaviour::integrate_debug(*m, opts, dt, b, e);
    *r = res.exit_status;
    *tsf = res.time_step_increase_factor;
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailureOnRange(res);
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_integrate_debug_material_data_manager_part_2

mgis_status mgis_bv_execute_initialize_function(
    int* const r,
    mgis_bv_BehaviourDataView* const d,
    const mgis_bv_Behaviour* const b,
    const char* const n,
    const mgis_real* const i,
    const mgis_size_type s) {
  if ((r == nullptr) || (d == nullptr) || (b == nullptr) || (n == nullptr) ||
      ((i == nullptr) && (s != 0))) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    *r = mgis::behaviour::executeInitializeFunction(
        *d, *b, n, std::span<const mgis_real>(i, s));
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  if (*r != 0) {
    return mgis_report_failure("initialize function failed");
  }
  return mgis_report_success();
}  // end of mgis_bv_execute_initialize_function

mgis_status mgis_bv_execute_initialize_function_2(
    int* const r,
    mgis_bv_BehaviourData* const d,
    const mgis_bv_Behaviour* const b,
    const char* const n,
    const mgis_real* const i,
    const mgis_size_type s) {
  if (d == nullptr) {
    return mgis_report_failure("invalid argument");
  }
  clearErrorMessage(*d);
  auto v = mgis::behaviour::make_view(*d);
  return addErrorMessage(mgis_bv_execute_initialize_function(r, &v, b, n, i, s),
                         *d);
}  // end of mgis_bv_execute_initialize_function_2

mgis_status mgis_bv_execute_initialize_function_material_data_manager(
    int* const r,
    mgis_ThreadPool* const p,
    mgis_bv_MaterialDataManager* const m,
    const char* const n,
    const mgis_real* const i,
    const mgis_size_type s) {
  if ((r == nullptr) || (p == nullptr) || (m == nullptr) || (n == nullptr) ||
      ((i == nullptr) && (s != 0))) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    const auto res = mgis::behaviour::executeInitializeFunction(
        *p, *m, n, std::span<const mgis_real>(i, s));
    *r = res.exit_status;
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailure(res,
                                               "initialize function failed");
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_execute_initialize_function_material_data_manager

mgis_status mgis_bv_execute_initialize_function_material_data_manager_part(
    int* const r,
    mgis_bv_MaterialDataManager* const m,
    const char* const n,
    const mgis_real* const i,
    const mgis_size_type s,
    const mgis_size_type b,
    const mgis_size_type e) {
  if ((r == nullptr) || (m == nullptr) || (n == nullptr) ||
      ((i == nullptr) && (s != 0))) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    const auto res = mgis::behaviour::executeInitializeFunction(
        *m, n, std::span<const mgis_real>(i, s), b, e);
    *r = res.exit_status;
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailureOnRange(
          res, "initialize function failed");
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_execute_initialize_function_material_data_manager_part

mgis_status mgis_bv_execute_post_processing(int* const r,
                                            mgis_real* const o,
                                            const mgis_size_type s,
                                            mgis_bv_BehaviourDataView* const d,
                                            const mgis_bv_Behaviour* const b,
                                            const char* const n) {
  if ((r == nullptr) || ((o == nullptr) && (s != 0)) || (d == nullptr) ||
      (b == nullptr) || (n == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    *r = mgis::behaviour::executePostProcessing(std::span<mgis_real>(o, s), *d,
                                                *b, n);
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  if (*r != 0) {
    return mgis_report_failure("post-processing failed");
  }
  return mgis_report_success();
}  // end of mgis_bv_execute_post_processing

mgis_status mgis_bv_execute_post_processing_2(int* const r,
                                              mgis_real* const o,
                                              const mgis_size_type s,
                                              mgis_bv_BehaviourData* const d,
                                              const mgis_bv_Behaviour* const b,
                                              const char* const n) {
  if (d == nullptr) {
    return mgis_report_failure("invalid argument");
  }
  clearErrorMessage(*d);
  auto v = mgis::behaviour::make_view(*d);
  return addErrorMessage(mgis_bv_execute_post_processing(r, o, s, &v, b, n),
                         *d);
}  // end of mgis_bv_execute_post_processing_2

mgis_status mgis_bv_execute_post_processing_material_data_manager(
    int* const r,
    mgis_real* const o,
    const mgis_size_type s,
    mgis_ThreadPool* const p,
    mgis_bv_MaterialDataManager* const m,
    const char* const n) {
  if ((r == nullptr) || ((o == nullptr) && (s != 0)) || (p == nullptr) ||
      (m == nullptr) || (n == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    const auto res = mgis::behaviour::executePostProcessing(
        std::span<mgis_real>(o, s), *p, *m, n);
    *r = res.exit_status;
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailure(res, "post-processing failed");
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_execute_post_processing_material_data_manager

mgis_status mgis_bv_execute_post_processing_material_data_manager_part(
    int* const r,
    mgis_real* const o,
    const mgis_size_type s,
    mgis_bv_MaterialDataManager* const m,
    const char* const n,
    const mgis_size_type b,
    const mgis_size_type e) {
  if ((r == nullptr) || ((o == nullptr) && (s != 0)) || (m == nullptr) ||
      (n == nullptr)) {
    return mgis_report_failure("invalid argument");
  }
  *r = -1;
  try {
    const auto res = mgis::behaviour::executePostProcessing(
        std::span<mgis_real>(o, s), *m, n, b, e);
    *r = res.exit_status;
    if ((*r != 1) && (*r != 0)) {
      return reportBehaviourIntegrationFailureOnRange(res,
                                                      "post-processing failed");
    }
  } catch (...) {
    return mgis_handle_cxx_exception();
  }
  return mgis_report_success();
}  // end of mgis_bv_execute_post_processing_material_data_manager_part

}  // end of extern "C"
