/*!
 * \file   Integrate.hxx
 * \brief
 * \author Thomas Helfer
 * \date   01/08/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_BEHAVIOUR_INTEGRATE_HXX
#define LIB_MGIS_BEHAVIOUR_INTEGRATE_HXX

#include <span>
#include <limits>
#include <thread>
#include <vector>
#include <optional>
#include "MGIS/Config.hxx"
#include "MGIS/Behaviour/BehaviourDataView.hxx"

namespace mgis {

  // forward declaration
  struct ThreadPool;

}  // namespace mgis

namespace mgis::behaviour {

  // forward declarations
  struct Behaviour;
  struct MaterialDataManager;

  namespace debug {

    // forward declaration
    struct BehaviourIntegrationFailureAnalyser;

#ifndef LIB_MGIS_BEHAVIOUR_BEHAVIOURINTEGRATIONFAILUREANALYSER_HXX
    // forward declaration
    MGIS_EXPORT const debug::BehaviourIntegrationFailureAnalyser&
    getDefaultBehaviourIntegrationFailureAnalyser();
#endif

  }  // end of namespace debug

  /*!
   * \brief type of integration to be performed
   */
  enum struct IntegrationType {
    PREDICTION_TANGENT_OPERATOR = -3,
    PREDICTION_SECANT_OPERATOR = -2,
    PREDICTION_ELASTIC_OPERATOR = -1,
    INTEGRATION_NO_TANGENT_OPERATOR = 0,
    INTEGRATION_ELASTIC_OPERATOR = 1,
    INTEGRATION_SECANT_OPERATOR = 2,
    INTEGRATION_TANGENT_OPERATOR = 3,
    INTEGRATION_CONSISTENT_TANGENT_OPERATOR = 4
  };  // end of enum IntegrationType

  enum struct SpeedOfSoundFlag {
    INTEGRATION_WITHOUT_SPEED_OF_SOUND = false,
    INTEGRATION_WITH_SPEED_OF_SOUND = true
  };  // end of enum SpeedOfSoundFlag

  /*!
   * \brief structure defining various option
   */
  struct BehaviourIntegrationOptions {
    //! \brief type of integration to be performed
    IntegrationType integration_type =
        IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR;
    //! \brief if true, the speed of sound shall be computed
    bool compute_speed_of_sound = false;
    /*!
     * \brief if true, the state variables at the end of the time step contain
     * an estimate of their values, such as the ones computed at the previous
     * iteration of the calling solver, from which the behaviour can start the
     * resolution of its implicit system.
     *
     * If this option is not defined, this estimate is used if the states are
     * handled by a `MaterialDataManager`, and is not used otherwise.
     *
     * This option has no effect if the behaviour does not support it (see
     * `BehaviourDescription::usesFinalStateAsInitialEstimate`).
     */
    std::optional<bool> use_final_state_as_initial_estimate;
  };  // end of BehaviourIntegrationOptions

  /*!
   * \brief structure in charge of reporting the result of a behaviour
   * integration.
   */
  struct MGIS_EXPORT BehaviourIntegrationResult {
    //! \brief default constructor
    BehaviourIntegrationResult();
    //! \brief move constructor
    BehaviourIntegrationResult(BehaviourIntegrationResult&&);
    //! \brief copy constructor
    BehaviourIntegrationResult(const BehaviourIntegrationResult&);
    //! \brief move assignement
    BehaviourIntegrationResult& operator=(BehaviourIntegrationResult&&);
    //! \brief copy assignement
    BehaviourIntegrationResult& operator=(const BehaviourIntegrationResult&);
    //! \brief destructor
    ~BehaviourIntegrationResult();
    /*! \brief exit status
     *
     * The returned value has the following meaning:
     * - -1: integration failed for at least one Gauss point
     * -  0: all integrations succeeded but results are unreliable for at least
     *       one Gauss point
     * -  1: integration succeeded and results are reliable.
     */
    int exit_status = 1;
    //! \brief proposed time step increase factor
    mgis::real time_step_increase_factor = 10;
    /*!
     * \brief number of the integration point that failed or number of
     * the last integration point that reported unreliable results.
     */
    mgis::size_type n = std::numeric_limits<mgis::size_type>::max();
    //! \brief error message, if any
    std::string error_message;
  };  // end of struct BehaviourIntegrationResult

  /*!
   * \brief structure in charge of reporting the result of a behaviour
   * integration.
   */
  struct MGIS_EXPORT MultiThreadedBehaviourIntegrationResult {
    //! \brief default constructor
    MultiThreadedBehaviourIntegrationResult();
    //! \brief move constructor
    MultiThreadedBehaviourIntegrationResult(
        MultiThreadedBehaviourIntegrationResult&&);
    //! \brief copye constructor
    MultiThreadedBehaviourIntegrationResult(
        const MultiThreadedBehaviourIntegrationResult&);
    //! \brief move assignement
    MultiThreadedBehaviourIntegrationResult& operator=(
        MultiThreadedBehaviourIntegrationResult&&);
    //! \brief copy assignement
    MultiThreadedBehaviourIntegrationResult& operator=(
        const MultiThreadedBehaviourIntegrationResult&);
    //! \brief destructor
    ~MultiThreadedBehaviourIntegrationResult();
    /*! \brief exit status
     *
     * The returned value has the following meaning:
     * - -1: integration failed for at least one Gauss point
     * -  0: all integrations succeeded but results are unreliable for at least
     *       one Gauss point
     * -  1: integration succeeded and results are reliable.
     */
    int exit_status = 1;
    //! \brief integration results per threads
    std::vector<BehaviourIntegrationResult> results;
  };  // end of struct MultiThreadedBehaviourIntegrationResult
  /*!
   * \brief execute the given initialize function.
   * \param[in,out] d: behaviour data view
   * \param[in] inputs: inputs of the initialize function
   * \param[in,out] b: behaviour
   * \param[in] n: name of the initialize function
   * \note Due to the structure of the `BehaviourDataView` structure in which
   * the state at the beginning of the time step is immutable, only the state
   * variables at the end of the time step can be updated. Hence, for
   * consistency, the behaviour data shall be updated after the call to all
   * initialize functions.
   */
  MGIS_EXPORT int executeInitializeFunction(BehaviourDataView&,
                                            const Behaviour&,
                                            const std::string_view,
                                            std::span<const real>);
  /*!
   * \brief execute the given initialize function.
   * \param[in,out] d: behaviour data view
   * \param[in,out] b: behaviour
   * \param[in] n: name of the initialize function
   * \note the initialize function is expected to have no inputs
   * \note Due to the structure of the `BehaviourDataView` structure in which
   * the state at the beginning of the time step is immutable, only the state
   * variables at the end of the time step can be updated. Hence, for
   * consistency, the behaviour data shall be updated after the call to all
   * initialize functions.
   */
  MGIS_EXPORT int executeInitializeFunction(BehaviourDataView&,
                                            const Behaviour&,
                                            const std::string_view);
  /*!
   * \brief execute the given initialize function
   * \param[in,out] d: material data manager
   * \param[in] n: name of the initialize function
   */
  MGIS_EXPORT BehaviourIntegrationResult
  executeInitializeFunction(MaterialDataManager&, const std::string_view);
  /*!
   * \brief execute the given initialize function
   * \param[in,out] d: material data manager
   * \param[in] n: name of the initialize function
   * \param[in] inputs: initialize function inputs
   *
   * \note the inputs can be uniform or not.
   */
  MGIS_EXPORT BehaviourIntegrationResult executeInitializeFunction(
      MaterialDataManager&, const std::string_view, std::span<const real>);
  /*!
   * \brief execute the given initialize function over a range of integration
   * points
   * \param[in,out] d: material data manager
   * \param[in] n: name of the initialize function
   * \param[in] b: index of the first integration point of the range
   * \param[in] e: index following the last integration point of the range
   *               (the integration points of indices in [b, e) are treated)
   */
  MGIS_EXPORT BehaviourIntegrationResult
  executeInitializeFunction(MaterialDataManager&,
                            const std::string_view,
                            const size_type,
                            const size_type);
  /*!
   * \brief execute the given initialize function over a range of integration
   * points
   * \param[in,out] d: material data manager
   * \param[in] n: name of the initialize function
   * \param[in] inputs: initialize function inputs
   * \param[in] b: index of the first integration point of the range
   * \param[in] e: index following the last integration point of the range
   *               (the integration points of indices in [b, e) are treated)
   *
   * \note the inputs can be uniform or not.
   */
  MGIS_EXPORT BehaviourIntegrationResult
  executeInitializeFunction(MaterialDataManager&,
                            const std::string_view,
                            std::span<const real>,
                            const size_type,
                            const size_type);
  /*!
   * \brief execute the given initialize function  over all integration points
   * using a thread pool to parallelize the integration.
   * \param[in,out] p: thread pool
   * \param[in,out] d: material data manager
   * \param[in] n: name of the initialize function
   */
  MGIS_EXPORT MultiThreadedBehaviourIntegrationResult executeInitializeFunction(
      ThreadPool&, MaterialDataManager&, const std::string_view);
  /*!
   * \brief execute the given initialize function  over all integration points
   * using a thread pool to parallelize the integration.
   * \param[in,out] p: thread pool
   * \param[in,out] d: material data manager
   * \param[in] n: name of the initialize function
   * \param[in] inputs: initialize function inputs
   *
   * \note the inputs can be uniform or not.
   */
  MGIS_EXPORT MultiThreadedBehaviourIntegrationResult
  executeInitializeFunction(ThreadPool&,
                            MaterialDataManager&,
                            const std::string_view,
                            std::span<const real>);
  /*!
   * \brief integrate the behaviour. The returned value has the following
   * meaning:
   * - -1: integration failed
   * -  0: integration succeeded but results are unreliable
   * -  1: integration succeeded and results are reliable
   *
   * \param[in,out] d: behaviour data
   * \param[in,out] b: behaviour
   *
   * \note: the type of integration to be performed, must be
   * explicitely set in d.K[0], as follows (see the `IntegrationType` enum).
   *
   * If d.K[0] is greater than 500, the state variables at the end of the time
   * step contain an estimate of their values from which the resolution of the
   * implicit system can start. This value must only be used if the
   * `usesFinalStateAsInitialEstimate` member of the behaviour is true.
   *
   * Let K0 be equal to:
   *
   * - d.K[0] - 1000 if d.K[0] is greater than 500
   * - d.K[0] otherwise.
   *
   * If K0 is greater than 50, the speed of sound must be computed.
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
   */
  int integrate(BehaviourDataView&, const Behaviour&);
  /*!
   * \brief integrate the behaviour.
   *
   * The returned value has the following meaning:
   * - -1: integration failed
   * -  0: integration succeeded but results are unreliable
   * -  1: integration succeeded and results are reliable
   *
   * \param[in,out] d: behaviour data
   * \param[in] b: behaviour
   * \param[in] opts: description of the operation to be performed
   *
   * \note d.K[0] is set by this function from the given options
   */
  MGIS_EXPORT int integrate(BehaviourDataView&,
                            const Behaviour&,
                            const BehaviourIntegrationOptions&);
  /*!
   * \brief integrate the behaviour. In case of integration failure, the
   * default analyser is called (a Markdown report is written).
   *
   * The returned value has the following meaning:
   * - -1: integration failed
   * -  0: integration succeeded but results are unreliable
   * -  1: integration succeeded and results are reliable
   *
   * \param[in,out] d: behaviour data
   * \param[in,out] b: behaviour
   */
  MGIS_EXPORT int integrate_debug(BehaviourDataView&, const Behaviour&);
  /*!
   * \brief integrate the behaviour. In case of integration failure, the
   * given analyser is called.
   *
   * The returned value has the following meaning:
   * - -1: integration failed
   * -  0: integration succeeded but results are unreliable
   * -  1: integration succeeded and results are reliable
   *
   * \param[in,out] d: behaviour data
   * \param[in,out] b: behaviour
   */
  MGIS_EXPORT int integrate_debug(
      BehaviourDataView&,
      const Behaviour&,
      const debug::BehaviourIntegrationFailureAnalyser&);
  /*!
   * \brief integrate the behaviour for a range of integration points.
   * \return the result of the behaviour integration.
   * \param[in,out] m: material data manager
   * \param[in] opts: description of the operation to be performed
   * \param[in] dt: time step
   *
   * \note if required, the memory associated with the tangent operator blocks
   * is automatically allocated.
   */
  MGIS_EXPORT BehaviourIntegrationResult integrate(
      MaterialDataManager&, const BehaviourIntegrationOptions&, const real);
  //! \brief debugging version
  MGIS_EXPORT BehaviourIntegrationResult integrate_debug(
      MaterialDataManager&, const BehaviourIntegrationOptions&, const real);
  //! \brief debugging version
  MGIS_EXPORT BehaviourIntegrationResult
  integrate_debug(MaterialDataManager&,
                  const BehaviourIntegrationOptions&,
                  const real,
                  const debug::BehaviourIntegrationFailureAnalyser&);
  /*!
   * \brief integrate the behaviour for a range of integration points.
   * \return the result of the behaviour integration.
   * \param[in,out] m: material data manager
   * \param[in] opts: description of the operation to be performed
   * \param[in] dt: time step
   * \param[in] b: index of the first integration point of the range
   * \param[in] e: index following the last integration point of the range
   *               (the integration points of indices in [b, e) are treated)
   *
   * \note if required, the memory associated with the tangent operator blocks
   * is automatically allocated.
   */
  MGIS_EXPORT BehaviourIntegrationResult
  integrate(MaterialDataManager&,
            const BehaviourIntegrationOptions&,
            const real,
            const size_type,
            const size_type);
  //! \brief debugging version
  MGIS_EXPORT BehaviourIntegrationResult
  integrate_debug(MaterialDataManager&,
                  const BehaviourIntegrationOptions&,
                  const real,
                  const size_type,
                  const size_type);
  //! \brief debugging version
  MGIS_EXPORT BehaviourIntegrationResult
  integrate_debug(MaterialDataManager&,
                  const BehaviourIntegrationOptions&,
                  const real,
                  const size_type,
                  const size_type,
                  const debug::BehaviourIntegrationFailureAnalyser&);
  /*!
   * \brief integrate the behaviour over all integration points using a thread
   * pool to parallelize the integration.
   * \return the result of the behaviour integration.
   * \param[in,out] p: thread pool
   * \param[in,out] m: material data manager
   * \param[in] c: description of the operation to be performed
   * \param[in] dt: time step
   *
   * \note if required, the memory associated with the tangent operator blocks
   * is automatically allocated.
   */
  MGIS_EXPORT MultiThreadedBehaviourIntegrationResult
  integrate(mgis::ThreadPool&,
            MaterialDataManager&,
            const BehaviourIntegrationOptions&,
            const real);
  //! \brief debugging version
  MGIS_EXPORT MultiThreadedBehaviourIntegrationResult
  integrate_debug(mgis::ThreadPool&,
                  MaterialDataManager&,
                  const BehaviourIntegrationOptions&,
                  const real);
  //! \brief debugging version
  MGIS_EXPORT MultiThreadedBehaviourIntegrationResult
  integrate_debug(mgis::ThreadPool&,
                  MaterialDataManager&,
                  const BehaviourIntegrationOptions&,
                  const real,
                  const debug::BehaviourIntegrationFailureAnalyser&);
  /*!
   * \brief integrate the behaviour for a range of integration points.
   * \return an exit status. The returned value has the following meaning:
   * - -1: integration failed for at least one integration point
   * -  0: all integrations succeeded but results are unreliable for at least
   *       one Gauss point
   * -  1: integration succeeded and results are reliable.
   *
   * \param[in,out] p: thread pool
   * \param[in,out] m: material data manager
   * \param[in] dt: time step
   *
   * \note if required, the memory associated with the tangent operator blocks
   * is automatically allocated.
   */
  MGIS_EXPORT int integrate(mgis::ThreadPool&,
                            MaterialDataManager&,
                            const IntegrationType it,
                            const real);
  //! \brief debugging version
  MGIS_EXPORT int integrate_debug(mgis::ThreadPool&,
                                  MaterialDataManager&,
                                  const IntegrationType it,
                                  const real);
  //! \brief debugging version
  MGIS_EXPORT int integrate_debug(
      mgis::ThreadPool&,
      MaterialDataManager&,
      const IntegrationType it,
      const real,
      const debug::BehaviourIntegrationFailureAnalyser&);
  /*!
   * \brief integrate the behaviour for a range of integration points.
   * \return an exit status. The returned value has the following meaning:
   * - -1: integration failed for at least one Gauss point
   * -  0: all integrations succeeded but results are unreliable for at least
   *       one Gauss point
   * -  1: integration succeeded and results are reliable.
   *
   * \param[in,out] m: material data manager
   * \param[in] dt: time step
   * \param[in] b: index of the first integration point of the range
   * \param[in] e: index following the last integration point of the range
   *               (the integration points of indices in [b, e) are treated)
   *
   * \note if required, the memory associated with the tangent operator blocks
   * is automatically allocated.
   */
  MGIS_EXPORT int integrate(MaterialDataManager&,
                            const IntegrationType,
                            const real,
                            const size_type,
                            const size_type);
  //! \brief debugging version
  MGIS_EXPORT int integrate_debug(MaterialDataManager&,
                                  const IntegrationType,
                                  const real,
                                  const size_type,
                                  const size_type);
  //! \brief debugging version
  MGIS_EXPORT int integrate_debug(
      MaterialDataManager&,
      const IntegrationType,
      const real,
      const size_type,
      const size_type,
      const debug::BehaviourIntegrationFailureAnalyser&);
  /*!
   * \brief execute the given post-processing
   * \param[out] outputs: post-processing results
   * \param[in,out] d: behaviour data
   * \param[in,out] b: behaviour
   * \param[in] n: name of the post-processing
   */
  MGIS_EXPORT int executePostProcessing(std::span<real>,
                                        BehaviourDataView&,
                                        const Behaviour&,
                                        const std::string_view);
  /*!
   * \brief execute the given post-processing
   * \param[out] outputs: post-processing results
   * \param[in,out] d: material data manager
   * \param[in] n: name of the post-processing
   */
  MGIS_EXPORT BehaviourIntegrationResult executePostProcessing(
      std::span<real>, MaterialDataManager&, const std::string_view);
  /*!
   * \brief execute the given post-processing over a range of integration points
   * \param[out] outputs: post-processing results
   * \param[in,out] d: material data manager
   * \param[in] n: name of the post-processing
   * \param[in] b: index of the first integration point of the range
   * \param[in] e: index following the last integration point of the range
   *               (the integration points of indices in [b, e) are treated)
   */
  MGIS_EXPORT BehaviourIntegrationResult
  executePostProcessing(std::span<real>,
                        MaterialDataManager&,
                        const std::string_view,
                        const size_type,
                        const size_type);
  /*!
   * \brief execute the given post-processing  over all integration points using
   * a thread pool to parallelize the integration.
   * \param[out] outputs: post-processing results
   * \param[in,out] p: thread pool
   * \param[in,out] d: material data manager
   * \param[in] n: name of the post-processing
   */
  MGIS_EXPORT MultiThreadedBehaviourIntegrationResult
  executePostProcessing(std::span<real>,
                        ThreadPool&,
                        MaterialDataManager&,
                        const std::string_view);

}  // end of namespace mgis::behaviour

#include "MGIS/Behaviour/Integrate.ixx"

#endif /* LIB_MGIS_BEHAVIOUR_INTEGRATE_HXX */
