/*!
 * \file   include/MGIS/Behaviour/MaterialDataManager.hxx
 * \brief
 * \author Thomas Helfer
 * \date   05/08/2018
 * \copyright (C) Copyright Thomas Helfer 2018.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LGPL-3.0.txt)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_BEHAVIOUR_MATERIALDATAMANAGER_HXX
#define LIB_MGIS_BEHAVIOUR_MATERIALDATAMANAGER_HXX

#include <map>
#include <thread>
#include <memory>
#include <vector>
#ifdef MGIS_HAVE_HDF5
#include "MGIS/Utilities/HDF5Forward.hxx"
#endif /* MGIS_HAVE_HDF5 */

#include "MGIS/Config.hxx"
#include "MGIS/Behaviour/MaterialStateManager.hxx"

namespace mgis::behaviour {

  // forward declaration
  struct Behaviour;

  //! \brief structure in charge of handling temporary memory access.
  struct MGIS_EXPORT BehaviourIntegrationWorkSpace {
    /*!
     * \brief constructor
     * \param[in] b: behaviour
     */
    BehaviourIntegrationWorkSpace(const Behaviour&);
    //! \brief move constructor
    BehaviourIntegrationWorkSpace(BehaviourIntegrationWorkSpace&&);
    //! \brief copye constructor
    BehaviourIntegrationWorkSpace(const BehaviourIntegrationWorkSpace&);
    //! \brief move assignement
    BehaviourIntegrationWorkSpace& operator=(BehaviourIntegrationWorkSpace&&);
    //! \brief copy assignement
    BehaviourIntegrationWorkSpace& operator=(
        const BehaviourIntegrationWorkSpace&);
    //! \brief destructor
    ~BehaviourIntegrationWorkSpace();
    //! \brief a buffer to hold error messages
    std::vector<char> error_message;
    //! \brief material properties at the beginning of the time step
    std::vector<mgis::real> mps0;
    //! \brief material properties at the end of the time step
    std::vector<mgis::real> mps1;
    //! \brief external state variables at the beginning of the time step
    std::vector<mgis::real> esvs0;
    //! \brief external state variables at the end of the time step
    std::vector<mgis::real> esvs1;
    //! \brief mass density at the beginning of the time step
    mgis::real rho0;
    //! \brief mass density at the end of the time step
    mgis::real rho1;
  };  // end of struct BehaviourIntegrationWorkSpace

  /*!
   * \brief a structure in charge of holding information on how a material
   * data manager shall be initialized.
   * It may contain pointers to externally allocated data, that won't be
   * handled by the final data manager.
   * If a pointer is not initialized, the material data manager will allocate
   * and handle memory internally.
   */
  struct MaterialDataManagerInitializer {
    /*!
     * \brief view to an externally allocated memory used to store the
     * tangent operator. If empty, the material data manager will
     * initialize the required memory internally if required.
     */
    std::span<mgis::real> K;
    /*!
     * \brief view to an externally allocated memory used to store the
     * speed_of_sound. If empty, the material data manager will
     * initialize the required memory internally if required.
     */
    std::span<mgis::real> speed_of_sound;
    /*!
     * \brief object used to initalize the state manager associated with the
     * beginning of the time step.
     */
    MaterialStateManagerInitializer s0;
    /*!
     * \brief object used to initalize the state manager associated with the
     * end of the time step.
     */
    MaterialStateManagerInitializer s1;
    /*!
     * \brief object owning the externally allocated memory used to store the
     * tangent operator, if any.
     *
     * An owner is optional: without it, the caller must keep the memory alive.
     * The material data manager built from this initializer shares the owners
     * of the memory that it uses, so this memory lives as long as this manager
     * uses it, whatever happens to the initializer. Code replacing a view
     * shall replace or reset its owner.
     */
    std::shared_ptr<void> K_owner = {};
    /*!
     * \brief object owning the externally allocated memory used to store the
     * speed of sound, if any (see `K_owner`).
     */
    std::shared_ptr<void> speed_of_sound_owner = {};
  };  // end of MaterialDataManagerInitializer

  /*!
   * \brief structure in charge of handling the data associated with a
   * material in an optimized way. Here, the "material" is defined by a
   * behaviour and a number of integration points.
   *
   * The following design choices were made:
   * - The material properties and the external state variables are treated
   *   individually. They can be uniform or spatially variable.
   * - The internal state variables are treated as a block.
   */
  struct MGIS_EXPORT MaterialDataManager {
    /*!
     * \brief main constructor
     * \param[in] behaviour: behaviour
     * \param[in] s: number of integration points
     */
    MaterialDataManager(const Behaviour&, const size_type);
    /*!
     * \brief main constructor
     * \param[in] behaviour: behaviour
     * \param[in] s: number of integration points
     * \param[in] i: initializer
     */
    MaterialDataManager(const Behaviour&,
                        const size_type,
                        const MaterialDataManagerInitializer&);
    //
    MaterialDataManager(MaterialDataManager&&) = delete;
    MaterialDataManager(const MaterialDataManager&) = delete;
    MaterialDataManager& operator=(MaterialDataManager&&) = delete;
    MaterialDataManager& operator=(const MaterialDataManager&) = delete;
    /*!
     * \brief set if the `MaterialDataManager` must take care of thread-safety.
     * This flag is mostly used in members functions allocating memory.
     * \param[in] bv: boolean
     */
    void setThreadSafe(const bool);
    /*!
     * \brief allocate the memory associated with the tangent operator blocks if
     * required.
     *
     * This method is useless if the memory associated with the tangent operator
     * blocks had previously been allocated or assigned to external memory (see
     * the `MaterialDataManagerInitializer` structure).
     *
     * \note This method is thread-safe if the `thread_safe` is `true`.
     * In this case, the memory allocation is guarded by a mutex.
     * See the `setThreadSafe` method for details
     */
    void allocateArrayOfTangentOperatorBlocks();
    /*!
     * \brief use an externally allocated memory to store the tangent operator
     * blocks.
     *
     * \param[in] m: memory view
     * \param[in] o: object owning the memory, if any. The manager shares this
     * object as long as it uses the memory. Without it, the caller must keep
     * the memory alive.
     *
     * \note this method calls `releaseArrayOfTangentOperatorBlocks` before
     * allocating the memory.
     */
    void useExternalArrayOfTangentOperatorBlocks(std::span<real>,
                                                 std::shared_ptr<void> = {});
    /*!
     * \brief release the memory associated with the tangent operator blocks.
     *
     * If the memory associated with the tangent operator blocks was handled
     * internally, this memory is freed.
     * If an external memory buffer was used, reference to this buffer is
     * removed, and its owner is released, if any.
     */
    void releaseArrayOfTangentOperatorBlocks();
    /*!
     * \brief allocate the memory associated with the speed of sound if
     * required.
     *
     * This method is useless if the memory associated with the speed of sound
     * had previously been allocated or assigned to external memory (see the
     * `MaterialDataManagerInitializer` structure).
     *
     * \note This method is thread-safe if the `thread_safe` is `true`.
     * In this case, the memory allocation is guarded by a mutex.
     * See the `setThreadSafe` method for details
     */
    void allocateArrayOfSpeedOfSounds();
    /*!
     * \brief use an externally allocated memory to store the tangent operator
     * blocks.
     *
     * \param[in] m: memory view
     * \param[in] o: object owning the memory, if any. The manager shares this
     * object as long as it uses the memory. Without it, the caller must keep
     * the memory alive.
     *
     * \note this method calls `releaseArrayOfSpeedOfSounds` before
     * allocating the memory.
     */
    void useExternalArrayOfSpeedOfSounds(std::span<real>,
                                         std::shared_ptr<void> = {});
    /*!
     * \brief release the memory associated with the tangent operator blocks.
     *
     * If the memory associated with the tangent operator blocks was handled
     * internally, this memory is freed.
     * If an external memory buffer was used, reference to this buffer is
     * removed, and its owner is released, if any.
     */
    void releaseArrayOfSpeedOfSounds();
    /*!
     * \brief return a workspace associated with the given behaviour.
     *
     * \note This method returns a object per thread if the `thread_safe` member
     * is `true`.
     */
    BehaviourIntegrationWorkSpace& getBehaviourIntegrationWorkSpace();
    /*!
     * \brief clear behaviour integration workspaces.
     *
     * \note This is only interesting if you keep allocating different thread
     * pools.
     */
    void releaseBehaviourIntegrationWorkspaces();
    //! \brief destructor
    ~MaterialDataManager();
    //! \brief state at the beginning of the time step
    MaterialStateManager s0;
    //! \brief state at the end of the time step
    MaterialStateManager s1;
    //! \brief view of the stiffness matrices, if required.
    std::span<real> K;
    /*!
     * \brief maximal time step increase factor that the behaviour may propose
     *
     * The calling solver shall set a suitable value on input
     * depending on its policy **before** each call to integrate.
     *
     * For instance, if the solver want to limit the increase to 20% at most, it
     * shall set it to 1.2. But setting it to 1, the solver won't allow the
     * behaviour to request an increase of the time step.
     *
     * By default, the behaviour may propose to increase the time step by a
     * factor 10 at most. The integration functions do not modify this member:
     * the factor proposed by the behaviour is returned in the
     * `time_step_increase_factor` member of their result.
     */
    real rdt = 10;
    //! \brief view on the speed of sound.
    std::span<real> speed_of_sound;
    //! \brief number of integration points
    const size_type n;
    /*!
     * \brief the size of the stiffness matrix for one integration point (the
     * size of K is K_stride times the number of integration points)
     */
    const size_type K_stride;
    //! \brief underlying behaviour
    const Behaviour& b;
    /*!
     * \brief object owning the external memory referenced by `K`, if any (see
     * `useExternalArrayOfTangentOperatorBlocks`)
     */
    std::shared_ptr<void> K_owner = {};
    /*!
     * \brief object owning the external memory referenced by
     * `speed_of_sound`, if any (see `useExternalArrayOfSpeedOfSounds`)
     */
    std::shared_ptr<void> speed_of_sound_owner = {};

   private:
    //! \brief values of the stiffness matrices, if hold internally.
    std::vector<real> K_values;
    //! \brief values of the speed of sound, if hold internally.
    std::vector<real> speed_of_sound_values;
    //! \brief integration workspace for individual threads.
    std::map<std::thread::id, std::unique_ptr<BehaviourIntegrationWorkSpace>>
        iwks;
    //! \brief a pointer to an integration workspace
    std::unique_ptr<BehaviourIntegrationWorkSpace> iwk;
    //! \brief boolean stating if thread safety must be unsured
    bool thread_safe = true;
  };  // end of struct MaterialDataManager

  //! \brief additional arguments passed to the upate function
  struct UpdateArguments {
    //! \brief boolean stating if tangent operator blocks must be zeroed
    const bool zero_tangent_operator_blocks = true;
  };

  /*!
   * \brief update the behaviour data by:
   * - setting s0 equal to s1
   * - filling the stiffness matrix with 0
   * \param[in,out] m: material data manager
   */
  MGIS_EXPORT void update(MaterialDataManager&);
  /*!
   * \brief update the behaviour data by:
   * - setting s0 equal to s1
   * - filling the tangent operator blocks with 0 if
   *   `args.zero_tangent_operator_blocks` is true
   * \param[in,out] m: material data manager
   * \param[in] args: additional arguments
   */
  MGIS_EXPORT void update(MaterialDataManager&, const UpdateArguments&);
  /*!
   * \brief revert the behaviour data by:
   * - setting s1 equal to s0
   * - filling the stiffness matrix with 0
   * \param[in,out] m: material data manager
   */
  MGIS_EXPORT void revert(MaterialDataManager&);

  /*!
   * \return an array containing the results of a post-processing.
   * \param[in] m: material data manager
   * \param[in] n: name of the post-processing
   */
  MGIS_EXPORT std::vector<mgis::real> allocatePostProcessingVariables(
      const MaterialDataManager&, const std::string_view);

#ifdef MGIS_HAVE_HDF5

  /*!
   * \brief structure used to customize the saving of a `MaterialDataManager`
   */
  struct MaterialDataManagerSavingOptions
      : public MaterialStateManagerSavingOptions {};

  /*!
   * \brief save a `MaterialDataManager` to an HDF5 group
   * \param[in] ctx: execution context
   * \param[in] g: group
   * \param[in] m: material data manager
   * \param[in] opts: options
   */
  MGIS_EXPORT MGIS_NODISCARD bool save(
      Context&,
      H5::Group&,
      const MaterialDataManager&,
      const MaterialDataManagerSavingOptions& = {}) MGIS_NOEXCEPT;
  /*!
   * \brief structure used to customize the saving of a `MaterialDataManager`
   */
  struct MaterialDataManagerRestoreOptions
      : public MaterialStateManagerRestoreOptions {};
  /*!
   * \brief restore a `MaterialDataManager` from an HDF5 group
   * \param[in] ctx: execution context
   * \param[in] g: group
   * \param[in] m: material data manager
   * \param[in] opts: options
   */
  MGIS_EXPORT MGIS_NODISCARD bool restore(
      Context&,
      MaterialDataManager&,
      const H5::Group&,
      const MaterialDataManagerRestoreOptions& = {}) MGIS_NOEXCEPT;

#endif /* MGIS_HAVE_HDF5 */

}  // end of namespace mgis::behaviour

#endif /* LIB_MGIS_BEHAVIOUR_MATERIALDATAMANAGER_HXX */
