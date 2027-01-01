/*!
 * \file   src/MaterialDataManager.cxx
 * \brief
 * \author Thomas Helfer
 * \date   21/08/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <mutex>
#include <thread>
#include <utility>
#include "MGIS/Raise.hxx"
#ifdef MGIS_HAVE_HDF5
#include "MGIS/Utilities/HDF5Support.hxx"
#endif /* MGIS_HAVE_HDF5 */
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MGIS/Behaviour/MaterialDataManager.hxx"

namespace mgis::behaviour {

  BehaviourIntegrationWorkSpace::BehaviourIntegrationWorkSpace(
      const Behaviour& b)
      : error_message(512),
        mps0(getArraySize(b.mps, b.hypothesis)),
        mps1(getArraySize(b.mps, b.hypothesis)),
        esvs0(getArraySize(b.esvs, b.hypothesis)),
        esvs1(getArraySize(b.esvs, b.hypothesis)) {
  }  // end of BehaviourIntegrationWorkSpace

  BehaviourIntegrationWorkSpace::BehaviourIntegrationWorkSpace(
      BehaviourIntegrationWorkSpace&&) = default;
  BehaviourIntegrationWorkSpace::BehaviourIntegrationWorkSpace(
      const BehaviourIntegrationWorkSpace&) = default;
  BehaviourIntegrationWorkSpace& BehaviourIntegrationWorkSpace::operator=(
      BehaviourIntegrationWorkSpace&&) = default;
  BehaviourIntegrationWorkSpace& BehaviourIntegrationWorkSpace::operator=(
      const BehaviourIntegrationWorkSpace&) = default;
  BehaviourIntegrationWorkSpace::~BehaviourIntegrationWorkSpace() = default;

  MaterialDataManager::MaterialDataManager(const Behaviour& behaviour,
                                           const size_type s)
      : s0(behaviour, s),
        s1(behaviour, s),
        n(s),
        K_stride(getTangentOperatorArraySize(behaviour)),
        b(behaviour) {}  // end of MaterialDataManager

  MaterialDataManager::MaterialDataManager(
      const Behaviour& behaviour,
      const size_type s,
      const MaterialDataManagerInitializer& i)
      : s0(behaviour, s, i.s0),
        s1(behaviour, s, i.s1),
        n(s),
        K_stride(getTangentOperatorArraySize(behaviour)),
        b(behaviour) {
    if (!i.K.empty()) {
      this->useExternalArrayOfTangentOperatorBlocks(i.K, i.K_owner);
    }
    if (!i.speed_of_sound.empty()) {
      this->useExternalArrayOfSpeedOfSounds(i.speed_of_sound,
                                            i.speed_of_sound_owner);
    }
  }  // end of MaterialDataManager

  static void allocateArrayWithoutSynchronization(
      std::span<real>& v,
      std::vector<mgis::real>& values,
      const mgis::size_type s) {
    if (v.empty()) {
      constexpr const auto zero = real{0};
      values.resize(s, zero);
      v = std::span<real>(values);
    }
  }  // end of allocateArrayWithoutSynchronization

  static void allocateArrayWithSynchronization(std::span<real>& v,
                                               std::vector<mgis::real>& values,
                                               const mgis::size_type s) {
    static std::mutex mt;
    std::lock_guard<std::mutex> lock(mt);
    allocateArrayWithoutSynchronization(v, values, s);
  }  // end of allocateArrayWithSynchronization

  void MaterialDataManager::setThreadSafe(const bool bv) {
    this->thread_safe = bv;
  }  // end of setThreadSafe

  void MaterialDataManager::allocateArrayOfTangentOperatorBlocks() {
    if (this->thread_safe) {
      allocateArrayWithSynchronization(this->K, this->K_values,
                                       this->n * this->K_stride);
    } else {
      allocateArrayWithoutSynchronization(this->K, this->K_values,
                                          this->n * this->K_stride);
    }
  }  // end of allocateArrayOfTangentOperatorBlocks

  void MaterialDataManager::releaseArrayOfTangentOperatorBlocks() {
    this->K = std::span<real>();
    this->K_values.clear();
    this->K_owner.reset();
  }  // end of releaseArrayOfTangentOperatorBlocks

  void MaterialDataManager::useExternalArrayOfTangentOperatorBlocks(
      std::span<real> m, std::shared_ptr<void> o) {
    if (m.size() != this->n * this->K_stride) {
      mgis::raise(
          "MaterialDataManager::useExternalArrayOfTangentOperatorBlocks: "
          "the external memory has not been allocated properly");
    }
    this->releaseArrayOfTangentOperatorBlocks();
    this->K = m;
    this->K_owner = std::move(o);
  }  // end of useExternalArrayOfTangentOperatorBlocks

  void MaterialDataManager::allocateArrayOfSpeedOfSounds() {
    if (this->thread_safe) {
      allocateArrayWithSynchronization(this->speed_of_sound,
                                       this->speed_of_sound_values, this->n);
    } else {
      allocateArrayWithoutSynchronization(this->speed_of_sound,
                                          this->speed_of_sound_values, this->n);
    }
  }  // end of allocateArrayOfSpeedOfSounds

  void MaterialDataManager::releaseArrayOfSpeedOfSounds() {
    this->speed_of_sound = std::span<real>();
    this->speed_of_sound_values.clear();
    this->speed_of_sound_owner.reset();
  }  // end of releaseArrayOfSpeedOfSounds

  void MaterialDataManager::useExternalArrayOfSpeedOfSounds(
      std::span<real> m, std::shared_ptr<void> o) {
    if (m.size() != this->n) {
      mgis::raise(
          "MaterialDataManager::useExternalArrayOfSpeedOfSounds: "
          "the external memory has not been allocated properly");
    }
    this->releaseArrayOfSpeedOfSounds();
    this->speed_of_sound = m;
    this->speed_of_sound_owner = std::move(o);
  }  // end of useExternalArrayOfSpeedOfSounds

  BehaviourIntegrationWorkSpace&
  MaterialDataManager::getBehaviourIntegrationWorkSpace() {
    if (this->thread_safe) {
      static std::mutex mt;
      std::lock_guard<std::mutex> lock(mt);
      const auto id = std::this_thread::get_id();
      auto p = this->iwks.find(id);
      if (p == this->iwks.end()) {
        auto wk = std::make_unique<BehaviourIntegrationWorkSpace>(b);
        p = this->iwks.insert({id, std::move(wk)}).first;
      }
      return *(p->second);
    }
    if (this->iwk == nullptr) {
      this->iwk = std::make_unique<BehaviourIntegrationWorkSpace>(b);
    }
    return *(this->iwk);
  }  // end of getBehaviourIntegrationWorkSpace

  void MaterialDataManager::releaseBehaviourIntegrationWorkspaces() {
    this->iwk.reset();
    this->iwks.clear();
  }  // end of releaseBehaviourIntegrationWorkspaces

  MaterialDataManager::~MaterialDataManager() = default;

  void update(MaterialDataManager& m, const UpdateArguments& args) {
    if (args.zero_tangent_operator_blocks) {
      std::fill(m.K.begin(), m.K.end(), real{0});
    }
    updateValues(m.s0, m.s1);
 }  // end of update

  void update(MaterialDataManager& m) {
    update(m, UpdateArguments{});
  }  // end of update

  void revert(MaterialDataManager& m) {
    std::fill(m.K.begin(), m.K.end(), real{0});
    updateValues(m.s1, m.s0);
  }  // end of update

  std::vector<mgis::real> allocatePostProcessingVariables(
      const MaterialDataManager& m, const std::string_view n) {
    const auto s = getPostProcessingVariablesArraySize(m.b, n);
    std::vector<mgis::real> outputs;
    outputs.resize(s * m.n, real{0});
    return outputs;
  }  // end of allocatePostProcessingVariables

#ifdef MGIS_HAVE_HDF5

  bool save(Context& ctx,
            H5::Group& g,
            const MaterialDataManager& m,
            const MaterialDataManagerSavingOptions& opts) MGIS_NOEXCEPT {
    using namespace mgis::utilities::hdf5;
    // group for the state at the beginning of the time step
    if ((opts.allow_overwrite) && (!unlinkIfExists(ctx, g, "s0"))) {
      return false;
    }
    auto og_s0 = createGroup(ctx, g, "s0");
    if (isInvalid(og_s0)) {
      return false;
    }
    // group for the state at the end of the time step
    if ((opts.allow_overwrite) && (!unlinkIfExists(ctx, g, "s1"))) {
      return false;
    }
    auto og_s1 = createGroup(ctx, g, "s1");
    if (isInvalid(og_s1)) {
      return false;
    }
    //
    if (!save(ctx, *og_s0, m.s0, opts)) {
      return false;
    }
    if (!save(ctx, *og_s1, m.s1, opts)) {
      return false;
    }
    return true;
  }  // end of save

  bool restore(Context& ctx,
               MaterialDataManager& m,
               const H5::Group& g,
               const MaterialDataManagerRestoreOptions& opts) MGIS_NOEXCEPT {
    using namespace mgis::utilities::hdf5;
    // group for the state at the beginning of the time step
    auto og_s0 = openGroup(ctx, g, "s0");
    if (isInvalid(og_s0)) {
      return false;
    }
    auto og_s1 = openGroup(ctx, g, "s1");
    if (isInvalid(og_s1)) {
      return false;
    }
    //
    if (!restore(ctx, m.s0, *og_s0, opts)) {
      return false;
    }
    if (!restore(ctx, m.s1, *og_s1, opts)) {
      return false;
    }
    return true;
  }  // end of restore

#endif /* MGIS_HAVE_HDF5 */

}  // end of namespace mgis::behaviour
