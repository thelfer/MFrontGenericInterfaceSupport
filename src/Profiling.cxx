/*!
 * \file   src/Profiling.cxx
 * \brief  This file implements the `Profiling` class
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include "MGIS/Profiling.hxx"
#include "MGIS/Context.hxx"

namespace mgis {

  ProfilingSection::ProfilingSection(Context& c,
                                     std::string n,
                                     bool enabled) MGIS_NOEXCEPT
      : ctx_ptr(&c),
        active(enabled) {
    if (this->active && this->ctx_ptr != nullptr) {
      this->ctx_ptr->pushProfilingNode(std::move(n));
      this->start = std::chrono::high_resolution_clock::now();
    }
  }  // end of ProfilingSection

  ProfilingSection::~ProfilingSection() noexcept {
    if (this->active && this->ctx_ptr != nullptr) {
      const auto end = std::chrono::high_resolution_clock::now();
      const std::chrono::duration<double> dt = end - this->start;

      this->ctx_ptr->popProfilingNode(dt.count());
    }
  }  // end of ~ProfilingSection

}  // end of namespace mgis