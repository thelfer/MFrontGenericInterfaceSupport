/*!
 * \file   src/Context.cxx
 * \brief  This file implements the `Context` class
 * \date   08/02/2023
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <fstream>
#include <algorithm>
#include "MGIS/LogStream.hxx"
#include "MGIS/Context.hxx"

namespace mgis {

  Context::Context() MGIS_NOEXCEPT
      : verbosity(mgis::getDefaultVerbosityLevel()) {
    // Initialisation de la racine du profilage
    this->root_profiling_data.name = "root";
    this->root_profiling_data.calls = 1;
    this->profiling_stack.push_back(&this->root_profiling_data);
  }  // end of Context

  Context::Context(const ContextInitializer& i) MGIS_NOEXCEPT
      : verbosity(i.verbosity) {
    // Initialisation de la racine du profilage
    this->root_profiling_data.name = "root";
    this->root_profiling_data.calls = 1;
    this->profiling_stack.push_back(&this->root_profiling_data);
  }  // end of Context

  const VerbosityLevel& Context::getVerbosityLevel() const MGIS_NOEXCEPT {
    return this->verbosity;
  }  // end of getVerbosityLevel

  void Context::setVerbosityLevel(const VerbosityLevel l) MGIS_NOEXCEPT {
    this->verbosity = l;
  }  // end of setVerbosityLevel

  void Context::enableProfiling(const bool b) MGIS_NOEXCEPT {
    this->profiling_enabled = b;
  }  // end of enableProfiling

  bool Context::isProfilingEnabled() const MGIS_NOEXCEPT {
    return this->profiling_enabled;
  }  // end of isProfilingEnabled

  ProfilingSection Context::startNewProfiling(std::string name,
                                              bool enabled) MGIS_NOEXCEPT {
    return ProfilingSection{*this, std::move(name), enabled};
  }  // end of startNewProfiling

  void Context::pushProfilingNode(std::string name) MGIS_NOEXCEPT {
    if (this->profiling_stack.empty()) return;

    ProfilingData *current = this->profiling_stack.back();

    auto it =
        std::find_if(current->children.begin(), current->children.end(),
                     [&name](const std::unique_ptr<ProfilingData> &child) {
                       return child->name == name;
                     });

    if (it != current->children.end()) {
      this->profiling_stack.push_back(it->get());
    } else {
      auto new_node = std::make_unique<ProfilingData>();
      new_node->name = std::move(name);

      ProfilingData *ptr = new_node.get();
      current->children.push_back(std::move(new_node));
      this->profiling_stack.push_back(ptr);
    }
  }  // end of pushProfilingNode

  void Context::popProfilingNode(double dt) MGIS_NOEXCEPT {
    if (this->profiling_stack.size() > 1) {
      ProfilingData *current = this->profiling_stack.back();
      current->time_in_seconds += dt;
      current->calls += 1;

      this->profiling_stack.pop_back();
    } else if (this->profiling_stack.size() == 1) {
      this->profiling_stack.back()->time_in_seconds += dt;
    }
  }  // end of popProfilingNode

  const ProfilingData& Context::getProfilingResultTree() const MGIS_NOEXCEPT {
    return this->root_profiling_data;
  }  // end of getProfilingResultTree

  void Context::setLogStream(std::ostream& s) MGIS_NOEXCEPT {
    this->log_stream = &s;
  }  // end of setLogStream

  void Context::setLogStream(std::shared_ptr<std::ostream> s) MGIS_NOEXCEPT {
    if (s.get() == nullptr) {
      this->resetLogStream();
      return;
    }
    this->log_stream = s;
  }  // end of setLogStream

  std::shared_ptr<std::ostream> Context::getLogStreamPointer() const
      MGIS_NOEXCEPT {
    if (std::holds_alternative<std::shared_ptr<std::ostream>>(
            this->log_stream)) {
      return std::get<std::shared_ptr<std::ostream>>(this->log_stream);
    }
    return {};
  }  // end of getLogStreamPointer

  void Context::resetLogStream() MGIS_NOEXCEPT {
    this->log_stream = std::monostate{};
  }

  void Context::disableLogStream() MGIS_NOEXCEPT {
    /*!
     * \brief a buffer which allows to create no-op output streams, i.e. streams
     * that does not nothing.
     *
     * see
     * https://stackoverflow.com/questions/11826554/standard-no-op-output-stream
     * for details
     */
    struct NullBuffer : public std::streambuf {
      int overflow(int c) override { return c; }
    };
    static NullBuffer null_buffer;
    static std::ostream null_stream(&null_buffer);
    this->setLogStream(null_stream);
  }

  std::ostream& Context::log() MGIS_NOEXCEPT {
    if (std::holds_alternative<std::ostream *>(this->log_stream)) {
      auto *const ptr = std::get<std::ostream *>(this->log_stream);
      if (ptr == nullptr) {
        return ::mgis::getDefaultLogStream();
      }
      return *ptr;
    } else if (std::holds_alternative<std::shared_ptr<std::ostream>>(
                   this->log_stream)) {
      auto ptr = std::get<std::shared_ptr<std::ostream>>(this->log_stream);
      if (ptr.get() == nullptr) {
        return ::mgis::getDefaultLogStream();
      }
      return *ptr;
    }
    return ::mgis::getDefaultLogStream();
  }  // end of log

  void Context::abort() {
    const auto msg = this->getErrorMessage();
    ::mgis::abort(msg.empty() ? "fatal error" : msg);
  }  // end of abort

  Context::~Context() noexcept = default;

}  // end of namespace mgis