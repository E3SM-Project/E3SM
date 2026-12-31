#ifndef E3SM_EMULATOR_HARNESS_HPP
#define E3SM_EMULATOR_HARNESS_HPP

/**
 * @file: harness.hpp
 * @brief: Implements `Harness` class for bridging external processes to
 * processes owned by the CouplerDriver.
 *
 * Design:
 *  ____________          ___________         ___________
 * |            | hooks  |           |       |          |
 * |  External  |<-----> |  Harness  |<----->|  Coupler |
 * |  Processes |        |___________|       |  Driver  |
 * |____________|                            |__________|
 *
 * The Harness contains a pointer to an external process and owns a
 * CouplerDriver instance.
 *
 * `to_external` --> run the import fields method on the external process
 * `from_external` --> run the export fields method on the external process
 *
 * Memory buffers from the external process are passed through to CouplerDriver
 * via `ExternalBindings`
 *
 * Processes are added via a `ProcessDescriptor`, which holds the information
 * for configuring and running the process
 */

#include "external_process.hpp"
#include "hook.hpp"

#include <coupler.hpp>
#include <coupler_driver.hpp>
#include <emulator_config.hpp>
#include <grid_types.hpp>
#include <process.hpp>

#include <map>

namespace e3sm::emulator {

using namespace coupler;

using ExternalRegistry = std::map<std::string, FieldView>;

class Harness {

  struct FieldOps {
    MaskType mask;
    CallbackType pack;
    CallbackType unpack;
  };

  struct ProcessState {
    ProcessRunOpts run_opts;
    int calls_since_run = 0;
    std::vector<FieldOps> ops;
  };

  using ProcessMap = std::map<std::string, ProcessState>;

public:
  Harness() = default;

  // neither copyable nor movable
  Harness(Harness&) = delete;
  Harness(const Harness&) = delete;
  Harness& operator=(const Harness&) = delete;
  Harness& operator=(const Harness&&) = delete;

  // Sets external process memory bindings to those given. Pass in via `std::move`.
  void add_bindings(ExternalBindings bindings);
  void add_hook(Hook hook);

  void initialize(const std::vector<CoupledFieldEntry>& coupled_fields);

  /// Runs the process with the given name. Call once per base step.
  /// A process with a coupling_interval of N imports, runs, and exports on
  /// every Nth call.
  /// @param the name of the process to call
  /// @param ymd the model date (YYYYMMDD) at the start of the base step (0: no clock)
  /// @param tod the time of day [s] at the start of the base step (0: no clock)
  /// @return whether the process ran
  bool run_process(std::string_view name, int ymd = 0, int tod = 0);

  // Registers a process with the harness, using the given descriptor to configure it.
  void add_process(ProcessDescriptor desc);

  // Imports all relevant process fields from the external process.
  void import_fields_from_external_process();

  // Exports all relevant process fields to the external process.
  void export_fields_to_external_process();

  // FIXME: what is `name` here?
  void register_field(std::string name, FieldView view);

  /// Diagnostic: writes every value of every external binding to os.
  void print_bindings(std::ostream& os) const;
  RouteBufferMap create_route_buffers() const;

  template <CoupledProcess P> P& get_process(std::string_view name) {
    return driver_.get_process_as<P>(name);
  };

private:
  ProcessMap processes_;
  CouplerDriver driver_;
  ExternalProcess* external_process_ = nullptr;
  bool initialized_ = false;
  ExternalRegistry external_registry_;
};

} // namespace e3sm::emulator

#endif
