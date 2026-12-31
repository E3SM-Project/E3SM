#ifndef E3SM_COUPLER_DRIVER_HPP
#define E3SM_COUPLER_DRIVER_HPP

#include "coupler.hpp"
#include "process.hpp"

#include <memory>

namespace e3sm::emulator::coupler {

/**
 */
class CouplerDriver {
public:
  CouplerDriver() = default;
  // neither copyable nor movable
  CouplerDriver(CouplerDriver&) = delete;
  CouplerDriver(const CouplerDriver&) = delete;
  CouplerDriver& operator=(const CouplerDriver&) = delete;
  CouplerDriver& operator=(const CouplerDriver&&) = delete;

  template <CoupledProcess C> void add_process(std::unique_ptr<C> process) {
    if (initialized_) {
      throw std::runtime_error(
          "CouplerDriver: cannot add a process after initialize()");
    }
    if (!process) {
      throw std::invalid_argument("CouplerDriver: Null process");
    }
    processes_.emplace_back(std::move(process));
  }

  // Initializes the coupler driver with the set of coupled fields and a route buffer map.
  void initialize(const std::vector<CoupledFieldEntry>& coupled_fields,
                  RouteBufferMap external_buffers,
                  const ProcessIntervals& intervals = {});

  // Initializes the coupler driver with the set of coupled fields and an empty
  // route buffer map.
  void initialize(const std::vector<CoupledFieldEntry>& coupled_fields) {
    initialize(coupled_fields, RouteBufferMap{});
  }

  // Returns true if the coupler driver has been initialized, false if not.
  bool is_initialized() const { return initialized_; }

  // Runs all processes attached to this driver with the given options.
  void run(const ProcessRunOpts run_opts) {
    for (auto& process : processes_) {
      process.run(run_opts);
    }
  }

  // Runs an individual process with the given name that is attached to this driver,
  // importing fields beforehand and exporting fields afterward.
  void run_process(std::string_view name, const ProcessRunOpts opts);

  // Exports input fields for the named process so it can be run.
  // NOTE: from the process's perspective, these input fields are imported.
  void export_process_fields(std::string_view name);

  // Imports the output fields for the named process after it has been run.
  // NOTE: from the process's perspective, these output fields are exported.
  void import_process_fields(std::string_view name);

  // Retrieves the process with the given name.
  AnyProcess& get_process(std::string_view name);

  // Rerieves the named process, casting it to a specific type.
  template <CoupledProcess C> C& get_process_as(std::string_view name) {
    return get_process(name).as<C>();
  }

  // Returns an internal reference to the coupler associated with this driver.
  Coupler& coupler() noexcept { return coupler_; }

private:
  void require_initialized(std::string_view action,
                           std::string_view name) const;

  std::vector<AnyProcess> processes_;
  Coupler coupler_;
  bool initialized_ = false;
};

} // namespace e3sm::emulator::coupler

#endif
