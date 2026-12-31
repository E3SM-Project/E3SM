#include "coupler.hpp"
#include "coupler_driver.hpp"
#include "process.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

namespace e3sm::emulator::coupler {
void CouplerDriver::initialize(const std::vector<CoupledFieldEntry>& coupled_fields,
                               RouteBufferMap external_buffers,
                               const ProcessIntervals& intervals) {
  if (initialized_) {
    throw std::runtime_error("CouplerDriver::initialize: already initialized");
  }
  for (auto& process : processes_) {
    process.populate_registry(coupler_.registry());
  }

  coupler_.build_routes(coupled_fields);
  coupler_.build_buffers(external_buffers, intervals);

  for (auto& process : processes_) {
    const auto name = process.name();
    const auto& plan = coupler_.coupling_plan(std::string(name));
    process.configure_coupling(plan);
  }

  initialized_ = true;
}

AnyProcess& CouplerDriver::get_process(std::string_view name) {
  if (auto result = std::ranges::find_if(
          processes_,
          [name](AnyProcess& process) { return name == process.name(); });
      result != processes_.end())
    return *result;
  else {
    std::string known;
    for (const auto& process : processes_) {
      known += (known.empty() ? "" : ", ") + std::string(process.name());
    }
    throw std::runtime_error("CouplerDriver: no process named '" +
                             std::string(name) + "'. Processes added: " +
                             (known.empty() ? "none" : known));
  }
}

void CouplerDriver::run_process(std::string_view name, const ProcessRunOpts opts) {
  auto& process = get_process(name);
  import_process_fields(name);
  process.run(opts);
  export_process_fields(name);
}

void CouplerDriver::import_process_fields(std::string_view name) {
  require_initialized("import", name);
  auto& comp = get_process(name);
  coupler_.compute_import_statistics(name);
  comp.import_fields(coupler_.import_buffers(name));
}

void CouplerDriver::export_process_fields(std::string_view name) {
  require_initialized("export", name);
  auto& comp = get_process(name);
  comp.export_fields(coupler_.export_buffers(name));
  coupler_.accumulate_process_exports(name);
}

void CouplerDriver::require_initialized(std::string_view action,
                                        std::string_view name) const {
  if (!initialized_) {
    throw std::runtime_error("CouplerDriver: cannot " + std::string(action) +
                             " '" + std::string(name) +
                             "' before initialize()");
  }
}

} // namespace e3sm::emulator::coupler
