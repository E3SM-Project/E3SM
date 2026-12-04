#ifndef E3SM_COUPLER_API_PROCESS_HPP
#define E3SM_COUPLER_API_PROCESS_HPP

#include "coupler.hpp"
#include "field_registry.hpp"
#include "field_types.hpp"

#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <typeindex>
#include <vector>

namespace e3sm::emulator::coupler {

struct FieldBinding {
  FieldID id;
  std::span<double> data;
};

struct ProcessRunOpts {
  /// Simulation timestep [s]
  float dt;
  /// Number of timesteps that pass before the process is called
  int coupling_interval = 1;
  /// Model time at the start of the interval the process integrates, as the
  /// driver reports it (zeroed when the model has no clock).
  struct {
    /// Integer encoded as YYYYMMDD
    int ymd = 0;
    /// Seconds elapsed during current day
    int tod = 0;
  } model_time;
};

template <typename T>
concept CoupledProcess =
    requires(T& component, std::string_view name, FieldRegistry& registry,
             const ActiveCouplingFields& plan, const ProcessRunOpts run_opts,
             std::span<ExportBuffer> export_buffers,
             std::span<const ImportBuffer> import_buffers,
             std::span<int> local_gids) {
      { component.name() } -> std::convertible_to<std::string_view>;
      { component.populate_registry(registry) } -> std::same_as<void>;
      { component.configure_coupling(plan) } -> std::same_as<void>;
      { component.run(run_opts) } -> std::same_as<void>;
      { component.export_fields(export_buffers) } -> std::same_as<void>;
      { component.import_fields(import_buffers) } -> std::same_as<void>;
      { component.get_local_gids() } -> std::same_as<std::span<const int>>;
    };

/**
 * @brief Class to hold any object that satifies `CoupledProcess` to be used by
 * the CouplerDriver
 */
class AnyComponent {
public:
  template <CoupledProcess C>
  AnyComponent(std::unique_ptr<C> component)
      : object_(component.release(),
                [](void* obj) { delete static_cast<C*>(obj); }),
        type_(typeid(C)),
        name_([](void* obj) { return static_cast<C*>(obj)->name(); }),
        populate_registry_([](void* obj, FieldRegistry& registry) {
          static_cast<C*>(obj)->populate_registry(registry);
        }),
        configure_coupling_([](void* obj, const ActiveCouplingFields& plan) {
          static_cast<C*>(obj)->configure_coupling(plan);
        }),
        run_([](void* obj, const ProcessRunOpts run_opts) {
          static_cast<C*>(obj)->run(run_opts);
        }),
        export_fields_([](void* obj, std::span<ExportBuffer> buf) {
          static_cast<C*>(obj)->export_fields(buf);
        }),
        import_fields_([](void* obj, std::span<ImportBuffer> buf) {
          static_cast<C*>(obj)->import_fields(buf);
        }),
        local_gids_(
            [](void* obj) { return static_cast<C*>(obj)->get_local_gids(); }) {}

  std::string_view name() const { return name_(object_.get()); }
  void populate_registry(FieldRegistry& registry) {
    populate_registry_(object_.get(), registry);
  }
  void configure_coupling(const ActiveCouplingFields& plan) {
    configure_coupling_(object_.get(), plan);
  }
  void run(const ProcessRunOpts run_opts) { run_(object_.get(), run_opts); }
  void export_fields(std::span<ExportBuffer> buf) {
    export_fields_(object_.get(), buf);
  }
  void import_fields(std::span<ImportBuffer> buf) {
    import_fields_(object_.get(), buf);
  }
  std::span<const int> local_gids() { return local_gids_(object_.get()); }

  template <typename C> C& as() {
    if (type_ != std::type_index(typeid(C))) {
      throw std::runtime_error("Component '" + std::string(name()) +
                               "' is not of the requested type");
    }
    return *static_cast<C*>(object_.get());
  }

private:
  using NameFn = std::string_view (*)(void*);
  using PopulateRegistryFn = void (*)(void*, FieldRegistry&);
  using ConfigCouplingFn = void (*)(void*, const ActiveCouplingFields&);
  using RunFn = void (*)(void*, const ProcessRunOpts);
  using ExportFn = void (*)(void*, std::span<ExportBuffer>);
  using ImportFn = void (*)(void*, std::span<ImportBuffer>);
  using GidFn = std::span<const int> (*)(void*);

  using DeleteFn = void (*)(void*);
  std::unique_ptr<void, DeleteFn> object_;
  std::type_index type_;
  NameFn name_;
  PopulateRegistryFn populate_registry_;
  ConfigCouplingFn configure_coupling_;
  RunFn run_;
  ExportFn export_fields_;
  ImportFn import_fields_;
  GidFn local_gids_;
};

// helper class for implementing processes / components
using FieldBufferList = std::vector<ExportBuffer>;
class CouplingAdapter {
public:
  void register_coupled_field(FieldRegistry& registry, RegisteredField metadata,
                              FieldView data);

  void configure(const ActiveCouplingFields& plan);

  struct CopyLog {
    FieldID id;
    std::size_t bytes;
    FieldRole role;
  };
  mutable std::vector<CopyLog> copies;

  void export_fields(std::span<ExportBuffer> buffers) const;
  void import_fields(std::span<const ImportBuffer> buffers);

  std::span<const int> get_local_gids() const;
  void set_local_gids(std::vector<int> gids);

  FieldBufferList resolve(std::span<const FieldID> ids) const;
  FieldBufferList fields;
  FieldBufferList active_exports;
  FieldBufferList active_imports;

  std::vector<int> local_gids;
};
} // namespace e3sm::emulator::coupler
#endif
