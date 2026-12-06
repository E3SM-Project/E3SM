#ifndef EAMXX_ZM_PROCESS_INTERFACE_HPP
#define EAMXX_ZM_PROCESS_INTERFACE_HPP

#include "share/atm_process/atmosphere_process.hpp"
#include "share/atm_process/ATMBufferManager.hpp"
#include "share/physics/eamxx_common_physics_functions.hpp"
#include "zm_functions.hpp"

#include <ekat_parameter_list.hpp>

namespace scream
{

// Zhang-McFarlane Deep Convection scheme

class ZMDeepConvection : public AtmosphereProcess
{
  using KT  = ekat::KokkosTypes<DefaultDevice>;
  using ZMF = zm::Functions<Real, DefaultDevice>;
  using PF  = scream::PhysicsFunctions<DefaultDevice>;
  using PC  = scream::physics::Constants<Real>;
  using WSM = typename ZMF::WorkspaceManager;

  using Scalar  = typename ZMF::Scalar;
  using Pack    = typename ZMF::Pack;
  using IntPack = typename ZMF::IntPack;

  static constexpr int nwind = ZMF::ZMC::nwind;

  public:

    // Constructors
    ZMDeepConvection(const ekat::Comm& comm, const ekat::ParameterList& params);

    // The type of subcomponent
    AtmosphereProcessType type() const override { return AtmosphereProcessType::Physics; }

    // The name of the subcomponent
    std::string name() const override { return "zm"; }

    // Create grid-dependent field requests
    void create_requests() override;

#ifndef KOKKOS_ENABLE_CUDA
  // Cuda requires methods enclosing __device__ lambda's to be public
  protected:
#endif

    void initialize_impl (const RunType run_type) override;
    void run_impl        (const double dt) override;

  protected:

    void finalize_impl   () override;

    // Computes total number of bytes needed for local variables
    size_t requested_buffer_size_in_bytes() const override;

    // Set local variables using memory provided by the ATMBufferManager
    void init_buffers(const ATMBufferManager &buffer_manager) override;

    // define ZM process variables
    std::shared_ptr<const AbstractGrid> m_grid;
    int m_ncol;
    int m_nlev;

    // structs to organize ZM data
    ZMF::ZmInputState zm_input;
    ZMF::ZmOutputTend zm_output;

    // Dry-air mass fraction q_dry = 1 - qv - q_cond (with water loading only)
    Field m_q_dry;

}; // class ZMDeepConvection

} // namespace scream

#endif // EAMXX_ZM_PROCESS_INTERFACE_HPP
