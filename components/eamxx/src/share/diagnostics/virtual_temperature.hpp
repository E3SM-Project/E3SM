#ifndef EAMXX_VIRTUAL_TEMPERATURE_HPP
#define EAMXX_VIRTUAL_TEMPERATURE_HPP

#include "share/diagnostics/abstract_diagnostic.hpp"

namespace scream
{

/*
 * This diagnostic will produce the virtual temperature,
 *   Tv = T*(q_dry + qv*Rv/Rd),
 * that is, T times R* divided by Rd, with R* = Rd*q_dry + Rv*qv computed from the
 * dry-air mass fraction q_dry = 1 - qv - q_cond. q_cond is the sum of the condensates
 * included in the condensate water loading (zero without water loading), which do
 * not contribute to R*. See share/physics/eamxx_water_loading.hpp.
 */

class VirtualTemperature : public AbstractDiagnostic
{
public:
  // Constructors
  VirtualTemperature (const ekat::Comm& comm, const ekat::ParameterList& params,
                      const std::shared_ptr<const AbstractGrid>& grid);

  // The name of the diagnostic CLASS (not the computed field)
  std::string name () const { return "VirtualTemperature"; }

protected:
#ifdef KOKKOS_ENABLE_CUDA
public:
#endif
  void compute_impl ();

  // Dry-air mass fraction q_dry = 1 - qv - q_cond, and the condensates in q_cond
  Field m_q_dry;
  std::vector<std::string> m_q_cond_names;
};

} //namespace scream

#endif // EAMXX_VIRTUAL_TEMPERATURE_HPP
