#include "atm_density.hpp"
#include "share/physics/eamxx_common_physics_functions.hpp"
#include "share/physics/eamxx_water_loading.hpp"

namespace scream
{

AtmDensity::
AtmDensity(const ekat::Comm& comm, const ekat::ParameterList& params,
           const std::shared_ptr<const AbstractGrid>& grid)
 : AbstractDiagnostic(comm,params,grid)
{
  using namespace ShortFieldTagsNames;

  // The fields required for this diagnostic to be computed
  m_field_in_names.push_back("T_mid");
  m_field_in_names.push_back("pseudo_density");
  m_field_in_names.push_back("p_mid");
  m_field_in_names.push_back("qv");
  m_q_cond_names = get_water_loading_condensates();
  for (const auto& n : m_q_cond_names) {
    m_field_in_names.push_back(n);
  }
}

void AtmDensity::initialize_impl()
{
  using namespace ekat::units;

  // Construct and allocate the diagnostic field
  const auto& T = m_fields_in.at("T_mid");
  auto fid = T.get_header().get_identifier().clone(name()).reset_units(kg/(m*m*m));
  add_output(fid);
}

void AtmDensity::compute_impl()
{
  using PF = scream::PhysicsFunctions<DefaultDevice>;

  const auto atm_dens = get().get_view<Real**>();
  const auto T    = m_fields_in.at("T_mid").get_view<const Real**>();
  const auto p    = m_fields_in.at("p_mid").get_view<const Real**>();
  const auto qv   = m_fields_in.at("qv").get_view<const Real**>();
  const auto pseudo_density = m_fields_in.at("pseudo_density").get_view<const Real**>();
  compute_q_dry(m_q_dry,m_q_cond_names,[&](const std::string& n) { return m_fields_in.at(n); });
  const auto q_dry = m_q_dry.get_view<const Real**>();

  int nlevs = m_grid->get_num_vertical_levels();
  int ncols = m_grid->get_num_local_dofs();
  Kokkos::parallel_for("AtmosphereDensityDiagnostic",
                       Kokkos::RangePolicy<>(0,ncols*nlevs),
                       KOKKOS_LAMBDA(const int& idx) {
      const int icol  = idx / nlevs;
      const int ilev = idx % nlevs;
      // R* uses q_dry = 1 - qv - q_cond and qv (see eamxx_water_loading.hpp)
      auto dz = PF::calculate_dz(pseudo_density(icol,ilev),p(icol,ilev),T(icol,ilev),
                                 q_dry(icol,ilev),qv(icol,ilev));
      atm_dens(icol,ilev) = PF::calculate_density(pseudo_density(icol,ilev),dz);
  });
}

} //namespace scream
