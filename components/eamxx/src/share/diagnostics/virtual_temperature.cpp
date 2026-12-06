#include "virtual_temperature.hpp"
#include "share/physics/eamxx_common_physics_functions.hpp"
#include "share/physics/eamxx_water_loading.hpp"

namespace scream
{

VirtualTemperature::
VirtualTemperature (const ekat::Comm& comm, const ekat::ParameterList& params,
                    const std::shared_ptr<const AbstractGrid>& grid)
 : AbstractDiagnostic(comm,params,grid)
{
  using namespace ekat::units;
  using namespace ShortFieldTagsNames;

  const auto& grid_name = m_grid->name();

  auto scalar3d = m_grid->get_3d_scalar_layout(LEV);

  m_field_in_names.push_back("T_mid");
  m_field_in_names.push_back("qv");
  m_q_cond_names = get_water_loading_condensates();
  for (const auto& n : m_q_cond_names) {
    m_field_in_names.push_back(n);
  }

  FieldIdentifier fid (name(), scalar3d, K, grid_name);
  add_output(fid);
}

void VirtualTemperature::compute_impl()
{
  using KT      = KokkosTypes<DefaultDevice>;
  using PF      = PhysicsFunctions<DefaultDevice>;
  using MDRange = Kokkos::MDRangePolicy<typename KT::ExeSpace,Kokkos::Rank<2>>;

  const auto& virtualT = get().get_view<Real**>();
  const auto& T_mid    = m_fields_in.at("T_mid").get_view<const Real**>();
  const auto& qv_mid   = m_fields_in.at("qv").get_view<const Real**>();
  compute_q_dry(m_q_dry,m_q_cond_names,[&](const std::string& n) { return m_fields_in.at(n); });
  const auto& q_dry    = m_q_dry.get_view<const Real**>();

  const int ncols = m_grid->get_num_local_dofs();
  const int nlevs = m_grid->get_num_vertical_levels();

  auto lambda = KOKKOS_LAMBDA(const int icol, const int ilev) {
    virtualT(icol,ilev) = PF::calculate_virtual_temperature(T_mid(icol,ilev),q_dry(icol,ilev),qv_mid(icol,ilev));
  };
  MDRange policy ({0,0},{ncols,nlevs});
  Kokkos::parallel_for("VirtualTemperature",policy,lambda);
}

} //namespace scream
