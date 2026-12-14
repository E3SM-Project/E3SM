#include "eamxx_spc_process_interface.hpp"

#include "share/algorithm/eamxx_data_interpolation.hpp"
#include "share/data_managers/IOPDataManager.hpp"
#include "share/physics/eamxx_trcmix.hpp"
#include "share/physics/physics_constants.hpp"
#include "share/scorpio_interface/eamxx_scorpio_interface.hpp"
#include "share/property_checks/field_within_interval_check.hpp"

#include <ekat_assert.hpp>
#include <ekat_std_utils.hpp>
#include <ekat_units.hpp>
#include <ekat_string_utils.hpp>

namespace scream
{

SPC::SPC (const ekat::Comm& comm, const ekat::ParameterList& params)
  : AtmosphereProcess(comm, params)
{
  for (const std::string p : {"spc_3d_data_file","spc_1d_data_file","spc_3d_gas_species","spc_1d_gas_species"}) {
    EKAT_REQUIRE_MSG(m_params.isParameter(p),
        "ERROR: " + p + " is missing from SPC parameter list.");
  }

  m_3d_gas_species = m_params.get<std::vector<std::string>>("spc_3d_gas_species");
  m_1d_gas_species = m_params.get<std::vector<std::string>>("spc_1d_gas_species");
  EKAT_REQUIRE_MSG(m_3d_gas_species.size()>0,
      "ERROR: spc_3d_gas_species list in SPC parameter list is empty.");
  EKAT_REQUIRE_MSG(m_1d_gas_species.size()>0,
      "ERROR: spc_1d_gas_species list in SPC parameter list is empty.");

  for (const auto& species : m_1d_gas_species) {
    EKAT_REQUIRE_MSG(not ekat::contains(m_3d_gas_species,species),
        "ERROR: gas species appears in both spc_1d_gas_species and spc_3d_gas_species.\n"
        " - species: " + species + "\n");
  }

  m_1d_ngas = m_1d_gas_species.size();
}

// =========================================================================================
void SPC::create_requests()
{
  using namespace ekat::units;
  using namespace ShortFieldTagsNames;

  constexpr int ps = SCREAM_PACK_SIZE;

  m_model_grid = m_grids_manager->get_grid("physics");
  const auto& grid_name = m_model_grid->name();

  m_nlev = m_model_grid->get_num_vertical_levels();
  
  // Define the different field layouts that will be used for this process
  auto scalar3d_mid = m_model_grid->get_3d_scalar_layout(LEV);

  // Set of fields used strictly as input
  add_field<Required>("p_mid"      , scalar3d_mid, Pa,     grid_name, ps);

  // Set of fields used strictly as output
  add_field<Computed>("n2_volume_mix_ratio", scalar3d_mid, mol/mol, grid_name, ps);
  add_field<Computed>("o2_volume_mix_ratio", scalar3d_mid, mol/mol, grid_name, ps);

  for (const auto& species : m_3d_gas_species) {
    add_field<Computed>(species + "_volume_mix_ratio", scalar3d_mid, mol/mol, grid_name, ps);
  }
  for (const auto& species : m_1d_gas_species) {
    add_field<Computed>(species + "_volume_mix_ratio", scalar3d_mid, mol/mol, grid_name, ps);
  }
}

// =========================================================================================
void SPC::initialize_impl (const RunType /* run_type */)
{
  using namespace ekat::units;

  // NOTE: SPC does not have an internal persistent state, so run_type is irrelevant

  // 3D input: (time,ncol,lev) fields, remapped in horiz and vert to the model grid
  std::vector<Field> spc_3d_fields;
  spc_3d_fields.reserve(m_3d_gas_species.size());
  for (const auto& species : m_3d_gas_species) {
    spc_3d_fields.push_back(get_field_out(species + "_volume_mix_ratio").alias(ekat::upper_case(species)));
  }
  auto spc_3d_data_file = m_params.get<std::string>("spc_3d_data_file");
  auto spc_3d_remap_file = m_params.get<std::string>("spc_3d_remap_file","");
  auto spc_3d_time_interpolation_method = m_params.get<std::string>("spc_3d_time_interpolation_method","yearly_periodic");

  m_3d_data_interpolation = std::make_shared<DataInterpolation>(m_model_grid,spc_3d_fields);
  m_3d_data_interpolation->setup_time_database({spc_3d_data_file}, spc_3d_time_interpolation_method);
  m_3d_data_interpolation->create_horiz_remappers(spc_3d_remap_file, m_iop_data_manager);
  DataInterpolation::VertRemapData vremap_data;
  vremap_data.vr_type = DataInterpolation::Dynamic3DRef;
  vremap_data.pname = "PS";
  vremap_data.pmid = get_field_in("p_mid");
  m_3d_data_interpolation->create_vert_remapper (vremap_data);
  m_3d_data_interpolation->init_time_interpolation (start_of_step_ts(), DataInterpolation::Linear);

  // 1D input: (time) global-mean vmr, interpolated in time only and broadcast to 3d via trcmix
  FieldLayout scalar0d({},{});
  for (const auto& species : m_1d_gas_species) {
    Field f(FieldIdentifier(species,scalar0d,mol/mol,m_model_grid->name()));
    f.allocate_view();
    m_1d_fields.push_back(f);
  }
  auto spc_1d_data_file = m_params.get<std::string>("spc_1d_data_file");
  auto spc_1d_time_interpolation_method = m_params.get<std::string>("spc_1d_time_interpolation_method","yearly_periodic");

  m_1d_data_interpolation = std::make_shared<DataInterpolation>(m_model_grid,m_1d_fields);
  m_1d_data_interpolation->setup_time_database({spc_1d_data_file}, spc_1d_time_interpolation_method);
  m_1d_data_interpolation->create_horiz_remappers();
  m_1d_data_interpolation->create_vert_remapper();
  m_1d_data_interpolation->init_time_interpolation (start_of_step_ts(), DataInterpolation::Linear);

  if (m_iop_data_manager) {
    m_lat = m_model_grid->get_geometry_data("lat").clone();
    m_lat.deep_copy(m_iop_data_manager->get_params().get<Real>("target_latitude"));
  } else {
    m_lat = m_model_grid->get_geometry_data("lat");
  }

  // Set property checks for fields in this process
  using FWI = FieldWithinIntervalCheck;

  // VMR of n2 and o2 is currently prescribed as a constant value
  auto n2_vmr = get_field_out("n2_volume_mix_ratio").get_view<Real**>();
  Kokkos::deep_copy(n2_vmr, 0.7906);

  auto o2_vmr = get_field_out("o2_volume_mix_ratio").get_view<Real**>();
  Kokkos::deep_copy(o2_vmr, 0.2094);
  
  for (const auto& species : m_3d_gas_species) {
    add_postcondition_check<FWI>(get_field_out(species + "_volume_mix_ratio"),m_model_grid,1e-36,1e-2,true);
  }
  //for (const auto& species : m_1d_gas_species) {
  //  add_postcondition_check<FWI>(get_field_out(species + "_volume_mix_ratio"),m_model_grid,1e-36,1e-2,true);
  //}
}

// =========================================================================================
void SPC::run_impl (const double /* dt */)
{
  using PC = physics::Constants<Real>;

  const auto ts = end_of_step_ts();
  m_3d_data_interpolation->run(ts);
  m_1d_data_interpolation->run(ts);

  const int nlev = m_nlev;
  const auto lat  = m_lat.get_view<const Real*>();
  const auto pmid = get_field_in("p_mid").get_view<const Real**>();

  for (int igas=0; igas<m_1d_ngas; ++igas) {
    const auto& name = m_1d_gas_species[igas];
    auto& f_1d = m_1d_fields[igas];
    f_1d.sync_to_host();
    const Real vmr_1d = f_1d.get_view<const Real,Host>()();

    auto f_out = get_field_out(name + "_volume_mix_ratio");
    auto vmr_3d = f_out.get_view<Real**>();
    // trcmix uses only the vmr matching 'name', and returns a (dry) mass mixing ratio
    physics::trcmix(name, nlev, lat, pmid, vmr_3d,
                    name=="co2"   ? vmr_1d : 0,
                    name=="n2o"   ? vmr_1d : 0,
                    name=="ch4"   ? vmr_1d : 0,
                    name=="cfc11" ? vmr_1d : 0,
                    name=="cfc12" ? vmr_1d : 0);
    f_out.scale(PC::MWdry.value / PC::get_gas_mol_weight(name));
  }
}

} // namespace scream
