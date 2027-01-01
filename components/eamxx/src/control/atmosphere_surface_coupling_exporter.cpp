#include "atmosphere_surface_coupling_exporter.hpp"
#include "share/physics/eamxx_common_physics_functions.hpp"
#include "share/physics/eamxx_water_loading.hpp"

#include <ekat_team_policy_utils.hpp>
#include <ekat_assert.hpp>
#include <ekat_units.hpp>

#include <iomanip>

#include <array>

namespace scream
{
// =========================================================================================
SurfaceCouplingExporter::SurfaceCouplingExporter (const ekat::Comm& comm, const ekat::ParameterList& params)
  : AtmosphereProcess(comm, params)
{

}
// =========================================================================================
void SurfaceCouplingExporter::create_requests()
{
  using namespace ekat::units;

  m_grid = m_grids_manager->get_grid("physics");
  const auto& grid_name = m_grid->name();
  m_num_cols = m_grid->get_num_local_dofs();       // Number of columns on this rank
  m_num_levs = m_grid->get_num_vertical_levels();  // Number of levels per column

  Units m2 (m*m,"m2");
  Units s2 (s*s,"s2");

  // Define the different field layouts that will be used for this process
  using namespace ShortFieldTagsNames;

  FieldLayout scalar2d_layout     { {COL   },      {m_num_cols                 } };
  FieldLayout vector2d_layout     { {COL,CMP},     {m_num_cols, 2,             } };
  FieldLayout vector3d_layout     { {COL,CMP,LEV}, {m_num_cols, 2, m_num_levs  } };
  FieldLayout scalar3d_layout_mid { {COL,LEV},     {m_num_cols,    m_num_levs  } };
  FieldLayout scalar3d_layout_int { {COL,ILEV},    {m_num_cols,    m_num_levs+1} };

  constexpr int ps = Pack::n;

  // These fields are required for computation/exports
  add_field<Required>("p_int",                scalar3d_layout_int,  Pa,     grid_name);
  add_field<Required>("pseudo_density",       scalar3d_layout_mid,  Pa,     grid_name, ps);
  add_field<Required>("phis",                 scalar2d_layout,      m2/s2,  grid_name);
  add_field<Required>("p_mid",                scalar3d_layout_mid,  Pa,     grid_name, ps);
  add_field<Required>("T_mid",                scalar3d_layout_mid,  K,      grid_name, ps);
  add_tracer<Required>("qv",                  m_grid,               kg/kg, ps);
  // TODO: Switch horiz_winds to using U and V, note right now there is an issue with when the subfields are created, so can't switch yet.
  add_field<Required>("horiz_winds",          vector3d_layout,      m/s,    grid_name);
  add_field<Required>("sfc_flux_dir_nir",     scalar2d_layout,      W/m2,   grid_name);
  add_field<Required>("sfc_flux_dir_vis",     scalar2d_layout,      W/m2,   grid_name);
  add_field<Required>("sfc_flux_dif_nir",     scalar2d_layout,      W/m2,   grid_name);
  add_field<Required>("sfc_flux_dif_vis",     scalar2d_layout,      W/m2,   grid_name);
  add_field<Required>("sfc_flux_sw_net" ,     scalar2d_layout,      W/m2,   grid_name);
  add_field<Required>("sfc_flux_lw_dn"  ,     scalar2d_layout,      W/m2,   grid_name);
  // Coupling-interval sums of the surface radiative fluxes (see RRTMGP), used to
  // export the interval mean when radiation is subcycled within the coupling step
  add_field<Required>("sfc_flux_dir_nir_cpl_accum", scalar2d_layout, W/m2, grid_name, "ACCUMULATED");
  add_field<Required>("sfc_flux_dir_vis_cpl_accum", scalar2d_layout, W/m2, grid_name, "ACCUMULATED");
  add_field<Required>("sfc_flux_dif_nir_cpl_accum", scalar2d_layout, W/m2, grid_name, "ACCUMULATED");
  add_field<Required>("sfc_flux_dif_vis_cpl_accum", scalar2d_layout, W/m2, grid_name, "ACCUMULATED");
  add_field<Required>("sfc_flux_sw_net_cpl_accum" , scalar2d_layout, W/m2, grid_name, "ACCUMULATED");
  add_field<Required>("sfc_flux_lw_dn_cpl_accum"  , scalar2d_layout, W/m2, grid_name, "ACCUMULATED");
  add_field<Required>("sfc_flux_cpl_accum_count"  , scalar2d_layout, none, grid_name, "ACCUMULATED");
  add_field<Required>("precip_liq_surf_mass", scalar2d_layout,      kg/m2,  grid_name);
  add_field<Required>("precip_ice_surf_mass", scalar2d_layout,      kg/m2,  grid_name);
  // Required for implicit flux coupling
  add_field<Required>("um_pert_diff",         scalar3d_layout_mid,  m/s,    grid_name, "ACCUMULATED", ps);
  add_field<Required>("vm_pert_diff",         scalar3d_layout_mid,  m/s,    grid_name, "ACCUMULATED", ps);
  add_field<Required>("surf_mom_flux",        vector2d_layout,      N/m2,   grid_name);
  add_field<Required>("tau_est",              scalar2d_layout,      Pa,     grid_name);
  // Required for ugust
  add_tracer<Updated>("tke",                  m_grid,               m2/s2, ps);

  create_helper_field("Sa_z",       scalar2d_layout, grid_name);
  create_helper_field("Sa_u",       scalar2d_layout, grid_name);
  create_helper_field("Sa_v",       scalar2d_layout, grid_name);
  create_helper_field("Sa_tbot",    scalar2d_layout, grid_name);
  create_helper_field("Sa_ptem",    scalar2d_layout, grid_name);
  create_helper_field("Sa_pbot",    scalar2d_layout, grid_name);
  create_helper_field("Sa_shum",    scalar2d_layout, grid_name);
  create_helper_field("Sa_dens",    scalar2d_layout, grid_name);
  create_helper_field("Sa_pslv",    scalar2d_layout, grid_name);
  create_helper_field("Faxa_rainl", scalar2d_layout, grid_name);
  create_helper_field("Faxa_snowl", scalar2d_layout, grid_name);
  create_helper_field("Faxa_swndr", scalar2d_layout, grid_name);
  create_helper_field("Faxa_swvdr", scalar2d_layout, grid_name);
  create_helper_field("Faxa_swndf", scalar2d_layout, grid_name);
  create_helper_field("Faxa_swvdf", scalar2d_layout, grid_name);
  create_helper_field("Faxa_swnet", scalar2d_layout, grid_name);
  create_helper_field("Faxa_lwdn",  scalar2d_layout, grid_name);
  create_helper_field("Sa_wsresp",  scalar2d_layout, grid_name);
  create_helper_field("Sa_tau_est", scalar2d_layout, grid_name);
  create_helper_field("Sa_ugust",   scalar2d_layout, grid_name);

  // Condensate water loading: the condensates for the dry-air mass fraction
  // q_dry = 1 - qv - q_cond (see share/physics/eamxx_water_loading.hpp)
  if (m_params.get<bool>("water_loading", false)) {
    for (const auto& n : m_params.get<std::vector<std::string>>("water_loading_condensates")) {
      if (not is_field_requested(get_field_requests(),n)) {
        add_field<Required>(n, scalar3d_layout_mid, kg/kg, grid_name, ps);
      }
    }
  }
}
// =========================================================================================
void SurfaceCouplingExporter::create_helper_field (const std::string& name,
                                                   const FieldLayout& layout,
                                                   const std::string& grid_name)
{
  FieldIdentifier id(name,layout,ekat::units::none,grid_name);

  // Create the field. Init with NaN's, so we spot instances of uninited memory usage
  Field f(id);
  f.get_header().get_alloc_properties().request_allocation();
  f.allocate_view();
  f.deep_copy(ekat::invalid<Real>());

  m_helper_fields[name] = f;
}
// =========================================================================================
size_t SurfaceCouplingExporter::requested_buffer_size_in_bytes() const
{
  // Number of Reals needed by local views in the interface
  return Buffer::num_2d_vector_mid*m_num_cols*ekat::npack<Pack>(m_num_levs)*sizeof(Pack) +
         Buffer::num_2d_vector_int*m_num_cols*ekat::npack<Pack>(m_num_levs+1)*sizeof(Pack);
}
// =========================================================================================
void SurfaceCouplingExporter::init_buffers(const ATMBufferManager &buffer_manager)
{
  const int nlev_packs       = ekat::npack<Pack>(m_num_levs);
  const int nlevi_packs      = ekat::npack<Pack>(m_num_levs+1);

  EKAT_REQUIRE_MSG(buffer_manager.allocated_bytes() >= requested_buffer_size_in_bytes(), "Error! Buffers size not sufficient.\n");

  Real* mem = reinterpret_cast<Real*>(buffer_manager.get_memory());

  // 2d views packed views
  Pack* s_mem = reinterpret_cast<Pack*>(mem);

  m_buffer.dz = decltype(m_buffer.dz)(s_mem, m_num_cols, nlev_packs);
  s_mem += m_buffer.dz.size();
  m_buffer.z_mid = decltype(m_buffer.z_mid)(s_mem, m_num_cols, nlev_packs);
  s_mem += m_buffer.z_mid.size();
  m_buffer.z_int = decltype(m_buffer.z_int)(s_mem, m_num_cols, nlevi_packs);
  s_mem += m_buffer.z_int.size();

  size_t used_mem = (reinterpret_cast<Real*>(s_mem) - buffer_manager.get_memory())*sizeof(Real);

  EKAT_REQUIRE_MSG(used_mem==requested_buffer_size_in_bytes(), "Error! Used memory != requested memory for SurfaceCouplingExporter.");
}
// =========================================================================================
void SurfaceCouplingExporter::setup_surface_coupling_data(const SCDataManager &sc_data_manager)
{
  m_num_cpl_exports    = sc_data_manager.get_num_cpl_fields();
  m_num_scream_exports = sc_data_manager.get_num_scream_fields();

  EKAT_ASSERT_MSG(m_num_scream_exports <= m_num_cpl_exports,
                  "Error! More SCREAM exports than actual cpl exports.\n");
  EKAT_ASSERT_MSG(m_num_cols == sc_data_manager.get_field_size(), "Error! Surface Coupling exports need to have size ncols.");

#ifdef HAVE_MOAB
  // MOAB layout: (num_cpl_exports, ncols) - column idx strides faster
  m_cpl_exports_view_h = decltype(m_cpl_exports_view_h) (sc_data_manager.get_field_data_ptr(),
                                                         m_num_cpl_exports, m_num_cols);
#else
  // MCT layout: (ncols, num_cpl_exports) - field idx strides faster
  m_cpl_exports_view_h = decltype(m_cpl_exports_view_h) (sc_data_manager.get_field_data_ptr(),
                                                         m_num_cols, m_num_cpl_exports);
#endif
  m_cpl_exports_view_d = Kokkos::create_mirror_view(DefaultDevice(), m_cpl_exports_view_h);

  m_export_field_names = new name_t[m_num_scream_exports];
  std::memcpy(m_export_field_names, sc_data_manager.get_field_name_ptr(), m_num_scream_exports*32*sizeof(char));

  m_cpl_indices_view =
    decltype(m_cpl_indices_view)          (sc_data_manager.get_field_cpl_indices_ptr(),
                                           m_num_scream_exports);

  m_vector_components_view =
      decltype(m_vector_components_view)  (sc_data_manager.get_field_vector_components_ptr(),
                                           m_num_scream_exports);
  m_constant_multiple_view =
      decltype(m_constant_multiple_view)  (sc_data_manager.get_field_constant_multiple_ptr(),
                                           m_num_scream_exports);
  m_do_export_during_init_view =
    decltype(m_do_export_during_init_view)(sc_data_manager.get_field_transfer_during_init_ptr(),
                                           m_num_scream_exports);

  m_column_info_d = decltype(m_column_info_d) ("m_info", m_num_scream_exports);
  m_column_info_h = Kokkos::create_mirror_view(m_column_info_d);
}
// =========================================================================================
void SurfaceCouplingExporter::initialize_impl (const RunType /* run_type */)
{
  bool any_initial_exports = false;

  for (int i=0; i<m_num_scream_exports; ++i) {

    std::string fname = m_export_field_names[i];
    m_export_field_names_vector.push_back(fname);
    EKAT_REQUIRE_MSG(has_helper_field(fname),"Error! Attempting to export "+fname+
                   " which has not been added as a helper field.\n");
    auto& field = m_helper_fields.at(fname);

    // Check that is valid
    EKAT_REQUIRE_MSG (field.is_allocated(), "Error! Export field view has not been allocated yet.\n");

    // Set view data ptr. Since the field could be only "Required", we
    // must use the unsafe version of the get_internal_view_data().
    m_column_info_h(i).data = field.get_internal_view_data_unsafe<Real>();

    // Get column info from field utility function
    get_col_info_for_surface_values(field.get_header_ptr(),
                                    m_vector_components_view(i),
                                    m_column_info_h(i).col_offset,
                                    m_column_info_h(i).col_stride);

    // Set constant multiple
    m_column_info_h(i).constant_multiple = m_constant_multiple_view(i);

    // Set whether or not this field should be exported during initialization
    m_column_info_h(i).transfer_during_initialization = m_do_export_during_init_view(i);
    if (m_do_export_during_init_view(i)) any_initial_exports = true;

    // Set index for referencing cpl data.
    m_column_info_h(i).cpl_indx = m_cpl_indices_view(i);
  }

  // Copy data to device for use in do_export()
  Kokkos::deep_copy(m_column_info_d, m_column_info_h);

  // Set the number of exports from eamxx or set to a constant, default type = FROM_MODEL
  using vos_type = std::vector<std::string>;
  using vor_type = std::vector<Real>;
  m_export_source     = view_1d<DefaultDevice,ExportType>("",m_num_scream_exports);
  m_export_source_h = Kokkos::create_mirror_view(m_export_source);
  Kokkos::deep_copy(m_export_source_h,FROM_MODEL);  // The default is that all export variables will be derived from the EAMxx state.
  m_num_from_model_exports = m_num_scream_exports;

  // Parse all fields that will be set by interpolating data from file(s):
  if (m_params.isSublist("prescribed_from_file")) {
    // Retrieve the parameters for prescribed from file
    auto export_from_file_params = m_params.sublist("prescribed_from_file");
    EKAT_REQUIRE_MSG(export_from_file_params.isParameter("fields"),
        "Error! surface_coupling_exporter::init - prescribed_from_file does not have 'fields' parameter.");
    auto export_from_file_fields = export_from_file_params.get<vos_type>("fields");

    EKAT_REQUIRE_MSG(export_from_file_params.isParameter("files"),
        "Error! surface_coupling_exporter::init - prescribed_from_file does not have 'files' parameter.");
    auto export_from_file_names = export_from_file_params.get<vos_type>("files");

    bool are_fields_present = export_from_file_fields.size() > 0;
    bool are_files_present  = export_from_file_names.size() > 0;
    EKAT_REQUIRE_MSG(are_files_present==are_fields_present,
        "ERROR!! When prescribing export fields from file, you must provide both fields names and file name(s).\n");
    bool do_export_from_file = are_fields_present and are_files_present;
    if (do_export_from_file) {
      vos_type export_from_file_reg_names;
      export_from_file_reg_names = export_from_file_fields;
      // Check if alternative names have been provided.  This is useful for source data files
      // that don't use the conventional EAMxx ATM->SRFC variable names.
      auto alt_names = export_from_file_params.get<vos_type>("fields_alt_name",{});
      for (auto entry : alt_names) {
        ekat::strip(entry, ' '); // remove empty spaces in case user did `a : b`
        auto tokens = ekat::split(entry,':');
        EKAT_REQUIRE_MSG(tokens.size()==2,
            "Error! surface_coupling_exporter::init - expected 'EAMxx_var_name:FILE_var_name' entry in fields_alt_names, got '" + entry + "' instead.\n");
        auto it = ekat::find(export_from_file_fields,tokens[0]);
        EKAT_REQUIRE_MSG(it!=export_from_file_fields.end(),
                       "Error! surface_coupling_exporter::init - LHS of entry '" + entry + "' in field_alt_names does not match a valid EAMxx field.\n");
        // Make sure that a user hasn't accidentally copy/pasted
        auto chk = ekat::find(export_from_file_reg_names,tokens[1]);
        EKAT_REQUIRE_MSG(chk==export_from_file_reg_names.end(),
                  "Error! surface_coupling_exporter::init - RHS of entry '" + entry + "' in field_alt_names has already been used for a different field.\n");
        auto idx = std::distance(export_from_file_fields.begin(),it);
        export_from_file_reg_names[idx] = tokens[1];
      }
      // Construct a time interpolation object
      m_time_interp = util::TimeInterpolation(m_grid,export_from_file_names);
      for (size_t ii=0; ii<export_from_file_fields.size(); ++ii) {
        auto fname = export_from_file_fields[ii];
        auto rname = export_from_file_reg_names[ii];
        // Find the index for this field in the list of export fields.
        auto v_loc = std::find(m_export_field_names_vector.begin(),m_export_field_names_vector.end(),fname);
        EKAT_REQUIRE_MSG(v_loc != m_export_field_names_vector.end(),
            "ERROR!! surface_coupling_exporter::init - prescribed_from_file has field with name " << fname << " which can't be found in set of exported fields\n.");
        auto idx = v_loc - m_export_field_names_vector.begin();
        EKAT_REQUIRE_MSG(m_export_source_h(idx)==FROM_MODEL,
            "Error! surface_coupling_exporter::init - attempting to set field " << fname << " export type, which has already been set. Please check namelist options");
        m_export_source_h(idx) = FROM_FILE;
        ++m_num_from_file_exports;
        --m_num_from_model_exports;
        auto& f_helper = m_helper_fields.at(fname);
        // We want to add the field as a deep copy so that the helper_fields are automatically updated.
        m_time_interp.add_field(f_helper.alias(rname), true);
        m_export_from_file_field_names.push_back(fname);
      }
      m_time_interp.initialize_data_from_files();
    }
  }

  // Parse all fields that will be set to a constant value:
  if (m_params.isSublist("prescribed_constants")) {
    auto export_constant_params = m_params.sublist("prescribed_constants");
    EKAT_REQUIRE_MSG(export_constant_params.isParameter("fields"),"Error! surface_coupling_exporter::init - prescribed_constants does not have 'fields' parameter.");
    EKAT_REQUIRE_MSG(export_constant_params.isParameter("values"),"Error! surface_coupling_exporter::init - prescribed_constants does not have 'values' parameter.");
    auto export_constant_fields = export_constant_params.get<vos_type>("fields");
    auto export_constant_values = export_constant_params.get<vor_type>("values");
    EKAT_REQUIRE_MSG(export_constant_fields.size()==export_constant_values.size(),"Error! surface_coupling_exporter::init - prescribed_constants 'fields' and 'values' are not the same size");
    bool are_fields_present = export_constant_fields.size() > 0;
    if (are_fields_present) {
      // Determine which fields need constants
      for (size_t ii=0; ii<export_constant_fields.size(); ii++) {
        auto fname = export_constant_fields[ii];
        // Find the index for this field in the list of export fields.
        auto v_loc = std::find(m_export_field_names_vector.begin(),m_export_field_names_vector.end(),fname);
        EKAT_REQUIRE_MSG(v_loc != m_export_field_names_vector.end(), "ERROR!! surface_coupling_exporter::init - prescribed_constants has field with name " << fname << " which can't be found in set of exported fields\n.");
        auto idx = v_loc - m_export_field_names_vector.begin();
        // This field should not have been set to anything else yet (recall FROM_MODEL is the default)
        EKAT_REQUIRE_MSG(m_export_source_h(idx)==FROM_MODEL,"Error! surface_coupling_exporter::init - attempting to set field " + fname + " export type, which has already been set.  Please check namelist options");
        m_export_source_h(idx) = CONSTANT;
        ++m_num_const_exports;
        --m_num_from_model_exports;
        m_export_constants.emplace(fname,export_constant_values[ii]);
      }
    }
  }
  // Copy host view back to device view
  Kokkos::deep_copy(m_export_source,m_export_source_h);
  // Final sanity check
  EKAT_REQUIRE_MSG(m_num_scream_exports = m_num_from_file_exports+m_num_const_exports+m_num_from_model_exports,"Error! surface_coupling_exporter - Something went wrong set the type of export for all variables.");
  EKAT_REQUIRE_MSG(m_num_from_model_exports>=0,"Error! surface_coupling_exporter - The number of exports derived from EAMxx < 0, something must have gone wrong in assigning the types of exports for all variables.");

  // Perform initial export (if any are marked for export during initialization)
  if (any_initial_exports) do_export(0, true);
}
// =========================================================================================
void SurfaceCouplingExporter::run_impl (const double dt)
{
  do_export(dt);
}
// =========================================================================================
void SurfaceCouplingExporter::do_export(const double dt, const bool called_during_initialization)
{
  if (m_num_const_exports>0) {
    set_constant_exports();
  }

  if (m_num_from_file_exports>0) {
    set_from_file_exports();
  }

  if (m_num_from_model_exports>0) {
    compute_eamxx_exports(dt,called_during_initialization);
  }

  // Finish up exporting vars
  do_export_to_cpl(called_during_initialization);
}
// =========================================================================================
void SurfaceCouplingExporter::set_constant_exports()
{
  // Cycle through those fields that will be set to a constant value:
  int num_set = 0; // Checker to make sure we got all the fields we wanted.
  for (int i=0; i<m_num_scream_exports; ++i) {
    if (m_export_source_h(i)==CONSTANT) {
      std::string fname = m_export_field_names[i];
      const auto field_view = m_helper_fields.at(fname).get_view<Real*>();
      Kokkos::deep_copy(field_view,m_export_constants.at(fname));
      num_set++;
    }
  }
  // Gotta catch em all
  EKAT_REQUIRE_MSG(num_set==m_num_const_exports,"ERROR! SurfaceCouplingExporter::set_constant_exports() - Number of fields set to a constant (" + std::to_string(num_set) +") doesn't match the number recorded at initialization (" + std::to_string(m_num_const_exports) +").  Something went wrong.");

}
// =========================================================================================
void SurfaceCouplingExporter::set_from_file_exports()
{
  // Perform interpolation on the data with the latest timestamp
  m_time_interp.perform_time_interpolation(end_of_step_ts());
}
// =========================================================================================
// This compute_eamxx_exports routine  handles all export variables that are derived from the EAMxx state.
// Important! This setup assumes the numerical order of export_cpl_indices as listed in
// /src/mct_coupling/eamxx_cpl_indices.F90
//
// If this order is changed or a new variable is added it is important to update the corresponding
// index query in the below.
void SurfaceCouplingExporter::compute_eamxx_exports(const double dt, const bool called_during_initialization)
{
  using PF  = scream::PhysicsFunctions<DefaultDevice>;
  using PC  = physics::Constants<Real>;
  using TPF = ekat::TeamPolicyFactory<KT::ExeSpace>;

  const auto& p_int                = get_field_in("p_int").get_view<const Real**>();
  const auto& pseudo_density       = get_field_in("pseudo_density").get_view<const Pack**>();
  const auto& qv                   = get_field_in("qv").get_view<const Pack**>();
  // Condensate water loading: R* uses the dry-air mass fraction q_dry (not used if disabled)
  const bool  water_loading        = m_params.get<bool>("water_loading", false);
  if (water_loading) {
    compute_q_dry(m_q_dry, m_params.get<std::vector<std::string>>("water_loading_condensates"),
                  [&](const std::string& n) { return get_field_in(n); });
  }
  const auto  q_dry                = water_loading ? m_q_dry.get_view<const Pack**>() : pseudo_density;
  const auto& T_mid                = get_field_in("T_mid").get_view<const Pack**>();
  // TODO: This will need to change if we ever switch from horiz_winds to U and V
  const auto& horiz_winds          = get_field_in("horiz_winds").get_view<const Real***>();
  const auto& p_mid                = get_field_in("p_mid").get_view<const Pack**>();
  const auto& phis                 = get_field_in("phis").get_view<const Real*>();
  const auto& sfc_flux_dir_nir     = get_field_in("sfc_flux_dir_nir").get_view<const Real*>();
  const auto& sfc_flux_dir_vis     = get_field_in("sfc_flux_dir_vis").get_view<const Real*>();
  const auto& sfc_flux_dif_nir     = get_field_in("sfc_flux_dif_nir").get_view<const Real*>();
  const auto& sfc_flux_dif_vis     = get_field_in("sfc_flux_dif_vis").get_view<const Real*>();
  const auto& sfc_flux_sw_net      = get_field_in("sfc_flux_sw_net" ).get_view<const Real*>();
  const auto& sfc_flux_lw_dn       = get_field_in("sfc_flux_lw_dn"  ).get_view<const Real*>();

  const auto& sfc_flux_dir_nir_accum = get_field_in("sfc_flux_dir_nir_cpl_accum").get_view<const Real*>();
  const auto& sfc_flux_dir_vis_accum = get_field_in("sfc_flux_dir_vis_cpl_accum").get_view<const Real*>();
  const auto& sfc_flux_dif_nir_accum = get_field_in("sfc_flux_dif_nir_cpl_accum").get_view<const Real*>();
  const auto& sfc_flux_dif_vis_accum = get_field_in("sfc_flux_dif_vis_cpl_accum").get_view<const Real*>();
  const auto& sfc_flux_sw_net_accum  = get_field_in("sfc_flux_sw_net_cpl_accum" ).get_view<const Real*>();
  const auto& sfc_flux_lw_dn_accum   = get_field_in("sfc_flux_lw_dn_cpl_accum"  ).get_view<const Real*>();
  const auto& sfc_flux_accum_count   = get_field_in("sfc_flux_cpl_accum_count"  ).get_view<const Real*>();

  const auto& precip_liq_surf_mass = get_field_in("precip_liq_surf_mass").get_view<const Real*>();
  const auto& precip_ice_surf_mass = get_field_in("precip_ice_surf_mass").get_view<const Real*>();

  const auto& um_pert_diff         = get_field_in("um_pert_diff").get_view<const Pack**>();
  const auto& vm_pert_diff         = get_field_in("vm_pert_diff").get_view<const Pack**>();
  const auto& surf_mom_flux        = get_field_in("surf_mom_flux").get_view<const Real**>();
  const auto& tau_est              = get_field_in("tau_est").get_view<const Real*>();
  const auto& tke                  = get_field_in("tke").get_view<const Pack**>();

  const auto Sa_z       = m_helper_fields.at("Sa_z").get_view<Real*>();
  const auto Sa_u       = m_helper_fields.at("Sa_u").get_view<Real*>();
  const auto Sa_v       = m_helper_fields.at("Sa_v").get_view<Real*>();
  const auto Sa_tbot    = m_helper_fields.at("Sa_tbot").get_view<Real*>();
  const auto Sa_ptem    = m_helper_fields.at("Sa_ptem").get_view<Real*>();
  const auto Sa_pbot    = m_helper_fields.at("Sa_pbot").get_view<Real*>();
  const auto Sa_shum    = m_helper_fields.at("Sa_shum").get_view<Real*>();
  const auto Sa_dens    = m_helper_fields.at("Sa_dens").get_view<Real*>();
  const auto Sa_pslv    = m_helper_fields.at("Sa_pslv").get_view<Real*>();
  const auto Faxa_rainl = m_helper_fields.at("Faxa_rainl").get_view<Real*>();
  const auto Faxa_snowl = m_helper_fields.at("Faxa_snowl").get_view<Real*>();
  const auto Faxa_swndr = m_helper_fields.at("Faxa_swndr").get_view<Real*>();
  const auto Faxa_swvdr = m_helper_fields.at("Faxa_swvdr").get_view<Real*>();
  const auto Faxa_swndf = m_helper_fields.at("Faxa_swndf").get_view<Real*>();
  const auto Faxa_swvdf = m_helper_fields.at("Faxa_swvdf").get_view<Real*>();
  const auto Faxa_swnet = m_helper_fields.at("Faxa_swnet").get_view<Real*>();
  const auto Faxa_lwdn  = m_helper_fields.at("Faxa_lwdn" ).get_view<Real*>();
  const auto Sa_wsresp  = m_helper_fields.at("Sa_wsresp").get_view<Real*>();
  const auto Sa_tau_est = m_helper_fields.at("Sa_tau_est").get_view<Real*>();
  const auto Sa_ugust   = m_helper_fields.at("Sa_ugust").get_view<Real*>();

  const auto dz    = m_buffer.dz;
  const auto z_int = m_buffer.z_int;
  const auto z_mid = m_buffer.z_mid;

  // Set the indexes for all of the exported variables
  int idx_Sa_z       =  0;
  int idx_Sa_u       =  1;
  int idx_Sa_v       =  2;
  int idx_Sa_tbot    =  3;
  int idx_Sa_ptem    =  4;
  int idx_Sa_pbot    =  5;
  int idx_Sa_shum    =  6;
  int idx_Sa_dens    =  7;
  int idx_Sa_pslv    =  8;
  int idx_Faxa_rainl =  9;
  int idx_Faxa_snowl = 10;
  int idx_Faxa_swndr = 11;
  int idx_Faxa_swvdr = 12;
  int idx_Faxa_swndf = 13;
  int idx_Faxa_swvdf = 14;
  int idx_Faxa_swnet = 15;
  int idx_Faxa_lwdn  = 16;
  int idx_Sa_wsresp  = 17;
  int idx_Sa_tau_est = 18;
  int idx_Sa_ugust   = 19;


  // Local copies, to deal with CUDA's handling of *this.
  const int  num_levs           = m_num_levs;
  const int  num_cols           = m_num_cols;

  // Preprocess exports
  auto export_source = m_export_source;
  const auto setup_policy = TPF::get_thread_range_parallel_scan_team_policy(num_cols, num_levs);
  Kokkos::parallel_for(setup_policy, KOKKOS_LAMBDA(const Kokkos::TeamPolicy<KT::ExeSpace>::member_type& team) {
    const int i = team.league_rank();

    // These views are needed by more than one export variable so we declare them here.
    const auto qv_i             = ekat::subview(qv, i);
    const auto T_mid_i          = ekat::subview(T_mid, i);
    const auto p_mid_i          = ekat::subview(p_mid, i);
    const auto p_int_i          = ekat::subview(p_int, i);
    const auto pseudo_density_i = ekat::subview(pseudo_density, i);
    const auto q_dry_i          = ekat::subview(q_dry, i);
    const auto dz_i             = ekat::subview(dz, i);

    const auto s_p_mid_i = ekat::scalarize(p_mid_i);
    const auto s_p_int_i = ekat::scalarize(p_int_i);
    const auto s_T_mid_i = ekat::scalarize(T_mid_i);
    const auto z_int_i = ekat::subview(z_int, i);
    const auto z_mid_i = ekat::subview(z_mid, i);

    // Compute vertical layer heights (relative to ground surface rather than from sea level).
    // Use z_int(nlevs) = z_surf = 0.0.
    // Currently only needed for Sa_z, Sa_dens and Sa_pslv
    const bool calculate_z_vars = export_source(idx_Sa_z)==FROM_MODEL
                               || export_source(idx_Sa_dens)==FROM_MODEL
                               || export_source(idx_Sa_pslv)==FROM_MODEL;
    if (calculate_z_vars) {
      PF::calculate_dz(team, pseudo_density_i, p_mid_i, T_mid_i, q_dry_i, qv_i, water_loading, dz_i);
      team.team_barrier();
      const Real z_surf = 0.0;
      PF::calculate_z_int(team, num_levs, dz_i, z_surf, z_int_i);
      team.team_barrier();
      PF::calculate_z_mid(team, num_levs, z_int_i, z_mid_i);
      team.team_barrier();
    }

    // Set the values in the helper fields which correspond to the exported variables

    if (export_source(idx_Sa_z)==FROM_MODEL) {
      const auto s_z_mid_i = ekat::scalarize(z_mid_i);
      Sa_z(i) = s_z_mid_i(num_levs-1);
    }

    if (export_source(idx_Sa_u)==FROM_MODEL) {
      const auto u_wind_i = ekat::subview(horiz_winds, i, 0); // TODO, when U and V work switch to using here instead of horiz_winds.
      Sa_u(i)             = u_wind_i(num_levs-1);
    }

    if (export_source(idx_Sa_v)==FROM_MODEL) {
      const auto v_wind_i = ekat::subview(horiz_winds, i, 1);
      Sa_v(i)             = v_wind_i(num_levs-1);
    }

    if (export_source(idx_Sa_tbot)==FROM_MODEL) {
      Sa_tbot(i) = s_T_mid_i(num_levs-1);
    }

    if (export_source(idx_Sa_ptem)==FROM_MODEL) {
      // WARNING - THE FOLLOWING IS A HACK
      // To make the flux calculations within the component coupler consistent with EAM we need to
      // provide theta based on an exner function that evaluates to 1 at the bottom interface.
      // To accomplish this we calculate a theta that replaces the reference pressure (P0) for exner
      // with the pressure of the lowest interface level => s_p_int_i(num_levs)
      Sa_ptem(i) = s_T_mid_i(num_levs-1) / pow( s_p_mid_i(num_levs-1)/s_p_int_i(num_levs), PC::RD.value*PC::INV_CP.value);
    }

    if (export_source(idx_Sa_pbot)==FROM_MODEL) {
      Sa_pbot(i) = s_p_mid_i(num_levs-1);
    }

    if (export_source(idx_Sa_shum)==FROM_MODEL) {
      const auto s_qv_i = ekat::scalarize(qv_i);
      Sa_shum(i) = s_qv_i(num_levs-1);
    }

    if (export_source(idx_Sa_dens)==FROM_MODEL) {
      const auto s_dz_i = ekat::scalarize(dz_i);
      const auto s_pseudo_density_i = ekat::scalarize(pseudo_density_i);
      Sa_dens(i) = PF::calculate_density(s_pseudo_density_i(num_levs-1), s_dz_i(num_levs-1));
    }

    if (export_source(idx_Sa_pslv)==FROM_MODEL) {
      const auto p_int_i   = ekat::subview(p_int, i);
      const auto s_z_mid_i = ekat::scalarize(z_mid_i);
      // Calculate air temperature at bottom of cell closest to the ground for PSL
      const Real T_int_bot = PF::calculate_surface_air_T(s_T_mid_i(num_levs-1),s_z_mid_i(num_levs-1));

      Sa_pslv(i) = PF::calculate_psl(T_int_bot, p_int_i(num_levs), phis(i));
    }

    if (not called_during_initialization) {
      // Precipitation has units of kg/m2, and Faxa_rainl/snowl
      // need units mm/s. Here, 1000 converts m->mm, dt has units s, and
      // rho_h2o has units kg/m3.
      if (export_source(idx_Faxa_rainl)==FROM_MODEL) { Faxa_rainl(i) = precip_liq_surf_mass(i)/dt*(1000.0/PC::RHO_H2O.value); }
      if (export_source(idx_Faxa_snowl)==FROM_MODEL) { Faxa_snowl(i) = precip_ice_surf_mass(i)/dt*(1000.0/PC::RHO_H2O.value); }
    }

    if (export_source(idx_Sa_ugust)==FROM_MODEL) {
      const auto tke_i = ekat::subview(tke, i);
      const auto s_tke_i = ekat::scalarize(tke_i);
      Sa_ugust(i) = PF::calculate_gustiness_speed(s_tke_i(num_levs-1));
    }

    if (export_source(idx_Sa_wsresp)==FROM_MODEL) {
      const auto um_pert_diff_i = ekat::subview(um_pert_diff, i);
      const auto s_um_pert_diff_i = ekat::scalarize(um_pert_diff_i);
      const auto vm_pert_diff_i = ekat::subview(vm_pert_diff, i);
      const auto s_vm_pert_diff_i = ekat::scalarize(vm_pert_diff_i);
      const auto surf_mom_flux_i = ekat::subview(surf_mom_flux, i);
      const auto s_pseudo_density_i = ekat::scalarize(pseudo_density_i);
      Sa_wsresp(i) = PF::calculate_wind_speed_sensitivity(surf_mom_flux_i(0), surf_mom_flux_i(1),
                                                          s_um_pert_diff_i(num_levs-1), s_vm_pert_diff_i(num_levs-1));
      // The linearization used for implicit momentum fluxes assumes that an
      // increase in surface friction is distributed by the turbulence scheme
      // across the boundary layer over the course of a time step. The maximum
      // response of the wind speed to a perturbation in stress, therefore,
      // should be the case where 100% of the incoming momentum is deposited in
      // the lowest model level, in which case the magnitude of the velocity
      // change would be simply tau divided by the mass of the layer, multiplied
      // by the time step. However, due to nonlinear effects in SHOC, we can get
      // wsresp above the expected maximum. In this case, we don't trust the
      // output and instead set wsresp to the maximum.
      Sa_wsresp(i) = ekat::impl::min(Sa_wsresp(i), sp(dt) * PC::gravit.value / s_pseudo_density_i(num_levs-1));
    }
  });
  // Surface radiative fluxes are exported as their mean over the coupling interval.
  // If radiation is not subcycled within the coupling step, there is a single
  // sample and the mean is exactly the instantaneous flux. If no samples were
  // accumulated (during initialization, or when no process provides the sums),
  // fall back to the instantaneous flux.
  const bool use_accum = not called_during_initialization;
  Kokkos::parallel_for(Kokkos::RangePolicy<KT::ExeSpace>(0,num_cols), KOKKOS_LAMBDA(const int i) {
    const Real count = sfc_flux_accum_count(i);
    const bool use_mean = use_accum && count>0;
    if (export_source(idx_Faxa_swndr)==FROM_MODEL) { Faxa_swndr(i) = use_mean ? sfc_flux_dir_nir_accum(i)/count : sfc_flux_dir_nir(i); }
    if (export_source(idx_Faxa_swvdr)==FROM_MODEL) { Faxa_swvdr(i) = use_mean ? sfc_flux_dir_vis_accum(i)/count : sfc_flux_dir_vis(i); }
    if (export_source(idx_Faxa_swndf)==FROM_MODEL) { Faxa_swndf(i) = use_mean ? sfc_flux_dif_nir_accum(i)/count : sfc_flux_dif_nir(i); }
    if (export_source(idx_Faxa_swvdf)==FROM_MODEL) { Faxa_swvdf(i) = use_mean ? sfc_flux_dif_vis_accum(i)/count : sfc_flux_dif_vis(i); }
    if (export_source(idx_Faxa_swnet)==FROM_MODEL) { Faxa_swnet(i) = use_mean ? sfc_flux_sw_net_accum(i) /count : sfc_flux_sw_net(i);  }
    if (export_source(idx_Faxa_lwdn )==FROM_MODEL) { Faxa_lwdn(i)  = use_mean ? sfc_flux_lw_dn_accum(i)  /count : sfc_flux_lw_dn(i);   }
  });
  // Variables that are already surface vars in the ATM can just be copied directly.
  if (m_export_source_h(idx_Sa_tau_est)==FROM_MODEL) { Kokkos::deep_copy(Sa_tau_est, tau_est); }

}
// =========================================================================================
void SurfaceCouplingExporter::do_export_to_cpl(const bool called_during_initialization)
{
  using policy_type = KT::RangePolicy;
  // Any field not exported by scream, or not exported
  // during initialization, is set to 0.0
  Kokkos::deep_copy(m_cpl_exports_view_d, 0.0);
  const auto cpl_exports_view_d = m_cpl_exports_view_d;
  const int  num_exports        = m_num_scream_exports;
  const int  num_cols           = m_num_cols;
  const auto col_info           = m_column_info_d;
  // Export to cpl data
  auto export_policy   = policy_type (0,num_exports*num_cols);
  Kokkos::parallel_for(export_policy, KOKKOS_LAMBDA(const int& i) {
    const int ifield = i / num_cols;
    const int icol   = i % num_cols;
    const auto& info = col_info(ifield);
    const auto offset = icol*info.col_stride + info.col_offset;

    // if this is during initialization, check whether or not the field should be exported.
    // Also skip if cpl_indx == -1 (field not found in MCT attribute vector via perrWith='quiet').
    // Note: indices are already converted from 1-based Fortran to 0-based C++, so valid indices are >= 0.
    bool do_export = (not called_during_initialization || info.transfer_during_initialization);
    if (do_export && info.cpl_indx >= 0) {
#ifdef HAVE_MOAB
      cpl_exports_view_d(info.cpl_indx, icol) = info.constant_multiple*info.data[offset];
#else
      cpl_exports_view_d(icol, info.cpl_indx) = info.constant_multiple*info.data[offset];
#endif
    }
  });
  // Deep copy fields from device to cpl host array
  Kokkos::deep_copy(m_cpl_exports_view_h,m_cpl_exports_view_d);

}
// =========================================================================================
void SurfaceCouplingExporter::finalize_impl()
{
  // Nothing to do
}
// =========================================================================================
} // namespace scream
