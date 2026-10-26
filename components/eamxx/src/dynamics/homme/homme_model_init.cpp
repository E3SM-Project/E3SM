#include "dynamics/homme/homme_model_init.hpp"
#include "dynamics/homme/homme_dimensions.hpp"
#include "dynamics/homme/homme_instance.hpp"
#include "dynamics/homme/interface/eamxx_homme_interface.hpp"
#include "share/remap/unique_grid_remapper.hpp"

// HOMMEXX Includes
#include "Context.hpp"
#include "SimulationParams.hpp"
#include "TimeLevel.hpp"

#include <ekat_assert.hpp>
#include <ekat_std_utils.hpp>

#include <set>

namespace scream
{

void HommeModelInit::
run (const std::shared_ptr<FieldManager>& fm,
     const util::TimeStamp& t0,
     const RunType run_type)
{
  auto instance = HommeInstance::get();
  EKAT_REQUIRE_MSG (instance->has_dyn_field("v_dyn"),
      "Error! HommeModelInit requires the 'homme' atm process, but it seems to be absent.\n"
      "       The Homme grids manager cannot be used without it.\n");

  // Is the physics grid a FV one? The instance was told the physics grid name by the grids manager.
  m_remapped_fields.clear();
  m_staged_fields.clear();
  const bool fv_phys = instance->fv_phys_active();
  const bool restart = run_type==RunType::Restart;

  const auto& params = Homme::Context::singleton().get<Homme::SimulationParams>();

  // 1) Init the atm fields. The field manager holding the GLL ICs is the main one,
  //    unless we are running on a FV physics grid.
  auto gll_ic_fm = init_atm_fields(fm,t0,run_type);

  // 2) Complete Homme prim_init1_xyz sequence
  prim_complete_init1_phase_f90 ();

  // 3) Init the gll<->pg remapper, and set the views of the dyn fields in Homme's data structures
  if (fv_phys) {
    instance->init_fv_phys();
  }
  instance->init_views ();

  // The first D->P remap during initialization happens before the dycore has computed
  // the strain components, so start from a benign value. Homme overwrites them after each
  // dynamics step when 3D turbulence is enabled.
  if (fv_phys and params.do_3d_turbulence) {
    instance->get_dyn_field("shear_strain3d_components_dyn").deep_copy(0);
    fm->get_field("tke_shear_strain3d_components",pg_grid_name()).deep_copy(0);
  }

  // 4) Init the dyn state
  if (restart) {
    // For BFB restarts, set nstep counter in Homme's TimeLevel to match the restarted value.
    EKAT_REQUIRE_MSG (m_restart_extra_data.count("homme_nsteps")==1,
        "Error! The restart extra data 'homme_nsteps' is needed to restart Homme.\n");
    const auto& nstep = std::any_cast<const int&>(*m_restart_extra_data.at("homme_nsteps"));
    Homme::Context::singleton().get<Homme::TimeLevel>().nstep = nstep;
    set_homme_param("num_steps",nstep);

    instance->finish_dyn_state_restart ();
  } else {
    init_dyn_state_from_gll_ic (fm,gll_ic_fm,t0);
  }

  // 5) Complete homme model initialization
  prim_init_model_f90 ();

  // For initial runs, set the step counter in the restart extra data, so it ends up in the restart files
  if (not restart) {
    const int nstep = Homme::Context::singleton().get<Homme::TimeLevel>().nstep;
    auto it = m_restart_extra_data.find("homme_nsteps");
    if (it!=m_restart_extra_data.end()) {
      std::any_cast<int&>(*it->second) = nstep;
    }

    if (not fv_phys) {
      // HommeDynamics computes forcings as "value coming in from AD minus value at the end of
      // last Homme run". At the first step there is no such value, so use the ICs.
      instance->get_phys_field("FT_phys").deep_copy(fm->get_field("T_mid","physics_gll"));
      instance->get_phys_field("FM_phys").deep_copy(fm->get_field("horiz_winds","physics_gll"));
    }
  }

  // 6) For FV physics grids, init the pg fields by remapping what we have on the GLL grid
  //    (the other IC fields, which are not restarted) and the dyn state.
  if (fv_phys) {
    if (not restart) {
      remap_gll_fields_to_pg (fm,gll_ic_fm,t0);
    }
    remap_dyn_state_to_pg (fm,t0,restart);
  }
}

std::shared_ptr<FieldManager> HommeModelInit::
init_atm_fields (const std::shared_ptr<FieldManager>& fm,
                 const util::TimeStamp& t0,
                 const RunType run_type)
{
  if (run_type==RunType::Restart) {
    init_all_grids(fm,t0,run_type);
    load_restart_extra_data();
    return fm;
  }

  if (not HommeInstance::get()->fv_phys_active()) {
    init_all_grids(fm,t0,run_type);
    run_gll_field_inits(fm,t0);
    finalize_startup(fm,t0);
    return fm;
  }

  // The IC file only has data on the GLL grid, so init the state there (in a separate field manager)
  auto gll_ic_fm = create_gll_ic_field_manager(fm);
  init_all_grids(gll_ic_fm,t0,run_type);
  run_gll_field_inits(gll_ic_fm,t0);
  finalize_startup(gll_ic_fm,t0);

  // Init the remaining fields (e.g., constants, topography),
  // but don't do IOP/perturbation again.
  init_all_grids(fm,t0,run_type);

  return gll_ic_fm;
}

void HommeModelInit::
init_dyn_state_from_gll_ic (const std::shared_ptr<FieldManager>& fm,
                            const std::shared_ptr<FieldManager>& gll_ic_fm,
                            const util::TimeStamp& t0)
{
  const std::string gll = "physics_gll";
  auto gm = fm->get_grids_manager();
  auto instance = HommeInstance::get();

  auto gll2dyn = std::make_shared<UniqueGridRemapper>(gm->get_grid("dynamics"));
  auto tracers_gll = gll_ic_fm->get_field_group("tracers",gll).monolithic_field();

  if (HommeInstance::get()->fv_phys_active()) {
    // The monolithic tracers field in the IC field manager may not have the tracers in the
    // same order as the one on the pg grid (and Homme's tracers follow the latter),
    // so copy the tracers (by name) in a field with the right order.
    const auto pg_tracers = fm->get_field_group("tracers",pg_grid_name());
    const int nq = pg_tracers.size();
    FieldIdentifier fid("tracers",gm->get_grid(gll)->get_3d_vector_layout(ShortFieldTagsNames::LEV,nq),
                        ekat::units::none,gll);
    Field ordered(fid);
    ordered.get_header().get_alloc_properties().request_allocation(HOMMEXX_PACK_SIZE);
    ordered.allocate_view();
    for (const auto& [name,f] : pg_tracers.individual_fields()) {
      const int idx = f.get_header().get_alloc_properties().get_subview_info().slice_idx;
      ordered.get_component(idx).deep_copy(gll_ic_fm->get_field(name,gll));
    }
    tracers_gll = ordered;
  }

  auto pseudo_density_gll = gll_ic_fm->get_field("pseudo_density",gll);
  instance->init_dyn_state_from_gll_ic(
      *gll2dyn,
      gll_ic_fm->get_field("horiz_winds",gll),
      gll_ic_fm->get_field("T_mid",gll),
      gll_ic_fm->get_field("ps",gll),
      gll_ic_fm->get_field("phis",gll),
      tracers_gll,
      pseudo_density_gll);

  // The pseudo density is computed by Homme (it is not in the IC file)
  pseudo_density_gll.get_header().get_tracking().update_time_stamp(t0);
}

void HommeModelInit::
remap_gll_fields_to_pg (const std::shared_ptr<FieldManager>& fm,
                        const std::shared_ptr<FieldManager>& gll_ic_fm,
                        const util::TimeStamp& t0)
{
  if (m_remapped_fields.empty()) {
    return;
  }

  using namespace ShortFieldTagsNames;
  constexpr int NGP = HOMMEXX_NP;

  const std::string gll = "physics_gll";
  auto gm = fm->get_grids_manager();
  auto instance = HommeInstance::get();

  const int nelem = instance->get_dyn_field("v_dyn").get_header().get_identifier().get_layout().dim(0);
  const int nlev = gm->get_grid("dynamics")->get_num_vertical_levels();

  // GLL -> dyn
  auto gll2dyn = std::make_shared<UniqueGridRemapper>(gm->get_grid("dynamics"));
  std::vector<Field> dgll_fields;
  for (const auto& name : m_remapped_fields) {
    FieldIdentifier fid(name,FieldLayout({EL,GP,GP,LEV},{nelem,NGP,NGP,nlev}),
                        ekat::units::none,"dynamics");
    Field f_dgll(fid);
    f_dgll.get_header().get_alloc_properties().request_allocation(HOMMEXX_PACK_SIZE);
    f_dgll.allocate_view();
    gll2dyn->register_field(f_dgll,gll_ic_fm->get_field(name,gll));
    dgll_fields.push_back(f_dgll);
  }
  gll2dyn->registration_ends();
  gll2dyn->remap_bwd();

  // dyn -> pg, as Homme does for the tracers
  std::vector<Field> remapped;
  for (size_t i=0; i<m_remapped_fields.size(); ++i) {
    auto f_phys = fm->get_field(m_remapped_fields[i],pg_grid_name());
    instance->remap_tracer_dyn_to_fv_phys(dgll_fields[i],f_phys);
    remapped.push_back(f_phys);
  }
  update_time_stamps(remapped,t0);
}

void HommeModelInit::
remap_dyn_state_to_pg (const std::shared_ptr<FieldManager>& fm,
                       const util::TimeStamp& t0,
                       const bool restart)
{
  const auto& params = Homme::Context::singleton().get<Homme::SimulationParams>();
  auto instance = HommeInstance::get();

  const auto& pgn = pg_grid_name();
  auto get = [&](const std::string& name) { return fm->get_field(name,pgn); };

  Field strain3d_fv;
  if (params.do_3d_turbulence) {
    strain3d_fv = get("tke_shear_strain3d_components");
  }
  auto tracers = fm->get_field_group("tracers",pgn).monolithic_field();

  auto T_prev  = instance->get_phys_field("FT_phys");
  auto uv_prev = instance->get_phys_field("FM_phys");

  if (restart) {
    // The state fields (T_mid, horiz_winds, and tracers) of the pg grid were restarted, and
    // they must not be overwritten, since they contain data used by HommeDynamics to compute
    // tendencies. So remap into temporary copies. We still need the remapped T and uv, to
    // set the "previous step" ones.
    auto make_tmp = [](const Field& f) {
      Field tmp(f.get_header().get_identifier());
      tmp.get_header().get_alloc_properties().request_allocation(HOMMEXX_PACK_SIZE);
      tmp.allocate_view();
      return tmp;
    };
    auto T_tmp  = make_tmp(get("T_mid"));
    auto uv_tmp = make_tmp(get("horiz_winds"));
    auto q_tmp  = make_tmp(tracers);

    instance->remap_dyn_to_fv_phys(get("ps"),get("phis"),T_tmp,get("omega"),
                                   uv_tmp,q_tmp,get("pseudo_density"),strain3d_fv);
    T_prev.deep_copy(T_tmp);
    uv_prev.deep_copy(uv_tmp);
  } else {
    instance->remap_dyn_to_fv_phys(get("ps"),get("phis"),get("T_mid"),get("omega"),
                                   get("horiz_winds"),tracers,get("pseudo_density"),strain3d_fv);
    T_prev.deep_copy(get("T_mid"));
    uv_prev.deep_copy(get("horiz_winds"));

    // The remapped fields are not inited by the IC file, so we need to set their time stamp
    std::vector<Field> remapped = {
      get("T_mid"), get("horiz_winds"), get("ps"), get("phis"), get("omega"),
      get("pseudo_density"), tracers
    };
    if (params.do_3d_turbulence) {
      remapped.push_back(strain3d_fv);
    }
    update_time_stamps(remapped,t0);

    // Now that the pg fields are valid, init the ones that have a recipe and were not staged
    run_pending_field_inits(fm,t0);
  }
}

void HommeModelInit::
run_gll_field_inits (const std::shared_ptr<FieldManager>& fm,
                     const util::TimeStamp& t0)
{
  if (m_pending_field_inits.size()==0) {
    return;
  }

  // The pseudo density is not an IC, but it is computed (hydrostatically) from ps
  // when initing Homme's state. Make it available for the recipes.
  const std::string gll = "physics_gll";
  if (fm->has_field("pseudo_density",gll) and fm->has_field("ps",gll)) {
    auto ps = fm->get_field("ps",gll);
    if (ps.get_header().get_tracking().get_time_stamp().is_valid()) {
      auto dp = fm->get_field("pseudo_density",gll);
      HommeInstance::get()->init_pseudo_density(ps,dp);
      dp.get_header().get_tracking().update_time_stamp(t0);
    }
  }

  run_pending_field_inits(fm,t0);
}

std::vector<Field> HommeModelInit::
get_fields (const std::shared_ptr<FieldManager>& fm,
            const std::string& group_name,
            const std::string& grid_name)
{
  auto fields = ModelInit::get_fields(fm,group_name,grid_name);
  if (not HommeInstance::get()->fv_phys_active()) {
    return fields;
  }

  if (grid_name=="physics_gll" and group_name=="RESTART") {
    // Nothing on physics_gll is part of a restart file: the fields there are only used to
    // init the state (the pg grid fields are what is restarted).
    return {};
  }

  if (grid_name==pg_grid_name() and group_name=="STARTUP") {
    // The IC file only has data on the GLL grid. The state fields, and the fields in the IC file
    // that we remap, are inited by remapping the dyn state, so skip them. In fact, skip anything
    // that is not constant (override, or default if not in the IC file) or topography.
    const auto& overrides = m_params.sublist("constant_fields").sublist("overrides");
    const auto& defaults  = m_params.sublist("constant_fields").sublist("defaults");
    const auto topo_names = get_topography_file_names(grid_name);
    std::erase_if(fields,[&](const Field& f) {
      const auto& n = f.name();
      if (overrides.isParameter(n) or topo_names.count(n)>0) {
        return false;
      }
      if (in_ic_file(n)) {
        // Can't read it on the pg grid
        return true;
      }
      // Not in the IC file: keep it if it has a default constant, or a recipe (unless it is a
      // staged field, whose recipe runs on the GLL grid)
      return not (defaults.isParameter(n) or
                  (m_field_inits.count(n)>0 and m_staged_fields.count(n)==0));
    });
  }
  return fields;
}

HommeModelInit::strmap_t<std::string> HommeModelInit::
get_topography_file_names (const std::string& grid_name) const
{
  auto names = ModelInit::get_topography_file_names(grid_name);
  if (grid_name==pg_grid_name()) {
    names.erase("phis");
  }
  return names;
}

std::string HommeModelInit::pg_grid_name () const
{
  auto instance = HommeInstance::get();
  return instance->fv_phys_active() ? instance->get_phys_grid_name() : "";
}

std::shared_ptr<FieldManager> HommeModelInit::
create_gll_ic_field_manager (const std::shared_ptr<FieldManager>& fm)
{
  using namespace ShortFieldTagsNames;
  constexpr int N = HOMMEXX_PACK_SIZE;

  auto gm = fm->get_grids_manager();
  auto gll = gm->get_grid("physics_gll");
  const auto& gln = gll->name();
  const auto& pgn = pg_grid_name();

  auto units = [&](const std::string& name) {
    return fm->get_field(name,pgn).get_header().get_identifier().get_units();
  };

  auto ic_fm = std::make_shared<FieldManager>(gm);

  // The state fields that Homme owns on the pg grid
  ic_fm->register_field(FieldRequest(FieldIdentifier("horiz_winds",gll->get_3d_vector_layout(LEV,2),units("horiz_winds"),gln),N));
  ic_fm->register_field(FieldRequest(FieldIdentifier("T_mid",gll->get_3d_scalar_layout(LEV),units("T_mid"),gln),N));
  ic_fm->register_field(FieldRequest(FieldIdentifier("ps",gll->get_2d_scalar_layout(),units("ps"),gln)));
  ic_fm->register_field(FieldRequest(FieldIdentifier("phis",gll->get_2d_scalar_layout(),units("phis"),gln)));

  // The pseudo density is not an IC: it is computed (hydrostatically) from ps
  ic_fm->register_field(FieldRequest(FieldIdentifier("pseudo_density",gll->get_3d_scalar_layout(LEV),units("pseudo_density"),gln),N));

  // Tracers. All of them are inited from the IC file/constants.
  const auto pg_tracers = fm->get_field_group("tracers",pgn);
  std::vector<std::string> tracers_names;
  for (const auto& [name,f] : pg_tracers.individual_fields()) {
    const auto& u = f.get_header().get_identifier().get_units();
    ic_fm->register_field(FieldRequest(FieldIdentifier(name,gll->get_3d_scalar_layout(LEV),u,gln),std::string("tracers"),N));
    tracers_names.push_back(name);
  }
  ic_fm->register_group(GroupRequest("tracers",gln,N,MonolithicAlloc::Required));
  ic_fm->register_group(GroupRequest("STARTUP",gln));

  // Other pg fields that are in the IC file. The IC file only has data on the GLL grid, so we read
  // them there. We only do this for 3d scalar fields at midpoints, which Homme can remap as tracers.
  // Fields that have a constant (override), or that are read from the topography file, are not.
  std::set<std::string> state_names = {"horiz_winds","U","V","T_mid","ps","phis"};
  for (const auto& n : tracers_names) {
    state_names.insert(n);
  }
  m_remapped_fields.clear();
  m_staged_fields.clear();
  const auto& overrides = m_params.sublist("constant_fields").sublist("overrides");
  const auto topo_names = get_topography_file_names(pgn);
  for (const auto& f : ModelInit::get_fields(fm,"STARTUP",pgn)) {
    const auto& name = f.name();
    const auto& fid = f.get_header().get_identifier();
    const auto& layout = fid.get_layout();
    const bool is_3d_mid = layout.rank()==2 and layout.tags()[0]==COL and layout.tags()[1]==LEV;
    if (state_names.count(name)>0 or overrides.isParameter(name) or
        topo_names.count(name)>0 or not is_3d_mid) {
      continue;
    }
    if (in_ic_file(name)) {
      m_remapped_fields.push_back(name);
      ic_fm->register_field(FieldRequest(FieldIdentifier(name,gll->get_3d_scalar_layout(LEV),fid.get_units(),gln),N));
    }
  }
  m_staged_fields = state_names;
  m_staged_fields.insert(m_remapped_fields.begin(),m_remapped_fields.end());
  ic_fm->registration_ends();

  // As the driver does, add U/V subfields of horiz_winds
  auto hw = ic_fm->get_field("horiz_winds",gln);
  ic_fm->add_field(hw.get_component(0).alias("U"));
  ic_fm->add_field(hw.get_component(1).alias("V"));

  // Only leaf fields are in the STARTUP group
  for (const auto& name : {"U","V","T_mid","ps","phis"}) {
    ic_fm->add_to_group(name,gln,"STARTUP");
  }
  for (const auto& name : tracers_names) {
    ic_fm->add_to_group(name,gln,"STARTUP");
  }
  for (const auto& name : m_remapped_fields) {
    ic_fm->add_to_group(name,gln,"STARTUP");
  }

  return ic_fm;
}

} // namespace scream
