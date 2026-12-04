#include "share/algorithm/eamxx_data_interpolation.hpp"

#include "share/remap/identity_remapper.hpp"
#include "share/remap/vertical_remapper.hpp"
#include "share/remap/horizontal_remapper.hpp"
#include "share/remap/iop_remapper.hpp"
#include "share/grid/point_grid.hpp"
#include "share/data_managers/IOPDataManager.hpp"
#include "share/scorpio_interface/eamxx_scorpio_interface.hpp"
#include "share/field/field_reader.hpp"
#include "share/util/eamxx_universal_constants.hpp"
#include "share/util/eamxx_utils.hpp"
#include "share/physics/physics_constants.hpp"

#include <ekat_team_policy_utils.hpp>

#include <filesystem>
#include <fstream>
#include <regex>
#include <unordered_set>

namespace scream{

DataInterpolation::
DataInterpolation (const std::shared_ptr<const AbstractGrid>& model_grid,
                   const std::vector<Field>& fields)
 : m_model_grid (model_grid)
 , m_fields     (fields)
{
  EKAT_REQUIRE_MSG (model_grid!=nullptr,
      "[DataInterpolation] Error! Invalid grid pointer.\n");

  m_nfields = m_fields.size();
  m_comm = model_grid->get_comm();

  using namespace ShortFieldTagsNames;
  for (const auto& f : fields) {
    const auto& fl = f.get_header().get_identifier().get_layout();
    m_fields_have_col_dim |= fl.has_tag(COL);
    m_fields_have_lev_dim |= fl.has_tag(LEV);
    m_fields_have_ilev_dim |= fl.has_tag(ILEV);
  }

  for (auto t : {COL,LEV,ILEV})
    m_input_files_dimnames[e2str(t)] = e2str(t);

  // Initialize logger with a console logger for warnings (logs on all ranks)
  m_logger = console_logger(ekat::logger::LogLevel::warn);
}

void DataInterpolation::
set_input_files_dimname (const std::string& name, const std::string& nc_name)
{
  m_input_files_dimnames[name] = nc_name;
}

void DataInterpolation::
set_logger (const std::shared_ptr<ekat::logger::LoggerBase>& logger)
{
  EKAT_REQUIRE_MSG (logger, "Error! Invalid logger pointer.\n");
  m_logger = logger;
}

void DataInterpolation::run (const util::TimeStamp& ts)
{
  EKAT_REQUIRE_MSG (m_data_initialized,
      "[DataInterpolation] Error! You must initialize the data before calling 'run'.\n");
  EKAT_REQUIRE_MSG (m_time_dependent,
      "[DataInterpolation] Error! run(TimeStamp) can only be called for time-dependent data.\n");

  // Read and interpolate fields
  m_logger->info("[DataInterpolation] Interpolating fields.");
  m_logger->info(" - ts: " + ts.to_string());
  m_logger->info(" - interval: [" + m_data_interval.beg.to_string() + ", " + m_data_interval.end.to_string() + "]");

  // If we went past the current interval end, we need to update the end state
  if (not m_data_interval.contains(ts)) {
    shift_data_interval ();
  }

  // Perform the time interpolation: f_out = f_beg*alpha + f_end*(1-alpha),
  // where alpha = (ts-t_beg) / (t_end-t_beg).
  // NOTE: pay attention to time strategy, since for YearlyPeriodic you may
  //       have t_beg>t_end
  util::TimeInterval beg_to_ts (m_data_interval.beg,ts,m_data_interval.timeline);
  double alpha = beg_to_ts.length / m_data_interval.length;
  EKAT_REQUIRE_MSG (alpha>=0 and alpha<=1,
    "[DataInterpolation] Error! Input timestamp is outside the current data time interval.\n"
    "  data interval beg  ; " + m_data_interval.beg.to_string() + "\n"
    "  data interval end  ; " + m_data_interval.end.to_string() + "\n"
    "  input timestamp    ; " + ts.to_string() + "\n"
    "  interval length    : " + std::to_string(m_data_interval.length) + "\n"
    "  interpolation coeff: " + std::to_string(alpha) + "\n");

  for (int i=0; i<m_nfields; ++i) {
    const auto& beg = m_horiz_remapper_beg->get_tgt_field(i);
    const auto& end = m_horiz_remapper_end->get_tgt_field(i);
          auto  out = m_vert_remapper->get_src_field(i);

    if (m_time_interp_type==Linear) {
      out.deep_copy(beg);
      out.update(end,alpha,1-alpha);
    } else {
      if (alpha>0.5) {
        out.deep_copy(end);
      } else {
        out.deep_copy(beg);
      }
    }
  }

  // For Dynamic3D/Dynamic3DRef profile we also need to compute the source pressure profile
  // NOTE: this can't be done in the loop above, since p_data is not a "remapped"
  //       field in the vertical remapper (also, we need to use a different ptr)
  if (m_vr_type==Dynamic3D) {
    // The pressure field is THE LAST registered in the horiz remappers
    const auto p_beg = m_horiz_remapper_beg->get_tgt_field(m_nfields);
    const auto p_end = m_horiz_remapper_end->get_tgt_field(m_nfields);

    auto p = m_helper_pressure_fields["p_data"];
    p.deep_copy(p_beg);
    p.update(p_end,alpha,1-alpha);
  } else if (m_vr_type==Dynamic3DRef) {
    // The surface pressure field is THE LAST registered in the horiz remappers
    const auto ps_beg = m_horiz_remapper_beg->get_tgt_field(m_nfields);
    const auto ps_end = m_horiz_remapper_end->get_tgt_field(m_nfields);

    auto ps = m_helper_pressure_fields["p_file"];
    ps.deep_copy(ps_beg);
    ps.update(ps_end,alpha,1-alpha);

    reconstruct_p_from_ps();
  }

  // The vertical remapper uses the time stamp of the source pressure to decide whether
  // it needs to recompute log(p), so we must update it. Since we may be asked to run at
  // a time that is not later than the previous one, invalidate the old stamp first.
  if (m_vr_type==Dynamic3D or m_vr_type==Dynamic3DRef) {
    auto& tracking = m_helper_pressure_fields["p_data"].get_header().get_tracking();
    tracking.invalidate_time_stamp();
    tracking.update_time_stamp(ts);
  }

  m_vert_remapper->remap_fwd();
}

void DataInterpolation::run ()
{
  EKAT_REQUIRE_MSG (not m_time_dependent,
      "[DataInterpolation] Error! run() can only be called for static (time-independent) data.\n");

  // We don't foresee the static reader being called 2+ times, but we'll allow it
  if (m_data_initialized) {
    return;
  }

  register_fields_in_remappers ();

  auto reader_grid = m_horiz_remapper_beg->get_src_grid();
  auto gids = reader_grid->get_partitioned_dim_gids();
  m_reader = std::make_shared<FieldReader>();
  m_reader->set_dim_decomp(gids,reader_grid->get_comm());

  // Assemble the list of fields the reader must load (src fields of hremap_beg)
  std::vector<Field> fields;
  for (int i=0; i<m_nfields; ++i) {
    fields.push_back(m_horiz_remapper_beg->get_src_field(i));
  }
  if (m_vr_type==Dynamic3D or m_vr_type==Dynamic3DRef) {
    fields.push_back(m_horiz_remapper_beg->get_src_field(m_nfields));
  }
  m_reader->set_fields(fields);
  m_reader->set_file_specs(m_time_database.files.front(),m_input_files_dimnames);

  m_logger->info("[DataInterpolation] Reading static (time-independent) fields.");
  m_logger->info(" - filename: " + m_time_database.files.front());
  if (m_static_time_idx >= 0) {
    m_logger->info(" - file time idx: " + std::to_string(m_static_time_idx));
  }
  m_reader->read(m_static_time_idx);
  m_horiz_remapper_beg->remap_fwd();

  for (int i=0; i<m_nfields; ++i) {
    m_vert_remapper->get_src_field(i).deep_copy(m_horiz_remapper_beg->get_tgt_field(i));
  }

  // For Dynamic3DRef, p_file (=PS) has been filled by hremap; reconstruct p_data.
  // For Dynamic3D, p_file==p_data and is filled by hremap directly.
  // For Static1D, p_data was already loaded in create_vert_remapper.
  if (m_vr_type==Dynamic3D) {
    m_helper_pressure_fields["p_data"].deep_copy(m_horiz_remapper_beg->get_tgt_field(m_nfields));
  } else if (m_vr_type==Dynamic3DRef) {
    m_helper_pressure_fields["p_file"].deep_copy(m_horiz_remapper_beg->get_tgt_field(m_nfields));
    reconstruct_p_from_ps();
  }

  m_vert_remapper->remap_fwd();

  m_data_initialized = true;
}

void DataInterpolation::shift_data_interval ()
{
  m_curr_interval_idx.first = m_curr_interval_idx.second;
  m_curr_interval_idx.second = m_time_database.get_next_idx(m_curr_interval_idx.first);

  m_data_interval.advance(m_time_database.slices[m_curr_interval_idx.second].time);
  std::swap (m_horiz_remapper_beg,m_horiz_remapper_end);
  update_end_fields ();
}

void DataInterpolation::
update_end_fields ()
{
  // First, set the correct fields in the reader
  std::vector<Field> fields;
  for (int i=0; i<m_nfields; ++i) {
    fields.push_back(m_horiz_remapper_end->get_src_field(i));
  }
  if (m_vr_type==Dynamic3D or m_vr_type==Dynamic3DRef) {
    // We also need to read the src pressure profile
    fields.push_back(m_horiz_remapper_end->get_src_field(m_nfields));
  }

  // If we're also changing the file, must (re)init the scorpio structures
  const auto& slice_beg = m_time_database.slices[m_curr_interval_idx.first];
  const auto& slice_end = m_time_database.slices[m_curr_interval_idx.second];

  // This triggers opening of a new file at read time ONLY if the filename/fields have changed
  m_reader->set_file_specs(slice_end.filename,m_input_files_dimnames);
  m_reader->set_fields(fields);

  // Read and interpolate fields
  m_logger->info("[DataInterpolation] Reading end of interval fields.");
  m_logger->info(" - interval: [" + slice_beg.time.to_string() + ", " + slice_end.time.to_string() + "]");
  m_logger->info(" - filename: " + slice_end.filename);
  m_logger->info(" - file time idx: " + std::to_string(slice_end.time_idx));
  m_reader->read(slice_end.time_idx);
  m_horiz_remapper_end->remap_fwd();
}

void DataInterpolation::
init_time_interpolation (const util::TimeStamp& t0,
                         const TimeInterpType interp_type)
{
  register_fields_in_remappers ();

  auto reader_grid = m_horiz_remapper_beg->get_src_grid();
  auto gids = reader_grid->get_partitioned_dim_gids();
  m_reader = std::make_shared<FieldReader>();
  m_reader->set_dim_decomp(gids,reader_grid->get_comm());

  // Loop over all stored time slices to find an interval that contains t0
  auto t0_interval = m_time_database.find_interval(t0);
  const auto& t_beg = m_time_database.slices[t0_interval].time;
  m_time_interp_type = interp_type;

  // We need to read in the beg/end fields for the initial interval. However, our generic
  // framework can only load the end slice (since that's what we need at runtime).
  // So, load end state for t=t_beg, then call shift_data_interval
  // NOTE: don't compute length now, since beg time point is invalid (we don't need length yet).
  m_data_interval = util::TimeInterval (util::TimeStamp(),t_beg,m_time_database.timeline,false);
  m_curr_interval_idx.second = t0_interval;
  update_end_fields ();
  shift_data_interval ();

  m_data_initialized = true;
}

void DataInterpolation::
setup_time_database (const strvec_t& input_files,
                    const std::string& time_interpolation_method,
                    const util::TimeStamp& ts)
{
  if (time_interpolation_method == "yearly_periodic") {
    setup_periodic_time_database(input_files, ts);
  } else if (time_interpolation_method == "linear") {
    setup_linear_time_database(input_files, ts);
  } else {
    EKAT_ERROR_MSG("Error! Invalid time_interpolation_method: " +
                   time_interpolation_method +
                   ". Valid options are: yearly_periodic, linear.\n");
  }
}

void DataInterpolation::
setup_linear_time_database (const strvec_t& input_files,
                            const util::TimeStamp& ref_ts)
{
  build_time_database_slices(input_files,util::TimeLine::Linear,ref_ts);
}

void DataInterpolation::
setup_periodic_time_database (const strvec_t& input_files,
                              const util::TimeStamp& year_start_ts)
{
  build_time_database_slices(input_files,util::TimeLine::YearlyPeriodic,{});

  // To avoid bugs at runtime, we want to retain AT MOST one year worth of time slices.
  // If input start_ts is invalid, we pick the 1st slice in the files

  auto& slices = m_time_database.slices;
  auto start_ts = year_start_ts.is_valid () ? year_start_ts : slices[0].time;

  // We need to:
  //  - remove all slices ahead of start_ts by 1yy or more.
  //  - call LVF the last valid slice in the future after the prev step
  //  - remove all slices that are more than 1yy in the past compared to LVF
  auto it_end = slices.begin();
  auto start_date_p1y = start_ts.get_date();
  start_date_p1y[0] += 1;
  util::TimeStamp start_ts_plus_1_year(start_date_p1y,start_ts.get_time());
  for (; it_end != slices.end();) {
    if (start_ts_plus_1_year <= it_end->time) {
      it_end = slices.erase(it_end); // too far in the future
    } else {
      ++it_end;
    }
  }

  auto last_valid_date = slices.back().time;
  auto last_valid_date_m1y = last_valid_date.get_date();
  last_valid_date_m1y[0] -= 1;
  util::TimeStamp first_valid_past(last_valid_date_m1y, last_valid_date.get_time());
  it_end = slices.begin();
  for (; it_end != slices.end();) {
    if (it_end->time <= first_valid_past) {
      it_end = slices.erase(it_end); // too far in the past
    } else {
      ++it_end;
    }
  }

  EKAT_REQUIRE_MSG (slices.size()>=2,
      "[DataInterpolation] Error! Not enough time slices in the database within 12 months from year_start_ts.\n"
      " - year_start_ts   : " + start_ts.to_string() + "\n"
      " - retained slices : " + std::to_string(slices.size()) + "\n");

  // Prune file names in the TimeDatabase that own none of the retained slices
  std::set<std::string> keep_files;
  for (const auto& s : slices)
    keep_files.insert(s.filename);

  for (auto it=m_time_database.files.begin(); it!=m_time_database.files.end(); ) {
    if (keep_files.count(*it)>0)
      ++it;
    else
      it = m_time_database.files.erase(it);
  }
}

void DataInterpolation::
check_files_readable (const strvec_t& input_files) const
{
  // Check readability of each file collectively across m_comm. We MUST NOT
  // let a single rank throw here while other ranks proceed to the
  // *collective* scorpio::register_file/PIOc_openfile call below: if a
  // transient filesystem hiccup makes std::ifstream::good() spuriously fail
  // on just one rank, that rank would throw/abort while its peers are stuck
  // waiting in the collective open, hanging until wallclock instead of
  // failing cleanly. So we all_reduce the readability flag first, and either
  // all ranks throw the same error, or none do.
  for (const auto& fname : input_files) {
    int readable = 1;
    {
      std::ifstream file(fname);
      readable = file.good() ? 1 : 0;
    }
    m_comm.all_reduce(&readable,1,MPI_MIN);
    EKAT_REQUIRE_MSG (readable==1,
        "[DataInterpolation] Error! One of the input files is not readable on at least one rank.\n"
        " - file: " + fname + "\n");
  }
}

void DataInterpolation::
setup_static_database (const strvec_t& input_files, int time_index)
{
  EKAT_REQUIRE_MSG (not m_input_db_created,
      "[DataInterpolation] Error! Database was already set up.\n");
  EKAT_REQUIRE_MSG (not input_files.empty(),
      "[DataInterpolation] Error! Input files list is empty.\n");

  check_files_readable(input_files);

  // Populate m_time_database.files so that get_input_files_dimlen works
  m_time_database.files = input_files;

  m_time_dependent   = false;
  m_static_time_idx  = time_index;
  m_input_db_created = true;
}

void DataInterpolation::
build_time_database_slices (const strvec_t& input_files,
                            util::TimeLine timeline,
                            const util::TimeStamp& ref_ts)
{
  EKAT_REQUIRE_MSG (not m_input_db_created,
      "[DataInterpolation] Error! Database was already set up.\n");

  // Log the final list of files, so the user know if something went wrong (e.g. a bad regex)
  m_logger->debug("Setting up DataInterpolation object. List of input files:");
  for (const auto& fname : input_files) {
    m_logger->debug("  - " + fname);
  }

  // Make sure there are no repetitions
  auto num_unique_files = std::unordered_set(input_files.begin(),input_files.end()).size();
  EKAT_REQUIRE_MSG (num_unique_files==input_files.size(),
      "[DataInterpolation] Error! The input files list contains duplicates.\n"
      " - input_files:\n     " + ekat::join(input_files,"\n     ") + "\n");

  // We perform a bunch of checks on the input files (collectively, so that a
  // spurious per-rank filesystem hiccup can't cause one rank to throw while
  // its peers proceed into the collective scorpio::register_file call below)
  check_files_readable(input_files);

  // Read what time stamps we have in each file
  auto ts2str = [](const util::TimeStamp& t) { return t.to_string(); };
  std::vector<std::pair<std::string,std::vector<util::TimeStamp>>> file_times;
  for (const auto& fname : input_files) {
    scorpio::register_file(fname,scorpio::Read);

    if (not scorpio::has_time_dim(fname)) {
      EKAT_REQUIRE_MSG (scorpio::has_dim(fname,"time"),
        "[DataInterpolation] Error! Input file does not contain a 'time' dimension.\n"
        " - file name: " + fname + "\n");
      scorpio::mark_dim_as_time(fname,"time");
    }
    auto raw_times = scorpio::get_all_times(fname);
    EKAT_REQUIRE_MSG (raw_times.size()>0,
        "[DataInterpolation] Error! Input file contains no time variable.\n"
        " - file name: " + fname + "\n");

    auto time_name  = scorpio::get_time_name(fname);
    auto time_units = scorpio::get_attribute<std::string>(fname,time_name,"units");

    util::TimeStamp parsed_ref;
    int time_mult;
    try {
      std::tie(parsed_ref, time_mult) = parse_cf_time_units(time_units);
    } catch (std::exception& e) {
      std::string msg = e.what();
      msg += " - Filename: " + fname + "\n";
      throw std::runtime_error(msg);
    }
    auto t_ref = ref_ts.is_valid() ? ref_ts : parsed_ref;

    file_times.emplace_back();
    file_times.back().first = fname;
    for (const auto& t : raw_times) {
      file_times.back().second.push_back(t_ref + t*time_mult);
    }
    scorpio::release_file(fname);

    // Ensure time slices are sorted (it would make code messy otherwise)
    EKAT_REQUIRE_MSG (std::is_sorted(file_times.back().second.begin(),file_times.back().second.end()),
        "[DataInterpolation] Error! One of the input files has time slices not sorted.\n"
        " - file name  : " + fname + "\n"
        " - time stamps: " + ekat::join(file_times.back().second,ts2str,", ") + "\n");
  }

  // Sort the files based on start date
  auto fileCmp = [](const auto& x,
                    const auto& y)
  {
    return x.second.front() < y.second.front();
  };
  std::sort(file_times.begin(),file_times.end(),fileCmp);

  // Setup the time database
  m_time_database.timeline = timeline;
  m_time_database.files.clear();

  int nfiles = file_times.size();
  for (int i=0; i<nfiles; ++i) {
    const auto& fname = file_times[i].first;
    const auto& times = file_times[i].second;
    m_time_database.files.push_back(fname);
    int time_idx = 0;
    for (const auto& t : times) {
      auto& slice = m_time_database.slices.emplace_back();
      slice.time = t;
      slice.filename = fname;
      slice.time_idx = time_idx;
      ++time_idx;
    }

    if (i>0) {
      // Ensure files don't overlap (it would be a mess)
      const auto& prev = file_times[i-1].second;
      const auto& next = file_times[i].second;
      EKAT_REQUIRE_MSG (prev.back() < next.front(),
          "[DataInterpolation] Error! The input files contain overlapping time slices.\n"
          " - file1 name : " + file_times[i-1].first + "\n"
          " - file2 name : " + file_times[i].first + "\n"
          " - file1 times: " + ekat::join(prev,ts2str,", ") + "\n"
          " - file2 times: " + ekat::join(next,ts2str,", ") + "\n");
    }
  }

  // To avoid trouble in our logic of handling time stamps relationship,
  // we must ensure we have 2+ time slices overall
  EKAT_REQUIRE_MSG (m_time_database.size()>=2,
      "[DataInterpolation] Error! Input file(s) only contain 1 time slice overall.\n");

  m_time_dependent   = true;
  m_input_db_created = true;
}

void DataInterpolation::
reconstruct_p_from_ps ()
{
  // Compute p_data(icol,k) = p_file(icol) * hybm(k) + P0 * hyam(k)
  // where p_file is the surface pressure and hyam/hybm are the hybrid
  // coordinate coefficients stored in the vert remapper src grid.
  using KT = KokkosTypes<DefaultDevice>;
  using ExeSpace = typename KT::ExeSpace;
  using MemberType = typename KT::MemberType;
  using TPF = ekat::TeamPolicyFactory<ExeSpace>;
  using C = scream::physics::Constants<Real>;
  using PT = ekat::Pack<Real,SCREAM_PACK_SIZE>;

  auto p  = m_helper_pressure_fields["p_data"];
  auto ps = m_helper_pressure_fields["p_file"];

  auto ps_v = ps.get_view<const Real*>();
  auto p_v  = p.get_view<PT**>();
  auto hyam = m_vert_remapper->get_src_grid()->get_geometry_data("hyam").get_view<const PT*>();
  auto hybm = m_vert_remapper->get_src_grid()->get_geometry_data("hybm").get_view<const PT*>();

  constexpr Real P0 = C::P0.value;

  const int ncols = ps_v.extent(0);
  const int num_vert_packs = p_v.extent(1);
  const auto policy = TPF::get_default_team_policy(ncols, num_vert_packs);

  Kokkos::parallel_for("data_interp_reconstruct_p_from_ps", policy,
    KOKKOS_LAMBDA (const MemberType& team) {
    const int icol = team.league_rank();
    Kokkos::parallel_for(Kokkos::TeamVectorRange(team,num_vert_packs),
                         [&](const int k) {
      p_v(icol,k) = ps_v(icol) * hybm(k) + P0 * hyam(k);
    });
  });
}

int DataInterpolation::TimeDatabase::
get_next_idx (int prev) const
{
  int next = prev+1;
  if (next >= size()) {
    EKAT_REQUIRE_MSG (timeline==util::TimeLine::YearlyPeriodic,
        "[TimeDatabase::get_next_idx] Error! Requesting slice that is past the database end.\n");
    next = next % size();
  }
  return next;
}

int DataInterpolation::TimeDatabase::
find_interval (const util::TimeStamp& t) const
{
  EKAT_REQUIRE_MSG (size()>1,
      "[TimeDatabase::find_interval] Error! The database has not been initialized yet.\n");

  auto contains = [&](int beg, int end, const util::TimeStamp& t) {
    const auto& t_beg = slices[beg].time;
    const auto& t_end = slices[end].time;
    util::TimeInterval t_int (t_beg,t_end,timeline);
    return t_int.contains(t);
  };
  for (int beg=0; beg<size()-1; ++beg) {
    if (contains(beg,beg+1,t)) {
      return beg;
    }
  }

  // If we got here, no interval [i,i+1] contains t. If the timeline is Linear,
  // this is an error (in fact, there should have been an error before!).
  // But if the timeline is YearlyPeriodic, then it must be the case that
  // t is in the interval (slices[N],slices[0]).
  EKAT_REQUIRE_MSG (timeline==util::TimeLine::YearlyPeriodic and contains(size()-1,0,t),
      "[TimeDatabase::find_interval] Error! Could not locate interval containing input timestamp.\n"
      "  - input time : " + t.to_string() + "\n"
      "  - timeline   : " + (timeline==util::TimeLine::Linear ? "linear" : "yearly_periodic") + "\n"
      "  - first slice: " + slices.front().time.to_string() + "\n"
      "  - last slice : " + slices.back().time.to_string() + "\n"
      "Did you mean to use YearlyPeriodic timeline?\n");

  // Since we are in YearlyPeriodic timeline, the interval starts at the last slice
  return size()-1;
}

int DataInterpolation::
get_input_files_dimlen (const std::string& dimname) const
{
  // Retrieve a dim len from input file.
  // Also check that all files agree on that dim len
  int dimlen = -1;
  for (const auto& fname : m_time_database.files) {
    scorpio::register_file(fname,scorpio::Read);

    EKAT_REQUIRE_MSG (scorpio::has_dim(fname,dimname),
        "Error! Input file is missing '" + dimname + "' dimension.\n"
        "  - input file: " + fname + "\n");

    auto this_file_dimlen = scorpio::get_dimlen(fname,dimname);
    EKAT_REQUIRE_MSG (dimlen==-1 or dimlen==this_file_dimlen,
        "Error! Input files do not agree on '" + dimname + "' dimension length.\n"
        "  - file1: " + m_time_database.files.front() + "\n"
        "  - file2: " + fname + "\n"
        "  - file1 dim len: " + std::to_string(dimlen) + "\n"
        "  - file2 dim len: " + std::to_string(this_file_dimlen) + "\n");
    scorpio::release_file(fname);

    dimlen = this_file_dimlen;
  }
  return dimlen;
}

void DataInterpolation::
create_horiz_remappers (const std::string& map_file)
{
  using namespace ShortFieldTagsNames;

  EKAT_REQUIRE_MSG (m_horiz_remapper_beg==nullptr,
      "[DataInterpolation] Error! Horizontal remappers were already setup.\n");

  int ncols_model = m_model_grid->get_num_global_dofs();
  int nlevs_model = m_model_grid->get_num_vertical_levels();

  // Create hremap tgt grid
  int nlevs_data = nlevs_model;
  int ncols_data = m_fields_have_col_dim ? get_input_files_dimlen (m_input_files_dimnames[e2str(COL)]) : ncols_model;

  if (m_fields_have_lev_dim) {
    nlevs_data = get_input_files_dimlen (m_input_files_dimnames[e2str(LEV)]);
  } else if (m_fields_have_ilev_dim) {
    nlevs_data = get_input_files_dimlen(m_input_files_dimnames[e2str(ILEV)]) - 1;
  }

  m_data_grid = create_point_grid(m_name+"_data",ncols_data,nlevs_data,m_model_grid->get_comm(),1);
  m_grid_after_hremap = m_model_grid->clone(m_name+"_post_hremap",true);
  m_grid_after_hremap->reset_vertical_configuration(nlevs_data, AbstractGrid::VKind::Model);

  if (map_file!="") {
    m_horiz_remapper_beg = std::make_shared<HorizontalRemapper>(m_data_grid,m_grid_after_hremap,map_file);
    if (m_time_dependent) {
      m_horiz_remapper_end = std::make_shared<HorizontalRemapper>(m_data_grid,m_grid_after_hremap,map_file);
    }
  } else {
    // No hremap: 'ncols' from the data must match the model grid (nlev can differ; vremap is not set yet)
    EKAT_REQUIRE_MSG (ncols_data==ncols_model,
        "[DataInterpolation] Error! No horiz remap requested, but the 'ncol' dim from data does not match the model grid one.\n"
        " - model grid num global cols: " + std::to_string(ncols_model) + "\n"
        " - input data num global cols: " + std::to_string(ncols_data) + "\n");

    using IDR = IdentityRemapper;
    constexpr auto SAT = IDR::SrcAliasTgt;

    m_horiz_remapper_beg = std::make_shared<IDR>(m_grid_after_hremap,SAT);
    if (m_time_dependent) {
      m_horiz_remapper_end = std::make_shared<IDR>(m_grid_after_hremap,SAT);
    }
  }
}

void DataInterpolation::
create_horiz_remappers (const std::string& map_file,
                        const std::shared_ptr<IOPDataManager>& iop_data_manager)
{
  // IOP cases cannot have a remap file. We will create a IOPRemapper as the horiz remapper
  if (iop_data_manager!=nullptr) {
    EKAT_REQUIRE_MSG(map_file == "" || map_file=="none",
      "[DataInterpolation] Error! Cannot define map_file for cases with an Intensive Observation Period defined. "
      "The IOP class defines its own remap from file data to model data.\n");

    // TODO: expose tgt lat/lon in IOPDataManager, to avoid injecting knowledge
    // of its parameter list structure in other places
    Real iop_lat = iop_data_manager->get_params().get<Real>("target_latitude");
    Real iop_lon = iop_data_manager->get_params().get<Real>("target_longitude");

    using namespace ShortFieldTagsNames;

    EKAT_REQUIRE_MSG (m_horiz_remapper_beg==nullptr,
        "[DataInterpolation] Error! Horizontal remappers were already setup.\n");

    EKAT_REQUIRE_MSG (not std::isnan(iop_lat) and not std::isnan(iop_lon),
        "[DataInterpolation] Error! At least one between iop_lat and iop_lon appears to be invalid.\n"
        "  - iop_lat: " << iop_lat << "\n"
        "  - iop_lon: " << iop_lon << "\n");

    int ncols_model = m_model_grid->get_num_global_dofs();
    int nlevs_model = m_model_grid->get_num_vertical_levels();

    // Create hremap tgt grid
    int nlevs_data = m_fields_have_lev_dim ? get_input_files_dimlen (m_input_files_dimnames[e2str(LEV)]) : nlevs_model;
    int ncols_data = m_fields_have_col_dim ? get_input_files_dimlen (m_input_files_dimnames[e2str(COL)]) : ncols_model;

    // Create grid for IO and load lat/lon field in IO grid from any data file
    m_data_grid = create_point_grid(m_name+"_data",ncols_data,nlevs_data,m_model_grid->get_comm());
    auto lat  = m_data_grid->create_geometry_data("lat",m_data_grid->get_2d_scalar_layout());
    auto lon  = m_data_grid->create_geometry_data("lon",m_data_grid->get_2d_scalar_layout());
    auto gids = m_data_grid->get_partitioned_dim_gids();
    auto comm = m_data_grid->get_comm();
    read_fields(m_time_database.files.front(),{lat,lon},gids,comm);

    // Create iop remap tgt grid
    m_grid_after_hremap = m_model_grid->clone(m_name+"_post_hremap",true);
    m_grid_after_hremap->reset_vertical_configuration(nlevs_data, AbstractGrid::VKind::Model);
    m_horiz_remapper_beg = std::make_shared<IOPRemapper>(m_data_grid,m_grid_after_hremap,iop_lat,iop_lon);
    if (m_time_dependent) {
      m_horiz_remapper_end = std::make_shared<IOPRemapper>(m_data_grid,m_grid_after_hremap,iop_lat,iop_lon);
    }
  } else {
    create_horiz_remappers(map_file=="none" ? "" : map_file);
  }
}

void DataInterpolation::
create_vert_remapper ()
{
  create_vert_remapper(VertRemapData());
}

void DataInterpolation::
create_vert_remapper (const VertRemapData& data)
{
  EKAT_REQUIRE_MSG (m_vert_remapper==nullptr,
      "[DataInterpolation] Error! Vertical remapper was already setup.\n");
  EKAT_REQUIRE_MSG (m_horiz_remapper_beg!=nullptr,
      "[DataInterpolation] Error! You must call `create_horiz_remappers` before `create_vert_remapper`.\n");

  m_vr_type = data.vr_type;

  int data_nlevs  = m_grid_after_hremap->get_num_vertical_levels();
  int model_nlevs = m_model_grid->get_num_vertical_levels();
  constexpr auto vkind_p = AbstractGrid::VKind::Pressure;

  if (m_vr_type==VRemapType::None) {
    // Not much to do. Set up a do-nothing remapper and return
    using IDR = IdentityRemapper;
    constexpr auto SAT = IDR::SrcAliasTgt;

    // If no vert remap is requested, model_grid and grid_after_hremap MUST have same nlevs
    EKAT_REQUIRE_MSG (model_nlevs==data_nlevs,
        "[DataInterpolation] Error! No vertical remap was requested, but the 'lev' dim from file does not match the model grid one.\n"
        " - model grid num vert levels: " + std::to_string(model_nlevs) + "\n"
        " - input data num vert levels: " + std::to_string(data_nlevs) + "\n");
    m_vert_remapper = std::make_shared<IDR>(m_grid_after_hremap,SAT);
    return;
  }

  // For non-Custom remap types, data is at pressure levels, so
  // the grids before/after hremap MUST have vkind=Pressure
  if (m_vr_type!=Custom) {
    m_grid_after_hremap->reset_vertical_configuration(data_nlevs,vkind_p);
    m_data_grid->reset_vertical_configuration(data_nlevs,vkind_p);
  }

  if (data.custom_remapper) {
    // The user provided a remapper. If vr_type is not Custom, this MUST be a VerticalRemapper.
    EKAT_REQUIRE_MSG (m_vr_type==Custom or std::dynamic_pointer_cast<VerticalRemapper>(data.custom_remapper),
        "[DataInterpolation] Error! Input vertical remapper MUST be of type VerticalRemapper (or derive from it) if the remap type is not 'Custom'.\n");

    // Sanity checks on src/tgt grids
    auto src_ncols = data.custom_remapper->get_src_grid()->get_num_global_dofs();
    auto tgt_ncols = data.custom_remapper->get_tgt_grid()->get_num_global_dofs();
    auto src_nlevs = data.custom_remapper->get_src_grid()->get_num_vertical_levels();
    auto tgt_nlevs = data.custom_remapper->get_tgt_grid()->get_num_vertical_levels();

    EKAT_REQUIRE_MSG (src_ncols==m_grid_after_hremap->get_num_global_dofs(),
        "[DataInterpolation] Error! Custom vert remapper src grid incompatible with the grid after horiz remap.\n"
        " - grid after horiz remap num global cols: " + std::to_string(m_grid_after_hremap->get_num_global_dofs()) + "\n"
        " - custom remapper num global cols       : " + std::to_string(src_ncols) + "\n");
    EKAT_REQUIRE_MSG (tgt_ncols==m_model_grid->get_num_global_dofs(),
        "[DataInterpolation] Error! Custom vert remapper tgt grid incompatible with the model grid.\n"
        " - model grid num global cols      : " + std::to_string(m_model_grid->get_num_global_dofs()) + "\n"
        " - custom remapper num global cols : " + std::to_string(tgt_ncols) + "\n");
    EKAT_REQUIRE_MSG (src_nlevs==data_nlevs,
        "[DataInterpolation] Error! Custom vert remapper src grid incompatible with the grid after horiz remap.\n"
        " - grid after horiz remap num levels: " + std::to_string(data_nlevs) + "\n"
        " - custom remapper num levels       : " + std::to_string(src_nlevs) + "\n");
    EKAT_REQUIRE_MSG (tgt_nlevs==m_model_grid->get_num_vertical_levels(),
        "[DataInterpolation] Error! Custom vert remapper tgt grid incompatible with the model grid.\n"
        " - model grid num levels      : " + std::to_string(model_nlevs) + "\n"
        " - custom remapper num levels : " + std::to_string(tgt_nlevs) + "\n");

    m_vert_remapper = data.custom_remapper;
  } else {
    auto s2et = [](const std::string& s) {
      if (s=="P0") {
        return VerticalRemapper::P0;
      } else if (s=="Mask") {
        return VerticalRemapper::Mask;
      } else {
        EKAT_ERROR_MSG (
            "Error! Invalid/unsupported extrapolation type.\n"
            " - input value : " + s + "\n"
            " - valid values: P0, Mask\n");
        return static_cast<VerticalRemapper::ExtrapType>(-1);
      }
    };

    // We need to build a vert remapper based on the input data.
    // Note: on src grid, we don't distinguish midpoints from interfaces, while on tgt we do.
    auto vremap = std::make_shared<VerticalRemapper>(m_grid_after_hremap,m_model_grid);

    vremap->set_extrapolation_type(s2et(data.extrap_top),VerticalRemapper::Top);
    vremap->set_extrapolation_type(s2et(data.extrap_bot),VerticalRemapper::Bot);

    m_vert_remapper = vremap;
  }

  // If the vremap type is not CUSTOM, we need to setup the source pressure profile
  if (m_vr_type!=Custom) {
    using namespace ShortFieldTagsNames;

    // If the remapper is not "custom", we MUST be able to cast down to VerticalRemapper
    auto vremap = std::dynamic_pointer_cast<VerticalRemapper>(m_vert_remapper);

    // Setup vertical pressure profiles (which can add 1 extra field to hremap)
    // NOTES:
    //  - both Dynamic3D and Dynamic3DRef use a 3d profile for the data
    //  - p_data is the full 3d pressure where data is defined, while p_file is the field
    //    we read from file. For Static1D and Dynamic3D they are the same, but for
    //    Dynamic3DRef, p_file is the surf pressure (2d), while p_data is the full 3d pmid
    auto p_layout = m_vr_type==Static1D ? m_grid_after_hremap->get_vertical_layout(LEVP)
                                        : m_grid_after_hremap->get_3d_scalar_layout(LEVP);
    auto& p_data = m_helper_pressure_fields ["p_data"];
    p_data = Field (FieldIdentifier("p_data",p_layout,ekat::units::Pa,m_grid_after_hremap->name()));
    p_data.get_header().get_alloc_properties().request_allocation(SCREAM_PACK_SIZE);
    p_data.allocate_view();
    if (m_vr_type==VRemapType::Dynamic3D) {
      // We load a full 3d profile, so p_file IS p_data
      m_helper_pressure_fields ["p_file"] = p_data.alias(data.pname);
    } else if (m_vr_type==VRemapType::Dynamic3DRef) {
      // We load the surface pressure, and reconstruct p_data via p=ps*hybm(k) + p0*hyam(k)
      auto& ps = m_helper_pressure_fields ["p_file"];
      ps = Field(FieldIdentifier(data.pname,m_grid_after_hremap->get_2d_scalar_layout(),ekat::units::Pa,m_grid_after_hremap->name()));
      ps.allocate_view();

      // We need to reconstruct the 3d pressure from ps, hybm, and hyam.
      // We read and store hyam/hybm in the vremap src grid
      auto layout = m_grid_after_hremap->get_vertical_layout(LEVP);
      DataType real_t = DataType::RealType;
      auto hyam = m_grid_after_hremap->create_geometry_data("hyam",layout,ekat::units::none,real_t,SCREAM_PACK_SIZE);
      auto hybm = m_grid_after_hremap->create_geometry_data("hybm",layout,ekat::units::none,real_t,SCREAM_PACK_SIZE);
      read_fields (m_time_database.files.front(),{hyam,hybm});
    } else if (m_vr_type==Static1D) {
      // Can load p now, since it's static
      std::vector<Field> fields = {p_data.alias(data.pname)};
      auto gids = m_grid_after_hremap->get_partitioned_dim_gids();
      read_fields(m_time_database.files.front(),fields);
    }
    // The source pressure is static if it is loaded only once (Static1D), or if
    // the data is time-independent (in which case, any pressure we reconstruct is too).
    // Otherwise, we update its time stamp every time we update it (see 'run(ts)').
    const bool p_is_static = m_vr_type==Static1D or not m_time_dependent;
    vremap->set_source_pressure (p_data,p_is_static);

    if (data.pint.is_allocated()) {
      vremap->set_target_pressure(data.pint);
    }
    if (data.pmid.is_allocated()) {
      vremap->set_target_pressure(data.pmid);
    }
  }
}

void DataInterpolation::register_fields_in_remappers ()
{
  EKAT_REQUIRE_MSG (m_vert_remapper!=nullptr,
      "[DataInterpolation] Error! Cannot register fields in remappers until after remappers creation.\n");

  // Register fields in the remappers. Vertical first, since we only have model-grid fields
  for (int i=0; i<m_nfields; ++i) {
    m_vert_remapper->register_field_from_tgt(m_fields[i]);
  }
  m_vert_remapper->registration_ends();

  // Horiz remapper(s)
  for (int i=0; i<m_nfields; ++i) {
    const auto& f = m_vert_remapper->get_src_field(i);
    m_horiz_remapper_beg->register_field_from_tgt(f.clone(f.name(), m_horiz_remapper_beg->get_src_grid()->name(), CloneFlags::MatchPacking));
    if (m_time_dependent) {
      m_horiz_remapper_end->register_field_from_tgt(f.clone(f.name(), m_horiz_remapper_end->get_src_grid()->name(), CloneFlags::MatchPacking));
    }
  }
  if (m_vr_type==Dynamic3D or m_vr_type==Dynamic3DRef) {
    const auto& data_p = m_helper_pressure_fields["p_file"];
    m_horiz_remapper_beg->register_field_from_tgt(data_p.clone(data_p.name(), m_horiz_remapper_beg->get_src_grid()->name(), CloneFlags::MatchPacking));
    if (m_time_dependent) {
      m_horiz_remapper_end->register_field_from_tgt(data_p.clone(data_p.name(), m_horiz_remapper_end->get_src_grid()->name(), CloneFlags::MatchPacking));
    }
  }
  m_horiz_remapper_beg->registration_ends();
  if (m_time_dependent) {
    m_horiz_remapper_end->registration_ends();
  }
}

} // namespace scream
