#ifndef EAMXX_MAM_TRACER_READER_UTILS
#define EAMXX_MAM_TRACER_READER_UTILS

#include "physics/mam/mam_coupling.hpp"
#include "share/scorpio_interface/eamxx_scorpio_interface.hpp"
#include "share/field/field_reader.hpp"
#include "share/util/eamxx_time_stamp.hpp"
#include "share/algorithm/eamxx_time_interpolation.hpp"

#include <ekat_assert.hpp>

#include <cstdint>
#include <string>
#include <vector>

namespace scream::mam_coupling {

// We have a similar version in MAM4xx.
// This version was created because the data view cannot be modified
// inside the parallel_for.
// This struct will be used in init while reading nc files.
// The MAM4xx version will be used instead of parallel_for that loops over cols.
constexpr int MAX_SECTION_NUM_FORCING=4;
struct ForcingHelper {
  // This index is in Fortran format. i.e. starts in 1
  int frc_ndx;
  // does this file have altitude?
  bool file_alt_data;
  // number of sectors per forcing
  int nsectors;
  // data of views
  view_2d fields[MAX_SECTION_NUM_FORCING];
};
// Convert a date in YYYYMMDD format, plus seconds of the day, to a TimeStamp.
inline util::TimeStamp convert_date(const int date, const int sec_of_day = 0) {
  constexpr int ten_thousand = 10000;
  constexpr int one_hundred  = 100;

  const int year  = date / ten_thousand;
  const int month = (date - year * ten_thousand) / one_hundred;
  const int day   = date - year * ten_thousand - month * one_hundred;

  return util::TimeStamp(year, month, day, sec_of_day / 3600,
                         (sec_of_day % 3600) / 60, sec_of_day % 60);
}
// FIXME: This function is not implemented in eamxx.
// FIXME: Assumes 365 days/year, 30 days/month;
// NOTE: that this assumption is mainly used for plotting.
// NOTE: This is not a direct port from EAM.
// We only use this routine for chlorine.
inline int compute_number_days_from_zero(const util::TimeStamp &ts) {
  return ts.get_year() * 365 + ts.get_month() * 30 + ts.get_day();
}

// mam4_chlorine_loading_type = LINEAR: the record dates are shifted so that
// chlorine_loading_ymd lines up with the model time at initialization, and
// the value is then interpolated linearly in time at every step.
inline void create_linoz_chlorine_reader(
    const std::string &linoz_chlorine_file, const util::TimeStamp &model_time,
    const int chlorine_loading_ymd,  // in format YYYYMMDD
    std::vector<Real> &values, std::vector<int> &time_secs) {
  auto time_stamp_beg = convert_date(chlorine_loading_ymd);

  const int offset_time = compute_number_days_from_zero(time_stamp_beg) -
                          compute_number_days_from_zero(model_time);
  scorpio::register_file(linoz_chlorine_file, scorpio::Read);
  const int nlevs_time = scorpio::get_time_len(linoz_chlorine_file);
  for(int itime = 0; itime < nlevs_time; ++itime) {
    int date;
    scorpio::read_var(linoz_chlorine_file, "date", &date, itime);
    // Keep all records so that the interval bracketing the (shifted)
    // model time can always be found, including the one containing
    // chlorine_loading_ymd.
    Real value;
    scorpio::read_var(linoz_chlorine_file, "chlorine_loading", &value, itime);
    values.push_back(value);
    auto time_stamp = convert_date(date);
    time_secs.push_back(compute_number_days_from_zero(time_stamp) -
                        offset_time);
  }  // end itime
  scorpio::release_file(linoz_chlorine_file);
  EKAT_REQUIRE_MSG(!values.empty(),
                   "Error! No chlorine loading records found in file: " +
                       linoz_chlorine_file + "\n");
}
inline Real chlorine_loading_advance(const util::TimeStamp &ts,
                                     std::vector<Real> &values,
                                     std::vector<int> &time_secs) {
  const int current_time = compute_number_days_from_zero(ts);
  const int ntimes       = static_cast<int>(values.size());
  // Outside the data range, hold the first/last record.
  if(ntimes == 1 || current_time <= time_secs[0]) {
    return values[0];
  }
  if(current_time >= time_secs[ntimes - 1]) {
    return values[ntimes - 1];
  }
  // Find the bracketing interval: last index with time_secs[index] <= current_time.
  int index = 0;
  for(int i = 0; i < ntimes - 1; ++i) {
    if(time_secs[i] <= current_time) {
      index = i;
    } else {
      break;
    }
  }

  const Real delt = static_cast<Real>(current_time - time_secs[index]) /
                    static_cast<Real>(time_secs[index + 1] - time_secs[index]);
  return values[index] + delt * (values[index + 1] - values[index]);
}


// mam4_chlorine_loading_type = FIXED (default).
// Chlorine loading for LINOZ, following EAM's chlorine_loading_data module
// with chlorine_loading_type = 'FIXED' (the setting EAM uses for F2010):
// the value is interpolated in time once, at the date ymd (YYYYMMDD) plus
// tod (seconds of the day), and then held constant for the whole run.
// Because it does not depend on the model time, restarted runs get the
// same value as the original run.
//   dates, datesecs, values: the file's date, datesec and chlorine_loading
//   records, in increasing time order.
inline Real chlorine_loading_fixed_value(const std::vector<int> &dates,
                                         const std::vector<int> &datesecs,
                                         const std::vector<Real> &values,
                                         const int ymd, const int tod) {
  const int ntimes = static_cast<int>(values.size());
  EKAT_REQUIRE_MSG(ntimes >= 2,
                   "Error! The chlorine loading file needs at least two "
                   "records, but it has "
                       << ntimes << ".\n");
  EKAT_REQUIRE_MSG(static_cast<int>(dates.size()) == ntimes &&
                       static_cast<int>(datesecs.size()) == ntimes,
                   "Error! The chlorine loading date, datesec and value "
                   "arrays must have the same length.\n");

  const auto target = convert_date(ymd, tod);

  // As in EAM: index is the record just before the first record that is
  // later than the target date, so that
  // time(index) <= target < time(index + 1).
  int index = -1;
  for(int i = 0; i < ntimes; ++i) {
    if(target < convert_date(dates[i], datesecs[i])) {
      index = i - 1;
      break;
    }
  }
  EKAT_REQUIRE_MSG(index >= 0,
                   "Error! mam4_chlorine_loading_ymd = "
                       << ymd << " (tod = " << tod
                       << " s) is outside the data in the chlorine loading "
                          "file, which spans "
                       << dates.front() << " to " << dates.back() << ".\n");

  const auto t0 = convert_date(dates[index], datesecs[index]);
  const auto t1 = convert_date(dates[index + 1], datesecs[index + 1]);
  double delt   = static_cast<double>(target - t0) /
                static_cast<double>(t1 - t0);
  // As in EAM's FIXED mode: round the weight to whole seconds of a day,
  // so that the value is bit-for-bit reproducible on restarts.
  constexpr double seconds_per_day = 86400.0;
  delt = static_cast<double>(
             static_cast<std::int64_t>(delt * seconds_per_day + 0.5)) /
         seconds_per_day;

  return values[index] + delt * (values[index + 1] - values[index]);
}

// Read the chlorine loading file and return the chlorine loading at
// ymd (YYYYMMDD) plus tod (seconds of the day); see
// chlorine_loading_fixed_value.
inline Real read_linoz_chlorine_loading_fixed(
    const std::string &linoz_chlorine_file, const int ymd, const int tod = 0) {
  scorpio::register_file(linoz_chlorine_file, scorpio::Read);
  const int ntimes = scorpio::get_time_len(linoz_chlorine_file);
  // datesec is optional, as in EAM.
  const bool has_datesec = scorpio::has_var(linoz_chlorine_file, "datesec");

  std::vector<int> dates(ntimes), datesecs(ntimes, 0);
  std::vector<Real> values(ntimes);
  for(int itime = 0; itime < ntimes; ++itime) {
    scorpio::read_var(linoz_chlorine_file, "date", &dates[itime], itime);
    if(has_datesec) {
      scorpio::read_var(linoz_chlorine_file, "datesec", &datesecs[itime],
                        itime);
    }
    scorpio::read_var(linoz_chlorine_file, "chlorine_loading", &values[itime],
                      itime);
  }
  scorpio::release_file(linoz_chlorine_file);

  return chlorine_loading_fixed_value(dates, datesecs, values, ymd, tod);
}

}  // namespace scream::mam_coupling
#endif  // EAMXX_MAM_HELPER_MICRO
