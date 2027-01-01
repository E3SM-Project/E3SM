#ifndef EAMXX_MAM_TRACER_READER_UTILS
#define EAMXX_MAM_TRACER_READER_UTILS

#include "physics/mam/mam_coupling.hpp"
#include "share/scorpio_interface/eamxx_scorpio_interface.hpp"
#include "share/field/field_reader.hpp"
#include "share/util/eamxx_time_stamp.hpp"
#include "share/algorithm/eamxx_time_interpolation.hpp"

#include <ekat_assert.hpp>

#include <algorithm>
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
// Read the date, datesec and chlorine_loading records of a LINOZ chlorine
// loading file. datesec is optional, as in EAM; it is 0 when missing.
inline void read_linoz_chlorine_records(const std::string &linoz_chlorine_file,
                                        std::vector<int> &dates,
                                        std::vector<int> &datesecs,
                                        std::vector<Real> &values) {
  scorpio::register_file(linoz_chlorine_file, scorpio::Read);
  const int ntimes = scorpio::get_time_len(linoz_chlorine_file);
  const bool has_datesec = scorpio::has_var(linoz_chlorine_file, "datesec");

  dates.assign(ntimes, 0);
  datesecs.assign(ntimes, 0);
  values.assign(ntimes, 0);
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
  EKAT_REQUIRE_MSG(ntimes > 0, "Error! No chlorine loading records found in "
                               "file: " << linoz_chlorine_file << "\n");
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
  std::vector<int> dates, datesecs;
  std::vector<Real> values;
  read_linoz_chlorine_records(linoz_chlorine_file, dates, datesecs, values);
  return chlorine_loading_fixed_value(dates, datesecs, values, ymd, tod);
}

// mam4_chlorine_loading_type = LINEAR.
// The model time is mapped onto the data time line so that the model start
// (model_start) lines up with ymd_ts (from mam4_chlorine_loading_ymd), and
// elapsed model time is added in seconds: the result follows the model
// calendar and changes within a day.
inline util::TimeStamp chlorine_loading_linear_time(
    const util::TimeStamp &model_start, const util::TimeStamp &ymd_ts,
    const util::TimeStamp &model_time) {
  const std::int64_t elapsed = model_time - model_start;
  EKAT_REQUIRE_MSG(elapsed >= 0,
                   "Error! The model time " << model_time.to_string()
                       << " is before the model start "
                       << model_start.to_string() << ".\n");
  return ymd_ts + static_cast<double>(elapsed);
}

// Linear interpolation in time of the chlorine loading records at time t,
// using the model calendar (elapsed seconds, util::TimeInterval). Before the
// first record or after the last one, the first or last value is held.
//   times, values: the record times (date plus datesec) and values, in
//   increasing time order.
inline Real chlorine_loading_linear_value(
    const std::vector<util::TimeStamp> &times, const std::vector<Real> &values,
    const util::TimeStamp &t) {
  const int ntimes = static_cast<int>(values.size());
  EKAT_REQUIRE_MSG(ntimes > 0 && static_cast<int>(times.size()) == ntimes,
                   "Error! The chlorine loading time and value arrays must "
                   "be non-empty and have the same length.\n");
  if(t <= times.front()) return values.front();
  if(times.back() <= t) return values.back();

  // First record later than t; the interval is [index, index + 1].
  const auto next  = std::upper_bound(times.begin(), times.end(), t);
  const int index  = static_cast<int>(next - times.begin()) - 1;
  const util::TimeInterval interval(times[index], times[index + 1],
                                    util::TimeLine::Linear);
  const util::TimeInterval elapsed(times[index], t, util::TimeLine::Linear);
  const double alpha = elapsed.length / interval.length;
  return values[index] + alpha * (values[index + 1] - values[index]);
}

}  // namespace scream::mam_coupling
#endif  // EAMXX_MAM_HELPER_MICRO
