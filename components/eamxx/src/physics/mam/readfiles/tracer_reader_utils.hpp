#ifndef EAMXX_MAM_TRACER_READER_UTILS
#define EAMXX_MAM_TRACER_READER_UTILS

#include "share/scorpio_interface/eamxx_scorpio_interface.hpp"
#include "share/field/field_reader.hpp"
#include "share/util/eamxx_time_stamp.hpp"
#include "share/algorithm/eamxx_time_interpolation.hpp"

#include <ekat_assert.hpp>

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
inline scream::util::TimeStamp convert_date(const int date) {
  constexpr int ten_thousand = 10000;
  constexpr int one_hundred = 100;

  int year = date / ten_thousand;
  int month = (date - year * ten_thousand) / one_hundred;
  int day = date - year * ten_thousand - month * one_hundred;

  return scream::util::TimeStamp(year, month, day, 0, 0, 0);
}
// FIXME: This function is not implemented in eamxx.
// FIXME: Assumes 365 days/year, 30 days/month;
// NOTE: that this assumption is mainly used for plotting.
// NOTE: This is not a direct port from EAM.
// We only use this routine for chlorine.
inline int compute_number_days_from_zero(const util::TimeStamp &ts) {
  return ts.get_year() * 365 + ts.get_month() * 30 + ts.get_day();
}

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

}  // namespace scream::mam_coupling
#endif  // EAMXX_MAM_HELPER_MICRO
