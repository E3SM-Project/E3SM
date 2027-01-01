#include <catch2/catch.hpp>

#include "physics/mam/readfiles/tracer_reader_utils.hpp"
#include "share/core/eamxx_config.hpp"
#include "share/core/eamxx_types.hpp"

#include <cmath>
#include <limits>
#include <vector>

// Tests for the LINOZ chlorine loading (mam4_chlorine_loading_type).
// FIXED follows EAM's chlorine_loading_type = 'FIXED' mode
// (chlorine_loading_data.F90); LINEAR interpolates in time every step,
// using the model calendar.
namespace {

using scream::Real;
using scream::mam_coupling::chlorine_loading_fixed_value;
using scream::mam_coupling::chlorine_loading_linear_time;
using scream::mam_coupling::chlorine_loading_linear_value;
using scream::mam_coupling::convert_date;
using scream::util::TimeStamp;

// Records from Linoz_Chlorine_Loading_CMIP6_0003-2017_c20171114.nc,
// which stores chlorine_loading as 32-bit floats dated 1 July each year.
const std::vector<int> dates    = {20090701, 20100701, 20110701};
const std::vector<int> datesecs = {0, 0, 0};
const std::vector<Real> values  = {static_cast<float>(3.2905023),
                                  static_cast<float>(3.2825305),
                                  static_cast<float>(3.2707736)};

Real tol() { return 10 * std::numeric_limits<Real>::epsilon(); }

bool close(const Real a, const Real b) {
  return std::abs(a - b) <= tol() * std::abs(b);
}

}  // namespace

TEST_CASE("chlorine_loading_fixed", "[mam][linoz]") {
  scream::set_use_leap_year(false);

  SECTION("matches EAM F2010 (FIXED at 20100101)") {
    // Value EAM writes to the lin_strat_chem_solve YAML files in
    // e3sm_mam4_refactor, and prints in atm.log for F2010 runs.
    const Real eam_reference = 3.2864836736409750;
    const Real value =
        chlorine_loading_fixed_value(dates, datesecs, values, 20100101, 0);
    REQUIRE(close(value, eam_reference));
  }

  SECTION("weight is rounded to whole seconds of a day, as in EAM") {
    // 2010-01-01 is 184 days after 2009-07-01, in a 365-day interval.
    double delt = 184.0 / 365.0;
    delt = static_cast<double>(static_cast<long long>(delt * 86400 + 0.5)) /
           86400;
    const Real expected = values[0] + delt * (values[1] - values[0]);
    REQUIRE(close(
        chlorine_loading_fixed_value(dates, datesecs, values, 20100101, 0),
        expected));
  }

  SECTION("time of day is used") {
    double delt = 184.5 / 365.0;
    delt = static_cast<double>(static_cast<long long>(delt * 86400 + 0.5)) /
           86400;
    const Real expected = values[0] + delt * (values[1] - values[0]);
    REQUIRE(close(
        chlorine_loading_fixed_value(dates, datesecs, values, 20100101, 43200),
        expected));
  }

  SECTION("on a record, the record value is returned") {
    REQUIRE(chlorine_loading_fixed_value(dates, datesecs, values, 20090701,
                                         0) == values[0]);
    REQUIRE(chlorine_loading_fixed_value(dates, datesecs, values, 20100701,
                                         0) == values[1]);
  }

  SECTION("the second interval is used, not only the first") {
    // 2011-01-01 is 184 days after 2010-07-01, in a 365-day interval to
    // 2011-07-01. A search that always used the first interval would
    // extrapolate from 2009-07-01 and 2010-07-01 instead.
    double delt = 184.0 / 365.0;
    delt = static_cast<double>(static_cast<long long>(delt * 86400 + 0.5)) /
           86400;
    const Real expected = values[1] + delt * (values[2] - values[1]);
    REQUIRE(close(
        chlorine_loading_fixed_value(dates, datesecs, values, 20110101, 0),
        expected));
  }

  SECTION("dates outside the data are an error, as in EAM") {
    REQUIRE_THROWS(
        chlorine_loading_fixed_value(dates, datesecs, values, 20090101, 0));
    // EAM needs a later record to interpolate to, so the last date fails too.
    REQUIRE_THROWS(
        chlorine_loading_fixed_value(dates, datesecs, values, 20110701, 0));
    REQUIRE_THROWS(
        chlorine_loading_fixed_value(dates, datesecs, values, 20120101, 0));
  }

  SECTION("fewer than two records is an error") {
    REQUIRE_THROWS(chlorine_loading_fixed_value({20100701}, {0}, {values[1]},
                                                20100701, 0));
  }
}

TEST_CASE("chlorine_loading_linear", "[mam][linoz]") {
  scream::set_use_leap_year(false);
  const std::vector<TimeStamp> times = {convert_date(dates[0]),
                                        convert_date(dates[1]),
                                        convert_date(dates[2])};
  auto expected = [](const double alpha) {
    return values[0] + alpha * (values[1] - values[0]);
  };

  SECTION("weight uses the model calendar") {
    // 2010-01-01 is 184 days after 2009-07-01, in a 365-day interval.
    REQUIRE(close(chlorine_loading_linear_value(times, values,
                                                convert_date(20100101)),
                  expected(184.0 / 365.0)));
  }

  SECTION("month ends are distinct days") {
    const Real jan31 =
        chlorine_loading_linear_value(times, values, convert_date(20100131));
    const Real feb01 =
        chlorine_loading_linear_value(times, values, convert_date(20100201));
    REQUIRE(close(jan31, expected(214.0 / 365.0)));
    REQUIRE(close(feb01, expected(215.0 / 365.0)));
  }

  SECTION("the value changes within a day") {
    REQUIRE(close(chlorine_loading_linear_value(
                      times, values, convert_date(20100101, 43200)),
                  expected(184.5 / 365.0)));
  }

  SECTION("record datesec is used") {
    const std::vector<TimeStamp> t = {convert_date(20090701, 43200),
                                      convert_date(20100701, 43200)};
    const std::vector<Real> v = {values[0], values[1]};
    REQUIRE(close(chlorine_loading_linear_value(t, v, convert_date(20100101)),
                  expected(183.5 / 365.0)));
  }

  SECTION("on a record, the record value is returned") {
    REQUIRE(chlorine_loading_linear_value(times, values, times[1]) ==
            values[1]);
  }

  SECTION("the second interval is used, not only the first") {
    // 2011-01-01 is 184 days after 2010-07-01, in a 365-day interval to
    // 2011-07-01. A search that always used the first interval would
    // extrapolate from 2009-07-01 and 2010-07-01 instead.
    const Real expected =
        values[1] + (184.0 / 365.0) * (values[2] - values[1]);
    REQUIRE(close(chlorine_loading_linear_value(times, values,
                                                convert_date(20110101)),
                  expected));
  }

  SECTION("holds the first and last values outside the data") {
    REQUIRE(chlorine_loading_linear_value(times, values,
                                          convert_date(20000101)) ==
            values.front());
    REQUIRE(chlorine_loading_linear_value(times, values,
                                          convert_date(20200101)) ==
            values.back());
  }

  SECTION("a single record is returned unchanged") {
    REQUIRE(chlorine_loading_linear_value({times[0]}, {values[0]},
                                          convert_date(20100101)) ==
            values[0]);
  }

  SECTION("model time is mapped onto the data time line") {
    // Model starts at 0001-01-01 and lines up with 2010-01-01.
    const TimeStamp start(1, 1, 1, 0, 0, 0);
    const TimeStamp ymd_ts = convert_date(20100101);
    REQUIRE(chlorine_loading_linear_time(start, ymd_ts, start) == ymd_ts);
    const TimeStamp now(1, 3, 2, 6, 0, 0);  // 60 days and 6 hours later
    REQUIRE(chlorine_loading_linear_time(start, ymd_ts, now) ==
            TimeStamp(2010, 3, 2, 6, 0, 0));
    // A time before the model start is an error.
    REQUIRE_THROWS(chlorine_loading_linear_time(now, ymd_ts, start));
  }
}
