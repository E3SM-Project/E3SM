#include "catch2/catch.hpp"

#include <cmath>

#include "share/core/eamxx_types.hpp"
#include "physics/zm/zm_functions.hpp"
#include "physics/zm/tests/infra/zm_test_data.hpp"

#include "zm_unit_tests_common.hpp"

namespace scream {
namespace zm {
namespace unit_test {

template <typename D>
struct UnitWrap::UnitTest<D>::TestIentropy : public UnitWrap::UnitTest<D>::Base {

  void run_bfb()
  {
    auto engine = Base::get_engine();

    // Set up inputs. Derive s from a known target temperature so the root is
    // reachable from the first guess (invert_entropy aborts if it cannot
    // bracket the root).
    using Functions = typename UnitWrap::UnitTest<D>::Functions;
    const Real p_in = 1000, qt_in = 0.01, t_target = 285;
    const Real s_in = Functions::entropy(t_target, p_in, qt_in);
    IentropyData baseline_data[] = {
      //              s,    p,    qt, tfg, t (output, set to zero), qst (output, set to zero)
      IentropyData(s_in, p_in, qt_in, 270, 0                      , 0),
    };

    static constexpr Int num_runs = sizeof(baseline_data) / sizeof(IentropyData);

    // Generate random input data
    // Alternatively, you can use the baseline_data constructors/initializer lists to hardcode data
    for (auto& d : baseline_data) {
      d.randomize(engine);
    }

    // Create copies of data for use by test. Needs to happen before read calls so that
    // inout data is in original state
    IentropyData test_data[] = {
      IentropyData(baseline_data[0]),
    };

    // Read baseline data
    if (this->m_baseline_action == COMPARE) {
      for (auto& d : baseline_data) {
        d.read(Base::m_ifile);
      }
    }

    // Get data from test
    for (auto& d : test_data) {
      ientropy(d);
    }

    // invert_entropy should recover the target temperature
    for (auto& d : test_data) {
      REQUIRE(d.t == Approx(t_target).margin(0.01));
    }

    // Verify BFB results, all data should be in C layout
    if (SCREAM_BFB_TESTING && this->m_baseline_action == COMPARE) {
      for (Int i = 0; i < num_runs; ++i) {
        IentropyData& d_baseline = baseline_data[i];
        IentropyData& d_test = test_data[i];
        REQUIRE(d_baseline.t == d_test.t);
        REQUIRE(d_baseline.qst == d_test.qst);
      }
    }
    else if (this->m_baseline_action == GENERATE) {
      for (Int i = 0; i < num_runs; ++i) {
        test_data[i].write(Base::m_ofile);
      }
    }
  } // run_bfb

  //----------------------------------------------------------------------------
  // Zero and slightly negative total water (e.g. unrepaired qv in the dCAPE
  // reference state) used to give 0*log(0) = NaN entropy. Check that entropy
  // stays finite and that invert_entropy still recovers the temperature.
  void run_nonpositive_humidity()
  {
    using Functions = typename UnitWrap::UnitTest<D>::Functions;
    const Real p_in = 1000, t_target = 285, tfg = 270;
    for (const Real qt_in : {Real(0), Real(-1e-6)}) {
      const Real s_in = Functions::entropy(t_target, p_in, qt_in);
      REQUIRE(std::isfinite(s_in));
      IentropyData d(s_in, p_in, qt_in, tfg, 0, 0);
      ientropy(d);
      REQUIRE(std::isfinite(d.t));
      REQUIRE(d.t == Approx(t_target).margin(0.01));
    }
  } // run_nonpositive_humidity

};

} // namespace unit_test
} // namespace zm
} // namespace scream

namespace {

TEST_CASE("ientropy_bfb", "[zm]")
{
  using TestStruct = scream::zm::unit_test::UnitWrap::UnitTest<scream::DefaultDevice>::TestIentropy;

  TestStruct t;
  t.run_bfb();
}

TEST_CASE("ientropy_nonpositive_humidity", "[zm]")
{
  using TestStruct = scream::zm::unit_test::UnitWrap::UnitTest<scream::DefaultDevice>::TestIentropy;

  TestStruct t;
  t.run_nonpositive_humidity();
}

} // empty namespace
