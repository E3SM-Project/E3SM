#include "catch2/catch.hpp"

#include "share/core/eamxx_types.hpp"
#include "physics/zm/zm_functions.hpp"
#include "physics/zm/tests/infra/zm_test_data.hpp"

#include "zm_unit_tests_common.hpp"

namespace scream {
namespace zm {
namespace unit_test {

template <typename D>
struct UnitWrap::UnitTest<D>::TestZmConvMcspTend : public UnitWrap::UnitTest<D>::Base {

  using ZMC = typename UnitWrap::UnitTest<D>::Functions::ZMC;

  void run_bfb()
  {
    auto engine = Base::get_engine();

    // Set up inputs
    ZmConvMcspTendData baseline_data[] = {
      //             pcols, ncol, pver, pverp, ztodt
      ZmConvMcspTendData(4,    4,   72,    73, 2.0),
      ZmConvMcspTendData(4,    4,   72,    73, 3.0),
      ZmConvMcspTendData(4,    4,   128,  129, 4.0),
      ZmConvMcspTendData(4,    4,   128,  129, 5.0),
    };

    static constexpr Int num_runs = sizeof(baseline_data) / sizeof(ZmConvMcspTendData);

    // Generate random input data
    // Alternatively, you can use the baseline_data constructors/initializer lists to hardcode data
    for (auto& d : baseline_data) {
      d.randomize(engine);
    }

    // Create copies of data for use by test. Needs to happen before read calls so that
    // inout data is in original state
    ZmConvMcspTendData test_data[] = {
      ZmConvMcspTendData(baseline_data[0]),
      ZmConvMcspTendData(baseline_data[1]),
      ZmConvMcspTendData(baseline_data[2]),
      ZmConvMcspTendData(baseline_data[3]),
    };

    // Read baseline data
    if (this->m_baseline_action == COMPARE) {
      for (auto& d : baseline_data) {
        d.read(Base::m_ifile);
      }
    }

    // Get data from test
    for (auto& d : test_data) {
      zm_conv_mcsp_tend(d);
    }

    // zm_conv_mcsp_test does a few sum reductions and we can't guarantee
    // order of operations consistency with fortran, so we need approx
    const auto margin = std::numeric_limits<Real>::epsilon() *
      (ekat::is_single_precision<Real>::value ? 1000 : 1);

    // Verify BFB results, all data should be in C layout
    if (SCREAM_BFB_TESTING && this->m_baseline_action == COMPARE) {
      for (Int i = 0; i < num_runs; ++i) {
        ZmConvMcspTendData& d_baseline = baseline_data[i];
        ZmConvMcspTendData& d_test = test_data[i];
        REQUIRE(d_baseline.total(d_baseline.ptend_s) == d_test.total(d_test.ptend_s));
        REQUIRE(d_baseline.total(d_baseline.ptend_s) == d_test.total(d_test.ptend_q));
        REQUIRE(d_baseline.total(d_baseline.ptend_s) == d_test.total(d_test.ptend_u));
        REQUIRE(d_baseline.total(d_baseline.ptend_s) == d_test.total(d_test.ptend_v));
        REQUIRE(d_baseline.total(d_baseline.ptend_s) == d_test.total(d_test.mcsp_ds_out));
        REQUIRE(d_baseline.total(d_baseline.ptend_s) == d_test.total(d_test.mcsp_dq_out));
        REQUIRE(d_baseline.total(d_baseline.ptend_s) == d_test.total(d_test.mcsp_du_out));
        REQUIRE(d_baseline.total(d_baseline.ptend_s) == d_test.total(d_test.mcsp_dv_out));
        for (Int k = 0; k < d_baseline.total(d_baseline.ptend_s); ++k) {
          // Momentum (u/v) fields use Approx() because the momentum tendency is
          // built from cos(), which is std::cos in C++ but bfb_cos in Fortran;
          // the two are not bit-for-bit. DSE (s) fields likewise use Approx().
          REQUIRE(d_baseline.ptend_s[k] == Approx(d_test.ptend_s[k]).margin(margin));
          REQUIRE(d_baseline.ptend_q[k] == d_test.ptend_q[k]);
          REQUIRE(d_baseline.ptend_u[k] == Approx(d_test.ptend_u[k]).margin(margin));
          REQUIRE(d_baseline.ptend_v[k] == Approx(d_test.ptend_v[k]).margin(margin));
          REQUIRE(d_baseline.mcsp_ds_out[k] == Approx(d_test.mcsp_ds_out[k]).margin(margin));
          REQUIRE(d_baseline.mcsp_dq_out[k] == d_test.mcsp_dq_out[k]);
          REQUIRE(d_baseline.mcsp_du_out[k] == Approx(d_test.mcsp_du_out[k]).margin(margin));
          REQUIRE(d_baseline.mcsp_dv_out[k] == Approx(d_test.mcsp_dv_out[k]).margin(margin));
        }
        REQUIRE(d_baseline.total(d_baseline.mcsp_freq) == d_test.total(d_test.mcsp_freq));
        REQUIRE(d_baseline.total(d_baseline.mcsp_freq) == d_test.total(d_test.mcsp_shear));
        REQUIRE(d_baseline.total(d_baseline.mcsp_freq) == d_test.total(d_test.zm_depth));
        for (Int k = 0; k < d_baseline.total(d_baseline.mcsp_freq); ++k) {
          REQUIRE(d_baseline.mcsp_freq[k] == d_test.mcsp_freq[k]);
          REQUIRE(d_baseline.mcsp_shear[k] == d_test.mcsp_shear[k]);
          REQUIRE(d_baseline.zm_depth[k] == d_test.zm_depth[k]);
        }
      }
    }
    else if (this->m_baseline_action == GENERATE) {
      for (Int i = 0; i < num_runs; ++i) {
        test_data[i].write(Base::m_ofile);
      }
    }
  } // run_bfb

  //----------------------------------------------------------------------------
  // Set up one deep convective column with net ZM heating and drying, shear in
  // the active MCSP range, and qv = q_sfc*(p/p_sfc)^q_exp. The ZM drying is
  // capped so the ZM-only state stays above the MCSP qv floor.
  static void setup_column(ZmConvMcspTendData& d, const Real q_sfc, const Real q_exp)
  {
    const Int pver = d.pver;
    const Real p_top = 1000, p_sfc = 1000e2;
    for (Int k = 0; k <= pver; ++k) {
      d.state_pint[k] = p_top + (p_sfc - p_top) * k / pver;
    }
    d.cldtop_klev[0] = -1;
    for (Int k = 0; k < pver; ++k) {
      d.state_pmid[k] = 0.5 * (d.state_pint[k] + d.state_pint[k+1]);
      d.state_pdel[k] = d.state_pint[k+1] - d.state_pint[k];
      if (d.cldtop_klev[0] < 0 && d.state_pmid[k] > 150e2) d.cldtop_klev[0] = k;
      d.state_q[k] = q_sfc * std::pow(d.state_pmid[k] / p_sfc, q_exp);
      d.state_s[k] = 3e5;
      d.state_u[k] = 30 * (1 - d.state_pmid[k] / p_sfc); // ~12 m/s shear between 600 hPa and the surface
      d.state_v[k] = 0;
      d.ptend_s[k] = 0;
      d.ptend_q[k] = 0;
      d.ptend_u[k] = 0;
      d.ptend_v[k] = 0;
    }
    for (Int k = 0; k < pver; ++k) {
      const bool in_cloud = (k >= d.cldtop_klev[0]);
      d.ptend_zm_s[k] = in_cloud ? 0.05 : 0; // ~4 K/day heating [J/kg/s]
      // drying of ~1e-7 kg/kg/s but never more than half of the vapor in a step
      d.ptend_zm_q[k] = in_cloud ? -std::min(Real(1e-7), Real(0.5) * d.state_q[k] / d.ztodt) : 0;
    }
  }

  void run_q_limiter()
  {
    const Int pver = 72, pverp = 73;
    const Real ztodt = 1800;
    const Real q_coeff = 0.3;
    const Real tol = std::numeric_limits<Real>::epsilon() * 100;

    //--------------------------------------------------------------------------
    // dry upper troposphere: the cap must be hit, qv must stay above the
    // floor, and the column integral of the MCSP qv tendency must stay zero
    {
      ZmConvMcspTendData d(1, 1, pver, pverp, ztodt);
      setup_column(d, 0.018, 6);
      zm_conv_mcsp_tend(d, q_coeff);

      REQUIRE(d.mcsp_freq[0] == 1);
      bool capped = false;
      Real dq_sum = 0, dq_abs_sum = 0;
      for (Int k = d.cldtop_klev[0]; k < pver; ++k) {
        const Real q_zm  = d.state_q[k] + ztodt * d.ptend_zm_q[k];
        const Real q_new = q_zm + ztodt * d.mcsp_dq_out[k];
        if (q_zm >= ZMC::MCSP_q_floor) {
          REQUIRE(q_new >= ZMC::MCSP_q_floor - tol * q_zm);
        }
        if (d.mcsp_dq_out[k] < 0 && std::abs(q_new - ZMC::MCSP_q_floor) <= tol * q_zm) capped = true;
        REQUIRE(d.ptend_q[k] == d.mcsp_dq_out[k]);
        dq_sum     += d.mcsp_dq_out[k] * d.state_pdel[k];
        dq_abs_sum += std::abs(d.mcsp_dq_out[k]) * d.state_pdel[k];
      }
      REQUIRE(capped);
      REQUIRE(std::abs(dq_sum) <= tol * dq_abs_sum);
    }

    //--------------------------------------------------------------------------
    // moist columns that never hit the cap: the MCSP qv tendency does not
    // depend on qv, so two different moist profiles must match exactly
    {
      ZmConvMcspTendData d1(1, 1, pver, pverp, ztodt);
      ZmConvMcspTendData d2(1, 1, pver, pverp, ztodt);
      setup_column(d1, 0.02, 0);
      setup_column(d2, 0.03, 0);
      zm_conv_mcsp_tend(d1, q_coeff);
      zm_conv_mcsp_tend(d2, q_coeff);
      bool any_dq = false;
      for (Int k = 0; k < pver; ++k) {
        REQUIRE(d1.mcsp_dq_out[k] == d2.mcsp_dq_out[k]);
        if (d1.mcsp_dq_out[k] != 0) any_dq = true;
      }
      REQUIRE(any_dq);
    }
  } // run_q_limiter

};

} // namespace unit_test
} // namespace zm
} // namespace scream

namespace {

TEST_CASE("zm_conv_mcsp_tend_bfb", "[zm]")
{
  using TestStruct = scream::zm::unit_test::UnitWrap::UnitTest<scream::DefaultDevice>::TestZmConvMcspTend;

  TestStruct t;
  t.run_bfb();
}

TEST_CASE("zm_conv_mcsp_tend_q_limiter", "[zm]")
{
  using TestStruct = scream::zm::unit_test::UnitWrap::UnitTest<scream::DefaultDevice>::TestZmConvMcspTend;

  TestStruct t;
  t.run_q_limiter();
}

} // empty namespace
