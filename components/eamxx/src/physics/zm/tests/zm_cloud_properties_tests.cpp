#include "catch2/catch.hpp"

#include "share/core/eamxx_types.hpp"
#include "physics/zm/zm_functions.hpp"
#include "physics/zm/tests/infra/zm_test_data.hpp"

#include "zm_unit_tests_common.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace scream {
namespace zm {
namespace unit_test {

template <typename D>
struct UnitWrap::UnitTest<D>::TestZmCloudProperties : public UnitWrap::UnitTest<D>::Base {

  void run_bfb()
  {
    auto engine = Base::get_engine();

    // Set up inputs
    ZmCloudPropertiesData baseline_data[] = {
      //                    pcols, ncol, pver, pverp, msg, limcnv
      ZmCloudPropertiesData(    4,    4,   72,    73,  10,  40),
      ZmCloudPropertiesData(    4,    4,   72,    73,  20,  50),
      ZmCloudPropertiesData(    4,    4,  128,   129,  30,  60),
      ZmCloudPropertiesData(    4,    4,  128,   129,  40,  70),
    };

    static constexpr Int num_runs = sizeof(baseline_data) / sizeof(ZmCloudPropertiesData);

    // Generate random input data
    // Alternatively, you can use the baseline_data constructors/initializer lists to hardcode data
    for (auto& d : baseline_data) {
      d.randomize(engine);
    }

    // Create copies of data for use by test. Needs to happen before read calls so that
    // inout data is in original state
    ZmCloudPropertiesData test_data[] = {
      ZmCloudPropertiesData(baseline_data[0]),
      ZmCloudPropertiesData(baseline_data[1]),
      ZmCloudPropertiesData(baseline_data[2]),
      ZmCloudPropertiesData(baseline_data[3]),
    };

    // Read baseline data
    if (this->m_baseline_action == COMPARE) {
      for (auto& d : baseline_data) {
        d.read(Base::m_ifile);
      }
    }

    // Get data from test
    for (auto& d : test_data) {
      zm_cloud_properties(d);
    }

    const auto margin = std::numeric_limits<Real>::epsilon() *
      (ekat::is_single_precision<Real>::value ? 1000 : 1);

    // Verify BFB results, all data should be in C layout
    if (SCREAM_BFB_TESTING && this->m_baseline_action == COMPARE) {
      for (Int i = 0; i < num_runs; ++i) {
        ZmCloudPropertiesData& d_baseline = baseline_data[i];
        ZmCloudPropertiesData& d_test = test_data[i];
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.mflx_up));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.entr_up));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.detr_up));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.mflx_dn));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.entr_dn));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.mflx_net));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.s_upd));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.q_upd));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.ql));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.s_dnd));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.q_dnd));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.qst));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.cu));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.evp));
        REQUIRE(d_baseline.total(d_baseline.mflx_up) == d_test.total(d_test.rprd));
        for (Int k = 0; k < d_baseline.total(d_baseline.mflx_up); ++k) {
          REQUIRE(d_baseline.mflx_up[k] == Approx(d_test.mflx_up[k]).margin(margin));
          REQUIRE(d_baseline.entr_up[k] == Approx(d_test.entr_up[k]).margin(margin));
          REQUIRE(d_baseline.detr_up[k] == Approx(d_test.detr_up[k]).margin(margin));
          REQUIRE(d_baseline.mflx_dn[k] == Approx(d_test.mflx_dn[k]).margin(margin));
          REQUIRE(d_baseline.entr_dn[k] == Approx(d_test.entr_dn[k]).margin(margin));
          REQUIRE(d_baseline.mflx_net[k] == Approx(d_test.mflx_net[k]).margin(margin));
          REQUIRE(d_baseline.s_upd[k] == Approx(d_test.s_upd[k]).margin(margin));
          REQUIRE(d_baseline.q_upd[k] == Approx(d_test.q_upd[k]).margin(margin));
          REQUIRE(d_baseline.ql[k] == Approx(d_test.ql[k]).margin(margin));
          REQUIRE(d_baseline.s_dnd[k] == Approx(d_test.s_dnd[k]).margin(margin));
          REQUIRE(d_baseline.q_dnd[k] == Approx(d_test.q_dnd[k]).margin(margin));
          REQUIRE(d_baseline.qst[k] == Approx(d_test.qst[k]).margin(margin));
          REQUIRE(d_baseline.cu[k] == Approx(d_test.cu[k]).margin(margin));
          REQUIRE(d_baseline.evp[k] == Approx(d_test.evp[k]).margin(margin));
          REQUIRE(d_baseline.rprd[k] == Approx(d_test.rprd[k]).margin(margin));
        }
        REQUIRE(d_baseline.total(d_baseline.pflx) == d_test.total(d_test.pflx));
        for (Int k = 0; k < d_baseline.total(d_baseline.pflx); ++k) {
          REQUIRE(d_baseline.pflx[k] == Approx(d_test.pflx[k]).margin(margin));
        }
        REQUIRE(d_baseline.total(d_baseline.cldtop_klev) == d_test.total(d_test.cldtop_klev));
        REQUIRE(d_baseline.total(d_baseline.cldtop_klev) == d_test.total(d_test.jlcl));
        REQUIRE(d_baseline.total(d_baseline.cldtop_klev) == d_test.total(d_test.j0));
        REQUIRE(d_baseline.total(d_baseline.cldtop_klev) == d_test.total(d_test.jd));
        for (Int k = 0; k < d_baseline.total(d_baseline.cldtop_klev); ++k) {
          REQUIRE(d_baseline.cldtop_klev[k] == d_test.cldtop_klev[k]);
          REQUIRE(d_baseline.jlcl[k] == d_test.jlcl[k]);
          REQUIRE(d_baseline.j0[k] == d_test.j0[k]);
          REQUIRE(d_baseline.jd[k] == d_test.jd[k]);
        }
      }
    }
    else if (this->m_baseline_action == GENERATE) {
      for (Int i = 0; i < num_runs; ++i) {
        test_data[i].write(Base::m_ofile);
      }
    }
  } // run_bfb

  // Property test for the turbulent entrainment/detrainment offsets
  // (frac_turb_entr, frac_turb_detr). This is deliberately NOT a "bfb" test:
  // it compares a baseline run (both 0) against runs with positive offsets on
  // identical inputs and checks the invariants the offsets must satisfy,
  // rather than comparing against a stored Fortran baseline. Equal offsets,
  // detrainment only and entrainment only are all exercised.
  void run_property()
  {
    // Positive turbulent rates [1/m], comparable in magnitude to the dynamic
    // entrainment parameter dmpdz and large enough to exercise the positivity
    // cap that bounds the added detrainment.
    const Real frac = 1e-3;
    run_property_case(frac, frac);
    run_property_case(0,    frac);
    run_property_case(frac, 0);
  }

  void run_property_case(const Real frac_turb_entr, const Real frac_turb_detr)
  {
    auto engine = Base::get_engine();

    ZmCloudPropertiesData base_data[] = {
      //                    pcols, ncol, pver, pverp, msg, limcnv
      ZmCloudPropertiesData(    4,    4,   72,    73,  10,  40),
      ZmCloudPropertiesData(    4,    4,   72,    73,  20,  50),
      ZmCloudPropertiesData(    4,    4,  128,   129,  30,  60),
      ZmCloudPropertiesData(    4,    4,  128,   129,  40,  70),
    };
    static constexpr Int num_runs = sizeof(base_data) / sizeof(ZmCloudPropertiesData);

    for (auto& d : base_data) {
      d.randomize(engine);
    }

    // Copies run with the turbulent mixing enabled. The copy constructor does
    // not carry the turbulent knobs (they are not PTD_STD_DEF scalars), so they
    // must be set explicitly here after the copy.
    ZmCloudPropertiesData mix_data[] = {
      ZmCloudPropertiesData(base_data[0]),
      ZmCloudPropertiesData(base_data[1]),
      ZmCloudPropertiesData(base_data[2]),
      ZmCloudPropertiesData(base_data[3]),
    };
    for (auto& d : mix_data) {
      d.frac_turb_entr = frac_turb_entr;
      d.frac_turb_detr = frac_turb_detr;
    }

    for (auto& d : base_data) { zm_cloud_properties(d); }
    for (auto& d : mix_data)  { zm_cloud_properties(d); }

    const auto margin = std::numeric_limits<Real>::epsilon() *
      (ekat::is_single_precision<Real>::value ? 10000 : 100);

    for (Int i = 0; i < num_runs; ++i) {
      ZmCloudPropertiesData& m = mix_data[i];
      const Int pver  = m.pver;
      const Int pverp = m.pverp;
      const Int pcols = m.pcols;

      for (Int c = 0; c < pcols; ++c) {
        for (Int k = 0; k < pver; ++k) {
          const Int idx = c*pver + k;

          // (1) Nonnegative updraft condensate: the positivity cap must keep
          //     the enhanced detrainment from driving liquid water negative.
          REQUIRE(m.ql[idx] >= -margin);

          // (1b) Turbulent detrainment exports updraft properties through an
          //      implicit (relaxation) form in the h, s and q budgets, which
          //      must stay finite and leave the condensation rate nonnegative.
          REQUIRE(std::isfinite(m.s_upd[idx]));
          REQUIRE(std::isfinite(m.q_upd[idx]));
          REQUIRE(std::isfinite(m.cu[idx]));
          REQUIRE(m.cu[idx] >= 0);

          // (1c) The updraft mass flux stays nonnegative, also when the
          //      turbulent detrainment exceeds the turbulent entrainment.
          REQUIRE(m.mflx_up[idx] >= -margin);

          // (2) Mass-flux divergence identity (E-D)*dz == dMflx: with unequal
          //     offsets the mass flux is rebuilt from the total rates, so the
          //     identity must still hold exactly.
          if (k < pver - 1) {
            const Int zidx = c*pverp + k;
            const Real dz  = m.z_int[zidx] - m.z_int[zidx+1];
            const Real lhs = (m.entr_up[idx] - m.detr_up[idx]) * dz;
            const Real rhs =  m.mflx_up[idx] - m.mflx_up[idx+1];
            REQUIRE(lhs == Approx(rhs).margin(margin));
          }
        }
      }
    }

    // (3) The offset must actually change the solution. The randomized
    //     columns above are not physically consistent soundings, so a plume
    //     there may terminate right above cloud base and leave no level that
    //     received turbulent mixing. Use a deterministic, conditionally
    //     unstable tropical sounding instead, where the plume is guaranteed to
    //     survive well above cloud base.
    run_sounding_effect(frac_turb_entr, frac_turb_detr, margin);
  } // run_property_case

  // Fill every column of d with the same idealized tropical sounding:
  // uniform layers up to 20 km, a 6.5 K/km lapse rate to a 15 km tropopause,
  // a moist boundary layer (RH=0.85 below 1.5 km) under a drier free
  // troposphere (RH=0.5), launched from the lowest model level.
  static void fill_sounding(ZmCloudPropertiesData& d)
  {
    using PC = scream::physics::Constants<Real>;
    const Real grav  = PC::gravit.value;
    const Real cpair = PC::Cpair.value;
    const Real rdair = PC::Rair.value;
    const Real ztop  = 20000;
    const Int  pver  = d.pver;
    const Int  pverp = d.pverp;
    const Real dzl   = ztop / pver;

    auto temp_at = [] (const Real z) {
      return z < 15000 ? Real(300) - Real(6.5e-3)*z : Real(202.5);
    };

    for (Int c = 0; c < d.pcols; ++c) {
      for (Int k = 0; k < pverp; ++k) {
        d.z_int[c*pverp + k] = ztop - k*dzl;
      }
      // Hydrostatic pressure, integrated upward from 1000 mb at the surface
      Real p_sfc_side = 1000;
      Real z_prev     = 0;
      for (Int k = pver - 1; k >= 0; --k) {
        const Int  idx = c*pver + k;
        const Real z   = (d.z_int[c*pverp + k] + d.z_int[c*pverp + k + 1]) / 2;
        const Real t   = temp_at(z);
        const Real tbar = (temp_at(z_prev) + t) / 2;
        const Real p   = p_sfc_side * std::exp(-grav*(z - z_prev)/(rdair*tbar));
        // Tetens saturation vapor pressure [mb]
        const Real es  = Real(6.112) * std::exp(Real(17.67)*(t - Real(273.15))/(t - Real(29.65)));
        const Real qs  = Real(0.622) * es / (p - es);
        const Real rh  = z < 1500 ? Real(0.85) : Real(0.5);
        d.z_mid[idx] = z;
        d.p_mid[idx] = p;
        d.t_mid[idx] = t;
        d.q_mid[idx] = std::max(Real(1e-6), rh*qs);
        d.s_mid[idx] = t + grav*z/cpair;
        p_sfc_side = p;
        z_prev     = z;
      }
      for (Int k = 0; k < pver; ++k) {
        const Int idx = c*pver + k;
        d.s_int[idx] = (k == 0) ? d.s_mid[idx] : (d.s_mid[idx-1] + d.s_mid[idx]) / 2;
      }
      d.landfrac[c] = 0;
      d.tpert_g[c]  = 0;
      d.jb[c]       = pver - 1;
      // Launch the cloud-top search at ~13 km
      d.lel[c]      = static_cast<Int>((ztop - 13000) / dzl);
    }
  }

  void run_sounding_effect(const Real frac_turb_entr, const Real frac_turb_detr,
                           const Real margin)
  {
    //                         pcols, ncol, pver, pverp, msg, limcnv
    ZmCloudPropertiesData base(    1,    1,   72,    73,   0,    5);
    fill_sounding(base);
    ZmCloudPropertiesData mix(base);
    mix.frac_turb_entr = frac_turb_entr;
    mix.frac_turb_detr = frac_turb_detr;

    zm_cloud_properties(base);
    zm_cloud_properties(mix);

    const Int jb   = mix.jb[0];
    const Int jt   = mix.cldtop_klev[0];

    // The plume must survive at least a few levels above cloud base,
    // otherwise this check would be vacuous.
    REQUIRE(jt < jb - 2);

    const Real tol = 1e3*margin;
    Real max_diff = 0;
    for (Int k = jt + 1; k < jb; ++k) {
      REQUIRE(mix.mflx_up[k] > 0);
      REQUIRE(mix.ql[k] >= -margin);
      max_diff = std::max(max_diff, std::abs(mix.entr_up[k] - base.entr_up[k]));
      max_diff = std::max(max_diff, std::abs(mix.detr_up[k] - base.detr_up[k]));

      // Net turbulent detrainment can only reduce the mass flux relative to
      // the dynamic profile, and net turbulent entrainment can only increase
      // it. Compare where both plumes are still active.
      if (base.mflx_up[k] > 0) {
        if (frac_turb_detr > frac_turb_entr) REQUIRE(mix.mflx_up[k] <= base.mflx_up[k]*(1 + tol));
        if (frac_turb_entr > frac_turb_detr) REQUIRE(mix.mflx_up[k] >= base.mflx_up[k]*(1 - tol));
      }
    }
    REQUIRE(max_diff > 0);
  }

  //----------------------------------------------------------------------------
  // The updraft starts from s_mid(jb) + tiedke_add + tpert_fac*tpert_g. With
  // the default tpert_fac a PBL perturbation must change the updraft, and with
  // tpert_fac = 0 it must have no effect at all. (Whether tpert_g is zero for
  // plumes launched above the PBL is decided by calc_pbl_tpert, tested with
  // compute_dilute_parcel.)
  void run_tpert()
  {
    for (const Real tpert_fac : {Real(-1), Real(0)}) {
      //                         pcols, ncol, pver, pverp, msg, limcnv
      ZmCloudPropertiesData base(    1,    1,   72,    73,   0,    5);
      fill_sounding(base);
      ZmCloudPropertiesData pert(base);
      base.tpert_fac = tpert_fac;
      pert.tpert_fac = tpert_fac;
      pert.tpert_g[0] = 1;

      zm_cloud_properties(base);
      zm_cloud_properties(pert);

      bool any_diff = false;
      for (Int k = 0; k < base.pver; ++k) {
        if (pert.s_upd[k]   != base.s_upd[k] ||
            pert.q_upd[k]   != base.q_upd[k] ||
            pert.mflx_up[k] != base.mflx_up[k]) any_diff = true;
      }
      if (tpert_fac == 0) {
        REQUIRE(!any_diff);
        REQUIRE(pert.cldtop_klev[0] == base.cldtop_klev[0]);
      } else {
        REQUIRE(any_diff);
      }
    }
  } // run_tpert

};

} // namespace unit_test
} // namespace zm
} // namespace scream

namespace {

TEST_CASE("zm_cloud_properties_bfb", "[zm]")
{
  using TestStruct = scream::zm::unit_test::UnitWrap::UnitTest<scream::DefaultDevice>::TestZmCloudProperties;

  TestStruct t;
  t.run_bfb();
}

TEST_CASE("zm_cloud_properties_turb_mix", "[zm]")
{
  using TestStruct = scream::zm::unit_test::UnitWrap::UnitTest<scream::DefaultDevice>::TestZmCloudProperties;

  TestStruct t;
  t.run_property();
}

TEST_CASE("zm_cloud_properties_tpert", "[zm]")
{
  using TestStruct = scream::zm::unit_test::UnitWrap::UnitTest<scream::DefaultDevice>::TestZmCloudProperties;

  TestStruct t;
  t.run_tpert();
}

} // empty namespace
