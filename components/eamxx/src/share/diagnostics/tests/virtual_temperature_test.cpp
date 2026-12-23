#include "catch2/catch.hpp"

#include "share/grid/point_grid.hpp"
#include "share/diagnostics/register_diagnostics.hpp"

#include "share/physics/physics_constants.hpp"

#include "share/core/eamxx_setup_random_test.hpp"
#include "share/physics/eamxx_common_physics_functions.hpp"
#include "share/field/field_utils.hpp"
#include "share/physics/eamxx_water_loading.hpp"

#include <ekat_pack.hpp>
#include <ekat_team_policy_utils.hpp>
#include <ekat_view_utils.hpp>

#include <iomanip>

namespace scream {


//-----------------------------------------------------------------------------------------------//
template<typename DeviceT>
void run(std::mt19937_64& engine)
{
  using PF         = scream::PhysicsFunctions<DeviceT>;
  using KT         = ekat::KokkosTypes<DeviceT>;
  using ExecSpace  = typename KT::ExeSpace;
  using MemberType = typename KT::MemberType;
  using TPF        = ekat::TeamPolicyFactory<ExecSpace>;

  const int packsize = SCREAM_PACK_SIZE;

  // A world comm
  ekat::Comm comm(MPI_COMM_WORLD);

  // Create a grids manager - single column for these tests
  const int ncols = 1;
  const int nlevs = packsize*2 + 1; // Number of levels to use for tests, make sure the last pack can also have some empty slots (packsize>1).
  auto grid = create_point_grid("physics",ncols,nlevs,comm);

  // Kokkos Policy
  auto policy = TPF::get_default_team_policy(ncols, nlevs);

  // Construct random input data
  using RPDF = std::uniform_real_distribution<Real>;
  RPDF pdf_qv(1e-6,1e-3),
       pdf_temp(200.0,400.0);

  // A time stamp
  util::TimeStamp t0 ({2022,1,1},{0,0,0});

  // Construct the Diagnostic
  ekat::ParameterList params;
  register_diagnostics();
  auto& diag_factory = DiagnosticFactory::instance();
  // Count qc as condensate (as with water loading), so that the dry-air mass
  // fraction is q_dry = 1 - qv - qc, rather than 1 - qv
  set_water_loading_condensates({"qc"});
  auto diag = diag_factory.create("VirtualTemperature",comm,params, grid);
  // Set the required fields for the diagnostic.
  std::map<std::string,Field> input_fields;
  {
    using namespace ShortFieldTagsNames;
    using namespace ekat::units;
    auto scalar3d = grid->get_3d_scalar_layout(LEV);
    for (const auto& fname : diag->get_input_fields_names()) {
      FieldIdentifier fid(fname, scalar3d, Pa, grid->name());
      Field f(fid);
      f.allocate_view();
      f.get_header().get_tracking().update_time_stamp(t0);
      diag->set_input_field(f);
      input_fields.emplace(fname, f);
    }
  }

  // Initialize the diagnostic
  diag->initialize();

  // Run tests, without and with condensate in the dry mass
  for (const bool condensate : {false, true}) {
    // Construct random data to use for test
    // Get views of input data and set to random values
    const auto& T_mid_f = input_fields["T_mid"];
    const auto& T_mid_v = T_mid_f.get_view<Real**>();
    const auto& qv_mid_f = input_fields["qv"];
    const auto& qv_mid_v = qv_mid_f.get_view<Real**>();
    const auto& qc_mid_f = input_fields["qc"];
    const auto& qc_mid_v = qc_mid_f.get_view<Real**>();
    for (int icol=0;icol<ncols;icol++) {
      const auto& T_sub = ekat::subview(T_mid_v,icol);
      const auto& qv_sub = ekat::subview(qv_mid_v,icol);
      ekat::genRandArray(T_sub,  engine, pdf_temp);
      ekat::genRandArray(qv_sub, engine, pdf_qv);
    }
    // qc=0 if there is no condensate
    qc_mid_f.deep_copy(0);
    if (condensate) {
      for (int icol=0;icol<ncols;icol++) {
        const auto& qc_sub = ekat::subview(qc_mid_v,icol);
        ekat::genRandArray(qc_sub, engine, pdf_qv);
      }
    }

    // Run diagnostic and compare with manual calculation. The second pass needs a new
    // time stamp, or the diagnostic returns its stored result without recomputing
    diag->compute(condensate ? t0+1 : t0);
    const auto& diag_out = diag->get();
    Field virtualT_f = diag_out.clone();
    virtualT_f.deep_copy(0);
    const auto& virtualT_v = virtualT_f.get_view<Real**>();
    // Use the same helpers as the diagnostic, so that the results match exactly.
    // The formula itself is tested in common_physics_functions_tests.cpp
    Field q_dry_f;
    compute_q_dry(q_dry_f,qv_mid_f,std::vector<Field>{qc_mid_f});
    const auto& q_dry_v = q_dry_f.get_view<const Real**>();
    Kokkos::parallel_for("", policy, KOKKOS_LAMBDA(const MemberType& team) {
      const int icol = team.league_rank();
      Kokkos::parallel_for(Kokkos::TeamVectorRange(team,nlevs), [&] (const Int& ilev) {
        virtualT_v(icol,ilev) = PF::calculate_virtual_temperature(T_mid_v(icol,ilev),q_dry_v(icol,ilev),qv_mid_v(icol,ilev));
      });
      team.team_barrier();
    });
    Kokkos::fence();
    REQUIRE(views_are_equal(diag_out,virtualT_f));

    // With condensate, the result differs from the qv-only virtual temperature
    if (condensate) {
      Field virtualT_qv_f = diag_out.clone();
      const auto& virtualT_qv_v = virtualT_qv_f.get_view<Real**>();
      Kokkos::parallel_for("", policy, KOKKOS_LAMBDA(const MemberType& team) {
        const int icol = team.league_rank();
        Kokkos::parallel_for(Kokkos::TeamVectorRange(team,nlevs), [&] (const Int& ilev) {
          virtualT_qv_v(icol,ilev) = PF::calculate_virtual_temperature(T_mid_v(icol,ilev),qv_mid_v(icol,ilev));
        });
      });
      Kokkos::fence();
      REQUIRE(not views_are_equal(diag_out,virtualT_qv_f));
    }
  }
  set_water_loading_condensates({});
 
} // run()

TEST_CASE("virtual_temperature_test", "virtual_temperature_test]"){
  // Run tests for both Real and Pack, and for (potentially) different pack sizes
  using scream::Real;
  using Device = scream::DefaultDevice;

  constexpr int num_runs = 5;

  auto engine = scream::setup_random_test();

  printf(" -> Number of randomized runs: %d\n\n", num_runs);

  printf(" -> Testing Pack<Real,%d> scalar type...",SCREAM_PACK_SIZE);
  for (int irun=0; irun<num_runs; ++irun) {
    run<Device>(engine);
  }
  printf("ok!\n");

  printf("\n");

} // TEST_CASE

} // namespace
