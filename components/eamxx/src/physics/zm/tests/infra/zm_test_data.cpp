#include "zm_test_data.hpp"
#include "zm_functions.hpp"

#include <ekat_pack_kokkos.hpp>
#include <ekat_subview_utils.hpp>

#include <random>

using scream::Real;
using scream::Int;

namespace scream {
namespace zm {

using ZMF = Functions<Real, DefaultDevice>;
using ZMC = typename ZMF::ZMC;

using ExeSpace   = typename ZMF::KT::ExeSpace;
using MemberType = typename ZMF::KT::MemberType;

using view0dr_d = ZMF::view_0d<Real>;
using view0di_d = ZMF::view_0d<Int>;
using view1di_d = ZMF::view_1d<Int>;
using view1db_d = ZMF::view_1d<bool>;
using view1dr_d = ZMF::view_1d<Real>;
using view2dr_d = ZMF::view_2d<Real>;
using view3dr_d = ZMF::view_3d<Real>;

using WSM = typename ZMF::WorkspaceManager;

namespace {

// Wrapper around zm_opts_init for cxx
void zm_opts_init()
{
  ZMF::zm_opts_init();
}

void zm_finalize_cxx()
{
  ZMF::zm_finalize();
}

}

void ientropy(IentropyData& d)
{
  zm_opts_init();

  // create device views and copy
  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(1, 1);

  // unpack data scalars because we do not want the lambda to capture d
  const Real p = d.p;
  const Real qt = d.qt;
  const Real s = d.s;
  const Real tfg = d.tfg;
  view0dr_d qst_d("qst_d");
  view0dr_d t_d("t_d");
  auto qst_h = Kokkos::create_mirror_view(qst_d);
  auto t_h   = Kokkos::create_mirror_view(t_d);

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    ZMF::invert_entropy(
      team,
      s,
      p,
      qt,
      tfg,
      t_d(),
      qst_d());
  });

  // Get outputs back, start with scalars
  Kokkos::deep_copy(qst_h, qst_d);
  d.qst = qst_h();
  Kokkos::deep_copy(t_h, t_d);
  d.t = t_h();

  zm_finalize_cxx();
}

void entropy(EntropyData& d)
{
  zm_opts_init();

  // create device views and copy
  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(1, 1);

  // unpack data scalars because we do not want the lambda to capture d
  const Real p = d.p;
  const Real qtot = d.qtot;
  const Real tk = d.tk;
  view0dr_d entropy_d("entropy_d");
  auto entropy_h = Kokkos::create_mirror_view(entropy_d);

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType&) {
    entropy_d() = ZMF::entropy(
      tk,
      p,
      qtot);
  });

  // Get outputs back, start with scalars
  Kokkos::deep_copy(entropy_h, entropy_d);
  d.entropy = entropy_h();

  zm_finalize_cxx();
}

void zm_transport_tracer(ZmTransportTracerData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view2dr_d> vec2dr_in(7);
  ekat::host_to_device({d.dp, d.dpdry, d.du, d.ed, d.eu, d.md, d.mu}, d.pcols, d.pver, vec2dr_in);

  std::vector<view3dr_d> vec3dr_in(3);
  ekat::host_to_device({d.dqdt, d.fracis, d.q}, d.pcols, d.pver, d.ncnst, vec3dr_in);

  std::vector<view1di_d> vec1di_in(3);
  ekat::host_to_device({d.ideep, d.cldtop_klev, d.mx}, d.pcols, vec1di_in);

  std::vector<view1db_d> vec1db_in(1);
  ekat::host_to_device({d.doconvtran}, d.ncnst, vec1db_in);

  view2dr_d
    dp_d(vec2dr_in[0]),
    dpdry_d(vec2dr_in[1]),
    du_d(vec2dr_in[2]),
    ed_d(vec2dr_in[3]),
    eu_d(vec2dr_in[4]),
    md_d(vec2dr_in[5]),
    mu_d(vec2dr_in[6]);

  view3dr_d
    dqdt_d(vec3dr_in[0]),
    fracis_d(vec3dr_in[1]),
    q_d(vec3dr_in[2]);

  view1di_d
    ideep_d(vec1di_in[0]),
    cldtop_klev_d(vec1di_in[1]),
    mx_d(vec1di_in[2]);

  view1db_d
    doconvtran_d(vec1db_in[0]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);

  WSM wsm(d.pver * d.ncnst, 10, policy);
  ZMF::ZmRuntimeOpt init_cp = ZMF::s_zm_opts;

  // unpack data scalars because we do not want the lambda to capture d
  const Real dt = d.dt;
  const Int ncnst = d.ncnst;
  const Int pver = d.pver;

  // Find min top and bottom
  assert(d.il1g == 0 && d.il2g == d.pcols-1);
  Int ktm, kbm;
  Kokkos::RangePolicy<ExeSpace> rpolicy(0, d.pcols);
  Kokkos::parallel_reduce("FindMinJt", rpolicy, KOKKOS_LAMBDA(const int i, Int& update) {
    if (cldtop_klev_d(i) < update) {
      update = cldtop_klev_d(i);
    }
  }, Kokkos::Min<Int>(ktm));

  Kokkos::parallel_reduce("FindMinMx", rpolicy, KOKKOS_LAMBDA(const int i, Int& update) {
    if (mx_d(i) < update) {
      update = mx_d(i);
    }
  }, Kokkos::Min<Int>(kbm));

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto q_c = ekat::subview(q_d, i);
    const auto mu_c = ekat::subview(mu_d, i);
    const auto md_c = ekat::subview(md_d, i);
    const auto du_c = ekat::subview(du_d, i);
    const auto eu_c = ekat::subview(eu_d, i);
    const auto ed_c = ekat::subview(ed_d, i);
    const auto dp_c = ekat::subview(dp_d, i);
    const auto fracis_c = ekat::subview(fracis_d, i);
    const auto dqdt_c = ekat::subview(dqdt_d, i);
    const auto dpdry_c = ekat::subview(dpdry_d, i);

    ZMF::zm_transport_tracer(
      team,
      wsm.get_workspace(team),
      init_cp,
      pver,
      doconvtran_d,
      q_c,
      ncnst,
      mu_c,
      md_c,
      du_c,
      eu_c,
      ed_c,
      dp_c,
      cldtop_klev_d(i),
      mx_d(i),
      ktm,
      kbm,
      fracis_c,
      dpdry_c,
      dt,
      dqdt_c);
  });

  // Now get arrays
  std::vector<view3dr_d> vec3dr_out = {dqdt_d};
  ekat::device_to_host({d.dqdt}, d.pcols, d.pver, d.ncnst, vec3dr_out);

  zm_finalize_cxx();
}

void zm_transport_momentum(ZmTransportMomentumData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view2dr_d> vec2dr_in(7);
  ekat::host_to_device({d.dp, d.du, d.ed, d.eu, d.md, d.mu, d.seten}, d.pcols, d.pver, vec2dr_in);

  std::vector<view3dr_d> vec3dr_in(6);
  ekat::host_to_device({d.icwd, d.icwu, d.pgdall, d.pguall, d.wind_in, d.wind_tend}, d.pcols, d.pver, d.nwind, vec3dr_in);

  std::vector<view1di_d> vec1di_in(2);
  ekat::host_to_device({d.cldtop_klev, d.mx}, d.pcols, vec1di_in);

  view2dr_d
    dp_d(vec2dr_in[0]),
    du_d(vec2dr_in[1]),
    ed_d(vec2dr_in[2]),
    eu_d(vec2dr_in[3]),
    md_d(vec2dr_in[4]),
    mu_d(vec2dr_in[5]),
    seten_d(vec2dr_in[6]);

  view3dr_d
    // unused diagnostics - commented out but kept for easy restoration
    // icwd_d(vec3dr_in[0]),
    // icwu_d(vec3dr_in[1]),
    // pgdall_d(vec3dr_in[2]),
    // pguall_d(vec3dr_in[3]),
    wind_in_d(vec3dr_in[4]),
    wind_tend_d(vec3dr_in[5]);

  view1di_d
    cldtop_klev_d(vec1di_in[0]),
    mx_d(vec1di_in[1]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);

  WSM wsm(d.pverp * d.nwind, 11, policy);

  // unpack data scalars because we do not want the lambda to capture d
  const Real dt = d.dt;
  const Int nwind = d.nwind;
  const Int pver = d.pver;
  const Int pverp = d.pverp;

  // Find min top and bottom
  assert(d.pverp == d.pver + 1);
  assert(d.il1g == 0 && d.il2g == d.pcols-1);
  Int ktm, kbm;
  Kokkos::RangePolicy<ExeSpace> rpolicy(0, d.pcols);
  Kokkos::parallel_reduce("FindMinJt", rpolicy, KOKKOS_LAMBDA(const int i, Int& update) {
    if (cldtop_klev_d(i) < update) {
      update = cldtop_klev_d(i);
    }
  }, Kokkos::Min<Int>(ktm));

  Kokkos::parallel_reduce("FindMinMx", rpolicy, KOKKOS_LAMBDA(const int i, Int& update) {
    if (mx_d(i) < update) {
      update = mx_d(i);
    }
  }, Kokkos::Min<Int>(kbm));

  // The C++ routine works with per-column wind arrays in (nwind, pver) layout
  // (matching the horiz_winds field), while the host/Fortran BFB data uses the
  // legacy (pcols, pver, nwind) layout. Transpose into (pcols, nwind, pver)
  // arrays here, run, then transpose the results back below.
  view3dr_d wind_mid_t_d ("wind_mid_t",  d.pcols, d.nwind, d.pver);
  view3dr_d wind_tend_t_d("wind_tend_t", d.pcols, d.nwind, d.pver);
  // unused diagnostics - commented out but kept for easy restoration
  // view3dr_d pguall_t_d   ("pguall_t",    d.pcols, d.nwind, d.pver);
  // view3dr_d pgdall_t_d   ("pgdall_t",    d.pcols, d.nwind, d.pver);
  // view3dr_d icwu_t_d     ("icwu_t",      d.pcols, d.nwind, d.pver);
  // view3dr_d icwd_t_d     ("icwd_t",      d.pcols, d.nwind, d.pver);

  Kokkos::parallel_for("transpose_wind_in",
    Kokkos::RangePolicy<ExeSpace>(0, d.pcols*d.pver*d.nwind), KOKKOS_LAMBDA(const int idx) {
      const int i = idx / (pver*nwind);
      const int k = (idx % (pver*nwind)) / nwind;
      const int m = idx % nwind;
      wind_mid_t_d(i,m,k) = wind_in_d(i,k,m);
    });

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto wind_mid_c = ekat::subview(wind_mid_t_d, i);
    const auto mu_c = ekat::subview(mu_d, i);
    const auto md_c = ekat::subview(md_d, i);
    const auto du_c = ekat::subview(du_d, i);
    const auto eu_c = ekat::subview(eu_d, i);
    const auto ed_c = ekat::subview(ed_d, i);
    const auto dp_c = ekat::subview(dp_d, i);
    const auto wind_tend_c = ekat::subview(wind_tend_t_d, i);
    // unused diagnostics - commented out but kept for easy restoration
    // const auto pguall_c = ekat::subview(pguall_t_d, i);
    // const auto pgdall_c = ekat::subview(pgdall_t_d, i);
    // const auto icwu_c = ekat::subview(icwu_t_d, i);
    // const auto icwd_c = ekat::subview(icwd_t_d, i);
    const auto seten_c = ekat::subview(seten_d, i);

    ZMF::zm_transport_momentum(
      team,
      wsm.get_workspace(team),
      pver,
      pverp,
      dt,
      wind_mid_c,
      nwind,
      mu_c,
      md_c,
      du_c,
      eu_c,
      ed_c,
      dp_c,
      cldtop_klev_d(i),
      mx_d(i),
      ktm,
      kbm,
      wind_tend_c,
      // unused diagnostics - commented out but kept for easy restoration
      // pguall_c,
      // pgdall_c,
      // icwu_c,
      // icwd_c,
      seten_c);
  });

  // Transpose the (nwind, pver) outputs back to the legacy (pver, nwind) layout
  Kokkos::parallel_for("transpose_wind_out",
    Kokkos::RangePolicy<ExeSpace>(0, d.pcols*d.pver*d.nwind), KOKKOS_LAMBDA(const int idx) {
      const int i = idx / (pver*nwind);
      const int k = (idx % (pver*nwind)) / nwind;
      const int m = idx % nwind;
      wind_tend_d(i,k,m) = wind_tend_t_d(i,m,k);
      // unused diagnostics - commented out but kept for easy restoration
      // pguall_d(i,k,m)    = pguall_t_d(i,m,k);
      // pgdall_d(i,k,m)    = pgdall_t_d(i,m,k);
      // icwu_d(i,k,m)      = icwu_t_d(i,m,k);
      // icwd_d(i,k,m)      = icwd_t_d(i,m,k);
    });

  // Now get arrays
  std::vector<view2dr_d> vec2dr_out = {seten_d};
  ekat::device_to_host({d.seten}, d.pcols, d.pver, vec2dr_out);

  // unused diagnostics - commented out but kept for easy restoration
  // std::vector<view3dr_d> vec3dr_out = {icwd_d, icwu_d, pgdall_d, pguall_d, wind_tend_d};
  // ekat::device_to_host({d.icwd, d.icwu, d.pgdall, d.pguall, d.wind_tend}, d.pcols, d.pver, d.nwind, vec3dr_out);
  std::vector<view3dr_d> vec3dr_out = {wind_tend_d};
  ekat::device_to_host({d.wind_tend}, d.pcols, d.pver, d.nwind, vec3dr_out);

  zm_finalize_cxx();
}

void compute_dilute_cape(ComputeDiluteCapeData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view1dr_d> vec1dr_in(5);
  ekat::host_to_device({d.cape, d.lcl_temperature, d.q_mx, d.t_mx, d.tpert}, d.pcols, vec1dr_in);

  std::vector<view2dr_d> vec2dr_in(7);
  std::vector<int> vec2dr_in_0_sizes = {d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols};
  std::vector<int> vec2dr_in_1_sizes = {d.pver, d.pver, d.pverp, d.pver, d.pver, d.pver, d.pver};
  ekat::host_to_device({d.parcel_qsat, d.parcel_temp, d.pint, d.pmid, d.sp_humidity_in, d.temperature_in, d.zmid}, vec2dr_in_0_sizes, vec2dr_in_1_sizes, vec2dr_in);

  std::vector<view1di_d> vec1di_in(5);
  ekat::host_to_device({d.eql_klev, d.lcl_klev, d.msemax_klev, d.pblt, d.prev_msemax_klev}, d.pcols, vec1di_in);

  view1dr_d
    cape_d(vec1dr_in[0]),
    lcl_temperature_d(vec1dr_in[1]),
    q_mx_d(vec1dr_in[2]),
    t_mx_d(vec1dr_in[3]),
    tpert_d(vec1dr_in[4]);

  view2dr_d
    parcel_qsat_d(vec2dr_in[0]),
    parcel_temp_d(vec2dr_in[1]),
    pint_d(vec2dr_in[2]),
    pmid_d(vec2dr_in[3]),
    sp_humidity_in_d(vec2dr_in[4]),
    temperature_in_d(vec2dr_in[5]),
    zmid_d(vec2dr_in[6]);

  view1di_d
    eql_klev_d(vec1di_in[0]),
    lcl_klev_d(vec1di_in[1]),
    msemax_klev_d(vec1di_in[2]),
    pblt_d(vec1di_in[3]),
    prev_msemax_klev_d(vec1di_in[4]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);

  WSM wsm(d.pver, 12, policy);
  ZMF::ZmRuntimeOpt init_cp = ZMF::s_zm_opts;

  // unpack data scalars because we do not want the lambda to capture d
  const Int num_cin = d.num_cin;
  const Int num_msg = d.num_msg;
  const Int pver = d.pver;
  const Int pverp = d.pverp;
  const bool calc_msemax_klev = d.calc_msemax_klev;
  const bool use_input_tq_mx = d.use_input_tq_mx;

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto sp_humidity_in_c = ekat::subview(sp_humidity_in_d, i);
    const auto temperature_in_c = ekat::subview(temperature_in_d, i);
    const auto zmid_c = ekat::subview(zmid_d, i);
    const auto pmid_c = ekat::subview(pmid_d, i);
    const auto pint_c = ekat::subview(pint_d, i);
    const auto parcel_temp_c = ekat::subview(parcel_temp_d, i);
    const auto parcel_qsat_c = ekat::subview(parcel_qsat_d, i);

    ZMF::compute_dilute_cape(
      team,
      wsm.get_workspace(team),
      init_cp,
      pver,
      pverp,
      num_cin,
      num_msg,
      sp_humidity_in_c,
      temperature_in_c,
      zmid_c,
      pmid_c,
      pint_c,
      pblt_d(i),
      tpert_d(i),
      calc_msemax_klev,
      prev_msemax_klev_d(i),
      use_input_tq_mx,
      parcel_qsat_c,
      msemax_klev_d(i),
      lcl_klev_d(i),
      eql_klev_d(i),
      cape_d(i),
      q_mx_d(i),
      t_mx_d(i),
      parcel_temp_c,
      lcl_temperature_d(i));
  });

  // Now get arrays
  std::vector<view1dr_d> vec1dr_out = {cape_d, lcl_temperature_d, q_mx_d, t_mx_d};
  ekat::device_to_host({d.cape, d.lcl_temperature, d.q_mx, d.t_mx}, d.pcols, vec1dr_out);

  std::vector<view2dr_d> vec2dr_out = {parcel_qsat_d, parcel_temp_d};
  ekat::device_to_host({d.parcel_qsat, d.parcel_temp}, d.pcols, d.pver, vec2dr_out);

  std::vector<view1di_d> vec1di_out = {eql_klev_d, lcl_klev_d, msemax_klev_d};
  ekat::device_to_host({d.eql_klev, d.lcl_klev, d.msemax_klev}, d.pcols, vec1di_out);

  zm_finalize_cxx();
}

void find_mse_max(FindMseMaxData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view1dr_d> vec1dr_in(1);
  ekat::host_to_device({d.mse_max_val}, d.pcols, vec1dr_in);

  std::vector<view2dr_d> vec2dr_in(3);
  ekat::host_to_device({d.sp_humidity, d.temperature, d.zmid}, d.pcols, d.pver, vec2dr_in);

  std::vector<view1di_d> vec1di_in(2);
  ekat::host_to_device({d.msemax_klev, d.msemax_top_k}, d.pcols, vec1di_in);

  view1dr_d
    mse_max_val_d(vec1dr_in[0]);

  view2dr_d
    sp_humidity_d(vec2dr_in[0]),
    temperature_d(vec2dr_in[1]),
    zmid_d(vec2dr_in[2]);

  view1di_d
    msemax_klev_d(vec1di_in[0]),
    msemax_top_k_d(vec1di_in[1]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);

  ZMF::ZmRuntimeOpt init_cp = ZMF::s_zm_opts;

  // unpack data scalars because we do not want the lambda to capture d
  const Int num_msg = d.num_msg;
  const Int pver = d.pver;
  const bool pergro_active = d.pergro_active;

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto temperature_c = ekat::subview(temperature_d, i);
    const auto zmid_c = ekat::subview(zmid_d, i);
    const auto sp_humidity_c = ekat::subview(sp_humidity_d, i);

    ZMF::find_mse_max(
      team,
      init_cp,
      pver,
      num_msg,
      msemax_top_k_d(i),
      pergro_active,
      temperature_c,
      zmid_c,
      sp_humidity_c,
      msemax_klev_d(i),
      mse_max_val_d(i));
  });

  // Now get arrays
  std::vector<view1dr_d> vec1dr_out = {mse_max_val_d};
  ekat::device_to_host({d.mse_max_val}, d.pcols, vec1dr_out);

  std::vector<view1di_d> vec1di_out = {msemax_klev_d};
  ekat::device_to_host({d.msemax_klev}, d.pcols, vec1di_out);

  zm_finalize_cxx();
}

void compute_dilute_parcel(ComputeDiluteParcelData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view1dr_d> vec1dr_in(3);
  ekat::host_to_device({d.lcl_pmid, d.lcl_temperature, d.tpert}, d.pcols, vec1dr_in);

  std::vector<view2dr_d> vec2dr_in(6);
  ekat::host_to_device({d.parcel_qsat, d.parcel_temp, d.parcel_vtemp, d.pmid, d.sp_humidity, d.temperature}, d.pcols, d.pver, vec2dr_in);

  std::vector<view1di_d> vec1di_in(3);
  ekat::host_to_device({d.klaunch, d.lcl_klev, d.pblt}, d.pcols, vec1di_in);

  view1dr_d
    lcl_pmid_d(vec1dr_in[0]),
    lcl_temperature_d(vec1dr_in[1]),
    tpert_d(vec1dr_in[2]);

  view2dr_d
    parcel_qsat_d(vec2dr_in[0]),
    parcel_temp_d(vec2dr_in[1]),
    parcel_vtemp_d(vec2dr_in[2]),
    pmid_d(vec2dr_in[3]),
    sp_humidity_d(vec2dr_in[4]),
    temperature_d(vec2dr_in[5]);

  view1di_d
    klaunch_d(vec1di_in[0]),
    lcl_klev_d(vec1di_in[1]),
    pblt_d(vec1di_in[2]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);

  WSM wsm(d.pver, 7, policy);
  ZMF::ZmRuntimeOpt init_cp = ZMF::s_zm_opts;
  if (d.tpert_fac >= 0) init_cp.tpert_fac = d.tpert_fac;

  // unpack data scalars because we do not want the lambda to capture d
  const Int num_msg = d.num_msg;
  const Int pver = d.pver;

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto pmid_c = ekat::subview(pmid_d, i);
    const auto temperature_c = ekat::subview(temperature_d, i);
    const auto sp_humidity_c = ekat::subview(sp_humidity_d, i);
    const auto parcel_temp_c = ekat::subview(parcel_temp_d, i);
    const auto parcel_vtemp_c = ekat::subview(parcel_vtemp_d, i);
    const auto parcel_qsat_c = ekat::subview(parcel_qsat_d, i);

    ZMF::compute_dilute_parcel(
      team,
      wsm.get_workspace(team),
      init_cp,
      pver,
      num_msg,
      klaunch_d(i),
      pmid_c,
      temperature_c,
      sp_humidity_c,
      tpert_d(i),
      pblt_d(i),
      parcel_temp_c,
      parcel_vtemp_c,
      parcel_qsat_c,
      lcl_pmid_d(i),
      lcl_temperature_d(i),
      lcl_klev_d(i));
  });

  // Now get arrays
  std::vector<view1dr_d> vec1dr_out = {lcl_pmid_d, lcl_temperature_d};
  ekat::device_to_host({d.lcl_pmid, d.lcl_temperature}, d.pcols, vec1dr_out);

  std::vector<view2dr_d> vec2dr_out = {parcel_qsat_d, parcel_temp_d, parcel_vtemp_d};
  ekat::device_to_host({d.parcel_qsat, d.parcel_temp, d.parcel_vtemp}, d.pcols, d.pver, vec2dr_out);

  std::vector<view1di_d> vec1di_out = {lcl_klev_d};
  ekat::device_to_host({d.lcl_klev}, d.pcols, vec1di_out);

  zm_finalize_cxx();
}

void compute_cape_from_parcel(ComputeCapeFromParcelData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view1dr_d> vec1dr_in(2);
  ekat::host_to_device({d.cape, d.lcl_pmid}, d.pcols, vec1dr_in);

  std::vector<view2dr_d> vec2dr_in(7);
  std::vector<int> vec2dr_in_0_sizes = {d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols};
  std::vector<int> vec2dr_in_1_sizes = {d.pver, d.pver, d.pver, d.pverp, d.pver, d.pver, d.pver};
  ekat::host_to_device({d.parcel_qsat, d.parcel_temp, d.parcel_vtemp, d.pint, d.sp_humidity, d.temperature, d.tv}, vec2dr_in_0_sizes, vec2dr_in_1_sizes, vec2dr_in);

  std::vector<view1di_d> vec1di_in(3);
  ekat::host_to_device({d.eql_klev, d.lcl_klev, d.msemax_klev}, d.pcols, vec1di_in);

  view1dr_d
    cape_d(vec1dr_in[0]),
    lcl_pmid_d(vec1dr_in[1]);

  view2dr_d
    parcel_qsat_d(vec2dr_in[0]),
    parcel_temp_d(vec2dr_in[1]),
    parcel_vtemp_d(vec2dr_in[2]),
    pint_d(vec2dr_in[3]),
    sp_humidity_d(vec2dr_in[4]),
    temperature_d(vec2dr_in[5]),
    tv_d(vec2dr_in[6]);

  view1di_d
    eql_klev_d(vec1di_in[0]),
    lcl_klev_d(vec1di_in[1]),
    msemax_klev_d(vec1di_in[2]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);

  WSM wsm(d.pver, 3, policy);
  ZMF::ZmRuntimeOpt init_cp = ZMF::s_zm_opts;

  // unpack data scalars because we do not want the lambda to capture d
  const Int num_cin = d.num_cin;
  const Int num_msg = d.num_msg;
  const Int pver = d.pver;
  const Int pverp = d.pverp;

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto temperature_c = ekat::subview(temperature_d, i);
    const auto tv_c = ekat::subview(tv_d, i);
    const auto sp_humidity_c = ekat::subview(sp_humidity_d, i);
    const auto pint_c = ekat::subview(pint_d, i);
    const auto parcel_qsat_c = ekat::subview(parcel_qsat_d, i);
    const auto parcel_temp_c = ekat::subview(parcel_temp_d, i);
    const auto parcel_vtemp_c = ekat::subview(parcel_vtemp_d, i);

    ZMF::compute_cape_from_parcel(
      team,
      wsm.get_workspace(team),
      init_cp,
      pver,
      pverp,
      num_cin,
      num_msg,
      temperature_c,
      tv_c,
      sp_humidity_c,
      pint_c,
      msemax_klev_d(i),
      lcl_pmid_d(i),
      lcl_klev_d(i),
      parcel_qsat_c,
      parcel_temp_c,
      parcel_vtemp_c,
      eql_klev_d(i),
      cape_d(i));
  });

  // Now get arrays
  std::vector<view1dr_d> vec1dr_out = {cape_d};
  ekat::device_to_host({d.cape}, d.pcols, vec1dr_out);

  std::vector<view2dr_d> vec2dr_out = {parcel_qsat_d, parcel_temp_d, parcel_vtemp_d};
  ekat::device_to_host({d.parcel_qsat, d.parcel_temp, d.parcel_vtemp}, d.pcols, d.pver, vec2dr_out);

  std::vector<view1di_d> vec1di_out = {eql_klev_d};
  ekat::device_to_host({d.eql_klev}, d.pcols, vec1di_out);

  zm_finalize_cxx();
}

void zm_conv_mcsp_calculate_shear(ZmConvMcspCalculateShearData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view1dr_d> vec1dr_in(2);
  ekat::host_to_device({d.shear_u, d.shear_v}, d.pcols, vec1dr_in);

  std::vector<view2dr_d> vec2dr_in(3);
  ekat::host_to_device({d.state_pmid, d.state_u, d.state_v}, d.pcols, d.pver, vec2dr_in);

  view1dr_d
    shear_u_d(vec1dr_in[0]),
    shear_v_d(vec1dr_in[1]);

  view2dr_d
    state_pmid_d(vec2dr_in[0]),
    state_u_d(vec2dr_in[1]),
    state_v_d(vec2dr_in[2]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);

  // unpack data scalars because we do not want the lambda to capture d
  const Int pver = d.pver;

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto state_pmid_c = ekat::subview(state_pmid_d, i);
    const auto state_u_c = ekat::subview(state_u_d, i);
    const auto state_v_c = ekat::subview(state_v_d, i);

    ZMF::zm_conv_mcsp_calculate_shear(
      team,
      pver,
      state_pmid_c,
      state_u_c,
      state_v_c,
      shear_u_d(i),
      shear_v_d(i));
  });

  // Now get arrays
  std::vector<view1dr_d> vec1dr_out = {shear_u_d, shear_v_d};
  ekat::device_to_host({d.shear_u, d.shear_v}, d.pcols, vec1dr_out);

  zm_finalize_cxx();
}

void zm_conv_mcsp_tend(ZmConvMcspTendData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view1dr_d> vec1dr_in(3);
  ekat::host_to_device({d.mcsp_freq, d.mcsp_shear, d.zm_depth}, d.pcols, vec1dr_in);

  std::vector<view2dr_d> vec2dr_in(17);
  std::vector<int> vec2dr_in_0_sizes = {d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols};
  std::vector<int> vec2dr_in_1_sizes = {d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pverp, d.pver, d.pver, d.pver, d.pver, d.pver};
  ekat::host_to_device({d.mcsp_dq_out, d.mcsp_ds_out, d.mcsp_du_out, d.mcsp_dv_out, d.ptend_q, d.ptend_s, d.ptend_u, d.ptend_v, d.ptend_zm_q, d.ptend_zm_s, d.state_pdel, d.state_pint, d.state_pmid, d.state_q, d.state_s, d.state_u, d.state_v}, vec2dr_in_0_sizes, vec2dr_in_1_sizes, vec2dr_in);

  std::vector<view1di_d> vec1di_in(1);
  ekat::host_to_device({d.cldtop_klev}, d.pcols, vec1di_in);

  view1dr_d
    mcsp_freq_d(vec1dr_in[0]),
    mcsp_shear_d(vec1dr_in[1]),
    zm_depth_d(vec1dr_in[2]);

  view2dr_d
    mcsp_dq_out_d(vec2dr_in[0]),
    mcsp_ds_out_d(vec2dr_in[1]),
    mcsp_du_out_d(vec2dr_in[2]),
    mcsp_dv_out_d(vec2dr_in[3]),
    ptend_q_d(vec2dr_in[4]),
    ptend_s_d(vec2dr_in[5]),
    ptend_u_d(vec2dr_in[6]),
    ptend_v_d(vec2dr_in[7]),
    ptend_zm_q_d(vec2dr_in[8]),
    ptend_zm_s_d(vec2dr_in[9]),
    state_pdel_d(vec2dr_in[10]),
    state_pint_d(vec2dr_in[11]),
    state_pmid_d(vec2dr_in[12]),
    state_q_d(vec2dr_in[13]),
    state_s_d(vec2dr_in[14]),
    state_u_d(vec2dr_in[15]),
    state_v_d(vec2dr_in[16]);

  view1di_d
    cldtop_klev_d(vec1di_in[0]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);

  WSM wsm(d.pver, 4, policy);
  ZMF::ZmRuntimeOpt init_cp = ZMF::s_zm_opts;

  // unpack data scalars because we do not want the lambda to capture d
  const Real ztodt = d.ztodt;
  const Int pver = d.pver;
  const Int pverp = d.pverp;

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto state_pmid_c = ekat::subview(state_pmid_d, i);
    const auto state_pint_c = ekat::subview(state_pint_d, i);
    const auto state_pdel_c = ekat::subview(state_pdel_d, i);
    const auto state_s_c = ekat::subview(state_s_d, i);
    const auto state_q_c = ekat::subview(state_q_d, i);
    const auto state_u_c = ekat::subview(state_u_d, i);
    const auto state_v_c = ekat::subview(state_v_d, i);
    const auto ptend_zm_s_c = ekat::subview(ptend_zm_s_d, i);
    const auto ptend_zm_q_c = ekat::subview(ptend_zm_q_d, i);
    const auto ptend_s_c = ekat::subview(ptend_s_d, i);
    const auto ptend_q_c = ekat::subview(ptend_q_d, i);
    const auto ptend_u_c = ekat::subview(ptend_u_d, i);
    const auto ptend_v_c = ekat::subview(ptend_v_d, i);
    const auto mcsp_ds_out_c = ekat::subview(mcsp_ds_out_d, i);
    const auto mcsp_dq_out_c = ekat::subview(mcsp_dq_out_d, i);
    const auto mcsp_du_out_c = ekat::subview(mcsp_du_out_d, i);
    const auto mcsp_dv_out_c = ekat::subview(mcsp_dv_out_d, i);

    // shear is computed outside of zm_conv_mcsp_tend (prior to zm_conv_main in eamxx)
    Real shear_u = 0;
    Real shear_v = 0;
    ZMF::zm_conv_mcsp_calculate_shear(team, pver, state_pmid_c, state_u_c, state_v_c, shear_u, shear_v);

    ZMF::zm_conv_mcsp_tend(
      team,
      wsm.get_workspace(team),
      init_cp,
      pver,
      pverp,
      ztodt,
      cldtop_klev_d(i),
      state_pmid_c,
      state_pint_c,
      state_pdel_c,
      state_s_c,
      state_q_c,
      state_u_c,
      state_v_c,
      shear_u,
      shear_v,
      ptend_zm_s_c,
      ptend_zm_q_c,
      ptend_s_c,
      ptend_q_c,
      ptend_u_c,
      ptend_v_c,
      mcsp_ds_out_c,
      mcsp_dq_out_c,
      mcsp_du_out_c,
      mcsp_dv_out_c,
      mcsp_freq_d(i),
      mcsp_shear_d(i),
      zm_depth_d(i));
  });

  // Now get arrays
  std::vector<view1dr_d> vec1dr_out = {mcsp_freq_d, mcsp_shear_d, zm_depth_d};
  ekat::device_to_host({d.mcsp_freq, d.mcsp_shear, d.zm_depth}, d.pcols, vec1dr_out);

  std::vector<view2dr_d> vec2dr_out = {mcsp_dq_out_d, mcsp_ds_out_d, mcsp_du_out_d, mcsp_dv_out_d, ptend_q_d, ptend_s_d, ptend_u_d, ptend_v_d};
  ekat::device_to_host({d.mcsp_dq_out, d.mcsp_ds_out, d.mcsp_du_out, d.mcsp_dv_out, d.ptend_q, d.ptend_s, d.ptend_u, d.ptend_v}, d.pcols, d.pver, vec2dr_out);

  zm_finalize_cxx();
}

std::vector<bool> zm_conv_main(ZmConvMainData& d)
{
  zm_opts_init();

  // Upload all 2D input/output arrays [pcols, pver] or [pcols, pverp]
  std::vector<view2dr_d> vec2dr(24);
  std::vector<int> dim0(24, d.pcols);
  std::vector<int> dim1 = {d.pver, d.pver, d.pver, d.pver, d.pver, d.pverp,
                             d.pver, d.pver, d.pver, d.pver, d.pver, d.pverp,
                             d.pver, d.pverp, d.pver, d.pver, d.pver, d.pver,
                             d.pver, d.pver, d.pver, d.pverp, d.pver, d.pver};
  ekat::host_to_device({d.detr_up, d.dlf, d.entr_dn, d.entr_up, d.heat, d.mcon,
                         d.mflx_dn, d.mflx_up, d.omega, d.p_del, d.p_del_in,
                         d.p_int_in, d.p_mid_in, d.pflx, d.q_mid_in, d.q_star,
                         d.ql, d.qtnd, d.rprd, d.t_mid, d.t_star,
                         d.z_int_in, d.z_mid_in, d.zdu},
                        dim0, dim1, vec2dr);
  view2dr_d
    detr_up_d  (vec2dr[0]),  dlf_d      (vec2dr[1]),
    entr_dn_d  (vec2dr[2]),  entr_up_d  (vec2dr[3]),
    heat_d     (vec2dr[4]),  mcon_d     (vec2dr[5]),
    mflx_dn_d  (vec2dr[6]),  mflx_up_d  (vec2dr[7]),
    omega_d    (vec2dr[8]),  p_del_d    (vec2dr[9]),
    p_del_in_d (vec2dr[10]), p_int_in_d (vec2dr[11]),
    p_mid_in_d (vec2dr[12]), pflx_d     (vec2dr[13]),
    q_mid_in_d (vec2dr[14]), q_star_d   (vec2dr[15]),
    ql_d       (vec2dr[16]), qtnd_d     (vec2dr[17]),
    rprd_d     (vec2dr[18]), t_mid_d    (vec2dr[19]),
    t_star_d   (vec2dr[20]), z_int_in_d (vec2dr[21]),
    z_mid_in_d (vec2dr[22]), zdu_d      (vec2dr[23]);

  // Upload 1D scalar arrays [pcols]
  std::vector<view1dr_d> vec1dr(9);
  ekat::host_to_device({d.cape, d.dcape, d.dsubcld, d.geos, d.landfrac,
                         d.pbl_hgt, d.prec, d.rliq, d.tpert},
                        d.pcols, vec1dr);
  view1dr_d cape_d(vec1dr[0]), dcape_d(vec1dr[1]), dsubcld_d(vec1dr[2]),
            geos_d(vec1dr[3]), landfrac_d(vec1dr[4]), pbl_hgt_d(vec1dr[5]),
            prec_d(vec1dr[6]), rliq_d(vec1dr[7]), tpert_d(vec1dr[8]);

  std::vector<view1di_d> vec1di(2);
  ekat::host_to_device({d.cldtop_klev, d.msemax_klev}, d.pcols, vec1di);
  view1di_d cldtop_klev_d(vec1di[0]), msemax_klev_d(vec1di[1]);

  ZMF::ZmRuntimeOpt init_cp = ZMF::s_zm_opts;

  // deep convection activity flag (1=active, 0=inactive) populated by zm_conv_main
  view1di_d active_d("active", d.ncol);

  // domain-wide convection level bounds (outputs not part of the F90 BFB comparison)
  Int ktm = d.pver - 1, kbm = d.pver - 1;

  // c0 humidity scaling factor (disabled in these tests, so one everywhere)
  view1dr_d c0_rh_fac_d("c0_rh_fac", d.pcols);
  Kokkos::deep_copy(c0_rh_fac_d, 1);

  ZMF::zm_conv_main(
    init_cp,
    d.ncol, d.pver, d.pverp, d.is_first_step, d.time_step,
    t_mid_d, q_mid_in_d, omega_d, p_mid_in_d, p_int_in_d, p_del_in_d,
    geos_d, z_mid_in_d, z_int_in_d, pbl_hgt_d, tpert_d, landfrac_d, c0_rh_fac_d,
    t_star_d, q_star_d,
    msemax_klev_d, cldtop_klev_d, active_d, prec_d,
    heat_d, qtnd_d, cape_d, dcape_d,
    mcon_d, pflx_d, zdu_d, mflx_up_d, entr_up_d, detr_up_d,
    mflx_dn_d, entr_dn_d, p_del_d, dsubcld_d, ql_d, rliq_d, rprd_d, dlf_d,
    ktm, kbm);

  // Determine active columns for gather_index (matches is_conv_active logic)
  view1di_d gather_index_d("gather_index", d.pcols);
  Kokkos::deep_copy(gather_index_d, 0);
  Int num_active = 0;
  Kokkos::parallel_reduce(Kokkos::RangePolicy<ExeSpace>(0, d.ncol),
    KOKKOS_LAMBDA(const Int i, Int& cnt) {
      const bool col_active = active_d(i) != 0;
      if (col_active) {
        gather_index_d(i) = i;
        cnt++;
      }
    }, num_active);
  d.lengath = num_active;

  // Copy results back to host
  auto active_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), active_d);
  std::vector<bool> active_v(active_h.data(), active_h.data() + active_h.size());

  std::vector<view1dr_d> vec1dr_out = {cape_d, dcape_d, dsubcld_d, prec_d, rliq_d};
  ekat::device_to_host({d.cape, d.dcape, d.dsubcld, d.prec, d.rliq}, d.pcols, vec1dr_out);

  std::vector<view2dr_d> vec2dr_out = {detr_up_d, dlf_d, entr_dn_d, entr_up_d, heat_d,
                                        mcon_d, mflx_dn_d, mflx_up_d, p_del_d, pflx_d,
                                        ql_d, qtnd_d, rprd_d, zdu_d};
  std::vector<int> out0(14, d.pcols);
  std::vector<int> out1 = {d.pver, d.pver, d.pver, d.pver, d.pver, d.pverp,
                             d.pver, d.pver, d.pver, d.pverp, d.pver, d.pver,
                             d.pver, d.pver};
  ekat::device_to_host({d.detr_up, d.dlf, d.entr_dn, d.entr_up, d.heat, d.mcon,
                         d.mflx_dn, d.mflx_up, d.p_del, d.pflx, d.ql, d.qtnd, d.rprd, d.zdu},
                        out0, out1, vec2dr_out);

  std::vector<view1di_d> vec1di_out = {gather_index_d, cldtop_klev_d, msemax_klev_d};
  ekat::device_to_host({d.gather_index, d.cldtop_klev, d.msemax_klev},
                        d.pcols, vec1di_out);

  zm_finalize_cxx();

  return active_v;
}

void zm_conv_evap(ZmConvEvapData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view1dr_d> vec1dr_in(2);
  ekat::host_to_device({d.prec, d.snow}, d.pcols, vec1dr_in);

  std::vector<view2dr_d> vec2dr_in(14);
  std::vector<int> vec2dr_in_0_sizes = {d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols};
  std::vector<int> vec2dr_in_1_sizes = {d.pver, d.pverp, d.pverp, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver};
  ekat::host_to_device({d.cldfrc, d.flxprec, d.flxsnow, d.ntprprd, d.ntsnprd, d.p_del, d.p_mid, d.prdprec, d.q_mid, d.t_mid, d.tend_q, d.tend_s, d.tend_s_snwevmlt, d.tend_s_snwprd}, vec2dr_in_0_sizes, vec2dr_in_1_sizes, vec2dr_in);

  view1dr_d
    prec_d(vec1dr_in[0]),
    snow_d(vec1dr_in[1]);

  view2dr_d
    cldfrc_d(vec2dr_in[0]),
    flxprec_d(vec2dr_in[1]),
    flxsnow_d(vec2dr_in[2]),
    ntprprd_d(vec2dr_in[3]),
    ntsnprd_d(vec2dr_in[4]),
    p_del_d(vec2dr_in[5]),
    p_mid_d(vec2dr_in[6]),
    prdprec_d(vec2dr_in[7]),
    q_mid_d(vec2dr_in[8]),
    t_mid_d(vec2dr_in[9]),
    tend_q_d(vec2dr_in[10]),
    tend_s_d(vec2dr_in[11]),
    tend_s_snwevmlt_d(vec2dr_in[12]),
    tend_s_snwprd_d(vec2dr_in[13]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);

  // unpack data scalars because we do not want the lambda to capture d
  const Real time_step = d.time_step;
  const Int pver = d.pver;
  const Int pverp = d.pverp;

  ZMF::ZmRuntimeOpt init_cp = ZMF::s_zm_opts;

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto p_mid_c = ekat::subview(p_mid_d, i);
    const auto p_del_c = ekat::subview(p_del_d, i);
    const auto t_mid_c = ekat::subview(t_mid_d, i);
    const auto q_mid_c = ekat::subview(q_mid_d, i);
    const auto prdprec_c = ekat::subview(prdprec_d, i);
    const auto cldfrc_c = ekat::subview(cldfrc_d, i);
    const auto tend_s_c = ekat::subview(tend_s_d, i);
    const auto tend_q_c = ekat::subview(tend_q_d, i);
    const auto tend_s_snwprd_c = ekat::subview(tend_s_snwprd_d, i);
    const auto tend_s_snwevmlt_c = ekat::subview(tend_s_snwevmlt_d, i);
    const auto ntprprd_c = ekat::subview(ntprprd_d, i);
    const auto ntsnprd_c = ekat::subview(ntsnprd_d, i);
    const auto flxprec_c = ekat::subview(flxprec_d, i);
    const auto flxsnow_c = ekat::subview(flxsnow_d, i);

    ZMF::zm_conv_evap(
      team,
      init_cp,
      pver,
      pverp,
      time_step,
      init_cp.evap_efficiency_max,
      p_mid_c,
      p_del_c,
      t_mid_c,
      q_mid_c,
      prdprec_c,
      cldfrc_c,
      tend_s_c,
      tend_q_c,
      tend_s_snwprd_c,
      tend_s_snwevmlt_c,
      prec_d(i),
      snow_d(i),
      ntprprd_c,
      ntsnprd_c,
      flxprec_c,
      flxsnow_c);
  });

  // Now get arrays
  std::vector<view1dr_d> vec1dr_out = {prec_d, snow_d};
  ekat::device_to_host({d.prec, d.snow}, d.pcols, vec1dr_out);

  std::vector<view2dr_d> vec2dr_out = {flxprec_d, flxsnow_d, ntprprd_d, ntsnprd_d, tend_q_d, tend_s_d, tend_s_snwevmlt_d, tend_s_snwprd_d};
  std::vector<int> vec2dr_out_0_sizes = {d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols};
  std::vector<int> vec2dr_out_1_sizes = {d.pverp, d.pverp, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver};
  ekat::device_to_host({d.flxprec, d.flxsnow, d.ntprprd, d.ntsnprd, d.tend_q, d.tend_s, d.tend_s_snwevmlt, d.tend_s_snwprd}, vec2dr_out_0_sizes, vec2dr_out_1_sizes, vec2dr_out);

  zm_finalize_cxx();
}

void zm_calc_fractional_entrainment(ZmCalcFractionalEntrainmentData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view1dr_d> vec1dr_in(2);
  ekat::host_to_device({d.h_env_min, d.lambda_max}, d.pcols, vec1dr_in);

  std::vector<view2dr_d> vec2dr_in(6);
  std::vector<int> vec2dr_in_0_sizes = {d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols};
  std::vector<int> vec2dr_in_1_sizes = {d.pver, d.pver, d.pver, d.pver, d.pverp, d.pver};
  ekat::host_to_device({d.dz, d.h_env, d.h_env_sat, d.lambda, d.z_int, d.z_mid}, vec2dr_in_0_sizes, vec2dr_in_1_sizes, vec2dr_in);

  std::vector<view1di_d> vec1di_in(3);
  ekat::host_to_device({d.j0, d.jb, d.cldtop_klev}, d.pcols, vec1di_in);

  view1dr_d
    h_env_min_d(vec1dr_in[0]),
    lambda_max_d(vec1dr_in[1]);

  view2dr_d
    dz_d(vec2dr_in[0]),
    h_env_d(vec2dr_in[1]),
    h_env_sat_d(vec2dr_in[2]),
    lambda_d(vec2dr_in[3]),
    z_int_d(vec2dr_in[4]),
    z_mid_d(vec2dr_in[5]);

  view1di_d
    j0_d(vec1di_in[0]),
    jb_d(vec1di_in[1]),
    cldtop_klev_d(vec1di_in[2]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);

  WSM wsm(d.pver, 5, policy);

  // unpack data scalars because we do not want the lambda to capture d
  const Int msg = d.msg;
  const Int pver = d.pver;
  const Int pverp = d.pverp;

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto z_mid_c = ekat::subview(z_mid_d, i);
    const auto z_int_c = ekat::subview(z_int_d, i);
    const auto dz_c = ekat::subview(dz_d, i);
    const auto h_env_c = ekat::subview(h_env_d, i);
    const auto h_env_sat_c = ekat::subview(h_env_sat_d, i);
    const auto lambda_c = ekat::subview(lambda_d, i);

    ZMF::zm_calc_fractional_entrainment(
      team,
      wsm.get_workspace(team),
      pver,
      pverp,
      msg,
      jb_d(i),
      cldtop_klev_d(i),
      j0_d(i),
      z_mid_c,
      z_int_c,
      dz_c,
      h_env_c,
      h_env_sat_c,
      h_env_min_d(i),
      lambda_c,
      lambda_max_d(i));
  });

  // Now get arrays
  std::vector<view1dr_d> vec1dr_out = {h_env_min_d, lambda_max_d};
  ekat::device_to_host({d.h_env_min, d.lambda_max}, d.pcols, vec1dr_out);

  std::vector<view2dr_d> vec2dr_out = {lambda_d};
  ekat::device_to_host({d.lambda}, d.pcols, d.pver, vec2dr_out);

  std::vector<view1di_d> vec1di_out = {j0_d};
  ekat::device_to_host({d.j0}, d.pcols, vec1di_out);

  zm_finalize_cxx();
}

void zm_downdraft_properties(ZmDowndraftPropertiesData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view1dr_d> vec1dr_in(2);
  ekat::host_to_device({d.lambda_max, d.totevp}, d.pcols, vec1dr_in);

  std::vector<view2dr_d> vec2dr_in(18);
  std::vector<int> vec2dr_in_0_sizes = {d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols};
  std::vector<int> vec2dr_in_1_sizes = {d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pverp};
  ekat::host_to_device({d.dz, d.entr_dn, d.evp, d.gamhat, d.h_dnd, d.h_env, d.hsthat, d.lambda, d.mflx_dn, d.mflx_up, d.q_dnd, d.q_dnd_sat, d.q_mid, d.qsthat, d.rprd, d.s_dnd, d.s_mid, d.z_int}, vec2dr_in_0_sizes, vec2dr_in_1_sizes, vec2dr_in);

  std::vector<view1di_d> vec1di_in(4);
  ekat::host_to_device({d.j0, d.jb, d.jd, d.cldtop_klev}, d.pcols, vec1di_in);

  view1dr_d
    lambda_max_d(vec1dr_in[0]),
    totevp_d(vec1dr_in[1]);

  view2dr_d
    dz_d(vec2dr_in[0]),
    entr_dn_d(vec2dr_in[1]),
    evp_d(vec2dr_in[2]),
    gamhat_d(vec2dr_in[3]),
    h_dnd_d(vec2dr_in[4]),
    h_env_d(vec2dr_in[5]),
    hsthat_d(vec2dr_in[6]),
    lambda_d(vec2dr_in[7]),
    mflx_dn_d(vec2dr_in[8]),
    mflx_up_d(vec2dr_in[9]),
    q_dnd_d(vec2dr_in[10]),
    q_dnd_sat_d(vec2dr_in[11]),
    q_mid_d(vec2dr_in[12]),
    qsthat_d(vec2dr_in[13]),
    rprd_d(vec2dr_in[14]),
    s_dnd_d(vec2dr_in[15]),
    s_mid_d(vec2dr_in[16]),
    z_int_d(vec2dr_in[17]);

  view1di_d
    j0_d(vec1di_in[0]),
    jb_d(vec1di_in[1]),
    jd_d(vec1di_in[2]),
    cldtop_klev_d(vec1di_in[3]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);
  ZMF::ZmRuntimeOpt init_cp = ZMF::s_zm_opts;

  // unpack data scalars because we do not want the lambda to capture d
  const Int msg = d.msg;
  const Int pver = d.pver;
  const Int pverp = d.pverp;

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto z_int_c = ekat::subview(z_int_d, i);
    const auto dz_c = ekat::subview(dz_d, i);
    const auto s_mid_c = ekat::subview(s_mid_d, i);
    const auto q_mid_c = ekat::subview(q_mid_d, i);
    const auto h_env_c = ekat::subview(h_env_d, i);
    const auto lambda_c = ekat::subview(lambda_d, i);
    const auto qsthat_c = ekat::subview(qsthat_d, i);
    const auto hsthat_c = ekat::subview(hsthat_d, i);
    const auto gamhat_c = ekat::subview(gamhat_d, i);
    const auto rprd_c = ekat::subview(rprd_d, i);
    const auto mflx_up_c = ekat::subview(mflx_up_d, i);
    const auto mflx_dn_c = ekat::subview(mflx_dn_d, i);
    const auto entr_dn_c = ekat::subview(entr_dn_d, i);
    const auto s_dnd_c = ekat::subview(s_dnd_d, i);
    const auto q_dnd_c = ekat::subview(q_dnd_d, i);
    const auto h_dnd_c = ekat::subview(h_dnd_d, i);
    const auto q_dnd_sat_c = ekat::subview(q_dnd_sat_d, i);
    const auto evp_c = ekat::subview(evp_d, i);

    Real temp = totevp_d(i);

    ZMF::zm_downdraft_properties(
      team,
      init_cp,
      pver,
      pverp,
      msg,
      jb_d(i),
      cldtop_klev_d(i),
      j0_d(i),
      jd_d(i),
      z_int_c,
      dz_c,
      s_mid_c,
      q_mid_c,
      h_env_c,
      lambda_c,
      lambda_max_d(i),
      qsthat_c,
      hsthat_c,
      gamhat_c,
      rprd_c,
      mflx_up_c,
      mflx_dn_c,
      entr_dn_c,
      s_dnd_c,
      q_dnd_c,
      h_dnd_c,
      q_dnd_sat_c,
      evp_c,
      temp);
    totevp_d(i) = temp;
  });

  // Now get arrays
  std::vector<view1dr_d> vec1dr_out = {totevp_d};
  ekat::device_to_host({d.totevp}, d.pcols, vec1dr_out);

  std::vector<view2dr_d> vec2dr_out = {entr_dn_d, evp_d, h_dnd_d, mflx_dn_d, q_dnd_d, q_dnd_sat_d, s_dnd_d};
  ekat::device_to_host({d.entr_dn, d.evp, d.h_dnd, d.mflx_dn, d.q_dnd, d.q_dnd_sat, d.s_dnd}, d.pcols, d.pver, vec2dr_out);

  std::vector<view1di_d> vec1di_out = {jd_d, cldtop_klev_d};
  ekat::device_to_host({d.jd, d.cldtop_klev}, d.pcols, vec1di_out);

  zm_finalize_cxx();
}

void zm_cloud_properties(ZmCloudPropertiesData& d)
{
  zm_cloud_properties(d, ZmC0ScalingTestOpts());
}

void zm_cloud_properties(ZmCloudPropertiesData& d, const ZmC0ScalingTestOpts& c0_opts)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view1dr_d> vec1dr_in(2);
  ekat::host_to_device({d.landfrac, d.tpert_g}, d.pcols, vec1dr_in);

  std::vector<view2dr_d> vec2dr_in(23);
  std::vector<int> vec2dr_in_0_sizes = {d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols};
  std::vector<int> vec2dr_in_1_sizes = {d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pverp, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pverp, d.pver};
  ekat::host_to_device({d.cu, d.detr_up, d.entr_dn, d.entr_up, d.evp, d.mflx_dn, d.mflx_net, d.mflx_up, d.p_mid, d.pflx, d.q_dnd, d.q_mid, d.q_upd, d.ql, d.qst, d.rprd, d.s_dnd, d.s_int, d.s_mid, d.s_upd, d.t_mid, d.z_int, d.z_mid}, vec2dr_in_0_sizes, vec2dr_in_1_sizes, vec2dr_in);

  std::vector<view1di_d> vec1di_in(6);
  ekat::host_to_device({d.j0, d.jb, d.jd, d.jlcl, d.cldtop_klev, d.lel}, d.pcols, vec1di_in);

  view1dr_d
    landfrac_d(vec1dr_in[0]),
    tpert_g_d(vec1dr_in[1]);

  view2dr_d
    cu_d(vec2dr_in[0]),
    detr_up_d(vec2dr_in[1]),
    entr_dn_d(vec2dr_in[2]),
    entr_up_d(vec2dr_in[3]),
    evp_d(vec2dr_in[4]),
    mflx_dn_d(vec2dr_in[5]),
    mflx_net_d(vec2dr_in[6]),
    mflx_up_d(vec2dr_in[7]),
    p_mid_d(vec2dr_in[8]),
    pflx_d(vec2dr_in[9]),
    q_dnd_d(vec2dr_in[10]),
    q_mid_d(vec2dr_in[11]),
    q_upd_d(vec2dr_in[12]),
    ql_d(vec2dr_in[13]),
    qst_d(vec2dr_in[14]),
    rprd_d(vec2dr_in[15]),
    s_dnd_d(vec2dr_in[16]),
    s_int_d(vec2dr_in[17]),
    s_mid_d(vec2dr_in[18]),
    s_upd_d(vec2dr_in[19]),
    t_mid_d(vec2dr_in[20]),
    z_int_d(vec2dr_in[21]),
    z_mid_d(vec2dr_in[22]);

  view1di_d
    j0_d(vec1di_in[0]),
    jb_d(vec1di_in[1]),
    jd_d(vec1di_in[2]),
    jlcl_d(vec1di_in[3]),
    cldtop_klev_d(vec1di_in[4]),
    lel_d(vec1di_in[5]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);
  ZMF::ZmRuntimeOpt init_cp = ZMF::s_zm_opts;
  // Override the turbulent mixing knobs from the test data (default to 0).
  init_cp.frac_turb_entr = d.frac_turb_entr;
  init_cp.frac_turb_detr = d.frac_turb_detr;
  if (d.tpert_fac >= 0) init_cp.tpert_fac = d.tpert_fac;
  WSM wsm(d.pverp, 21, policy);

  // apply the optional c0 scaling settings (no-op for the legacy defaults)
  init_cp.use_rh_scaling_c0   = c0_opts.use_rh_scaling_c0;
  init_cp.use_temp_scaling_c0 = c0_opts.use_temp_scaling_c0;
  if (c0_opts.c0_t_min_frac >= 0) init_cp.c0_t_min_frac = c0_opts.c0_t_min_frac;
  const Real c0_rh_fac = c0_opts.c0_rh_fac;

  // unpack data scalars because we do not want the lambda to capture d
  const Int limcnv = d.limcnv;
  const Int msg = d.msg;
  const Int pver = d.pver;
  const Int pverp = d.pverp;

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto p_mid_c = ekat::subview(p_mid_d, i);
    const auto z_mid_c = ekat::subview(z_mid_d, i);
    const auto z_int_c = ekat::subview(z_int_d, i);
    const auto t_mid_c = ekat::subview(t_mid_d, i);
    const auto s_mid_c = ekat::subview(s_mid_d, i);
    const auto s_int_c = ekat::subview(s_int_d, i);
    const auto q_mid_c = ekat::subview(q_mid_d, i);
    const auto mflx_up_c = ekat::subview(mflx_up_d, i);
    const auto entr_up_c = ekat::subview(entr_up_d, i);
    const auto detr_up_c = ekat::subview(detr_up_d, i);
    const auto mflx_dn_c = ekat::subview(mflx_dn_d, i);
    const auto entr_dn_c = ekat::subview(entr_dn_d, i);
    const auto mflx_net_c = ekat::subview(mflx_net_d, i);
    const auto s_upd_c = ekat::subview(s_upd_d, i);
    const auto q_upd_c = ekat::subview(q_upd_d, i);
    const auto ql_c = ekat::subview(ql_d, i);
    const auto s_dnd_c = ekat::subview(s_dnd_d, i);
    const auto q_dnd_c = ekat::subview(q_dnd_d, i);
    const auto qst_c = ekat::subview(qst_d, i);
    const auto cu_c = ekat::subview(cu_d, i);
    const auto evp_c = ekat::subview(evp_d, i);
    const auto pflx_c = ekat::subview(pflx_d, i);
    const auto rprd_c = ekat::subview(rprd_d, i);

    ZMF::zm_cloud_properties(
      team,
      wsm.get_workspace(team),
      init_cp,
      pver,
      pverp,
      msg,
      limcnv,
      p_mid_c,
      z_mid_c,
      z_int_c,
      t_mid_c,
      s_mid_c,
      s_int_c,
      q_mid_c,
      landfrac_d(i),
      c0_rh_fac,
      tpert_g_d(i),
      jb_d(i),
      lel_d(i),
      cldtop_klev_d(i),
      jlcl_d(i),
      j0_d(i),
      jd_d(i),
      mflx_up_c,
      entr_up_c,
      detr_up_c,
      mflx_dn_c,
      entr_dn_c,
      mflx_net_c,
      s_upd_c,
      q_upd_c,
      ql_c,
      s_dnd_c,
      q_dnd_c,
      qst_c,
      cu_c,
      evp_c,
      pflx_c,
      rprd_c);
  });

  // Now get arrays
  std::vector<view2dr_d> vec2dr_out = {cu_d, detr_up_d, entr_dn_d, entr_up_d, evp_d, mflx_dn_d, mflx_net_d, mflx_up_d, pflx_d, q_dnd_d, q_upd_d, ql_d, qst_d, rprd_d, s_dnd_d, s_upd_d};
  std::vector<int> vec2dr_out_0_sizes = {d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols};
  std::vector<int> vec2dr_out_1_sizes = {d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pverp, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver};
  ekat::device_to_host({d.cu, d.detr_up, d.entr_dn, d.entr_up, d.evp, d.mflx_dn, d.mflx_net, d.mflx_up, d.pflx, d.q_dnd, d.q_upd, d.ql, d.qst, d.rprd, d.s_dnd, d.s_upd}, vec2dr_out_0_sizes, vec2dr_out_1_sizes, vec2dr_out);

  std::vector<view1di_d> vec1di_out = {j0_d, jd_d, jlcl_d, cldtop_klev_d};
  ekat::device_to_host({d.j0, d.jd, d.jlcl, d.cldtop_klev}, d.pcols, vec1di_out);

  zm_finalize_cxx();
}

void zm_closure(ZmClosureData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view1dr_d> vec1dr_in(4);
  ekat::host_to_device({d.cape, d.cld_base_mass_flux, d.dsubcld, d.t_pcl_lcl}, d.pcols, vec1dr_in);

  std::vector<view2dr_d> vec2dr_in(21);
  std::vector<int> vec2dr_in_0_sizes = {d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols, d.pcols};
  std::vector<int> vec2dr_in_1_sizes = {d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pver, d.pverp, d.pver};
  ekat::host_to_device({d.detr_up, d.mflx_dn, d.mflx_net, d.mflx_up, d.p_del, d.p_mid, d.q_dnd, d.q_int, d.q_mid, d.q_pcl_sat, d.q_upd, d.ql, d.qs, d.s_dnd, d.s_int, d.s_mid, d.s_upd, d.t_mid, d.t_pcl, d.z_int, d.z_mid}, vec2dr_in_0_sizes, vec2dr_in_1_sizes, vec2dr_in);

  std::vector<view1di_d> vec1di_in(4);
  ekat::host_to_device({d.cldtop_klev, d.lcl, d.lel, d.mx}, d.pcols, vec1di_in);

  view1dr_d
    cape_d(vec1dr_in[0]),
    cld_base_mass_flux_d(vec1dr_in[1]),
    dsubcld_d(vec1dr_in[2]),
    t_pcl_lcl_d(vec1dr_in[3]);

  view2dr_d
    detr_up_d(vec2dr_in[0]),
    mflx_dn_d(vec2dr_in[1]),
    mflx_net_d(vec2dr_in[2]),
    mflx_up_d(vec2dr_in[3]),
    p_del_d(vec2dr_in[4]),
    p_mid_d(vec2dr_in[5]),
    q_dnd_d(vec2dr_in[6]),
    q_int_d(vec2dr_in[7]),
    q_mid_d(vec2dr_in[8]),
    q_pcl_sat_d(vec2dr_in[9]),
    q_upd_d(vec2dr_in[10]),
    ql_d(vec2dr_in[11]),
    qs_d(vec2dr_in[12]),
    s_dnd_d(vec2dr_in[13]),
    s_int_d(vec2dr_in[14]),
    s_mid_d(vec2dr_in[15]),
    s_upd_d(vec2dr_in[16]),
    t_mid_d(vec2dr_in[17]),
    t_pcl_d(vec2dr_in[18]),
    z_int_d(vec2dr_in[19]),
    z_mid_d(vec2dr_in[20]);

  view1di_d
    cldtop_klev_d(vec1di_in[0]),
    lcl_d(vec1di_in[1]),
    lel_d(vec1di_in[2]),
    mx_d(vec1di_in[3]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);

  WSM wsm(d.pver, 3, policy);
  ZMF::ZmRuntimeOpt init_cp = ZMF::s_zm_opts;

  // unpack data scalars because we do not want the lambda to capture d
  const Real cape_threshold_in = d.cape_threshold_in;
  const Int msg = d.msg;
  const Int pver = d.pver;
  const Int pverp = d.pverp;

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto z_mid_c = ekat::subview(z_mid_d, i);
    const auto z_int_c = ekat::subview(z_int_d, i);
    const auto p_mid_c = ekat::subview(p_mid_d, i);
    const auto p_del_c = ekat::subview(p_del_d, i);
    const auto t_mid_c = ekat::subview(t_mid_d, i);
    const auto s_mid_c = ekat::subview(s_mid_d, i);
    const auto q_mid_c = ekat::subview(q_mid_d, i);
    const auto qs_c = ekat::subview(qs_d, i);
    const auto ql_c = ekat::subview(ql_d, i);
    const auto s_int_c = ekat::subview(s_int_d, i);
    const auto q_int_c = ekat::subview(q_int_d, i);
    const auto t_pcl_c = ekat::subview(t_pcl_d, i);
    const auto q_pcl_sat_c = ekat::subview(q_pcl_sat_d, i);
    const auto s_upd_c = ekat::subview(s_upd_d, i);
    const auto q_upd_c = ekat::subview(q_upd_d, i);
    const auto mflx_net_c = ekat::subview(mflx_net_d, i);
    const auto detr_up_c = ekat::subview(detr_up_d, i);
    const auto mflx_up_c = ekat::subview(mflx_up_d, i);
    const auto mflx_dn_c = ekat::subview(mflx_dn_d, i);
    const auto q_dnd_c = ekat::subview(q_dnd_d, i);
    const auto s_dnd_c = ekat::subview(s_dnd_d, i);

    ZMF::zm_closure(
      team,
      wsm.get_workspace(team),
      init_cp,
      pver,
      pverp,
      msg,
      cape_threshold_in,
      lcl_d(i),
      lel_d(i),
      cldtop_klev_d(i),
      mx_d(i),
      dsubcld_d(i),
      z_mid_c,
      z_int_c,
      p_mid_c,
      p_del_c,
      t_mid_c,
      s_mid_c,
      q_mid_c,
      qs_c,
      ql_c,
      s_int_c,
      q_int_c,
      t_pcl_lcl_d(i),
      t_pcl_c,
      q_pcl_sat_c,
      s_upd_c,
      q_upd_c,
      mflx_net_c,
      detr_up_c,
      mflx_up_c,
      mflx_dn_c,
      q_dnd_c,
      s_dnd_c,
      cape_d(i),
      cld_base_mass_flux_d(i));
  });

  // Now get arrays
  std::vector<view1dr_d> vec1dr_out = {cld_base_mass_flux_d};
  ekat::device_to_host({d.cld_base_mass_flux}, d.pcols, vec1dr_out);

  zm_finalize_cxx();
}

void zm_calc_output_tend(ZmCalcOutputTendData& d)
{
  zm_opts_init();

  // create device views and copy
  std::vector<view1dr_d> vec1dr_in(1);
  ekat::host_to_device({d.dsubcld}, d.pcols, vec1dr_in);

  std::vector<view2dr_d> vec2dr_in(16);
  ekat::host_to_device({d.cu, d.detr_up, d.dl, d.dqdt, d.dsdt, d.evp, d.mflx_dn, d.mflx_up, d.p_del, d.q_dnd, d.q_int, d.q_upd, d.ql, d.s_dnd, d.s_int, d.s_upd}, d.pcols, d.pver, vec2dr_in);

  std::vector<view1di_d> vec1di_in(2);
  ekat::host_to_device({d.cldtop_klev, d.mx}, d.pcols, vec1di_in);

  view1dr_d
    dsubcld_d(vec1dr_in[0]);

  view2dr_d
    cu_d(vec2dr_in[0]),
    detr_up_d(vec2dr_in[1]),
    dl_d(vec2dr_in[2]),
    dqdt_d(vec2dr_in[3]),
    dsdt_d(vec2dr_in[4]),
    evp_d(vec2dr_in[5]),
    mflx_dn_d(vec2dr_in[6]),
    mflx_up_d(vec2dr_in[7]),
    p_del_d(vec2dr_in[8]),
    q_dnd_d(vec2dr_in[9]),
    q_int_d(vec2dr_in[10]),
    q_upd_d(vec2dr_in[11]),
    ql_d(vec2dr_in[12]),
    s_dnd_d(vec2dr_in[13]),
    s_int_d(vec2dr_in[14]),
    s_upd_d(vec2dr_in[15]);

  view1di_d
    cldtop_klev_d(vec1di_in[0]),
    mx_d(vec1di_in[1]);

  const auto policy = ekat::TeamPolicyFactory<ExeSpace>::get_default_team_policy(d.pcols, d.pver);

  Int ktm, kbm;
  Kokkos::RangePolicy<ExeSpace> rpolicy(0, d.pcols);
  Kokkos::parallel_reduce("FindMinJt", rpolicy, KOKKOS_LAMBDA(const int i, Int& update) {
    if (cldtop_klev_d(i) < update) {
      update = cldtop_klev_d(i);
    }
  }, Kokkos::Min<Int>(ktm));

  Kokkos::parallel_reduce("FindMinMx", rpolicy, KOKKOS_LAMBDA(const int i, Int& update) {
    if (mx_d(i) < update) {
      update = mx_d(i);
    }
  }, Kokkos::Min<Int>(kbm));

  // unpack data scalars because we do not want the lambda to capture d
  const Int msg = d.msg;
  const Int pver = d.pver;
  const Int pverp = d.pverp;

  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    // Get single-column subviews of all inputs, shouldn't need any i-indexing
    // after this.
    const auto p_del_c = ekat::subview(p_del_d, i);
    const auto s_int_c = ekat::subview(s_int_d, i);
    const auto q_int_c = ekat::subview(q_int_d, i);
    const auto s_upd_c = ekat::subview(s_upd_d, i);
    const auto q_upd_c = ekat::subview(q_upd_d, i);
    const auto mflx_up_c = ekat::subview(mflx_up_d, i);
    const auto detr_up_c = ekat::subview(detr_up_d, i);
    const auto mflx_dn_c = ekat::subview(mflx_dn_d, i);
    const auto s_dnd_c = ekat::subview(s_dnd_d, i);
    const auto q_dnd_c = ekat::subview(q_dnd_d, i);
    const auto ql_c = ekat::subview(ql_d, i);
    const auto evp_c = ekat::subview(evp_d, i);
    const auto cu_c = ekat::subview(cu_d, i);
    const auto dsdt_c = ekat::subview(dsdt_d, i);
    const auto dqdt_c = ekat::subview(dqdt_d, i);
    const auto dl_c = ekat::subview(dl_d, i);

    ZMF::zm_calc_output_tend(
      team,
      pver,
      pverp,
      msg,
      cldtop_klev_d(i),
      mx_d(i),
      ktm,
      kbm,
      dsubcld_d(i),
      p_del_c,
      s_int_c,
      q_int_c,
      s_upd_c,
      q_upd_c,
      mflx_up_c,
      detr_up_c,
      mflx_dn_c,
      s_dnd_c,
      q_dnd_c,
      ql_c,
      evp_c,
      cu_c,
      dsdt_c,
      dqdt_c,
      dl_c);
  });

  // Now get arrays
  std::vector<view2dr_d> vec2dr_out = {dl_d, dqdt_d, dsdt_d};
  ekat::device_to_host({d.dl, d.dqdt, d.dsdt}, d.pcols, d.pver, vec2dr_out);

  zm_finalize_cxx();
}
// end glue impls

} // namespace zm
} // namespace scream
