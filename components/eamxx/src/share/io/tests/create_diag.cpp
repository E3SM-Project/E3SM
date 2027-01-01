#include "catch2/catch.hpp"

#include "share/diagnostics/register_diagnostics.hpp"

#include "share/io/eamxx_dexpr_diags.hpp"
#include "share/io/eamxx_io_utils.hpp"
#include "share/grid/point_grid.hpp"

#include <ekat_string_utils.hpp>

#include <algorithm>

namespace scream {

TEST_CASE("create_diag")
{
  ekat::Comm comm(MPI_COMM_WORLD);

  register_diagnostics();

  // Create a grid
  const int ncols = 3*comm.size();
  const int nlevs = 10;
  auto grid = create_point_grid("physics",ncols,nlevs,comm);

  // Some diags look up geometry data as they are constructed
  grid->create_geometry_data("area",grid->get_2d_scalar_layout()).deep_copy(1.0);
  grid->create_geometry_data("lat", grid->get_2d_scalar_layout()).deep_copy(0.0);

  SECTION ("precip_mass_flux") {
    auto d1 = create_diagnostic("precip_liq_surf_mass_flux",grid);
    REQUIRE (std::dynamic_pointer_cast<PrecipSurfMassFlux>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("precip_type")=="liq");

    auto d2 = create_diagnostic("precip_ice_surf_mass_flux",grid);
    REQUIRE (std::dynamic_pointer_cast<PrecipSurfMassFlux>(d2)!=nullptr);
    REQUIRE (d2->get_params().get<std::string>("precip_type")=="ice");

    auto d3 = create_diagnostic("precip_total_surf_mass_flux",grid);
    REQUIRE (std::dynamic_pointer_cast<PrecipSurfMassFlux>(d3)!=nullptr);
    REQUIRE (d3->get_params().get<std::string>("precip_type")=="total");
  }

  SECTION ("water_and_number_path") {
    auto d1 = create_diagnostic("LiqWaterPath",grid);
    REQUIRE (std::dynamic_pointer_cast<WaterPath>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("water_kind")=="Liq");

    auto d2 = create_diagnostic("IceWaterPath",grid);
    REQUIRE (std::dynamic_pointer_cast<WaterPath>(d2)!=nullptr);
    REQUIRE (d2->get_params().get<std::string>("water_kind")=="Ice");

    auto d3 = create_diagnostic("RainWaterPath",grid);
    REQUIRE (std::dynamic_pointer_cast<WaterPath>(d3)!=nullptr);
    REQUIRE (d3->get_params().get<std::string>("water_kind")=="Rain");

    auto d4 = create_diagnostic("RimeWaterPath",grid);
    REQUIRE (std::dynamic_pointer_cast<WaterPath>(d4)!=nullptr);
    REQUIRE (d4->get_params().get<std::string>("water_kind")=="Rime");

    auto d5 = create_diagnostic("VapWaterPath",grid);
    REQUIRE (std::dynamic_pointer_cast<WaterPath>(d5)!=nullptr);
    REQUIRE (d5->get_params().get<std::string>("water_kind")=="Vap");

    // Each name is one of the outputs of NumberPath, which computes all three
    for (const std::string n : {"LiqNumberPath","IceNumberPath","RainNumberPath"}) {
      auto d = create_diagnostic(n,grid);
      REQUIRE (std::dynamic_pointer_cast<NumberPath>(d)!=nullptr);
      const auto& outs = d->get_outputs();
      REQUIRE (outs.size()==3);
      for (const std::string o : {"LiqNumberPath","IceNumberPath","RainNumberPath"}) {
        REQUIRE (outs.count(o)==1);
      }
    }
  }

  SECTION ("vapor_flux") {
    auto d1 = create_diagnostic("MeridionalVapFlux",grid);
    REQUIRE (std::dynamic_pointer_cast<VaporFlux>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("wind_component")=="Meridional");

    auto d2 = create_diagnostic("ZonalVapFlux",grid);
    REQUIRE (std::dynamic_pointer_cast<VaporFlux>(d2)!=nullptr);
    REQUIRE (d2->get_params().get<std::string>("wind_component")=="Zonal");
  }

  SECTION ("pot_temp") {
    auto d1 = create_diagnostic("LiqPotentialTemperature",grid);
    REQUIRE (std::dynamic_pointer_cast<PotentialTemperature>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("temperature_kind")=="Liq");

    auto d2 = create_diagnostic("PotentialTemperature",grid);
    REQUIRE (std::dynamic_pointer_cast<PotentialTemperature>(d2)!=nullptr);
    REQUIRE (d2->get_params().get<std::string>("temperature_kind")=="Tot");
  }

  SECTION ("vert_layer") {
    auto d1 = create_diagnostic("z_mid",grid);
    REQUIRE (std::dynamic_pointer_cast<VerticalLayer>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("vert_location")=="mid");
    auto d2 = create_diagnostic("z_int",grid);
    REQUIRE (std::dynamic_pointer_cast<VerticalLayer>(d2)!=nullptr);
    REQUIRE (d2->get_params().get<std::string>("vert_location")=="int");

    auto d3 = create_diagnostic("height_mid",grid);
    REQUIRE (std::dynamic_pointer_cast<VerticalLayer>(d3)!=nullptr);
    REQUIRE (d3->get_params().get<std::string>("vert_location")=="mid");
    auto d4 = create_diagnostic("height_int",grid);
    REQUIRE (std::dynamic_pointer_cast<VerticalLayer>(d4)!=nullptr);
    REQUIRE (d4->get_params().get<std::string>("vert_location")=="int");

    auto d5 = create_diagnostic("geopotential_mid",grid);
    REQUIRE (std::dynamic_pointer_cast<VerticalLayer>(d5)!=nullptr);
    REQUIRE (d5->get_params().get<std::string>("vert_location")=="mid");
    auto d6 = create_diagnostic("geopotential_int",grid);
    REQUIRE (std::dynamic_pointer_cast<VerticalLayer>(d6)!=nullptr);
    REQUIRE (d6->get_params().get<std::string>("vert_location")=="int");

    auto d7 = create_diagnostic("dz",grid);
    REQUIRE (std::dynamic_pointer_cast<VerticalLayer>(d7)!=nullptr);
    REQUIRE (d7->get_params().get<std::string>("vert_location")=="mid");
  }

  // ==========================================================================
  //  Expression syntax
  // ==========================================================================
  // Anything but a plain name goes to the dexpr front end, which drives the
  // factory from the parsed expression. Operands go down by canonical
  // expression string and come back through create_diagnostic one at a time.

  SECTION ("dexpr_operators") {
    auto d1 = create_diagnostic("(qc+qv)*p_mid",grid);
    REQUIRE (std::dynamic_pointer_cast<BinaryOp>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("arg1")=="(qc+qv)");
    REQUIRE (d1->get_params().get<std::string>("arg2")=="p_mid");
    REQUIRE (d1->get_params().get<std::string>("binary_op")=="times");
    // The field is named after the request, not after "(qc+qv)_times_p_mid"
    REQUIRE (d1->get_params().get<std::string>("output_field_name")=="(qc+qv)*p_mid");

    // ...and the operand resolves on its own when it comes back around.
    auto inner = create_diagnostic("(qc+qv)",grid);
    REQUIRE (std::dynamic_pointer_cast<BinaryOp>(inner)!=nullptr);
    REQUIRE (inner->get_params().get<std::string>("arg1")=="qc");
    REQUIRE (inner->get_params().get<std::string>("arg2")=="qv");
    REQUIRE (inner->get_params().get<std::string>("binary_op")=="plus");

    auto d2 = create_diagnostic("T_mid-p_mid",grid);
    REQUIRE (d2->get_params().get<std::string>("binary_op")=="minus");
    auto d3 = create_diagnostic("T_mid/p_mid",grid);
    REQUIRE (d3->get_params().get<std::string>("binary_op")=="over");
  }

  SECTION ("dexpr_unary_minus") {
    // No diagnostic negates a field, so '-X' goes through BinaryOp as (-1)*X.
    auto d1 = create_diagnostic("-T_mid",grid);
    REQUIRE (std::dynamic_pointer_cast<BinaryOp>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("arg1")=="-1");
    REQUIRE (d1->get_params().get<std::string>("arg2")=="T_mid");
    REQUIRE (d1->get_params().get<std::string>("binary_op")=="times");
    // -1 is a scalar, so only T_mid is requested as an input field
    REQUIRE (d1->get_input_fields_names().size()==1);
    REQUIRE (d1->get_input_fields_names().front()=="T_mid");

    // Prefix binds tighter than '*', so '-qc*qv' is '(-qc)*qv'...
    auto d2 = create_diagnostic("-qc*qv",grid);
    REQUIRE (d2->get_params().get<std::string>("binary_op")=="times");
    REQUIRE (d2->get_params().get<std::string>("arg1")=="(-qc)");
    REQUIRE (d2->get_params().get<std::string>("arg2")=="qv");
    // ...and the negated operand resolves on its own when it comes back around
    auto inner = create_diagnostic("(-qc)",grid);
    REQUIRE (inner->get_params().get<std::string>("arg1")=="-1");
    REQUIRE (inner->get_params().get<std::string>("arg2")=="qc");
  }

  SECTION ("dexpr_operator_precedence") {
    // '*' binds tighter than '+'.
    auto d1 = create_diagnostic("qc+qv*p_mid",grid);
    REQUIRE (d1->get_params().get<std::string>("binary_op")=="plus");
    REQUIRE (d1->get_params().get<std::string>("arg1")=="qc");
    REQUIRE (d1->get_params().get<std::string>("arg2")=="(qv*p_mid)");
  }

  SECTION ("dexpr_numeric_literals") {
    // p_mid/100 must not look for a field called "100".
    auto d1 = create_diagnostic("p_mid/100",grid);
    REQUIRE (std::dynamic_pointer_cast<BinaryOp>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("arg2")=="100");
    // 100 is a scalar, so it is not requested as an input field
    REQUIRE (d1->get_input_fields_names().size()==1);
    REQUIRE (d1->get_input_fields_names().front()=="p_mid");

    auto d2 = create_diagnostic("T_mid*0.5",grid);
    REQUIRE (d2->get_params().get<std::string>("arg2")=="0.5");
    REQUIRE (d2->get_input_fields_names().size()==1);
  }

  SECTION ("dexpr_composition_is_unambiguous") {
    // Operands go down as canonical expression strings, parenthesized, so a
    // nested operand cannot be mis-bound when it comes back around.
    auto d1 = create_diagnostic("qc.where(p_mid>100) + qv",grid);
    REQUIRE (std::dynamic_pointer_cast<BinaryOp>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("arg1")=="qc.where((p_mid>100))");
    REQUIRE (d1->get_params().get<std::string>("arg2")=="qv");

    auto lhs = create_diagnostic("qc.where((p_mid>100))",grid);
    REQUIRE (std::dynamic_pointer_cast<ConditionalSampling>(lhs)!=nullptr);
    REQUIRE (lhs->get_params().get<std::string>("field_name")=="qc");
    REQUIRE (lhs->get_params().get<std::string>("condition_lhs")=="p_mid");
    REQUIRE (lhs->get_params().get<std::string>("condition_cmp")=="gt");
    REQUIRE (lhs->get_params().get<std::string>("condition_rhs")=="100");

    // Two levels of nesting
    auto d2 = create_diagnostic("(qc.where(p_mid>100) + qv) * T_mid",grid);
    REQUIRE (d2->get_params().get<std::string>("arg1")=="(qc.where((p_mid>100))+qv)");
    REQUIRE (d2->get_params().get<std::string>("binary_op")=="times");
  }

  SECTION ("dexpr_isel") {
    auto d1 = create_diagnostic("T_mid.isel(lev=3)",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldAtLevel>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("field_name")=="T_mid");
    REQUIRE (d1->get_params().get<std::string>("vertical_location")=="lev_3");

    // xarray negative indexing; -1 is the one we can resolve without the
    // level count.
    auto d2 = create_diagnostic("T_mid.isel(lev=-1)",grid);
    REQUIRE (d2->get_params().get<std::string>("vertical_location")=="model_bot");
    REQUIRE_THROWS (create_diagnostic("T_mid.isel(lev=-2)",grid));

    // lev=0 is the model top; there is no separate label for it
    auto d3 = create_diagnostic("T_mid.isel(lev=0)",grid);
    REQUIRE (d3->get_params().get<std::string>("vertical_location")=="lev_0");
    REQUIRE_THROWS (create_diagnostic("T_mid.isel(lev='model_top')",grid));
  }

  SECTION ("dexpr_broadcast") {
    auto d1 = create_diagnostic("T_mid.broadcast_like(qv)",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldBroadcast>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("field_name")=="T_mid");
    REQUIRE (d1->get_params().get<std::string>("target_name")=="qv");

    // Both the receiver and the target can be expressions
    auto d2 = create_diagnostic("(qc+qv).broadcast_like(T_mid*2)",grid);
    REQUIRE (d2->get_params().get<std::string>("field_name")=="(qc+qv)");
    REQUIRE (d2->get_params().get<std::string>("target_name")=="(T_mid*2)");

    // Exactly one positional arg, no keywords
    REQUIRE_THROWS (create_diagnostic("T_mid.broadcast_like()",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.broadcast_like(qv,qc)",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.broadcast_like(input=qv)",grid));
  }

  SECTION ("dexpr_interp") {
    // The coordinate is the field that holds it: its name tells the coordinate and the layer
    auto d1 = create_diagnostic("T_mid.interp(p_mid=500,units='hPa')",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldVerticalInterp>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("vertical_coordinate")=="p");
    REQUIRE (d1->get_params().get<std::string>("vertical_layer")=="mid");
    REQUIRE (d1->get_params().get<std::string>("value")=="500");
    REQUIRE (d1->get_params().get<std::string>("units")=="hPa");

    // Pa is the default, matching the units everything else in EAMxx uses
    auto d2 = create_diagnostic("T_mid.interp(p_mid=50000)",grid);
    REQUIRE (d2->get_params().get<std::string>("units")=="Pa");

    // Interface fields are interpolated in an interface coordinate
    auto d3 = create_diagnostic("T_int.interp(p_int=500,units='hPa')",grid);
    REQUIRE (d3->get_params().get<std::string>("vertical_coordinate")=="p");
    REQUIRE (d3->get_params().get<std::string>("vertical_layer")=="int");

    // The heights above the surface and above the sea level are different coordinates
    auto d4 = create_diagnostic("T_mid.interp(height_mid=10)",grid);
    REQUIRE (d4->get_params().get<std::string>("vertical_coordinate")=="height");
    REQUIRE (d4->get_params().get<std::string>("vertical_layer")=="mid");
    REQUIRE (d4->get_params().get<std::string>("value")=="10");
    REQUIRE (d4->get_params().get<std::string>("units")=="m");
    auto d5 = create_diagnostic("T_int.interp(z_int=10)",grid);
    REQUIRE (d5->get_params().get<std::string>("vertical_coordinate")=="z");
    REQUIRE (d5->get_params().get<std::string>("vertical_layer")=="int");

    // Exactly one coordinate
    REQUIRE_THROWS (create_diagnostic("T_mid.interp(p_mid=500,z_mid=10)",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.interp(p_mid=500,p_int=500)",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.interp()",grid));
    // The keywords that named the coordinate by what it is, or its reference, are gone
    REQUIRE_THROWS (create_diagnostic("T_mid.interp(p=500)",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.interp(z_mid=10,reference='surface')",grid));
    // Heights are in meters
    REQUIRE_THROWS (create_diagnostic("T_mid.interp(height_mid=10,units='km')",grid));
  }

  SECTION ("dexpr_reductions") {
    auto d1 = create_diagnostic("T_mid.mean('col')",grid);
    REQUIRE (std::dynamic_pointer_cast<HorizAvg>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("field_name")=="T_mid");

    auto d2 = create_diagnostic("T_mid.mean('lev')",grid);
    REQUIRE (std::dynamic_pointer_cast<VertContract>(d2)!=nullptr);
    REQUIRE (d2->get_params().get<std::string>("contract_method")=="avg");

    auto d3 = create_diagnostic("T_mid.sum('lev')",grid);
    REQUIRE (std::dynamic_pointer_cast<VertContract>(d3)!=nullptr);
    REQUIRE (d3->get_params().get<std::string>("contract_method")=="sum");

    auto d4 = create_diagnostic("T_mid.mean('lev',weights='dp')",grid);
    REQUIRE (d4->get_params().get<std::string>("weighting_method")=="dp");
    REQUIRE (d4->get_params().get<std::string>("weight_name","").empty());

    // The weights may be a field or an expression; they go down by name, like the receiver
    auto d5 = create_diagnostic("T_mid.mean('lev',weights=cldfrac_tot)",grid);
    REQUIRE (std::dynamic_pointer_cast<VertContract>(d5)!=nullptr);
    REQUIRE (d5->get_params().get<std::string>("field_name")=="T_mid");
    REQUIRE (d5->get_params().get<std::string>("weight_name")=="cldfrac_tot");
    REQUIRE (d5->get_params().get<std::string>("contract_method")=="avg");
    REQUIRE (d5->get_params().get<std::string>("weighting_method","none")=="none");

    auto d6 = create_diagnostic("(qc+qi).sum('lev',weights=pseudo_density/gravit)",grid);
    REQUIRE (std::dynamic_pointer_cast<VertContract>(d6)!=nullptr);
    REQUIRE (d6->get_params().get<std::string>("contract_method")=="sum");
    REQUIRE (d6->get_params().get<std::string>("field_name").find("qi")!=std::string::npos);
    REQUIRE (d6->get_params().get<std::string>("weight_name").find("gravit")!=std::string::npos);

    REQUIRE_THROWS (create_diagnostic("T_mid.mean('time')",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.sum('col')",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.mean('col',weights='dp')",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.mean('col',weights=pseudo_density)",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.sum('lev',weights=2)",grid));
  }

  SECTION ("dexpr_where") {
    auto d1 = create_diagnostic("T_mid.where(qv>0.01)",grid);
    REQUIRE (std::dynamic_pointer_cast<ConditionalSampling>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("condition_rhs")=="0.01");
    REQUIRE (d1->get_params().get<std::string>("condition_cmp")=="gt");

    // The special operand names: 'mask' (the 0/1 indicator) and 'lev'
    auto d2 = create_diagnostic("mask.where(lev>5)",grid);
    REQUIRE (d2->get_params().get<std::string>("field_name")=="mask");
    REQUIRE (d2->get_params().get<std::string>("condition_lhs")=="lev");

    auto d3 = create_diagnostic("T_mid.where(qv<=0.01)",grid);
    REQUIRE (d3->get_params().get<std::string>("condition_cmp")=="le");
    auto d4 = create_diagnostic("T_mid.where(qv!=0)",grid);
    REQUIRE (d4->get_params().get<std::string>("condition_cmp")=="ne");

    // ConditionalSampling takes exactly one comparison
    REQUIRE_THROWS (create_diagnostic("T_mid.where(qv>0 and qc<1)",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.where(qv)",grid));
    // ...and a comparison is meaningless anywhere else
    REQUIRE_THROWS (create_diagnostic("T_mid>0",grid));
  }

  SECTION ("dexpr_other_calls") {
    auto d1 = create_diagnostic("T_mid.derivative('p_mid')",grid);
    REQUIRE (std::dynamic_pointer_cast<VertDerivative>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("derivative_method")=="p");
    REQUIRE_THROWS (create_diagnostic("T_mid.derivative('t')",grid));
    // the bare shorthands are gone; name the coordinate
    REQUIRE_THROWS (create_diagnostic("T_mid.derivative('p')",grid));

    auto d2 = create_diagnostic("T_mid.histogram(bins=[0,1.5,2])",grid);
    REQUIRE (std::dynamic_pointer_cast<Histogram>(d2)!=nullptr);
    REQUIRE (d2->get_params().get<std::string>("bin_configuration")=="0_1.5_2");
    // Edges are passed down as dexpr renders them
    auto d2b = create_diagnostic("T_mid.histogram(bins=[0,1e3])",grid);
    REQUIRE (d2b->get_params().get<std::string>("bin_configuration")=="0_1000.0");
    REQUIRE_THROWS (create_diagnostic("T_mid.histogram(bins=[0])",grid));

    auto d3 = create_diagnostic("T_mid.zonal_mean(bins=20)",grid);
    REQUIRE (std::dynamic_pointer_cast<ZonalAvg>(d3)!=nullptr);
    REQUIRE (d3->get_params().get<std::string>("number_of_zonal_bins")=="20");
    REQUIRE_THROWS (create_diagnostic("T_mid.zonal_mean(bins=-1)",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.zonal_mean(bins='many')",grid));

    auto d4 = create_diagnostic("T_mid.shift(time=1)",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldPrev>(d4)!=nullptr);
    REQUIRE (d4->get_params().get<std::string>("field_name")=="T_mid");
    // A positive shift looks back, as in xarray. -1 would look ahead, which we
    // cannot do, and is the mistake isel(lev=-1) invites.
    REQUIRE_THROWS (create_diagnostic("T_mid.shift(time=-1)",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.shift(time=0)",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.shift(time=2)",grid));
    REQUIRE_THROWS (create_diagnostic("T_mid.prev()",grid));

    auto d5 = create_diagnostic("T_mid.over_dt()",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldOverDt>(d5)!=nullptr);
  }

  SECTION ("dexpr_tend") {
    // Shorthand for (X-X.shift(time=1)).over_dt().
    auto d1 = create_diagnostic("T_mid.tend()",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldOverDt>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("field_name")=="(T_mid-T_mid.shift((time=1)))");

    // The expansion is the canonical rendering, so writing it out by hand
    // resolves to the same diag.
    auto diff = create_diagnostic("(T_mid-T_mid.shift(time=1))",grid);
    REQUIRE (std::dynamic_pointer_cast<BinaryOp>(diff)!=nullptr);
    REQUIRE (diff->get_params().get<std::string>("binary_op")=="minus");
    REQUIRE (diff->get_params().get<std::string>("arg2")=="T_mid.shift((time=1))");

    auto prev = create_diagnostic("T_mid.shift(time=1)",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldPrev>(prev)!=nullptr);
  }

  SECTION ("dexpr_searchsorted") {
    // The level index interp(..) depends on; the receiver picks the coordinate
    auto d1 = create_diagnostic("p_mid.searchsorted(500,units='hPa')",grid);
    REQUIRE (std::dynamic_pointer_cast<VerticalLevelIndex>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("vertical_coordinate")=="p");
    REQUIRE (d1->get_params().get<std::string>("value")=="500");
    REQUIRE (d1->get_params().get<std::string>("units")=="hPa");
    REQUIRE (d1->get_params().get<std::string>("vertical_layer")=="mid");

    auto d2 = create_diagnostic("p_int.searchsorted(50000)",grid);
    REQUIRE (d2->get_params().get<std::string>("units")=="Pa");
    REQUIRE (d2->get_params().get<std::string>("vertical_layer")=="int");

    auto d3 = create_diagnostic("z_mid.searchsorted(1000)",grid);
    REQUIRE (std::dynamic_pointer_cast<VerticalLevelIndex>(d3)!=nullptr);
    REQUIRE (d3->get_params().get<std::string>("vertical_coordinate")=="z");
    REQUIRE (d3->get_params().get<std::string>("units")=="m");
    auto d4 = create_diagnostic("height_int.searchsorted(10,units='m')",grid);
    REQUIRE (d4->get_params().get<std::string>("vertical_coordinate")=="height");
    REQUIRE (d4->get_params().get<std::string>("vertical_layer")=="int");

    // interp(..) asks for exactly these names
    auto fp = create_diagnostic("T_mid.interp(p_mid=500,units='hPa')",grid);
    const auto& fp_in = fp->get_input_fields_names();
    REQUIRE (std::find(fp_in.begin(),fp_in.end(),"p_mid.searchsorted(500,units='hPa')")!=fp_in.end());
    auto fz = create_diagnostic("T_mid.interp(height_mid=10)",grid);
    const auto& fz_in = fz->get_input_fields_names();
    REQUIRE (std::find(fz_in.begin(),fz_in.end(),"height_mid.searchsorted(10,units='m')")!=fz_in.end());
    // ...and only for the layer of the coordinate it names
    REQUIRE (std::find(fz_in.begin(),fz_in.end(),"height_int.searchsorted(10,units='m')")==fz_in.end());
    auto fi = create_diagnostic("T_int.interp(height_int=10)",grid);
    const auto& fi_in = fi->get_input_fields_names();
    REQUIRE (std::find(fi_in.begin(),fi_in.end(),"height_int.searchsorted(10,units='m')")!=fi_in.end());
    REQUIRE (std::find(fi_in.begin(),fi_in.end(),"height_mid.searchsorted(10,units='m')")==fi_in.end());

    REQUIRE_THROWS (create_diagnostic("T_mid.searchsorted(500)",grid));
    REQUIRE_THROWS (create_diagnostic("p_mid.searchsorted()",grid));
  }

  SECTION ("dexpr_aerocom") {
    // A field at cloud top is a sum weighted by the AeroCom weights
    const std::string w_top = "cldfrac_tot.aerocom_weights('top')";
    auto d1 = create_diagnostic("T_mid.sum('lev', weights=" + w_top + ")",grid);
    REQUIRE (std::dynamic_pointer_cast<VertContract>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("field_name")=="T_mid");
    REQUIRE (d1->get_params().get<std::string>("contract_method")=="sum");

    // The weights go down by name, and that name builds them
    const auto& d1_in = d1->get_input_fields_names();
    const auto w_name = d1->get_params().get<std::string>("weight_name");
    REQUIRE (std::find(d1_in.begin(),d1_in.end(),w_name)!=d1_in.end());
    auto w = create_diagnostic(w_name,grid);
    REQUIRE (std::dynamic_pointer_cast<AeroComWeights>(w)!=nullptr);
    REQUIRE (w->get_params().get<std::string>("position")=="top");
    REQUIRE (w->get_params().get<std::string>("phase")=="none");
    REQUIRE (w->get_input_fields_names()==std::list<std::string>{"cldfrac_tot","qc","qi"});

    // Two fields at the same position and phase ask for the same weights
    auto d2 = create_diagnostic("nc.sum('lev', weights=cldfrac_tot.aerocom_weights('top', phase='liq'))",grid);
    auto d3 = create_diagnostic("(nc*pseudo_density/dz/gravit/cldfrac_tot.where(cldfrac_tot>0))"
                                ".sum('lev', weights=cldfrac_tot.aerocom_weights('top', phase='liq'))",grid);
    REQUIRE (d2->get_params().get<std::string>("weight_name")==d3->get_params().get<std::string>("weight_name"));
    auto w2 = create_diagnostic(d2->get_params().get<std::string>("weight_name"),grid);
    REQUIRE (w2->get_params().get<std::string>("phase")=="liq");

    // The cloud fraction seen from below is the sum of the weights
    auto d4 = create_diagnostic("cldfrac_tot.aerocom_weights('bot', phase='ice').sum('lev')",grid);
    REQUIRE (std::dynamic_pointer_cast<VertContract>(d4)!=nullptr);
    // unweighted: the diag fills in an empty weight_name
    REQUIRE (d4->get_params().get<std::string>("weight_name").empty());
    REQUIRE (d4->get_params().get<std::string>("field_name").find("aerocom_weights")!=std::string::npos);

    REQUIRE_THROWS (create_diagnostic("cldfrac_tot.aerocom_weights('middle')",grid));
    REQUIRE_THROWS (create_diagnostic("cldfrac_tot.aerocom_weights('top',phase='water')",grid));
    REQUIRE_THROWS (create_diagnostic("cldfrac_tot.aerocom_weights(top)",grid));
    REQUIRE_THROWS (create_diagnostic("cldfrac_tot.aerocom_weights()",grid));
    REQUIRE_THROWS (create_diagnostic("qc.aerocom_weights('top')",grid));
  }

  SECTION ("dexpr_rejects") {
    // Unknown function: the message names what IS available
    REQUIRE_THROWS (create_diagnostic("T_mid.iselect(lev=1)",grid));
    // Unknown keyword
    REQUIRE_THROWS (create_diagnostic("T_mid.isel(levl=1)",grid));
    // Free-standing spelling of a method
    REQUIRE_THROWS (create_diagnostic("mean(T_mid,'lev')",grid));
    // Operators with no diagnostic behind them
    REQUIRE_THROWS (create_diagnostic("!T_mid",grid));
    // Attribute access with no call
    REQUIRE_THROWS (create_diagnostic("T_mid.prev",grid));
    // An expression must produce a field
    REQUIRE_THROWS (create_diagnostic("[1,2]",grid));
    // A non-name on the lhs of '=' is not a keyword argument, so it counts
    // against the positional arity rather than dereferencing a null name
    REQUIRE_THROWS (create_diagnostic("T_mid.isel(1=2)",grid));
  }

  SECTION ("dexpr_math_functions") {
    auto get = [](const std::shared_ptr<AbstractDiagnostic>& d, const std::string& p) {
      return d->get_params().get<std::string>(p);
    };

    for (std::string op : {"log","exp","sqrt","abs"}) {
      auto d = create_diagnostic(op + "(qv)",grid);
      REQUIRE (std::dynamic_pointer_cast<UnaryMath>(d)!=nullptr);
      REQUIRE (get(d,"op")==op);
      REQUIRE (get(d,"field_name")=="qv");
      // 'invalid' defaults to 'nan' (UnaryMath stores it as it reads it)
      if (op=="log" or op=="sqrt") {
        REQUIRE (get(d,"invalid")=="nan");
      }
      REQUIRE_FALSE (d->get_params().isParameter("units"));
      REQUIRE (get(d,"output_field_name")==op + "(qv)");
    }

    // The keywords go down as they are
    auto d1 = create_diagnostic("log(T_mid,invalid='mask',units='ignore')",grid);
    REQUIRE (get(d1,"invalid")=="mask");
    REQUIRE (get(d1,"units")=="ignore");
    auto d2 = create_diagnostic("sqrt(qv,invalid='nan')",grid);
    REQUIRE (get(d2,"invalid")=="nan");
    auto d3 = create_diagnostic("exp(qv,units='check')",grid);
    REQUIRE (get(d3,"units")=="check");
    // ...but only the values each one takes
    REQUIRE_THROWS (create_diagnostic("log(qv,invalid='zero')",grid));
    REQUIRE_THROWS (create_diagnostic("log(qv,invalid=1)",grid));
    REQUIRE_THROWS (create_diagnostic("log(qv,units='K')",grid));
    // ...and only where they apply
    REQUIRE_THROWS (create_diagnostic("exp(qv,invalid='mask')",grid));
    REQUIRE_THROWS (create_diagnostic("sqrt(qv,units='ignore')",grid));
    REQUIRE_THROWS (create_diagnostic("abs(qv,invalid='mask')",grid));

    // pow(X,p) and X**p are the same diag class. The exponent is a number, or a
    // fraction of two integers, and goes down as written (a negative one as a number)
    // (or a constant: see below)
    auto p1 = create_diagnostic("pow(T_mid,2)",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(p1)!=nullptr);
    REQUIRE (get(p1,"base")=="T_mid");
    REQUIRE (get(p1,"exponent")=="2");
    auto p2 = create_diagnostic("T_mid**2",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(p2)!=nullptr);
    REQUIRE (get(p2,"base")=="T_mid");
    REQUIRE (get(p2,"exponent")=="2");
    REQUIRE (get(create_diagnostic("pow(qv,-0.5,invalid='mask')",grid),"invalid")=="mask");
    REQUIRE (get(create_diagnostic("pow(qv,-0.5,invalid='mask')",grid),"exponent")=="-0.5");
    REQUIRE (get(create_diagnostic("qv**(-1)",grid),"exponent")=="-1");
    REQUIRE (get(create_diagnostic("qv**-1",grid),"exponent")=="-1");
    REQUIRE (get(create_diagnostic("qv**(1/3)",grid),"exponent")=="1/3");
    REQUIRE (get(create_diagnostic("pow(qv,-2/3)",grid),"exponent")=="-2/3");
    REQUIRE (get(create_diagnostic("pow(qv,1e-1)",grid),"exponent")=="0.1");
    // Only the form 'n/d' is a fraction. X**1/3 is (X**1)/3
    auto p3 = create_diagnostic("qv**1/3",grid);
    REQUIRE (std::dynamic_pointer_cast<BinaryOp>(p3)!=nullptr);
    REQUIRE (get(p3,"arg1")=="(qv**1)");
    // '**' binds tighter than '*' and than a prefix minus
    auto p4 = create_diagnostic("2*qv**2",grid);
    REQUIRE (std::dynamic_pointer_cast<BinaryOp>(p4)!=nullptr);
    REQUIRE (get(p4,"arg2")=="(qv**2)");
    auto p5 = create_diagnostic("-qv**2",grid);
    REQUIRE (get(p5,"arg2")=="(qv**2)");
    // The exponent must be a number, an integer fraction, or a constant (a physical constant,
    // or an expression of them and numbers). A constant goes down by name
    auto k1 = create_diagnostic("pow(p_mid/P0,Rair/Cpair)",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(k1)!=nullptr);
    REQUIRE (get(k1,"base")=="(p_mid/P0)");
    REQUIRE (get(k1,"exponent")=="(Rair/Cpair)");
    REQUIRE (get(create_diagnostic("qv**(Rair/Cpair)",grid),"exponent")=="(Rair/Cpair)");
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(create_diagnostic("pow(qv,1.5/2)",grid))!=nullptr);
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(create_diagnostic("pow(qv,(1+1)/3)",grid))!=nullptr);
    // Negated constants are constants
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(create_diagnostic("pow(qv,-Rair/Cpair)",grid))!=nullptr);
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(create_diagnostic("qv**(-(Rair/Cpair))",grid))!=nullptr);
    // A constant can be raised to a field, e.g. dBZ to linear reflectivity
    auto b1 = create_diagnostic("10**(qv/10)",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(b1)!=nullptr);
    REQUIRE (get(b1,"base")=="10");
    REQUIRE (get(b1,"exponent")=="(qv/10)");
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(create_diagnostic("pow(Rair/Cpair,qv)",grid))!=nullptr);
    // ...and a constant to a constant is a constant (a FieldPow too)
    auto b2 = create_diagnostic("pow(2,1/3)",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(b2)!=nullptr);
    REQUIRE (get(b2,"base")=="2");
    REQUIRE (get(b2,"exponent")=="1/3");
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(create_diagnostic("2**3",grid))!=nullptr);
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(create_diagnostic("pow(Rair,2)",grid))!=nullptr);
    // ...also if it is made of physical constants, as a normalization constant would be. It goes down by name
    auto b3 = create_diagnostic("pow(Rair/Cpair,2)",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(b3)!=nullptr);
    REQUIRE (get(b3,"base")=="(Rair/Cpair)");
    // ...and it is an operand like any other
    REQUIRE (std::dynamic_pointer_cast<BinaryOp>(create_diagnostic("T_mid/pow(Rair*Tmelt,2)",grid))!=nullptr);
    // Anything else is not a constant
    REQUIRE_THROWS (create_diagnostic("pow(qv,-T_mid)",grid));
    REQUIRE_THROWS (create_diagnostic("pow(qv,T_mid)",grid));
    REQUIRE_THROWS (create_diagnostic("qv**T_mid",grid));
    REQUIRE_THROWS (create_diagnostic("pow(qv,qv/Rair)",grid));
    REQUIRE_THROWS (create_diagnostic("qv**2**3",grid));    // qv**(2**3)
    REQUIRE_THROWS (create_diagnostic("pow(qv,'2')",grid));
    // The same keywords as the others, with the same checks
    REQUIRE_THROWS (create_diagnostic("pow(qv,2,invalid='zero')",grid));
    REQUIRE_THROWS (create_diagnostic("pow(qv,2,units='K')",grid));
    REQUIRE_THROWS (create_diagnostic("pow(qv,2,units='ignore')",grid));  // pow has no 'units' (its output has u^p)

    // Operands go down by name, and come back around
    auto c1 = create_diagnostic("log(qv+qc)",grid);
    REQUIRE (get(c1,"field_name")=="(qv+qc)");
    auto c2 = create_diagnostic("sqrt(p_mid/P0)",grid);
    REQUIRE (get(c2,"field_name")=="(p_mid/P0)");
    auto c2b = create_diagnostic("pow(p_mid/P0,0.25)",grid);
    REQUIRE (std::dynamic_pointer_cast<FieldPow>(c2b)!=nullptr);
    REQUIRE (get(c2b,"base")=="(p_mid/P0)");
    // ...and compose with methods, either way around
    auto c3 = create_diagnostic("log(qv).mean('lev')",grid);
    REQUIRE (std::dynamic_pointer_cast<VertContract>(c3)!=nullptr);
    REQUIRE (get(c3,"field_name")=="log(qv)");
    auto c4 = create_diagnostic("log(qv.mean('lev'))",grid);
    REQUIRE (std::dynamic_pointer_cast<UnaryMath>(c4)!=nullptr);
    REQUIRE (get(c4,"field_name")=="qv.mean('lev')");

    // One spelling each: functions are not methods, and methods are not functions
    REQUIRE_THROWS_WITH (create_diagnostic("qv.log()",grid),
                         Catch::Contains("'log' is a function, not a method"));
    REQUIRE_THROWS_WITH (create_diagnostic("mean(T_mid,'lev')",grid),
                         Catch::Contains("'mean' is a method, not a function"));
    // Arity
    REQUIRE_THROWS (create_diagnostic("log()",grid));
    REQUIRE_THROWS (create_diagnostic("log(qv,qc)",grid));
    REQUIRE_THROWS (create_diagnostic("sqrt(qv,qc)",grid));
    REQUIRE_THROWS (create_diagnostic("pow(qv)",grid));
    // A callee that is not a name
    REQUIRE_THROWS (create_diagnostic("(qv+qc)(2)",grid));
  }

  SECTION ("dexpr_negative_literals") {
    // A negated numeric literal is passed down as a number, not as "(-2)"
    auto d1 = create_diagnostic("T_mid*(-2)",grid);
    REQUIRE (std::dynamic_pointer_cast<BinaryOp>(d1)!=nullptr);
    REQUIRE (d1->get_params().get<std::string>("arg2")=="-2");
    REQUIRE (d1->get_input_fields_names().size()==1);
    REQUIRE (d1->get_input_fields_names().front()=="T_mid");

    auto d2 = create_diagnostic("-2*T_mid",grid);
    REQUIRE (d2->get_params().get<std::string>("arg1")=="-2");
    REQUIRE (d2->get_params().get<std::string>("arg2")=="T_mid");
    REQUIRE (d2->get_input_fields_names().size()==1);

    auto d3 = create_diagnostic("T_mid.where(qv>-1)",grid);
    REQUIRE (std::dynamic_pointer_cast<ConditionalSampling>(d3)!=nullptr);
    REQUIRE (d3->get_params().get<std::string>("condition_rhs")=="-1");
    auto d4 = create_diagnostic("T_mid.where(qv<=-0.5)",grid);
    REQUIRE (d4->get_params().get<std::string>("condition_rhs")=="-0.5");
    // The lhs of a where() condition must be a field
    REQUIRE_THROWS (create_diagnostic("qc.where(-1<qv)",grid));
    REQUIRE_THROWS (create_diagnostic("qc.where(0.5>qv)",grid));

    // A negated field is still an operand by name
    auto d5 = create_diagnostic("T_mid*(-qv)",grid);
    REQUIRE (d5->get_params().get<std::string>("arg2")=="(-qv)");
  }

  SECTION ("dexpr_histogram_edges") {
    // The edges, as the Histogram diag reads them back from its configuration
    auto edges = [&](const std::string& expr) {
      auto h = create_diagnostic(expr,grid);
      std::vector<double> vals;
      for (const auto& s : ekat::split(h->get_params().get<std::string>("bin_configuration"),"_")) {
        vals.push_back(std::stod(s));
      }
      return vals;
    };
    // Small edges, large ones, and negative ones
    REQUIRE (edges("qc.histogram(bins=[0,1e-5,1e-4])")==std::vector<double>{0,1e-5,1e-4});
    REQUIRE (edges("qc.histogram(bins=[0.5,1e15,1e30])")==std::vector<double>{0.5,1e15,1e30});
    REQUIRE (edges("qc.histogram(bins=[-1.5,-1e-3,0,2])")==std::vector<double>{-1.5,-1e-3,0,2});

    // Edges must be numbers, in increasing order
    REQUIRE_THROWS (create_diagnostic("qc.histogram(bins=[qv,1])",grid));
    REQUIRE_THROWS (create_diagnostic("qc.histogram(bins=['0','1'])",grid));
    REQUIRE_THROWS (create_diagnostic("qc.histogram(bins=[1,-1])",grid));
  }

  SECTION ("dexpr_leaves_plain_names_alone") {
    // A bare identifier is a diag class name or a typo; the factory decides.
    auto d1 = create_diagnostic("AtmosphereDensity",grid);
    REQUIRE (std::dynamic_pointer_cast<AtmDensity>(d1)!=nullptr);
    REQUIRE_FALSE (d1->get_params().isParameter("from_expression"));

    REQUIRE_THROWS (create_diagnostic("NotADiagnostic",grid));
  }

  SECTION ("dexpr_marks_what_it_built") {
    // Customers must tell an expression from a plain name, since an
    // expression needs a ':=' output name.
    auto d1 = create_diagnostic("(qc+qv)*p_mid",grid);
    REQUIRE (d1->get_params().isParameter("from_expression"));
    REQUIRE (d1->get_params().get<bool>("from_expression"));
  }

}

} // namespace scream
