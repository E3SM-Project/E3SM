#include <catch2/catch.hpp>

#include "share/remap/vertical_remapper.hpp"
#include "share/grid/point_grid.hpp"
#include "share/scorpio_interface/eamxx_scorpio_interface.hpp"
#include "share/util/eamxx_timing.hpp"
#include "share/field/field_utils.hpp"

namespace scream {

constexpr int vec_dim = 3;
constexpr auto P0 = VerticalRemapper::P0;
constexpr auto Mask = VerticalRemapper::Mask;
constexpr auto Top = VerticalRemapper::Top;
constexpr auto Bot = VerticalRemapper::Bot;
constexpr Real fill_val = constants::fill_value<Real>;

template<typename... Args>
void print (const std::string& fmt, const ekat::Comm& comm, Args&&... args) {
  if (comm.am_i_root()) {
    printf(fmt.c_str(),std::forward<Args>(args)...);
  }
}
// Overload for when there are no additional arguments
void print(const std::string& fmt, const ekat::Comm& comm) {
  if (comm.am_i_root()) {
    printf("%s",fmt.c_str());
  }
}

// Helper function to create a grid given the number of dof's and a comm group.
std::shared_ptr<AbstractGrid>
build_grid(const ekat::Comm& comm, const int nldofs, const int nlevs)
{
  using gid_type = AbstractGrid::gid_type;

  auto grid = std::make_shared<PointGrid>("src",nldofs,nlevs,comm);

  auto dofs = grid->get_dofs_gids();
  auto dofs_h = dofs.get_view<gid_type*,Host>();
  std::iota(dofs_h.data(),dofs_h.data()+nldofs,nldofs*comm.rank());
  dofs.sync_to_dev();

  return grid;
}

// Helper function to create fields
Field
create_field(const std::string& name,
             const std::shared_ptr<const AbstractGrid>& grid,
             const bool create_valid_mask, const bool twod,
             const bool vec, const FieldTag vtag = FieldTag::Invalid, const int ps = 1)
{
  using namespace ShortFieldTagsNames;
  constexpr int vec_dim = 3;
  auto fl = twod
          ? (vec ? grid->get_2d_vector_layout (vec_dim)
                 : grid->get_2d_scalar_layout ())
          : (vec ? grid->get_3d_vector_layout (vtag,vec_dim)
                 : grid->get_3d_scalar_layout (vtag));
  FieldIdentifier fid(name,fl,ekat::units::none,grid->name());
  Field f(fid);
  f.get_header().get_alloc_properties().request_allocation(ps);
  f.allocate_view();

  if (create_valid_mask) {
    f.create_valid_mask(Field::MaskInit::Valid);
  }
  return f;
}

// Helper function to set variable data
Real data_func(const int col, const int vec, const Real pres) {
  // Using a function that is linear in log(p), and depends on
  //   - col, the horizontal column,
  //   - vec, the vector dimension, and
  //   - pres, the current pressure
  // Should ensure that the interpolated values match exactly, since vertical interp is a linear interpolator in log(p).
  // Note, we don't use the level, because here the vertical interpolation is over log(p), so it represents the level.
  // Note: the pressures in these tests are large enough so that the result is always positive
  //       (we divide by the expected value to compute relative errors)
  return (col+1)*std::log(pres) + vec*100.0;
}

void compute_field (const Field& f, const Field& p)
{
  Field::view_host_t<const Real*> p1d;
  Field::view_host_t<const Real**> p2d;
  bool rank1 = p.rank()==1;
  const auto& l = f.get_header().get_identifier().get_layout();
  const int ncols = l.dims().front();
  const int nlevs = l.dims().back();
  if (rank1) {
    p1d = p.get_view<const Real*,Host>();
  } else {
    p2d = p.get_view<const Real**,Host>();
  }

  // Grab correct pressure (1d or 2d)
  auto pval = [&](int i, int k) {
    if (rank1) return p1d(k);
    else       return p2d(i,k);
  };

  switch (l.type()) {
    case LayoutType::Scalar2D:
    {
      const auto v = f.get_view<Real*,Host>();
      for (int i=0; i<ncols; ++i) {
        v(i) = i+1;
      }
    } break;
    case LayoutType::Vector2D:
    {
      const auto v = f.get_view<Real**,Host>();
      for (int i=0; i<ncols; ++i) {
        for (int j=0; j<vec_dim; ++j) {
          v(i,j) = i+1 + ncols*(j+1);
      }}
    } break;
    case LayoutType::Scalar3D:
    {
      const auto v = f.get_view<Real**,Host>();
      for (int i=0; i<ncols; ++i) {
        for (int j=0; j<nlevs; ++j) {
          v(i,j) = data_func(i,0,pval(i,j));
      }}
    } break;
    case LayoutType::Vector3D:
    {
      const auto v = f.get_view<Real***,Host>();
      for (int i=0; i<ncols; ++i) {
        for (int j=0; j<vec_dim; ++j) {
          for (int k=0; k<nlevs; ++k) {
            v(i,j,k) = data_func(i,j,pval(i,k));
      }}}
    } break;
    default:
      EKAT_ERROR_MSG ("Unexpected layout.\n");
  }
  f.sync_to_dev();
}

void extrapolate (const Field& p_src, const Field& p_tgt, const Field& f,
                  const VerticalRemapper::ExtrapType etype_top,
                  const VerticalRemapper::ExtrapType etype_bot)
{
  Field::view_host_t<const Real*>  p1d_src,p1d_tgt;
  Field::view_host_t<const Real**> p2d_src,p2d_tgt;
  if (p_src.rank()==1) {
    p1d_src = p_src.get_view<const Real*,Host>();
  } else {
    p2d_src = p_src.get_view<const Real**,Host>();
  }
  if (p_tgt.rank()==1) {
    p1d_tgt = p_tgt.get_view<const Real*,Host>();
  } else {
    p2d_tgt = p_tgt.get_view<const Real**,Host>();
  }

  auto pval = [&](auto p1d, auto p2d, int i, int k, int rank) {
    if (rank==1) return p1d(k);
    else         return p2d(i,k);
  };

  const auto& l = f.get_header().get_identifier().get_layout();
  const int ncols = l.dims().front();
  const int nlevs = l.dims().back();
  const int nlevs_src = p_src.get_header().get_identifier().get_layout().dims().back();
  auto mask = f.get_valid_mask();

  switch (l.type()) {
    case LayoutType::Scalar2D: break;
    case LayoutType::Vector2D: break;
    case LayoutType::Scalar3D:
    {
      const auto v = f.get_view<Real**,Host>();
      const auto m = mask.get_view<int**,Host>();

      for (int i=0; i<ncols; ++i) {
        auto pmin = pval(p1d_src,p2d_src,i,0,p_src.rank());
        auto pmax = pval(p1d_src,p2d_src,i,nlevs_src-1,p_src.rank());
        for (int j=0; j<nlevs; ++j) {
          auto p = pval(p1d_tgt,p2d_tgt,i,j,p_tgt.rank());
          if (p>pmax) {
            if (etype_bot==Mask) {
              v(i,j) = fill_val;
              m(i,j) = 0;
            } else {
              v(i,j) = data_func(i,0,pmax);
            }
          } else if (p<pmin) {
            if (etype_top==Mask) {
              v(i,j) = fill_val;
              m(i,j) = 0;
            } else {
              v(i,j) = data_func(i,0,pmin);
            }
          }
      }}
    } break;
    case LayoutType::Vector3D:
    {
      const auto v = f.get_view<Real***,Host>();
      const auto m = mask.get_view<int***,Host>();

      for (int i=0; i<ncols; ++i) {
        auto pmin = pval(p1d_src,p2d_src,i,0,p_src.rank());
        auto pmax = pval(p1d_src,p2d_src,i,nlevs_src-1,p_src.rank());
        for (int j=0; j<vec_dim; ++j) {
          for (int k=0; k<nlevs; ++k) {
            auto p = pval(p1d_tgt,p2d_tgt,i,k,p_tgt.rank());
            if (p>pmax) {
              if (etype_bot==Mask) {
                v(i,j,k) = fill_val;
                m(i,j,k) = 1;
              } else {
                v(i,j,k) = data_func(i,j,pmax);
              }
            } else if (p<pmin) {
              if (etype_top==Mask) {
                v(i,j,k) = fill_val;
                m(i,j,k) = 1;
              } else {
                v(i,j,k) = data_func(i,j,pmin);
              }
            }
      }}}
    } break;
    default:
      EKAT_ERROR_MSG ("Unexpected layout.\n");
  }
  f.sync_to_dev();

  mask.sync_to_dev();
}

// Helper function to create a remap file
void create_remap_file(const std::string& filename, const int nlevs, const std::vector<std::int64_t>& dofs_p, const std::vector<Real>& p_tgt) 
{
  scorpio::register_file(filename, scorpio::FileMode::Write);
  scorpio::define_dim(filename,"lev",nlevs);
  scorpio::define_var(filename,"p_levs",{"lev"},"real");
  scorpio::enddef(filename);

  scorpio::write_var(filename,"p_levs",p_tgt.data());

  scorpio::release_file(filename);
}

TEST_CASE ("create_tgt_grid") {

  // -------------------------------------- //
  //           Init MPI and PIO             //
  // -------------------------------------- //

  ekat::Comm comm(MPI_COMM_WORLD);

  print ("Testing retrieval of tgt grid from map file ...\n",comm);

  scorpio::init_subsystem(comm);

  // -------------------------------------- //
  //           Set grid/map sizes           //
  // -------------------------------------- //

  const int nlevs_src  = 2*SCREAM_PACK_SIZE + 2;  // Make sure we check what happens when the vertical extent is a little larger than the max PACK SIZE
  const int nlevs_tgt  = nlevs_src/2;
  const int nldofs = 1;

  // -------------------------------------- //
  //           Create a map file            //
  // -------------------------------------- //

  print (" -> creating map file ...\n",comm);


  std::string filename = "vertical_map_file_np" + std::to_string(comm.size()) + ".nc";

  // Create target pressure levels to be remapped onto
  const Real ptop_tgt = 1;
  const Real pbot_tgt = nlevs_src-2;
  const Real dp_tgt   = (pbot_tgt-ptop_tgt)/(nlevs_tgt-1);
  std::vector<std::int64_t> dofs_p(nlevs_tgt);
  std::iota(dofs_p.begin(),dofs_p.end(),0);
  std::vector<Real> p_tgt;
  for (int k=0; k<nlevs_tgt; ++k) {
    p_tgt.push_back(ptop_tgt + dp_tgt*k);
  }

  create_remap_file(filename, nlevs_tgt, dofs_p, p_tgt);
  print (" -> creating map file ... done!\n",comm);

  // -------------------------------------- //
  //             Build src grid             //
  // -------------------------------------- //

  print (" -> creating src grid ...\n",comm);
  auto src_grid = build_grid(comm, nldofs, nlevs_src);
  print (" -> creating src grid ... done!\n",comm);

  // -------------------------------------- //
  //           Retrieve tgt grid            //
  // -------------------------------------- //

  print (" -> retreiving tgt grid ...\n",comm);
  auto tgt_grid = VerticalRemapper::create_tgt_grid (src_grid,filename);
  print (" -> retreiving tgt grid ... done!\n",comm);

  // -------------------------------------- //
  //             Check tgt grid             //
  // -------------------------------------- //

  print (" -> checking tgt grid ...\n",comm);
  REQUIRE (tgt_grid->get_num_local_dofs()==src_grid->get_num_local_dofs());
  REQUIRE (tgt_grid->get_num_vertical_levels()==nlevs_tgt);
  REQUIRE (tgt_grid->has_geometry_data("p_levs"));
  auto p_levs = tgt_grid->get_geometry_data("p_levs");
  auto p_levs_v = p_levs.get_view<const Real*,Host>();
  for (int k=0; k<nlevs_tgt; ++k) {
    REQUIRE (p_tgt[k]==p_levs_v[k]);
  }

  print (" -> checking tgt grid ... done!\n",comm);

  // Clean up scorpio stuff
  scorpio::finalize_subsystem();

  print ("Testing retrieval of tgt grid from map file ...\n",comm);
}

TEST_CASE ("vertical_remapper") {
  using namespace ShortFieldTagsNames;
  // -------------------------------------- //
  //           Init MPI and PIO             //
  // -------------------------------------- //

  ekat::Comm comm(MPI_COMM_WORLD);

  print ("Testing vertical remapper ...\n",comm);

  scorpio::init_subsystem(comm);

  // -------------------------------------- //
  //           Set grid/map sizes           //
  // -------------------------------------- //

  const int nlevs_src  = 2*SCREAM_PACK_SIZE + 2;  // Make sure we check what happens when the vertical extent is a little larger than the max PACK SIZE
  const int nldofs = 1;

  // -------------------------------------- //
  //             Build src grid             //
  // -------------------------------------- //

  print (" -> creating src grid ...\n",comm);
  auto src_grid = build_grid(comm, nldofs, nlevs_src);
  print ("      nlevs src: %d\n",comm,nlevs_src);
  print (" -> creating src grid ...done!\n",comm);

  // Tgt grid must have same 2d layout as src grid
  REQUIRE_THROWS (std::make_shared<VerticalRemapper>(src_grid,build_grid(comm,nldofs+1,nlevs_src)));

  // Helper lambda, to create p_int profile. If it is a 3d field, make same profile on each col
  auto create_pint = [&](const auto& grid, const bool one_d, const Real ptop, const Real pbot) {
    using namespace ShortFieldTagsNames;
    auto tag = grid->get_vkind()==AbstractGrid::VKind::Model ? ILEV : LEVP;
    auto layout = one_d ? grid->get_vertical_layout(tag)
                        : grid->get_3d_scalar_layout(tag);
    FieldIdentifier fid("p_int",layout,ekat::units::Pa,grid->name());
    Field pint (fid);
    pint.get_header().get_alloc_properties().request_allocation(SCREAM_PACK_SIZE);
    pint.allocate_view();

    bool p_grid = grid->get_vkind()==AbstractGrid::VKind::Pressure;
    int num_intervals = grid->get_num_vertical_levels();
    if (p_grid)
      --num_intervals;
    const Real dp = (pbot-ptop)/num_intervals;

    if (one_d) {
      auto pv = pint.get_view<Real*,Host>();
      pv(num_intervals) = pbot;
      for (int k=num_intervals; k>0; --k) {
        pv(k-1) = pv(k) - dp;
      }
    } else {
      auto pv = pint.get_view<Real**,Host>();
      for (int i=0; i<nldofs; ++i) {
        pv(i,num_intervals) = pbot;
        for (int k=num_intervals; k>0; --k) {
          pv(i,k-1) = pv(i,k) - dp;
        }
      }
    }
    pint.sync_to_dev();
    return pint;
  };

  // Helper lambda to create pmid from pint
  auto create_pmid = [&](const Field& pint) {
    using namespace ShortFieldTagsNames;
    auto fid_int = pint.get_header().get_identifier();
    auto layout = fid_int.get_layout();
    if (layout.tags().back()==LEVP) {
      return pint;
    }
    int nlevs = layout.dims().back()-1;
    layout.strip_dim(ILEV);
    layout.append_dim(LEV,nlevs);
    FieldIdentifier fid("p_mid",layout,ekat::units::Pa,fid_int.get_grid_name());
    Field pmid(fid);
    pmid.get_header().get_alloc_properties().request_allocation(SCREAM_PACK_SIZE);
    pmid.allocate_view();
    if (pmid.rank()==1) {
      auto pint_v = pint.get_view<const Real*,Host>();
      auto pmid_v = pmid.get_view<      Real*,Host>();
      for (int k=0; k<nlevs; ++k) {
        pmid_v(k) = 0.5*(pint_v(k) + pint_v(k+1));
      }
    } else {
      auto pint_v = pint.get_view<const Real**,Host>();
      auto pmid_v = pmid.get_view<      Real**,Host>();
      for (int i=0; i<nldofs; ++i) {
        for (int k=0; k<nlevs; ++k) {
          pmid_v(i,k) = 0.5*(pint_v(i,k) + pint_v(i,k+1));
        }
      }
    }
    pmid.sync_to_dev();
    return pmid;
  };

  const Real ptop_src = 50;
  const Real pbot_src = 1000;

  // Test tgt grid with 2x and 0.5x as many levels as src grid
  for (int nlevs_tgt : {nlevs_src/2, 2*nlevs_src}) {
    for (bool src_1d : {true, false}) {
      for (bool tgt_1d : {true, false}) {
        for (auto etype_top : {P0, Mask}) {
          for (auto etype_bot : {P0, Mask}) {
            print ("************************************************\n",comm);
            print ("      nlevs tgt: %d\n",comm,nlevs_tgt);
            print ("      src pressure is 1d: %s\n",comm,src_1d ? "true" : "false");
            print ("      tgt pressure is 1d: %s\n",comm,tgt_1d ? "true" : "false");
            print ("      extrap type at top: %s\n",comm,etype_top==P0 ? "p0" : "masked");
            print ("      extrap type at bot: %s\n",comm,etype_bot==P0 ? "p0" : "masked");
            print ("************************************************\n",comm);

            print (" -> creating tgt grid ...\n",comm);
            auto tgt_grid = src_grid->clone("tgt",true);
            tgt_grid->reset_vertical_configuration(nlevs_tgt, AbstractGrid::VKind::Pressure);
            print (" -> creating tgt grid ...done!\n",comm);

            print (" -> creating src/tgt pressure fields ...\n",comm);
            auto pint_src   = create_pint(src_grid, src_1d, ptop_src, pbot_src);
            auto pmid_src   = create_pmid(pint_src);

            // Make ptop_tgt<ptop_src and psurf_tgt>psurf_src, so we do have extrapolation
            const Real ptop_tgt = 10;
            const Real pbot_tgt = 1020;
            auto pint_tgt   = create_pint(tgt_grid, tgt_1d, ptop_tgt, pbot_tgt);
            auto pmid_tgt   = create_pmid(pint_tgt);
            print (" -> creating src/tgt pressure fields ... done!\n",comm);

            print (" -> creating fields ... done!\n",comm);
            auto src_s2d   = create_field("s2d",  src_grid,false,true,false);
            auto src_v2d   = create_field("v2d",  src_grid,false,true,true);
            auto src_s3d_m = create_field("s3d_m",src_grid,false,false,false,LEV, 1);
            auto src_s3d_i = create_field("s3d_i",src_grid,false,false,false,ILEV,SCREAM_PACK_SIZE);
            auto src_v3d_m = create_field("v3d_m",src_grid,false,false,true ,LEV, 1);
            auto src_v3d_i = create_field("v3d_i",src_grid,false,false,true ,ILEV,SCREAM_PACK_SIZE);

            auto tgt_s2d   = create_field("s2d",  tgt_grid,false,true,false);
            auto tgt_v2d   = create_field("v2d",  tgt_grid,false,true,true);
            auto tgt_s3d_m = create_field("s3d_m",tgt_grid,false,false,false,LEVP, 1);
            auto tgt_s3d_i = create_field("s3d_i",tgt_grid,false,false,false,LEVP, SCREAM_PACK_SIZE);
            auto tgt_v3d_m = create_field("v3d_m",tgt_grid,false,false,true ,LEVP, 1);
            auto tgt_v3d_i = create_field("v3d_i",tgt_grid,false,false,true ,LEVP, SCREAM_PACK_SIZE);

            // For expected fields, also create the mask extra data
            auto expected_s2d   = create_field("s2d",  tgt_grid,true,true,false);
            auto expected_v2d   = create_field("v2d",  tgt_grid,true,true,true);
            auto expected_s3d_m = create_field("s3d_m",tgt_grid,true,false,false,LEVP, 1);
            auto expected_s3d_i = create_field("s3d_i",tgt_grid,true,false,false,LEVP, SCREAM_PACK_SIZE);
            auto expected_v3d_m = create_field("v3d_m",tgt_grid,true,false,true ,LEVP, 1);
            auto expected_v3d_i = create_field("v3d_i",tgt_grid,true,false,true ,LEVP, SCREAM_PACK_SIZE);
            print (" -> creating fields ... done!\n",comm);

            // -------------------------------------- //
            //     Register fields in the remapper    //
            // -------------------------------------- //

            print (" -> creating and initializing remapper ...\n",comm);
            auto remap = std::make_shared<VerticalRemapper>(src_grid,tgt_grid);
            remap->set_source_pressure (pmid_src);
            remap->set_source_pressure (pint_src);
            remap->set_target_pressure (pmid_tgt);
            remap->set_target_pressure (pint_tgt);
            remap->set_extrapolation_type(etype_top,Top);
            remap->set_extrapolation_type(etype_bot,Bot);

            remap->register_field(src_s2d,  tgt_s2d);
            remap->register_field(src_v2d,  tgt_v2d);
            remap->register_field(src_s3d_m,tgt_s3d_m);
            remap->register_field(src_s3d_i,tgt_s3d_i);
            remap->register_field(src_v3d_m,tgt_v3d_m);
            remap->register_field(src_v3d_i,tgt_v3d_i);
            remap->registration_ends();
            print (" -> creating and initializing remapper ... done!\n",comm);

            // -------------------------------------- //
            //       Generate data for src fields     //
            // -------------------------------------- //

            print (" -> generate fields data ...\n",comm);
            compute_field(src_s2d,  pmid_src);
            compute_field(src_v2d,  pmid_src);
            compute_field(src_s3d_m,pmid_src);
            compute_field(src_s3d_i,pint_src);
            compute_field(src_v3d_m,pmid_src);
            compute_field(src_v3d_i,pint_src);

            // Pre-compute what we expect the tgt fields to be
            compute_field(expected_s2d,  pmid_tgt);
            compute_field(expected_v2d,  pmid_tgt);
            compute_field(expected_s3d_m,pmid_tgt);
            compute_field(expected_s3d_i,pint_tgt);
            compute_field(expected_v3d_m,pmid_tgt);
            compute_field(expected_v3d_i,pint_tgt);

            extrapolate(pmid_src,pmid_tgt,expected_s2d,  etype_top,etype_bot);
            extrapolate(pmid_src,pmid_tgt,expected_v2d,  etype_top,etype_bot);
            extrapolate(pmid_src,pmid_tgt,expected_s3d_m,etype_top,etype_bot);
            extrapolate(pint_src,pint_tgt,expected_s3d_i,etype_top,etype_bot);
            extrapolate(pmid_src,pmid_tgt,expected_v3d_m,etype_top,etype_bot);
            extrapolate(pint_src,pint_tgt,expected_v3d_i,etype_top,etype_bot);
            print (" -> generate fields data ... done!\n",comm);

            // -------------------------------------- //
            //              Perform remap             //
            // -------------------------------------- //

            // No bwd remap
            REQUIRE_THROWS(remap->remap_bwd());

            print (" -> run remap ...\n",comm);
            remap->remap_fwd();
            print (" -> run remap ... done!\n",comm);

            // -------------------------------------- //
            //          Check remapped fields         //
            // -------------------------------------- //

            using namespace Catch::Matchers;
            // NOTE: weights depend on differences of log(p), so we allow for a bit more roundoff
            Real tol = 100*std::numeric_limits<Real>::epsilon();

            auto check = [&](const Field& computed, Field& expected) {
              // Only compare where the expected field is valid
              auto mask = expected.get_valid_mask();
              auto rel_diff = computed.clone("rel_diff", CloneFlags::CopyData);
              rel_diff.create_valid_mask();
              rel_diff.get_valid_mask().deep_copy(mask);
              rel_diff.update(expected,1,-1);
              // By construction, expected fields are always > 0, so we can divide
              rel_diff.scale_inv(expected);

              // Now set rel_diff=0 where mask==0, so we don't pollute the norm with masked-out entries
              rel_diff.deep_copy(0,mask,true);
              using Catch::Matchers::WithinAbs;
              REQUIRE_THAT (inf_norm(rel_diff).as<Real>(), WithinAbs(0,tol));
            };

            print (" -> check tgt fields ...\n",comm);
            check(tgt_s2d,expected_s2d);
            check(tgt_v2d,expected_v2d);
            check(tgt_s3d_m,expected_s3d_m);
            check(tgt_v3d_m,expected_v3d_m);
            check(tgt_s3d_i,expected_s3d_i);
            check(tgt_v3d_i,expected_v3d_i);
            print (" -> check tgt fields ... done!\n",comm);
          }
        }
      }
    }
  }

  // Clean up scorpio stuff
  scorpio::finalize_subsystem();

  print ("Testing vertical remapper ... done!\n",comm);
}

// A tgt level interpolated from a filled src level must be filled (and masked
// out), while all other tgt levels must be interpolated as usual.
TEST_CASE ("vertical_remapper_filled_src") {
  using namespace ShortFieldTagsNames;

  ekat::Comm comm(MPI_COMM_WORLD);

  const int ncols = 2;
  const int nlevs_src = 2*SCREAM_PACK_SIZE + 2;
  // Every src midpoint, and every point halfway between two of them
  const int nlevs_tgt = 2*nlevs_src - 1;

  auto src_grid = build_grid(comm, ncols, nlevs_src);
  auto tgt_grid = src_grid->clone("tgt",true);
  tgt_grid->reset_vertical_configuration(nlevs_tgt, AbstractGrid::VKind::Pressure);

  // p_int = 50,150,..., so that p_mid = 100,200,...; p_tgt = 100,150,200,...
  auto create_p = [&](const std::string& name, const std::shared_ptr<const AbstractGrid>& grid,
                      const FieldTag tag, const Real p0, const Real dp) {
    FieldIdentifier fid(name,grid->get_vertical_layout(tag),ekat::units::Pa,grid->name());
    Field p(fid);
    p.get_header().get_alloc_properties().request_allocation(SCREAM_PACK_SIZE);
    p.allocate_view();
    auto pv = p.get_view<Real*,Host>();
    for (int k=0; k<fid.get_layout().dims().back(); ++k) {
      pv(k) = p0 + dp*k;
    }
    p.sync_to_dev();
    return p;
  };
  auto pmid_src = create_p("p_mid",src_grid,LEV, 100,100);
  auto pint_src = create_p("p_int",src_grid,ILEV, 50,100);
  auto p_tgt    = create_p("p_int",tgt_grid,LEVP,100, 50);

  // The masked-out src entries: one level in col 0 (and, for vectors, not in the last cmp).
  // Masking the second to last level (when kfill is nlevs_src-2) checks that the last tgt level,
  // which coincides with the last src level, is not masked out. We use the mirrored level, so that
  // a tgt mask shared by a masked field and an unmasked field would show.
  int kfill;
  auto is_filled = [&](const int icol, const int icmp, const int k) {
    return icol==0 and icmp<vec_dim-1 and k==nlevs_src-1-kfill;
  };

  // Set a (masked) src field, and mask out its invalid entries (the value is left alone)
  auto fill_src = [&](const Field& f, const Field& p) {
    compute_field(f,p);
    const bool vec = f.rank()==3;
    const int nlevs = f.get_header().get_identifier().get_layout().dims().back();
    f.get_valid_mask().sync_to_host();
    for (int i=0; i<ncols; ++i) {
      for (int j=0; j<(vec ? vec_dim : 1); ++j) {
        for (int k=0; k<nlevs; ++k) {
          if (not is_filled(i,j,k)) continue;
          if (vec) f.get_valid_mask().get_view<int***,Host>()(i,j,k) = 0;
          else     f.get_valid_mask().get_view<int**, Host>()(i,k)   = 0;
        }
      }
    }
    f.sync_to_dev();
    f.get_valid_mask().sync_to_dev();
  };

  // Check a tgt field, given the src pressure and whether the src had filled entries
  auto check = [&](const Field& f, const Field& p_src, const bool src_filled, const bool tgt_masked) {
    const bool vec = f.rank()==3;
    const int nlevs = p_src.get_header().get_identifier().get_layout().dims().back();
    auto ps = p_src.get_view<const Real*,Host>();
    auto pt = p_tgt.get_view<const Real*,Host>();
    f.sync_to_host();
    REQUIRE (f.has_valid_mask()==tgt_masked);
    if (tgt_masked) {
      f.get_valid_mask().sync_to_host();
    }
    const Real tol = 100*std::numeric_limits<Real>::epsilon();
    int num_filled = 0;
    for (int i=0; i<ncols; ++i) {
      for (int j=0; j<(vec ? vec_dim : 1); ++j) {
        for (int k=0; k<nlevs_tgt; ++k) {
          const Real x = pt(k);
          // All tgt levels are within the src range, by construction
          REQUIRE ((x>=ps(0) and x<=ps(nlevs-1)));
          // A src level has nonzero weight iff x is strictly between its neighbors
          bool expect_fill = false;
          for (int ks=0; ks<nlevs; ++ks) {
            const bool weighted = (ks==0 or x>ps(ks-1)) and (ks==nlevs-1 or x<ps(ks+1));
            expect_fill |= src_filled and weighted and is_filled(i,j,ks);
          }
          const Real val = vec ? f.get_view<const Real***,Host>()(i,j,k)
                               : f.get_view<const Real**,Host>()(i,k);
          CAPTURE (f.name(),i,j,k,x,val);
          if (expect_fill) {
            REQUIRE (val==fill_val);
            ++num_filled;
          } else {
            const Real expected = data_func(i,vec ? j : 0,x);
            REQUIRE (std::abs(val-expected)<=tol*expected);
          }
          if (tgt_masked) {
            const int m = vec ? f.get_valid_mask().get_view<const int***,Host>()(i,j,k)
                              : f.get_valid_mask().get_view<const int**,Host>()(i,k);
            REQUIRE (m==(expect_fill ? 0 : 1));
          }
        }
      }
    }
    // One filled src level spoils 3 tgt levels: itself, and one on each side
    REQUIRE (num_filled==(src_filled ? 3*(vec ? vec_dim-1 : 1) : 0));
  };

  for (int k : {1, nlevs_src-2}) {
    kfill = k;
    CAPTURE (kfill);
    for (auto etype : {Mask, P0}) {
      // A src with a valid mask, and a src without
      auto src_masked = create_field("masked",src_grid,true ,false,false,LEV, 1);
      auto src_plain  = create_field("plain", src_grid,false,false,false,LEV, 1);
      // A vector field on interfaces, with packs
      auto src_vec_m  = create_field("vec_m", src_grid,true ,false,true ,ILEV,SCREAM_PACK_SIZE);

      auto tgt_masked = create_field("masked",tgt_grid,false,false,false,LEVP,1);
      auto tgt_plain  = create_field("plain", tgt_grid,false,false,false,LEVP,1);
      auto tgt_vec_m  = create_field("vec_m", tgt_grid,false,false,true ,LEVP,SCREAM_PACK_SIZE);

      auto remap = std::make_shared<VerticalRemapper>(src_grid,tgt_grid);
      remap->set_source_pressure (pmid_src);
      remap->set_source_pressure (pint_src);
      remap->set_target_pressure (p_tgt);
      remap->set_extrapolation_type(etype);

      remap->register_field(src_masked,tgt_masked);
      remap->register_field(src_plain, tgt_plain);
      remap->register_field(src_vec_m, tgt_vec_m);
      remap->registration_ends();

      fill_src(src_masked,pmid_src);
      compute_field(src_plain,pmid_src);
      fill_src(src_vec_m,pint_src);

      remap->remap_fwd();

      // The tgt of a masked src is masked, whatever the extrapolation type. The tgt of an unmasked
      // src is masked only if we mask when extrapolating
      const bool plain_has_mask = etype==Mask;
      check(tgt_masked,pmid_src,true ,true);
      check(tgt_vec_m, pint_src,true ,true);
      // The plain field has the layout of the masked one, but must not get its mask
      check(tgt_plain, pmid_src,false,plain_has_mask);
    }
  }
}

// The interpolation must be linear in log(p) (NOT in p), and log(p) must be
// recomputed when (and only when) needed. Pressure must be strictly positive.
TEST_CASE ("vertical_remapper_log_pressure") {
  using namespace ShortFieldTagsNames;

  ekat::Comm comm(MPI_COMM_WORLD);

  const int ncols = 2;
  const int nlevs_src = 2;
  const int nlevs_tgt = 1;

  auto src_grid = build_grid(comm, ncols, nlevs_src);
  auto tgt_grid = src_grid->clone("tgt",true);
  tgt_grid->reset_vertical_configuration(nlevs_tgt, AbstractGrid::VKind::Pressure);

  // 1d pressure profiles, so that the data can be set by hand
  auto create_p = [&](const std::string& name, const std::shared_ptr<const AbstractGrid>& grid,
                      const FieldTag tag, const std::vector<Real>& vals) {
    FieldIdentifier fid(name,grid->get_vertical_layout(tag),ekat::units::Pa,grid->name());
    Field p(fid);
    p.allocate_view();
    auto pv = p.get_view<Real*,Host>();
    for (int k=0; k<static_cast<int>(vals.size()); ++k) {
      pv(k) = vals[k];
    }
    p.sync_to_dev();
    return p;
  };
  auto set_p = [](const Field& p, const std::vector<Real>& vals) {
    auto pv = p.get_view<Real*,Host>();
    for (int k=0; k<static_cast<int>(vals.size()); ++k) {
      pv(k) = vals[k];
    }
    p.sync_to_dev();
  };

  auto p_src = create_p("p_mid",src_grid,LEV, {100,400});
  auto p_tgt = create_p("p_tgt",tgt_grid,LEVP,{200});

  auto src = create_field("f",src_grid,false,false,false,LEV, 1);
  auto tgt = create_field("f",tgt_grid,false,false,false,LEVP,1);
  auto set_src = [&](const Real f0, const Real f1) {
    auto v = src.get_view<Real**,Host>();
    for (int i=0; i<ncols; ++i) {
      v(i,0) = f0;
      v(i,1) = f1;
    }
    src.sync_to_dev();
  };
  auto check_tgt = [&](const Real expected) {
    tgt.sync_to_host();
    auto v = tgt.get_view<const Real**,Host>();
    const Real tol = 100*std::numeric_limits<Real>::epsilon();
    for (int i=0; i<ncols; ++i) {
      REQUIRE (std::abs(v(i,0)-expected)<=tol*std::abs(expected));
    }
  };

  auto build_remap = [&](const bool src_static) {
    auto remap = std::make_shared<VerticalRemapper>(src_grid,tgt_grid);
    remap->set_source_pressure (p_src,src_static);
    remap->set_target_pressure (p_tgt);
    remap->register_field(src,tgt);
    remap->registration_ends();
    return remap;
  };

  SECTION ("linear_in_log_p") {
    // p=200 is the geometric mean of 100 and 400: linear interp in log(p) gives
    // the average of the two values (while linear interp in p would give 1/3 of the way)
    auto remap = build_remap(false);
    set_src(1,3);
    remap->remap_fwd();
    check_tgt(2);

    // Another weight: p=100*4^0.25 should be 1/4 of the way
    set_p(p_tgt,{100*std::pow(Real(4),Real(0.25))});
    remap->remap_fwd();
    check_tgt(1.5);
  }

  SECTION ("recompute_when_needed") {
    set_src(1,3);

    // Invalid time stamp: we cannot tell if p changed, so log(p) is recomputed at every call
    {
      auto remap = build_remap(false);
      remap->remap_fwd();
      check_tgt(2);
      // p=200 is now 1/4 of the way (in log) between 100 and 1600
      set_p(p_src,{100,1600});
      remap->remap_fwd();
      check_tgt(1.5);
      set_p(p_src,{100,400});
      remap->remap_fwd();
      check_tgt(2);
    }

    // Valid time stamp, which we update when changing p
    {
      set_p(p_src,{100,400});
      set_p(p_tgt,{200});
      auto remap = build_remap(false);
      auto& tracking = p_src.get_header().get_tracking();
      tracking.update_time_stamp(util::TimeStamp(2000,1,1,0,0,0));
      remap->remap_fwd();
      check_tgt(2);

      // Same ts, same p: nothing to recompute (and the result is the same)
      remap->remap_fwd();
      check_tgt(2);

      // New ts and new p: must recompute
      set_p(p_src,{100,1600});
      tracking.update_time_stamp(util::TimeStamp(2000,1,1,0,0,1));
      remap->remap_fwd();
      check_tgt(1.5);
    }
  }

  SECTION ("static_pressure") {
    set_p(p_src,{100,400});
    set_p(p_tgt,{200});
    set_src(1,3);
    auto remap = build_remap(true);
    remap->remap_fwd();
    check_tgt(2);

    // Data changes, but p does not. This must not be an issue
    set_src(2,6);
    remap->remap_fwd();
    check_tgt(4);
  }

  SECTION ("non_positive_pressure") {
    set_src(1,3);
    for (Real bad : {Real(0),Real(-1)}) {
      set_p(p_src,{bad,400});
      set_p(p_tgt,{200});
      auto remap = build_remap(false);
      REQUIRE_THROWS (remap->remap_fwd());
    }
    set_p(p_src,{100,400});
    for (Real bad : {Real(0),Real(-1)}) {
      set_p(p_tgt,{bad});
      auto remap = build_remap(false);
      REQUIRE_THROWS (remap->remap_fwd());
    }
  }
}

} // namespace scream
