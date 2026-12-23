#include <catch2/catch.hpp>
#include <numeric>

#include "share/field/field.hpp"
#include "share/field/field_utils.hpp"

#include "share/core/eamxx_setup_random_test.hpp"

namespace {

TEST_CASE("field", "") {
  using namespace scream;
  using namespace ShortFieldTagsNames;
  using namespace ekat::units;

  auto seed = get_random_test_seed();

  // Subfields
  SECTION("subfield") {
    std::vector<FieldTag> t1 = {COL, CMP, LEV};
    std::vector<int> d1 = {3, 10, 24};

    FieldIdentifier fid1("3d", {t1, d1}, m / s, "some_grid");

    Field f1(fid1);
    f1.allocate_view();
    randomize_uniform(f1, seed++, 0.01, 0.99);

    const int idim = 1;
    const int ivar = 2;

    auto f2 = f1.subfield(idim, ivar);

    // A single-slice subfield along dim1 of a rank==3 parent is not contiguous,
    // but is still LayoutRight-compatible (Kokkos has special LayoutRightPadded
    // for this specific case).
    REQUIRE(f2.get_header().get_alloc_properties().contiguous() == false);
    REQUIRE(f2.get_header().get_alloc_properties().allows_layout_right() == true);

    // Wrong rank for the subfield f2
    REQUIRE_THROWS(f2.get_view<Real***>());

    auto v3d_h = f1.get_view<Real***, Host>();
    auto v2d_h = f2.get_view<Real**, Host>();
    for (int i = 0; i < d1[0]; ++i)
      for (int k = 0; k < d1[2]; ++k) {
        REQUIRE(v3d_h(i, ivar, k) == v2d_h(i, k));
      }

    // Check that the mask is kept in sync
    auto mask = f1.create_valid_mask();

    auto f3 = f1.subfield(idim,ivar);
    randomize_uniform(mask,seed++,0,1);

    REQUIRE (f3.has_valid_mask());
    auto f3_mask = f3.get_valid_mask();
    auto mask_sf = mask.subfield(idim,ivar);
    REQUIRE (views_are_equal(f3_mask,mask_sf));
  }

  SECTION("nested strided subfields") {
    // This tests check that nested strided subfields correctly access the correct view types
    constexpr int ncol = 4, ncmp0 = 5, ncmp1 = 3, nlev = 6;
    FieldIdentifier fid("nested", {{COL,CMP,CMP,LEV}, {ncol,ncmp0,ncmp1,nlev}}, m/s, "some_grid");
    Field field(fid);
    field.get_header().get_alloc_properties().request_allocation(4);
    field.allocate_view();
    randomize_uniform(field, seed++, 0.01, 0.99);
    auto root = field.get_view<Real****,Host>();

    constexpr int idim_1 = 1, ivar_1 = 2;
    constexpr int idim_multislice = 2, sl_beg = 1, sl_end = 3;

    auto sub3d = field.subfield(idim_1, ivar_1);
    auto sub3d_multislice = sub3d.subfield(idim_multislice, sl_beg, sl_end);

    auto sub3d_v = sub3d.get_strided_view<Real***,Host>();
    auto sub3d_multislice_v = sub3d_multislice.get_strided_view<Real***,Host>();
    REQUIRE(sub3d_v.extent_int(0)==ncol);
    REQUIRE(sub3d_v.extent_int(1)==root.extent_int(2));
    REQUIRE(sub3d_v.extent_int(2)==root.extent_int(3));
    REQUIRE(sub3d_multislice_v.extent_int(0)==ncol);
    REQUIRE(sub3d_multislice_v.extent_int(1)==root.extent_int(2));
    REQUIRE(sub3d_multislice_v.extent_int(2)==sl_end-sl_beg);
    for (int col=0; col<ncol; ++col) {
      for (int cmp1=0; cmp1<ncmp1; ++cmp1) {
        for (int lev=0; lev<nlev; ++lev) {
          REQUIRE(sub3d_v(col,cmp1,lev)==root(col,ivar_1,cmp1,lev));
          if (lev>sl_beg && lev<sl_end) {
            REQUIRE(sub3d_multislice_v(col,cmp1,lev-sl_beg)==root(col,ivar_1,cmp1,lev));
          }
        }
      }
    }

    constexpr int idim_2 = 1, ivar_2 = 1;
    auto sub2d = sub3d.subfield(idim_2, ivar_2);
    auto sub2d_v = sub2d.get_strided_view<Real**,Host>();
    for (int col=0; col<ncol; ++col) {
      for (int lev=0; lev<nlev; ++lev) {
        REQUIRE(sub2d_v(col,lev)==root(col,ivar_1,ivar_2,lev));
      }
    }

    constexpr int idim_3 = 0, ivar_3 = 3;
    auto sub1d = sub2d.subfield(idim_3, ivar_3);
    auto sub1d_v = sub1d.get_strided_view<Real*,Host>();
    for (int lev=0; lev<nlev; ++lev) {
      REQUIRE(sub1d_v(lev)==root(ivar_3,ivar_1,ivar_2,lev));
    }

    constexpr int idim_4 = 0, ivar_4 = 4;
    auto sub0d = sub1d.subfield(idim_4, ivar_4);
    auto sub0d_v = sub0d.get_view<Real,Host>();
    REQUIRE(sub0d_v() == root(ivar_3, ivar_1, ivar_2, ivar_4));
  }

  SECTION("multi-sliced subfield") {
    SECTION("1D multi-slice") {
      // ==============
      /* Rank-1 view */
      // ==============
      std::vector<FieldTag> t1 = {COL};
      std::vector<int> d1 = {11};
      FieldIdentifier fid1("1d", {t1, d1}, m / s, "some_grid");

      Field f1(fid1);
      f1.allocate_view();
      randomize_uniform(f1, seed++, 0.01, 0.99);

      const int idim = {0};
      const int sl_beg = {3};
      const int sl_end = {7};

      auto v1d_h = f1.get_view<Real*, Host>();
      auto sf = f1.subfield(idim, sl_beg, sl_end);
      REQUIRE(sf.get_header().get_alloc_properties().allows_layout_right() == false);
      auto sv_h = sf.get_strided_view<Real*, Host>();
      REQUIRE(sv_h.extent_int(idim) == (sl_end - sl_beg));

      for (int i = sl_beg; i < sl_end; i++) {
        REQUIRE(v1d_h(i) == sv_h(i - sl_beg));
      }
    }

    SECTION("2D multi-slice") {
      std::vector<FieldTag> t2 = {COL, CMP};
      std::vector<int> d2 = {5, 10};
      FieldIdentifier fid2("2d", {t2, d2}, m / s, "some_grid");

      Field f2(fid2);
      f2.allocate_view();
      randomize_uniform(f2, seed++, 0.01, 0.99);

      const int idim[2] = {0, 1};
      const int sl_beg[2] = {0, 3};
      const int sl_end[2] = {4, 6};

      auto v2d_h = f2.get_view<Real**, Host>();
      int i1, i2, j1, j2;

      for (int ens = 0; ens < 2; ens++) {
        auto sf = f2.subfield(idim[ens], sl_beg[ens], sl_end[ens]);
        auto sv_h = sf.get_strided_view<Real**, Host>();
        i1 = (ens == 0) ? sl_beg[0] : 0;
        i2 = (ens == 0) ? sl_end[0] : d2[0];
        j1 = (ens == 1) ? sl_beg[1] : 0;
        j2 = (ens == 1) ? sl_end[1] : d2[1];
        for (int i = i1; i < i2; i++) {
          for (int j = j1; j < j2; j++) {
            REQUIRE(v2d_h(i, j) == sv_h(i - i1, j - j1));
          }
        }
      }
    }
    SECTION("3D multi-slice") {
      // ==============
      /* Rank-3 view */
      // ==============
      std::vector<FieldTag> t3 = {COL, CMP, LEV};
      std::vector<int> d3 = {5, 10, 2};
      FieldIdentifier fid3("3d", {t3, d3}, m / s, "some_grid");

      Field f3(fid3);
      f3.allocate_view();
      randomize_uniform(f3, seed++, 0.01, 0.99);

      const int idim[3] = {0, 1, 2};
      const int sl_beg[3] = {2, 3, 0};
      const int sl_end[3] = {4, 6, 1};

      auto v3d_h = f3.get_view<Real***, Host>();
      int i1, i2, j1, j2, k1, k2;

      for (int ens = 0; ens < 3; ens++) {
        auto sf = f3.subfield(idim[ens], sl_beg[ens], sl_end[ens]);
        auto sv_h = sf.get_strided_view<Real***, Host>();
        i1 = (ens == 0) ? sl_beg[0] : 0;
        i2 = (ens == 0) ? sl_end[0] : d3[0];
        j1 = (ens == 1) ? sl_beg[1] : 0;
        j2 = (ens == 1) ? sl_end[1] : d3[1];
        k1 = (ens == 2) ? sl_beg[2] : 0;
        k2 = (ens == 2) ? sl_end[2] : d3[2];
        for (int i = i1; i < i2; i++) {
          for (int j = j1; j < j2; j++) {
            for (int k = k1; k < k2; k++) {
              REQUIRE(v3d_h(i, j, k) == sv_h(i - i1, j - j1, k - k1));
            }
          }
        }
      }
      // ======================
      /*  get_components test */
      // ======================
      auto cmp3 = f3.get_components(sl_beg[1], sl_end[1]);

      auto svc_h = cmp3.get_strided_view<Real***, Host>();
      for (int i = 0; i < d3[0]; i++) {
        for (int j = sl_beg[1]; j < sl_end[1]; j++) {
          for (int k = 0; k < d3[2]; k++) {
            REQUIRE(v3d_h(i, j, k) == svc_h(i, j - sl_beg[1], k));
          }
        }
      }
    }
    SECTION("4D multi-slice") {
      // ==============
      /* Rank-4 view */
      // ==============
      std::vector<FieldTag> t4 = {COL, CMP, CMP, LEV};
      std::vector<int> d4 = {5, 10, 2, 23};
      FieldIdentifier fid4("4d", {t4, d4}, m / s, "some_grid");

      Field f4(fid4);
      f4.allocate_view();
      randomize_uniform(f4, seed++, 0.01, 0.99);

      const int idim[4] = {0, 1, 2, 3};
      const int sl_beg[4] = {2, 3, 0, 9};
      const int sl_end[4] = {4, 6, 1, 15};

      auto v4d_h = f4.get_view<Real****, Host>();
      int i1, i2, j1, j2, k1, k2, l1, l2;

      for (int ens = 0; ens < 4; ens++) {
        auto sf = f4.subfield(idim[ens], sl_beg[ens], sl_end[ens]);
        auto sv_h = sf.get_strided_view<Real****, Host>();
        i1 = (ens == 0) ? sl_beg[0] : 0;
        i2 = (ens == 0) ? sl_end[0] : d4[0];
        j1 = (ens == 1) ? sl_beg[1] : 0;
        j2 = (ens == 1) ? sl_end[1] : d4[1];
        k1 = (ens == 2) ? sl_beg[2] : 0;
        k2 = (ens == 2) ? sl_end[2] : d4[2];
        l1 = (ens == 3) ? sl_beg[3] : 0;
        l2 = (ens == 3) ? sl_end[3] : d4[3];
        for (int i = i1; i < i2; i++) {
          for (int j = j1; j < j2; j++) {
            for (int k = k1; k < k2; k++) {
              for (int l = l1; l < l2; l++) {
                REQUIRE(v4d_h(i, j, k, l) ==
                        sv_h(i - i1, j - j1, k - k1, l - l1));
              }
            }
          }
        }
      }
    }
    SECTION("5D multi-slice") {
      // ==============
      /* Rank-5 view */
      // ==============
      std::vector<FieldTag> t5 = {EL, CMP, GP, GP, LEV};
      std::vector<int> d5 = {5, 10, 4, 2, 23};
      FieldIdentifier fid5("5d", {t5, d5}, m / s, "some_grid");

      Field f5(fid5);
      f5.allocate_view();
      randomize_uniform(f5, seed++, 0.01, 0.99);

      const int idim[5] = {0, 1, 2, 3, 4};
      const int sl_beg[5] = {2, 3, 1, 0, 9};
      const int sl_end[5] = {4, 6, 3, 1, 15};

      auto v5d_h = f5.get_view<Real*****, Host>();
      int i1, i2, j1, j2, k1, k2, l1, l2, m1, m2;

      for (int ens = 0; ens < 5; ens++) {
        auto sf = f5.subfield(idim[ens], sl_beg[ens], sl_end[ens]);
        auto sv_h = sf.get_strided_view<Real*****, Host>();
        i1 = (ens == 0) ? sl_beg[0] : 0;
        i2 = (ens == 0) ? sl_end[0] : d5[0];
        j1 = (ens == 1) ? sl_beg[1] : 0;
        j2 = (ens == 1) ? sl_end[1] : d5[1];
        k1 = (ens == 2) ? sl_beg[2] : 0;
        k2 = (ens == 2) ? sl_end[2] : d5[2];
        l1 = (ens == 3) ? sl_beg[3] : 0;
        l2 = (ens == 3) ? sl_end[3] : d5[3];
        m1 = (ens == 4) ? sl_beg[4] : 0;
        m2 = (ens == 4) ? sl_end[4] : d5[4];
        for (int i = i1; i < i2; i++) {
          for (int j = j1; j < j2; j++) {
            for (int k = k1; k < k2; k++) {
              for (int l = l1; l < l2; l++) {
                for (int m = m1; m < m2; m++) {
                  REQUIRE(v5d_h(i, j, k, l, m) ==
                          sv_h(i - i1, j - j1, k - k1, l - l1, m - m1));
                }
              }
            }
          }
        }
      }
    }
    SECTION("6D multi-slice") {
      // ==============
      /* Rank-6 view */
      // ==============
      std::vector<FieldTag> t6 = {EL, TL, CMP, GP, GP, LEV};
      std::vector<int> d6 = {5, 10, 4, 2, 9, 23};
      FieldIdentifier fid6("6d", {t6, d6}, m / s, "some_grid");

      Field f6(fid6);
      f6.allocate_view();
      randomize_uniform(f6, seed++, 0.01, 0.99);

      const int idim[6] = {0, 1, 2, 3, 4, 5};
      const int sl_beg[6] = {2, 3, 1, 0, 5, 9};
      const int sl_end[6] = {4, 6, 3, 1, 8, 15};

      auto v6d_h = f6.get_view<Real******, Host>();
      int i1, i2, j1, j2, k1, k2, l1, l2, m1, m2, n1, n2;

      for (int ens = 0; ens < 6; ens++) {
        auto sf = f6.subfield(idim[ens], sl_beg[ens], sl_end[ens]);
        REQUIRE(sf.get_header().get_alloc_properties().allows_layout_right() == false);
        auto sv_h = sf.get_strided_view<Real******, Host>();
        i1 = (ens == 0) ? sl_beg[0] : 0;
        i2 = (ens == 0) ? sl_end[0] : d6[0];
        j1 = (ens == 1) ? sl_beg[1] : 0;
        j2 = (ens == 1) ? sl_end[1] : d6[1];
        k1 = (ens == 2) ? sl_beg[2] : 0;
        k2 = (ens == 2) ? sl_end[2] : d6[2];
        l1 = (ens == 3) ? sl_beg[3] : 0;
        l2 = (ens == 3) ? sl_end[3] : d6[3];
        m1 = (ens == 4) ? sl_beg[4] : 0;
        m2 = (ens == 4) ? sl_end[4] : d6[4];
        n1 = (ens == 5) ? sl_beg[5] : 0;
        n2 = (ens == 5) ? sl_end[5] : d6[5];
        for (int i = i1; i < i2; i++) {
          for (int j = j1; j < j2; j++) {
            for (int k = k1; k < k2; k++) {
              for (int l = l1; l < l2; l++) {
                for (int m = m1; m < m2; m++) {
                  for (int n = n1; n < n2; n++) {
                    REQUIRE(v6d_h(i, j, k, l, m, n) == sv_h(i - i1, j - j1,
                                                            k - k1, l - l1,
                                                            m - m1, n - n1));
                    REQUIRE((sv_h.extent_int(0) == (i2 - i1) &&
                             sv_h.extent_int(1) == (j2 - j1) &&
                             sv_h.extent_int(2) == (k2 - k1) &&
                             sv_h.extent_int(3) == (l2 - l1) &&
                             sv_h.extent_int(4) == (m2 - m1) &&
                             sv_h.extent_int(5) == (n2 - n1)));
                  }
                }
              }
            }
          }
        }
      }
    }
    SECTION("Subfield deep_copy") {
      // ==============
      /* Rank-3 view */
      // ==============
      std::vector<FieldTag> t3 = {COL, CMP, LEV};
      std::vector<int> d3 = {5, 10, 2};
      FieldIdentifier fid3("3d", {t3, d3}, m / s, "some_grid");

      Field f3a(fid3);
      f3a.allocate_view();
      randomize_uniform(f3a, seed++, 0.01, 0.99);

      Field f3b(fid3);
      f3b.allocate_view();
      randomize_uniform(f3b, seed++, 0.01, 0.99);

      const int idim = 1;
      const int sl_beg = 3;
      const int sl_end = 6;

      auto sfa = f3a.subfield(idim, sl_beg, sl_end);
      auto sv_a = sfa.get_strided_view<Real***, Host>();

      auto sfb = f3b.subfield(idim, sl_beg, sl_end);
      auto sv_b = sfb.get_strided_view<Real***, Host>();

      sfb.deep_copy(sfa);
      sfb.sync_to_host();

      for (int i = 0; i < d3[0]; i++) {
        for (int j = sl_beg; j < sl_end; j++) {
          for (int k = 0; k < d3[2]; k++) {
            REQUIRE(sv_a(i, j - sl_beg, k) == sv_b(i, j - sl_beg, k));
          }
        }
      }
    }
  }
  // Dynamic Subfields
  SECTION("dynamic_subfield") {
    const int vec_dim = 10;
    std::vector<FieldTag> t1 = {COL, CMP, CMP, LEV};
    std::vector<int> d1 = {3, vec_dim, 2, 24};

    FieldIdentifier fid1("4d", {t1, d1}, m / s, "some_grid");

    Field f1(fid1);
    f1.allocate_view();
    randomize_uniform(f1, seed++, 0.01, 0.99);

    const int idim = 1;
    const int ivar = 0;

    auto f2 = f1.subfield(idim, ivar, /* dynamic = */ true);

    // Cannot reset subview idx of non-subfield fields
    REQUIRE_THROWS(f1.get_header().get_alloc_properties().reset_subview_idx(0));

    // subview idx out of bounds
    auto& f2_ap = f2.get_header().get_alloc_properties();
    REQUIRE_THROWS(f2_ap.reset_subview_idx(-1));
    REQUIRE_THROWS(f2_ap.reset_subview_idx(vec_dim));

    // Fill f1 with random numbers, and verify corresponding subviews get same
    // values
    randomize_uniform(f1, seed++, 0.01, 0.99);

    for (int ivar_dyn = 0; ivar_dyn < vec_dim; ++ivar_dyn) {
      // Reset slice idx
      f2_ap.reset_subview_idx(ivar_dyn);
      REQUIRE(f2_ap.get_subview_info().slice_idx == ivar_dyn);

      auto v4d_h = f1.get_view<Real****, Host>();
      auto v3d_h = f2.get_strided_view<Real***, Host>();
      for (int i = 0; i < d1[0]; ++i)
        for (int j = 0; j < d1[2]; ++j)
          for (int k = 0; k < d1[3]; ++k) {
            REQUIRE(v4d_h(i, ivar_dyn, j, k) == v3d_h(i, j, k));
          }
    }
  }

  SECTION("vector_component") {
    std::vector<FieldTag> tags_2 = {COL, CMP, LEV};
    std::vector<int> dims_2 = {3, 2, 24};

    FieldIdentifier fid_2("vec_3d", {tags_2, dims_2}, m / s, "some_grid");

    Field f_vec(fid_2);
    f_vec.allocate_view();

    auto f0 = f_vec.get_component(0);
    auto f1 = f_vec.get_component(1);

    // No 3rd component
    REQUIRE_THROWS(f_vec.get_component(2));

    // f0 is scalar, no vector dimension
    REQUIRE_THROWS(f0.get_component(0));

    f0.deep_copy(1.0);
    f1.deep_copy(2.0);

    f_vec.sync_to_host();

    auto v = f_vec.get_view<Real***, Host>();
    for (int col = 0; col < 3; ++col) {
      for (int lev = 0; lev < 24; ++lev) {
        REQUIRE(v(col, 0, lev) == 1.0);
        REQUIRE(v(col, 1, lev) == 2.0);
      }
    }
  }
}

TEST_CASE ("constant_field") {
  using namespace scream;
  using namespace ShortFieldTagsNames;
  using namespace ekat::units;

  std::vector<FieldTag> tags = {COL, LEV};
  std::vector<int> dims = {3, 4};
  FieldIdentifier fid("f",{tags,dims},m/s,"some_grid");

  // A subfield cannot be made constant, and neither can a field that has one
  {
    Field g(fid);
    g.allocate_view();
    auto gs = g.subfield(0,1);
    REQUIRE_THROWS (gs.set_constant());
    REQUIRE_THROWS (g.set_constant());
  }

  // Same if the subfield was made through an alias of the field
  {
    Field g(fid);
    g.allocate_view();
    auto ga = g.alias("ga");
    auto gs = ga.subfield(0,1);
    REQUIRE_THROWS (g.set_constant());
    REQUIRE_THROWS (ga.set_constant());
  }

  Field f(fid);
  f.allocate_view();
  f.deep_copy(1.5);
  REQUIRE_FALSE (f.get_header().is_constant());
  REQUIRE_FALSE (f.is_read_only());

  // An alias made before sees it later: it shares the data, and so the flag
  auto a = f.alias("a");

  f.set_constant();
  REQUIRE (f.get_header().is_constant());
  REQUIRE (f.is_read_only());

  // The flag is not part of the public extra data: a key with that name can neither clear it nor set it
  f.get_header().set_extra_data("constant",false);
  REQUIRE (f.get_header().is_constant());
  Field h(fid);
  h.get_header().set_extra_data("constant",true);
  REQUIRE_FALSE (h.get_header().is_constant());

  // Reading is fine, writing is not, and syncing does nothing
  REQUIRE_NOTHROW (f.get_view<const Real**,Host>());
  REQUIRE_THROWS (f.get_view<Real**,Host>());
  REQUIRE_THROWS (f.deep_copy(2.0));
  REQUIRE_NOTHROW (f.sync_to_host());
  REQUIRE_NOTHROW (f.sync_to_dev());
  REQUIRE (f.get_view<const Real**,Host>()(2,3)==1.5);

  REQUIRE (a.get_header().is_constant());
  REQUIRE_THROWS (a.deep_copy(2.0));

  // Subfields of a constant are constant (by slice or by range)
  auto sf1 = f.subfield(0,1);
  auto sf2 = f.subfield("sf2",m/s,1,1,3);
  for (const auto& sf : {sf1,sf2}) {
    REQUIRE (sf.get_header().is_constant());
    REQUIRE_THROWS (sf.deep_copy(2.0));
  }

  // A clone has its own data
  auto c = f.clone("c");
  REQUIRE_FALSE (c.get_header().is_constant());
  REQUIRE_NOTHROW (c.deep_copy(2.0));
}

TEST_CASE ("sync_subfields") {
  // This test is for previously incorrect behavior, where syncing a subfield
  // to host/device would deep copy the entire data view (including all entries of
  // the parent view). Here, if memory space is not shared between host and device,
  // syncing a subfield to host/device will not sync the data of the other subfields.

  using namespace scream;
  using namespace ekat::units;
  using namespace ShortFieldTagsNames;
  using FID = FieldIdentifier;
  using FL  = FieldLayout;

  constexpr int ncols = 10;
  constexpr int ndims = 4;
  constexpr int nlevs = 8;

  // Create field with (col, cmp, lev)
  FID fid ("V",FL({COL,CMP,LEV},{ncols,ndims,nlevs}),none,"the_grid",DataType::IntType);
  Field f (fid);
  f.allocate_view();

  // Store whether mem space for host and device are the same for testing subfield values
  const bool shared_mem_space = f.host_and_device_share_memory_space();

  // Deep copy all values to ndims on device and host
  f.deep_copy(ndims);
  f.sync_to_host();

  // Set subfield values to their index on device
  for (int c=0; c<ndims; ++c) {
    f.get_component(c).deep_copy(c);
  }

  // Sync only component 0 to host
  f.get_component(0).sync_to_host();

  // For components 1,...,ndims-1, if device and host do not share a
  // memory space, host values should be equal to ndims, else host
  // values should be equal to component index
  for (int c=1; c<ndims; ++c) {
    auto host_subview = f.get_component(c).get_view<int**, Host>();
    for (int idx=0; idx<ncols*nlevs; ++idx) {
      const int icol = idx/nlevs; const int ilev = idx%nlevs;
      if (shared_mem_space) REQUIRE(host_subview(icol, ilev) == c);
      else                  REQUIRE(host_subview(icol, ilev) == ndims);
    }
  }
}

} // anonymous namespace
