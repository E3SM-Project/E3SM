#ifndef EAMXX_VERTICAL_REMAPPER_HPP
#define EAMXX_VERTICAL_REMAPPER_HPP

#include "share/remap/abstract_remapper.hpp"
#include "share/util/eamxx_time_stamp.hpp"

#include <ekat_lin_interp.hpp>

namespace scream
{

/*
 * A remapper to interpolate fields on a separate vertical grid
 *
 * The interpolation is linear in log(p), where p is the pressure profile of the
 * source/target vertical grids. This is the ONLY interpolation type supported.
 * Consequences:
 *  - all pressure values MUST be strictly positive (we error out otherwise).
 *  - the user provides p (not log(p)). The remapper computes log(p) internally,
 *    and stores it in separate fields (the input pressure fields are never modified).
 *  - to avoid recomputing log(p) at every call of remap_fwd, we track the time stamp
 *    of the pressure fields. The log is recomputed only if the time stamp of p changed
 *    since the last time log(p) was computed, or if the time stamp is invalid.
 *    Hence, if p changes in time, the user MUST update its time stamp. Alternatively,
 *    one can tell the remapper that p is static (see set_{source,target}_pressure).
 */

class VerticalRemapper : public AbstractRemapper
{
public:
  enum ExtrapType {
    Mask,  // Use fixed value
    P0     // Constant extrapolation
  };

  enum TopBot {
    Top = 1,
    Bot = 2,
    TopAndBot = Top | Bot
  };

  VerticalRemapper (const grid_ptr_type& src_grid,
                    const std::string& map_file);

  VerticalRemapper (const grid_ptr_type& src_grid,
                    const grid_ptr_type& tgt_grid);

  ~VerticalRemapper () = default;

  void set_extrapolation_type (const ExtrapType etype, const TopBot where = TopAndBot);

  // Set the pressure profile for the src/tgt grid.
  // If is_static=true, we promise that the values of p will not change after the first
  // call to remap_fwd, so that log(p) is computed only once (regardless of p's time stamp).
  // Otherwise, log(p) is recomputed if p's time stamp changed since the last computation,
  // or is invalid (see class docs above).
  void set_source_pressure (const Field& p, const bool is_static = false);
  void set_target_pressure (const Field& p, const bool is_static = false);

  // This method simply creates the tgt grid from a map file
  static std::shared_ptr<AbstractGrid>
  create_tgt_grid (const grid_ptr_type& src_grid, const std::string& map_file);

  bool compatible_layouts (const FieldLayout& src, const FieldLayout& tgt) const override;

  bool is_valid_tgt_layout (const FieldLayout& layout) const override;
  bool is_valid_src_layout (const FieldLayout& layout) const override;
protected:

  void set_pressure (const Field& p, const std::string& src_or_tgt, const bool is_static);

  FieldLayout create_layout (const FieldLayout& from_layout,
                             const std::shared_ptr<const AbstractGrid>& to_grid) const override;

  void registration_ends_impl () override;

  void remap_fwd_impl () override;

#ifdef KOKKOS_ENABLE_CUDA
public:
#endif

  template<int N>
  void apply_vertical_interpolation (const ekat::LinInterp<Real,N>& lin_interp,
                                     const Field& f_src, const Field& f_tgt,
                                     const Field& p_src, const Field& p_tgt) const;

  void extrapolate (const Field& f_src, const Field& f_tgt,
                    const Field& p_src, const Field& p_tgt) const;

  // Set to fill_value any tgt level interpolated with nonzero weight from an invalid src level
  void mask_fill_contaminated (const Field& f_src, const Field& f_tgt,
                               const Field& p_src, const Field& p_tgt) const;

  // NOTE: despite the names of the input args of the methods above (p_src/p_tgt),
  //       the fields passed to them are log(p), not p.
  template<int N>
  void setup_lin_interp (const ekat::LinInterp<Real,N>& lin_interp,
                         const Field& p_src, const Field& p_tgt) const;
protected:

  // Log of a pressure profile, plus the info needed to decide if it must be recomputed
  struct LogP {
    Field          logp;                // Allocated lazily (so derived classes not using it pay nothing)
    util::TimeStamp ts;                 // Time stamp of p when logp was last computed
    bool           computed  = false;   // Whether logp was ever computed
    bool           is_static = false;   // If true, p never changes, so logp is computed only once
    bool           needed    = false;   // Whether any registered field needs this profile
  };

  // (Re)compute logp, if needed. Errors out if any p entry is not positive.
  void update_log_pressure (const Field& p, LogP& lp) const;

  // Fills logp with log(p), and returns the number of non-positive entries in p
  int compute_log_pressure (const Field& p, const Field& logp) const;

  void create_lin_interp ();

  using KT = KokkosTypes<DefaultDevice>;

  template<typename T>
  using view_1d = typename KT::template view_1d<T>;
  template<typename T>
  using view_2d = typename KT::template view_2d<T>;

  ekat::Comm            m_comm;

  // Tgt grid masks (in case extrap type at top or bot is Mask)
  std::map<std::string,Field>    m_masks;

  // Vertical profile fields, both for source and target.
  std::map<FieldTag,Field> m_src_pressure;
  std::map<FieldTag,Field> m_tgt_pressure;

  // log(p) counterparts of the pressure fields above (same keys). This is what
  // the interpolation/extrapolation methods use.
  std::map<FieldTag,LogP>  m_src_logp;
  std::map<FieldTag,LogP>  m_tgt_logp;

  // If user provides pressure profiles that are NOT compatible with SCREAM_PACK_SIZE,
  // we will set these booleans to false, and use ONLY the "scalar" LinInterp structures
  std::map<FieldTag, bool> m_packs_supported;

  // Extrapolation settings at top/bottom. Default to P0 extrapolation
  ExtrapType            m_etype_top = P0;
  ExtrapType            m_etype_bot = P0;

  // Small struct holding metadata for a field's vertical remapping:
  //  - packs_supported: true if both field and pressure data allow SIMD packing.
  //  - src_vtag/tgt_vtag: the vertical FieldTag for source/target (Invalid for 2D fields).
  //  - li_vtag: used to select the correct LinInterp object. To ensure midpoints (LEV)
  //    and interfaces (ILEV) fields (if present) use separate LinInterp objects,
  //    this tag follows the "most specific" vertical identity available:
  //      1. If either src or tgt field has LEV or ILEV, li_vtag takes that tag.
  //      2. If neither field has it (i.e., both src and tgt grids have vkind=Pressure),
  //         li_vtag defaults to LEVP.
  struct FType {
    bool packs_supported = false;
    bool src_masked      = false; // The src field has a mask
    FieldTag li_vtag  = FieldTag::Invalid;
    FieldTag src_vtag = FieldTag::Invalid;
    FieldTag tgt_vtag = FieldTag::Invalid;
  };
  std::map<std::string,FType> m_field2type;

  // Maps to store the interpolation operators, keyed by the logical 'li_vtag'.
  // We maintain separate packed and scalar variants to maximize SIMD usage.
  // See FType::li_vtag for how the FieldTag key is determined in mixed-grid cases.
  std::map<FieldTag, ekat::LinInterp<Real,SCREAM_PACK_SIZE>> m_lin_interp_packed;
  std::map<FieldTag, ekat::LinInterp<Real,1>>                m_lin_interp_scalar;
};

} // namespace scream

#endif // EAMXX_VERTICAL_REMAPPER_HPP
