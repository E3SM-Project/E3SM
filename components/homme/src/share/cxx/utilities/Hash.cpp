/********************************************************************************
 * HOMMEXX 1.0: Copyright of Sandia Corporation
 * This software is released under the BSD license
 * See the file 'COPYRIGHT' in the HOMMEXX/src/share/cxx directory
 *******************************************************************************/

#include "Hash.hpp"
#include "DbgClock.hpp"

#include <cstdlib>
#include <cstdio>
#include <set>
#include <typeinfo>
#ifdef KOKKOS_ENABLE_CUDA
#include <cuda_runtime.h>
#endif
#include <string>
#include <type_traits>
#include <utility>

#if defined(DBG_HASH_MODE) && DBG_HASH_MODE==4
#define DBG_ACCUM_INIT = 0
#else
#define DBG_ACCUM_INIT
#endif

#if defined(DBG_HASH_MODE) && DBG_HASH_MODE==7
#define DBG_FENCE Kokkos::fence();
#else
#define DBG_FENCE
#endif

namespace Homme {

// TEMP debug (do not merge): print the resolved MDRangePolicy tiling (env DBG_PRINT_TILES)
template <class P, class = void> struct dbg_has_tile : std::false_type {};
template <class P>
struct dbg_has_tile<P, std::void_t<decltype(std::declval<const P&>().m_tile),
                                   decltype(std::declval<const P&>().m_lower),
                                   decltype(std::declval<const P&>().m_upper),
                                   decltype(std::declval<const P&>().m_prod_tile_dims),
                                   decltype(std::declval<const P&>().m_num_tiles)>> : std::true_type {};

template <class... Props>
static void dbg_print_policy (const Kokkos::MDRangePolicy<Props...>& p) {
  using P = Kokkos::MDRangePolicy<Props...>;
  static const bool on = std::getenv("DBG_PRINT_TILES") != nullptr;
  if (!on) return;
  static std::set<std::string> seen;
  if constexpr (dbg_has_tile<P>::value) {
    const int rk = static_cast<int>(p.m_tile.size());
    std::string ext, tile;
    for (int i = 0; i < rk; ++i) {
      ext  += (i ? "," : "") + std::to_string(static_cast<long long>(p.m_upper[i] - p.m_lower[i]));
      tile += (i ? "," : "") + std::to_string(static_cast<long long>(p.m_tile[i]));
    }
    const std::string key = ext + "|" + tile;
    if (!seen.insert(key).second) return;
    std::fprintf(stderr, "dbgtile> rank=%d extents=(%s) tile=(%s) prod_tile=%lld num_tiles=%lld\n",
                 rk, ext.c_str(), tile.c_str(),
                 static_cast<long long>(p.m_prod_tile_dims), static_cast<long long>(p.m_num_tiles));
  } else {
    if (!seen.insert("noaccess").second) return;
    std::fprintf(stderr, "dbgtile> MDRangePolicy tile members are not accessible in this Kokkos version\n");
  }
}
template <class P> static void dbg_print_policy (const P&) {}

// TEMP debug helper: all hash reductions go through here
template <typename Policy, typename Functor>
static void dbg_parallel_reduce (const Policy& p, const Functor& f, HashType& accum) {
  dbg_clk(2);
  dbg_print_policy(p);
#ifdef KOKKOS_ENABLE_CUDA
  // TEMP debug: report CUDA launch/runtime errors around each hash reduction (env DBG_CUDA_ERR)
  static const bool chk = std::getenv("DBG_CUDA_ERR") != nullptr;
  static int nrep = 0;
  if (chk) {
    Kokkos::fence();
    const cudaError_t e0 = cudaGetLastError();  // clear anything pending, report it
    if (e0 != cudaSuccess && nrep++ < 40)
      std::fprintf(stderr, "dbgcuda> pending error BEFORE reduce: %s\n", cudaGetErrorString(e0));
  }
#endif
#if defined(DBG_HASH_MODE) && DBG_HASH_MODE==10
  // built-in reducer (host result), bitwise identical to hash() accumulation (modular sum)
  Kokkos::parallel_reduce(p, f, Kokkos::Sum<HashType>(accum));
#elif defined(DBG_HASH_MODE) && DBG_HASH_MODE==11
  // device-side result view + explicit copy back; no host reference handed to Kokkos
  Kokkos::View<HashType, typename ExecSpace::memory_space> dv("dbg_hash_result");
  Kokkos::parallel_reduce(p, f, Kokkos::Sum<HashType, typename ExecSpace::memory_space>(dv));
  Kokkos::fence();
  auto hv = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), dv);
  accum = hv();
#else
  Kokkos::parallel_reduce(p, f, HashReducer<>(accum));
#endif
#ifdef KOKKOS_ENABLE_CUDA
  if (chk) {
    Kokkos::fence();
    const cudaError_t e1 = cudaGetLastError();
    if (e1 != cudaSuccess && nrep++ < 40)
      std::fprintf(stderr, "dbgcuda> error AFTER reduce (policy type: %s): %s\n",
                   typeid(Policy).name(), cudaGetErrorString(e1));
  }
#endif
  dbg_clk(3);
}

void hash (const int tl, const ExecViewManaged<Scalar******>& v, int n5,
           HashType& accum_out) {
  HashType accum DBG_ACCUM_INIT;
  dbg_parallel_reduce(
    MDRangePolicy<ExecSpace, 6>(
      {0, tl, 0, 0, 0, 0},
      {v.extent_int(0), tl+1, v.extent_int(2), v.extent_int(3), v.extent_int(4), n5}),
    KOKKOS_LAMBDA(int i0, int i1, int i2, int i3, int i4, int i5, HashType& accum) {
      const auto* vcol = &v(i0,i1,i2,i3,i4,0)[0];
      Homme::hash(vcol[i5], accum);
    }, accum);
  DBG_FENCE
  hash(accum, accum_out);
}

void hash (const int tl, const ExecViewManaged<Scalar*****>& v, int n4,
           HashType& accum_out) {
  HashType accum DBG_ACCUM_INIT;
  dbg_parallel_reduce(
    MDRangePolicy<ExecSpace, 5>(
      {0, tl, 0, 0, 0},
      {v.extent_int(0), tl+1, v.extent_int(2), v.extent_int(3), n4}),
    KOKKOS_LAMBDA(int i0, int i1, int i2, int i3, int i4, HashType& accum) {
      const auto* vcol = &v(i0,i1,i2,i3,0)[0];
      Homme::hash(vcol[i4], accum);
    }, accum);
  DBG_FENCE
  hash(accum, accum_out);
}

void hash (const ExecViewManaged<Scalar*****>& v, int n4,
           HashType& accum_out) {
  HashType accum DBG_ACCUM_INIT;
  dbg_parallel_reduce(
    MDRangePolicy<ExecSpace, 5>(
      {0, 0, 0, 0, 0},
      {v.extent_int(0), v.extent_int(1), v.extent_int(2), v.extent_int(3), n4}),
    KOKKOS_LAMBDA(int i0, int i1, int i2, int i3, int i4, HashType& accum) {
      const auto* vcol = &v(i0,i1,i2,i3,0)[0];
      Homme::hash(vcol[i4], accum);
    }, accum);
  DBG_FENCE
  hash(accum, accum_out);
}

void hash (const int tl, const ExecViewManaged<Real****>& v,
           HashType& accum_out) {
  // TEMP debug (do not merge): DBG_PS_IMPL selects the implementation (0 = original)
  int impl = 0;
  if (const char* e = std::getenv("DBG_PS_IMPL")) impl = std::atoi(e);
  const int n0 = v.extent_int(0), n2 = v.extent_int(2), n3 = v.extent_int(3);
  HashType accum = 0;
  if (impl == 1) {
    // flattened 1d range (as in EAMxx)
    dbg_parallel_reduce(
      Kokkos::RangePolicy<ExecSpace>(0, n0*n2*n3),
      KOKKOS_LAMBDA(const int idx, HashType& accum) {
        const int i3 = idx % n3;
        const int r  = idx / n3;
        const int i2 = r % n2;
        const int i0 = r / n2;
        Homme::hash(v(i0,tl,i2,i3), accum);
      }, accum);
  } else if (impl == 2) {
    // rank-3 md range, time level fixed
    dbg_parallel_reduce(
      MDRangePolicy<ExecSpace, 3>({0, 0, 0}, {n0, n2, n3}),
      KOKKOS_LAMBDA(int i0, int i2, int i3, HashType& accum) {
        Homme::hash(v(i0,tl,i2,i3), accum);
      }, accum);
  } else if (impl == 3) {
    // rank-4 md range with explicit tile
    dbg_parallel_reduce(
      MDRangePolicy<ExecSpace, 4>({0, tl, 0, 0}, {n0, tl+1, n2, n3}, {1, 1, 4, 4}),
      KOKKOS_LAMBDA(int i0, int i1, int i2, int i3, HashType& accum) {
        Homme::hash(v(i0,i1,i2,i3), accum);
      }, accum);
  } else if (impl == 5) {
    // rank-4 md range with the tile read from env DBG_PS_TILE="t0,t1,t2,t3"
    int t[4] = {1, 1, 4, 4};
    if (const char* e = std::getenv("DBG_PS_TILE")) std::sscanf(e, "%d,%d,%d,%d", &t[0], &t[1], &t[2], &t[3]);
    dbg_parallel_reduce(
      MDRangePolicy<ExecSpace, 4>({0, tl, 0, 0}, {n0, tl+1, n2, n3}, {t[0], t[1], t[2], t[3]}),
      KOKKOS_LAMBDA(int i0, int i1, int i2, int i3, HashType& accum) {
        Homme::hash(v(i0,i1,i2,i3), accum);
      }, accum);
  } else if (impl == 4) {
    // no kernel: copy to host and hash there
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), v);
    for (int i0 = 0; i0 < n0; ++i0)
      for (int i2 = 0; i2 < n2; ++i2)
        for (int i3 = 0; i3 < n3; ++i3)
          Homme::hash(h(i0,tl,i2,i3), accum);
  } else {
    // original
    dbg_parallel_reduce(
      MDRangePolicy<ExecSpace, 4>(
        {0, tl, 0, 0},
        {v.extent_int(0), tl+1, v.extent_int(2), v.extent_int(3)}),
      KOKKOS_LAMBDA(int i0, int i1, int i2, int i3, HashType& accum) {
        Homme::hash(v(i0,i1,i2,i3), accum);
      }, accum);
  }
  // TEMP debug (do not merge): reduce a dummy rank-4 view with N elements (same trailing shape as ps_v)
  // with the ORIGINAL rank-4 MDRangePolicy, to test whether the crash is specific to ps_v or to
  // the rank-4 reduction, and whether the workload size matters (env DBG_BIG_N).
  {
    static const int big_n = []{ const char* e = std::getenv("DBG_BIG_N"); return e ? std::atoi(e) : 0; }();
    if (big_n > 0) {
      static ExecViewManaged<Real****>* dummy_p = nullptr;  // never destroyed (avoid finalize-order issues)
      if (dummy_p == nullptr) {
        dummy_p = new ExecViewManaged<Real****>("dbg_dummy", big_n, v.extent_int(1), n2, n3);
        Kokkos::deep_copy(*dummy_p, 1.5);
        Kokkos::fence();
      }
      auto dv = *dummy_p;
      HashType dacc = 0;
      dbg_parallel_reduce(
        MDRangePolicy<ExecSpace, 4>({0, tl, 0, 0}, {big_n, tl+1, n2, n3}),
        KOKKOS_LAMBDA(int i0, int i1, int i2, int i3, HashType& accum) {
          Homme::hash(dv(i0,i1,i2,i3), accum);
        }, dacc);
      hash(dacc, accum);
    }
  }
  hash(accum, accum_out);
}

} // Homme
