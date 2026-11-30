/********************************************************************************
 * HOMMEXX 1.0: Copyright of Sandia Corporation
 * This software is released under the BSD license
 * See the file 'COPYRIGHT' in the HOMMEXX/src/share/cxx directory
 *******************************************************************************/

#include "Hash.hpp"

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

// TEMP debug helper: all hash reductions go through here
template <typename Policy, typename Functor>
static void dbg_parallel_reduce (const Policy& p, const Functor& f, HashType& accum) {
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
  HashType accum DBG_ACCUM_INIT;
  dbg_parallel_reduce(
    MDRangePolicy<ExecSpace, 4>(
      {0, tl, 0, 0},
      {v.extent_int(0), tl+1, v.extent_int(2), v.extent_int(3)}),
    KOKKOS_LAMBDA(int i0, int i1, int i2, int i3, HashType& accum) {
      Homme::hash(v(i0,i1,i2,i3), accum);
    }, accum);
  DBG_FENCE
  hash(accum, accum_out);
}

} // Homme
