/********************************************************************************
 * HOMMEXX 1.0: Copyright of Sandia Corporation
 * This software is released under the BSD license
 * See the file 'COPYRIGHT' in the HOMMEXX/src/share/cxx directory
 *******************************************************************************/

#include "Hash.hpp"

namespace Homme {

void hash (const int tl, const ExecViewManaged<Scalar******>& v, int n5,
           HashType& accum_out) {
  HashType accum;
  Kokkos::parallel_reduce(
    MDRangePolicy<ExecSpace, 6>(
      {0, tl, 0, 0, 0, 0},
      {v.extent_int(0), tl+1, v.extent_int(2), v.extent_int(3), v.extent_int(4), n5}),
    KOKKOS_LAMBDA(int i0, int i1, int i2, int i3, int i4, int i5, HashType& accum) {
      const auto* vcol = &v(i0,i1,i2,i3,i4,0)[0];
      Homme::hash(vcol[i5], accum);
    }, HashReducer<>(accum));
  hash(accum, accum_out);
}

void hash (const int tl, const ExecViewManaged<Scalar*****>& v, int n4,
           HashType& accum_out) {
  HashType accum;
  Kokkos::parallel_reduce(
    MDRangePolicy<ExecSpace, 5>(
      {0, tl, 0, 0, 0},
      {v.extent_int(0), tl+1, v.extent_int(2), v.extent_int(3), n4}),
    KOKKOS_LAMBDA(int i0, int i1, int i2, int i3, int i4, HashType& accum) {
      const auto* vcol = &v(i0,i1,i2,i3,0)[0];
      Homme::hash(vcol[i4], accum);
    }, HashReducer<>(accum));
  hash(accum, accum_out);
}

void hash (const ExecViewManaged<Scalar*****>& v, int n4,
           HashType& accum_out) {
  HashType accum;
  Kokkos::parallel_reduce(
    MDRangePolicy<ExecSpace, 5>(
      {0, 0, 0, 0, 0},
      {v.extent_int(0), v.extent_int(1), v.extent_int(2), v.extent_int(3), n4}),
    KOKKOS_LAMBDA(int i0, int i1, int i2, int i3, int i4, HashType& accum) {
      const auto* vcol = &v(i0,i1,i2,i3,0)[0];
      Homme::hash(vcol[i4], accum);
    }, HashReducer<>(accum));
  hash(accum, accum_out);
}

void hash (const int tl, const ExecViewManaged<Real****>& v,
           HashType& accum_out) {
  // NOTE: do not use a rank-4 MDRangePolicy here. In cuda builds, a parallel_reduce over a rank-4
  //       MDRangePolicy (also with an explicit tile) corrupts host memory, and crashes the model
  //       when internal diagnostics are on. Flatten the index space and use a 1d RangePolicy instead
  //       (like EAMxx does when hashing its fields). The hash is a modular sum, so it does not depend
  //       on the order of the reduction: hash values are unchanged.
  const int n0 = v.extent_int(0);
  const int n2 = v.extent_int(2);
  const int n3 = v.extent_int(3);
  HashType accum = 0;
  Kokkos::parallel_reduce(
    Kokkos::RangePolicy<ExecSpace>(0, n0*n2*n3),
    KOKKOS_LAMBDA(const int idx, HashType& accum) {
      const int i3 = idx % n3;
      const int r  = idx / n3;
      const int i2 = r % n2;
      const int i0 = r / n2;
      Homme::hash(v(i0,tl,i2,i3), accum);
    }, HashReducer<>(accum));
  hash(accum, accum_out);
}

} // Homme
