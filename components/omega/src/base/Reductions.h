#ifndef OMEGA_REDUCTIONS_H
#define OMEGA_REDUCTIONS_H
//===-- base/Reductions.h - MPI reduction definitions -----------*- C++ -*-===//
//
/// \file
/// \brief Functions for computing global reductions of distributed values
///
/// Global reductions compute global sums, minimum value or maximum value
/// of distributed data across MPI tasks. All sums are reproducible with
/// respect to the order in which the values are computed (eg due to different
/// numbers of tasks or different decompositions of data). For real (single
/// precision) values, reproducibility is obtained by computing the sums in
/// double precision and truncating the result. For double precision values,
/// the sums are computed using the double-double algorithms of Knuth and
/// Bailey following the implementation of He and Ding. See:
///   Knuth, DE., 1969, The Art of Computer Programming, chapter 4, vol 2.
///   Yozo Hida and S Xiaoye and David H Bailey, 2008, Library for double-double
///      and quad-double arithmetic,
///      https://www.davidhbailey.com/dhbpapers/qd.pdf
///   He, Yun and Chris Ding, 2001, Using Accurate Arithmetics to Improve
///      Numerical Reproducibility and Stability in Parallel Applications,
///      J. Supercomputing, vol 18, pp 259-277
///
/// Array functions are templated on memory local (host/device) because these
/// are the same on CPU-only machines. However, the sums are calculated
/// differently for each data type and we cannot assume linear storage for
/// Kokkos arrays, so there are separate function definitions for type and
/// array dimension.
//
//===----------------------------------------------------------------------===//

#include "MathUtils.h"
#include <complex>
using std::complex;

#include "DataTypes.h"
#include "Error.h"
#include "OmegaKokkos.h"

namespace OMEGA {

inline bool R8SumNotInitialized = true;

inline MPI_Op MPI_SUMDD; // special MPI operator for reproducible R8 sum

//------------------------------------------------------------------------------
/// Adds a double to a double-double sum, held as its high and low parts.
/// Callable on host and device, so sums computed in kernels match those
/// computed on the host.
KOKKOS_INLINE_FUNCTION void
sumDDLocal(R8 &Hi,      ///< [inout] high part of the sum
           R8 &Lo,      ///< [inout] low part (residual) of the sum
           const R8 Val ///< [in] value to add to the sum
) {
   R8 T1 = Val + Hi;
   R8 E  = T1 - Val;
   R8 T2 = ((Hi - E) + (Val - (T1 - E))) + Lo;
   Hi    = T1 + T2;
   Lo    = T2 - ((T1 + T2) - T1);
}

/// Adds one double-double sum to another. Callable on host and device.
KOKKOS_INLINE_FUNCTION void
sumDDPair(R8 &Hi,        ///< [inout] high part of the sum
          R8 &Lo,        ///< [inout] low part (residual) of the sum
          const R8 InHi, ///< [in] high part of the sum to add
          const R8 InLo  ///< [in] low part of the sum to add
) {
   R8 T1 = InHi + Hi;
   R8 E  = T1 - InHi;
   R8 T2 = ((Hi - E) + (InHi - (T1 - E))) + InLo + Lo;
   Hi    = T1 + T2;
   Lo    = T2 - ((T1 + T2) - T1);
}

//------------------------------------------------------------------------------
// Special sum function to use in custom double precision MPI reduction.
// Implements the DD algorithm for reproducible sums as implemented in
//
inline void sumDD(void *InBuffer, void *OutBuffer, int *Len,
                  MPI_Datatype *DataType) {
   complex<double> *DDa = (complex<double> *)InBuffer;
   complex<double> *DDb = (complex<double> *)OutBuffer;
   for (int I = 0; I < *Len; I++) {
      R8 Hi = real(DDb[I]);
      R8 Lo = imag(DDb[I]);
      sumDDPair(Hi, Lo, real(DDa[I]), imag(DDa[I]));
      DDb[I] = complex<double>(Hi, Lo);
   }
}

// Local iteration of a DD sum for use in local sums
inline void sumDDLocal(complex<double> &DDb, //< [inout] local sum and residual
                       const double &DDa     //< [in] local double to add to sum
) {
   R8 Hi = real(DDb);
   R8 Lo = imag(DDb);
   sumDDLocal(Hi, Lo, DDa);
   DDb = complex<double>(Hi, Lo);
}

//------------------------------------------------------------------------------
// Special functions to extract array properties and index range
/// Determines whether a Kokkos array is on host
template <typename T, typename ML, typename MS>
bool isReduceArrayOnHost(
    const Kokkos::View<T, ML, MS> Array ///< [in] array to extract info
) {
   // Determine where array is located
   return Kokkos::SpaceAccessibility<MS, Kokkos::HostSpace>::accessible;
}

/// Extracts range and strides from Kokkos array
template <typename T, typename ML, typename MS>
void getReduceArrayInfo(
    std::vector<I4> &IRange,              ///< [out] index range for reduction
    std::vector<I8> &Strides,             ///< [out] array stride for each dim
    const Kokkos::View<T, ML, MS> &Array, ///< [in] array to extract info
    const std::vector<I4> *IndxRange      ///< [in] input index range
) {
   // Get array and layout information
   int ArrDim = Array.rank;
   OMEGA_REQUIRE((ArrDim > 0) and (ArrDim < 6),
                 "Reductions: Array with {} dimensions not supported", ArrDim);
   // Kokkos may pad array dims so extract the actual stride used for storage
   // For some reason, need to use plain array for the stride function rather
   // than the data pointer from std::vector and copy to vector later...
   size_t TmpStrides[ArrDim + 1];
   Array.stride(TmpStrides);
   // Strides returns non-zero stride for last dims so only set up to Dim - 1
   for (int IDim = 0; IDim < ArrDim; ++IDim)
      Strides[IDim] = TmpStrides[IDim];
   // Set index range
   std::fill(IRange.begin(), IRange.end(), 0); // init to zero
   if (IndxRange == nullptr) {
      if (ArrDim > 0)
         IRange[1] = Array.extent(0) - 1;
      if (ArrDim > 1)
         IRange[3] = Array.extent(1) - 1;
      if (ArrDim > 2)
         IRange[5] = Array.extent(2) - 1;
      if (ArrDim > 3)
         IRange[7] = Array.extent(3) - 1;
      if (ArrDim > 4)
         IRange[9] = Array.extent(4) - 1;
   } else {
      if (ArrDim > 0) {
         IRange[0] = (*IndxRange)[0];
         IRange[1] = (*IndxRange)[1];
      }
      if (ArrDim > 1) {
         IRange[2] = (*IndxRange)[2];
         IRange[3] = (*IndxRange)[3];
      }
      if (ArrDim > 2) {
         IRange[4] = (*IndxRange)[4];
         IRange[5] = (*IndxRange)[5];
      }
      if (ArrDim > 3) {
         IRange[6] = (*IndxRange)[6];
         IRange[7] = (*IndxRange)[7];
      }
      if (ArrDim > 4) {
         IRange[8] = (*IndxRange)[8];
         IRange[9] = (*IndxRange)[9];
      }
   }
}

/// Copies some array index info to device
inline void copyReduceInfoToDevice(
    Array1DI4 &DevRange,     ///< [out] index range for reduction
    Array1DI8 &DevStrides,   ///< [out] array stride for each dim
    std::vector<I4> &IRange, ///< [in] index range for reduction
    std::vector<I8> &Strides ///< [in] array stride for each dim
) {
   HostArray1DI4 HostRange("IRange", 10);
   HostArray1DI8 HostStrides("Strides", 5);
   for (int I = 0; I < 5; ++I) {
      HostStrides(I)       = Strides[I];
      HostRange(2 * I)     = IRange[2 * I];
      HostRange(2 * I + 1) = IRange[2 * I + 1];
   }
   deepCopy(DevRange, HostRange);
   deepCopy(DevStrides, HostStrides);
}

//------------------------------------------------------------------------------
// Initialize the special DD sum operator for double precision reproducible sums
inline void globalSumInit() {
   int Err = MPI_Op_create(&sumDD, 1, &MPI_SUMDD);
   if (Err == 0)
      R8SumNotInitialized = false;
}

///-----------------------------------------------------------------------------
/// Scalar sum - sums local scalar values across all MPI processors associated
/// with the communicator.  Return value is sum across all tasks and sums are
/// bit reproducible.
/// I4 specific interface
inline I4 globalSum(const I4 &Val, ///< [in] local scalar value to be summed
                    const MPI_Comm Comm ///< [in] MPI communicator
) {
   I4 Result;
   int Err = MPI_Allreduce(&Val, &Result, 1, MPI_INT32_T, MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (I4 scalar): Error in MPI_Allreduce");
   return Result;
}

/// I8 specific interface
inline I8 globalSum(const I8 &Val, ///< [in] local scalar value to be summed
                    const MPI_Comm Comm ///< [in] MPI communicator
) {
   I8 Result;
   int Err = MPI_Allreduce(&Val, &Result, 1, MPI_INT64_T, MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (I8 scalar): Error in MPI_Allreduce");
   return Result;
}

/// R4 specific interface
inline R4 globalSum(const R4 &Val, ///< [in] local scalar value to be summed
                    const MPI_Comm Comm ///< [in] MPI communicator
) {
   R8 LocalTmp, GlobalTmp;
   LocalTmp = Val; // convert to double for reproducibility
   int Err = MPI_Allreduce(&LocalTmp, &GlobalTmp, 1, MPI_DOUBLE, MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (R4 scalar): Error in MPI_Allreduce");
   R4 Result = GlobalTmp; // convert back to R4
   return Result;
}

/// R8 specific interface
inline R8 globalSum(const R8 &Val, ///< [in] local scalar value to be summed
                    const MPI_Comm Comm ///< [in] MPI communicator
) {
   // initialize reproducible MPI_SUMDD operator
   if (R8SumNotInitialized)
      globalSumInit();

   // For reproducibility, store sum and residual in a complex number pair
   // and use special MPI sum operator defined at init
   complex<double> LocalTmp(Val, 0.0);
   complex<double> GlobalTmp(0.0, 0.0);

   int Err = MPI_Allreduce(&LocalTmp, &GlobalTmp, 1, MPI_C_DOUBLE_COMPLEX,
                           MPI_SUMDD, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (R8 scalar): Error in MPI_Allreduce");
   // Final sum is the real part of the complex pair
   R8 Result = real(GlobalTmp);
   return Result;
}

///-----------------------------------------------------------------------------
/// Multifield scalar sums - sums a set of scalar values across MPI tasks
/// Return value is a vector containg the sum of each scalar across all tasks
/// I4 specific interface
inline std::vector<I4> globalSum(
    const std::vector<I4> &Scalars, ///< [in] vector of scalars to be summed
    const MPI_Comm Comm             ///< [in] MPI communicator
) {
   int NFields = Scalars.size();
   std::vector<I4> Results(NFields);
   int Err = MPI_Allreduce(&Scalars[0], &Results[0], NFields, MPI_INT32_T,
                           MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (I4 scalar multifield): Error in MPI_Allreduce");
   return Results;
}

/// I8 specific interface
inline std::vector<I8> globalSum(
    const std::vector<I8> &Scalars, ///< [in] vector of scalars to be summed
    const MPI_Comm Comm             ///< [in] MPI communicator
) {
   int NFields = Scalars.size();
   std::vector<I8> Results(NFields);
   int Err = MPI_Allreduce(&Scalars[0], &Results[0], NFields, MPI_INT64_T,
                           MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (I8 scalar multifield): Error in MPI_Allreduce");
   return Results;
}

/// R4 specific interface
inline std::vector<R4> globalSum(
    const std::vector<R4> &Scalars, ///< [in] vector of scalars to be summed
    const MPI_Comm Comm             ///< [in] MPI communicator
) {
   int NFields = Scalars.size();
   // For reproducibility, perform sum in double precision
   std::vector<R8> LocalTmp(NFields);
   std::vector<R8> GlobalTmp(NFields);
   for (int i = 0; i < NFields; i++) {
      LocalTmp[i] = Scalars[i]; // R8<-R4
   }
   int Err = MPI_Allreduce(&LocalTmp[0], &GlobalTmp[0], NFields, MPI_DOUBLE,
                           MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (R4 scalar multifield): Error in MPI_Allreduce");
   std::vector<R4> Results(NFields);
   for (int i = 0; i < NFields; i++) {
      Results[i] = GlobalTmp[i]; // R4<-R8
   }
   return Results;
}

/// R8 specific interface
inline std::vector<R8> globalSum(
    const std::vector<R8> &Scalars, ///< [in] vector of scalars to be summed
    const MPI_Comm Comm             ///< [in] MPI communicator
) {
   if (R8SumNotInitialized)
      globalSumInit();

   int NFields = Scalars.size();
   // The DD algorithm uses a complex number to store sums and residuals
   complex<double> LocalTmp[NFields], GlobalTmp[NFields];
   for (int i = 0; i < NFields; i++) {
      LocalTmp[i]  = complex<double>(Scalars[i], 0.0);
      GlobalTmp[i] = complex<double>(0.0, 0.0);
   }
   int Err = MPI_Allreduce(LocalTmp, GlobalTmp, NFields, MPI_C_DOUBLE_COMPLEX,
                           MPI_SUMDD, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (R8 scalar multifield): Error in MPI_Allreduce");
   std::vector<R8> Results(NFields);
   for (int i = 0; i < NFields; i++) {
      Results[i] = real(GlobalTmp[i]); // result is in real part of complex
   }
   return Results;
}

/// Sums double-double partial sums element-wise across MPI tasks. Each
/// element holds a task's local sum in its real part and the residual in its
/// imaginary part, as accumulated by sumDDLocal. Passing the residuals keeps
/// the full precision of the local sums, so the result does not depend on how
/// the values were divided among tasks.
inline std::vector<R8>
globalSumDD(const std::vector<complex<double>>
                &Partials,      ///< [in] local double-double sums
            const MPI_Comm Comm ///< [in] MPI communicator
) {
   if (R8SumNotInitialized)
      globalSumInit();

   int NFields = Partials.size();
   std::vector<complex<double>> GlobalTmp(NFields, complex<double>(0.0, 0.0));
   int Err = MPI_Allreduce(Partials.data(), GlobalTmp.data(), NFields,
                           MPI_C_DOUBLE_COMPLEX, MPI_SUMDD, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSumDD: Error in MPI_Allreduce");
   std::vector<R8> Results(NFields);
   for (int I = 0; I < NFields; ++I)
      Results[I] = real(GlobalTmp[I]); // result is in real part of complex
   return Results;
}

///-----------------------------------------------------------------------------
/// Computes sums of distributed arrays over the local indices and across MPI
/// tasks. The optional IndxRange argument is a vector that supplies the
/// min and max local indices along each dimension over which the sum is
/// computed. If not provided, the sum is computed over the full array.
/// The final scalar sum is returned as the result. The sums are bit-by-bit
/// reproducible.
/// I4 specific interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<I4, typename Kokkos::View<T>::value_type>, I4>
globalSum(const Kokkos::View<T, ML, MS> Array, ///< [in] array to be summed
          const MPI_Comm Comm,                 ///< [in] MPI Communicator
          const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Array);
   std::vector<I8> Strides(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides, Array, IndxRange);

   // Compute local sum on host or device
   I4 LocalSum = 0;
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     LocalSum += Array.data()[LinearAdd];
                  }
               }
            }
         }
      }
   } else { // on device
      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArray, Array);
      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, I4 &Accum) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {
                size_t LinearAdd = I * LocStrides(0) + J * LocStrides(1) +
                                   K * LocStrides(2) + L * LocStrides(3) +
                                   M * LocStrides(4);
                Accum += LocArray.data()[LinearAdd];
             }
          },
          LocalSum);
   } // end if onHost
   // Compute final sum by adding local sums from each MPI task
   I4 GlobalSum;
   int Err =
       MPI_Allreduce(&LocalSum, &GlobalSum, 1, MPI_INT32_T, MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (I4 Array): Error in MPI_Allreduce");
   return GlobalSum;
}
/// I8 specific interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<I8, typename Kokkos::View<T>::value_type>, I8>
globalSum(const Kokkos::View<T, ML, MS> Array, ///< [in] array to be summed
          const MPI_Comm Comm,                 ///< [in] MPI Communicator
          const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Array);
   std::vector<I8> Strides(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides, Array,
                      IndxRange); ///< [out] true if host array

   // Compute local sum on host or device
   I8 LocalSum = 0;
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     LocalSum += Array.data()[LinearAdd];
                  }
               }
            }
         }
      }
   } else { // on device
      // Transfer some info on device
      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArray, Array);
      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, I8 &Accum) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {
                size_t LinearAdd = I * LocStrides(0) + J * LocStrides(1) +
                                   K * LocStrides(2) + L * LocStrides(3) +
                                   M * LocStrides(4);
                Accum += LocArray.data()[LinearAdd];
             }
          },
          LocalSum);
   } // end if onHost
   // Compute final sum by adding local sums from each MPI task
   I8 GlobalSum;
   int Err =
       MPI_Allreduce(&LocalSum, &GlobalSum, 1, MPI_INT64_T, MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (I8 Array): Error in MPI_Allreduce");
   return GlobalSum;
}
/// R4 specific interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<R4, typename Kokkos::View<T>::value_type>, R4>
globalSum(const Kokkos::View<T, ML, MS> Array, ///< [in] array to be summed
          const MPI_Comm Comm,                 ///< [in] MPI Communicator
          const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Array);
   std::vector<I8> Strides(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides, Array,
                      IndxRange); ///< [out] true if host array

   // Compute local sum on host or device
   R8 LocalSum = 0;
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     LocalSum += Array.data()[LinearAdd];
                  }
               }
            }
         }
      }
   } else { // on device
      // Transfer some info on device
      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArray, Array);
      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, R8 &Accum) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {
                size_t LinearAdd = I * LocStrides[0] + J * LocStrides[1] +
                                   K * LocStrides[2] + L * LocStrides[3] +
                                   M * LocStrides[4];
                Accum += LocArray.data()[LinearAdd];
             }
          },
          LocalSum);
   } // end if onHost
   // Compute final sum by adding local sums from each MPI task
   R8 GlobalTmp;
   int Err = MPI_Allreduce(&LocalSum, &GlobalTmp, 1, MPI_DOUBLE, MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (R4 Array): Error in MPI_Allreduce");
   R4 GlobalSum = GlobalTmp; // convert back to R4
   return GlobalSum;
}
/// R8 specific interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<R8, typename Kokkos::View<T>::value_type>, R8>
globalSum(const Kokkos::View<T, ML, MS> Array, ///< [in] array to be summed
          const MPI_Comm Comm,                 ///< [in] MPI Communicator
          const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // initialize reproducible MPI_SUMDD operator
   if (R8SumNotInitialized)
      globalSumInit();

   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Array);
   std::vector<I8> Strides(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides, Array,
                      IndxRange); ///< [out] true if host array

   // Compute local sum on host or device
   complex<double> DDTmp; // Sum and residual for DD algorithm
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     R8 DataTmp       = Array.data()[LinearAdd];
                     sumDDLocal(DDTmp, DataTmp);
                  }
               }
            }
         }
      }
   } else { // on device
      // Kokkos sums not reproducible so transfer data to host and compute
      // reproducible sum there
      auto ArrayH = createHostMirrorCopy(Array);
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     R8 DataTmp       = ArrayH.data()[LinearAdd];
                     sumDDLocal(DDTmp, DataTmp);
                  }
               }
            }
         }
      }
      // Original Kokkos sum code
      // R8 LocalSum = 0;
      // Transfer some info on device
      // Array1DI4 DevRange("IRange", 10);
      // Array1DI8 DevStrides("Strides", 5);
      // copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides);
      // OMEGA_SCOPE(LocStrides, DevStrides);
      // OMEGA_SCOPE(LocRange, DevRange);
      // OMEGA_SCOPE(LocArray, Array);
      // parallelReduce(
      //    {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
      //     IRange[9] + 1},
      //    KOKKOS_LAMBDA(int I, int J, int K, int L, int M, R8 &Accum) {
      //       if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4)
      //       and
      //           L >= LocRange(6) and M >= LocRange(8)) {
      //          size_t LinearAdd = I * LocStrides[0] + J * LocStrides[1] +
      //                             K * LocStrides[2] + L * LocStrides[3] +
      //                             M * LocStrides[4];
      //          Accum += LocArray.data()[LinearAdd];
      //       }
      //    },
      //    LocalSum);
      // DDTmp = complex<double>(LocalSum, 0.0);
   } // end if onHost
   // Compute final sum by adding local sums from each MPI task
   complex<double> GlobalTmp(0.0, 0.0);
   int Err = MPI_Allreduce(&DDTmp, &GlobalTmp, 1, MPI_C_DOUBLE_COMPLEX,
                           MPI_SUMDD, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (R8 Array): Error in MPI_Allreduce");
   R8 GlobalSum = real(GlobalTmp); // final sum is in real part
   return GlobalSum;
}
///-----------------------------------------------------------------------------
/// Sums a product of two arrays (eg a mask), computing the global sum of a
/// product of two distributed arrays over the local index dimensions and
/// across MPI tasks. The two arrays must be the same size and type. An optional
/// index range can be specified through a vector of min, max indices for each
/// dimension of the arrays.
/// I4 specific interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<I4, typename Kokkos::View<T>::value_type>, I4>
globalSum(const Kokkos::View<T, ML, MS> Arr1, ///< [in] first  array in product
          const Kokkos::View<T, ML, MS> Arr2, ///< [in] second array in product
          const MPI_Comm Comm,                ///< [in] MPI Communicator
          const std::vector<I4> *IndxRange = nullptr ///< [in] opt index range
) {
   // Some error checks
   OMEGA_REQUIRE(Arr1.rank == Arr2.rank,
                 "globalSum (I4 Array product): Arrays must have same rank");
   OMEGA_REQUIRE(Arr1.size() == Arr2.size(),
                 "globalSum (I4 Array product): Arrays must have same size");
   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Arr1);
   std::vector<I8> Strides(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides, Arr1,
                      IndxRange); ///< [out] true if host array

   // Compute local sum on host or device
   I4 LocalSum = 0;
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     LocalSum +=
                         Arr1.data()[LinearAdd] * Arr2.data()[LinearAdd];
                  }
               }
            }
         }
      }
   } else { // on device
      // Transfer some info on device
      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArr1, Arr1);
      OMEGA_SCOPE(LocArr2, Arr2);
      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, I4 &Accum) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {
                size_t LinearAdd = I * LocStrides[0] + J * LocStrides[1] +
                                   K * LocStrides[2] + L * LocStrides[3] +
                                   M * LocStrides[4];
                Accum += LocArr1.data()[LinearAdd] * LocArr2.data()[LinearAdd];
             }
          },
          LocalSum);
   } // end if onHost
   // Compute final sum by adding local sums from each MPI task
   I4 GlobalSum;
   int Err =
       MPI_Allreduce(&LocalSum, &GlobalSum, 1, MPI_INT32_T, MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (I4 Array product): Error in MPI_Allreduce");
   return GlobalSum;
}
/// I8 specific interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<I8, typename Kokkos::View<T>::value_type>, I8>
globalSum(const Kokkos::View<T, ML, MS> Arr1, // [in] first  array in product
          const Kokkos::View<T, ML, MS> Arr2, // [in] second array in product
          const MPI_Comm Comm,                // [in] MPI Communicator
          const std::vector<I4> *IndxRange = nullptr ///< [in] opt index range
) {
   // Some error checks
   OMEGA_REQUIRE(Arr1.rank == Arr2.rank,
                 "globalSum (I8 Array product): Arrays must have same rank");
   OMEGA_REQUIRE(Arr1.size() == Arr2.size(),
                 "globalSum (I8 Array product): Arrays must have same size");
   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Arr1);
   std::vector<I8> Strides(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides, Arr1,
                      IndxRange); ///< [out] true if host array

   // Compute local sum on host or device
   I8 LocalSum = 0;
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     LocalSum +=
                         Arr1.data()[LinearAdd] * Arr2.data()[LinearAdd];
                  }
               }
            }
         }
      }
   } else { // on device
      // Transfer some info on device
      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArr1, Arr1);
      OMEGA_SCOPE(LocArr2, Arr2);
      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, I8 &Accum) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {
                size_t LinearAdd = I * LocStrides[0] + J * LocStrides[1] +
                                   K * LocStrides[2] + L * LocStrides[3] +
                                   M * LocStrides[4];
                Accum += LocArr1.data()[LinearAdd] * LocArr2.data()[LinearAdd];
             }
          },
          LocalSum);
   } // end if onHost
   // Compute final sum by adding local sums from each MPI task
   I8 GlobalSum;
   int Err =
       MPI_Allreduce(&LocalSum, &GlobalSum, 1, MPI_INT64_T, MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (I8 array product): Error in MPI_Allreduce");
   return GlobalSum;
}
/// R4 specific interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<R4, typename Kokkos::View<T>::value_type>, R4>
globalSum(const Kokkos::View<T, ML, MS> Arr1, // [in] first  array in product
          const Kokkos::View<T, ML, MS> Arr2, // [in] second array in product
          const MPI_Comm Comm,                // [in] MPI Communicator
          const std::vector<I4> *IndxRange = nullptr ///< [in] opt index range
) {
   // Some error checks
   OMEGA_REQUIRE(Arr1.rank == Arr2.rank,
                 "globalSum (R4 Array product): Arrays must have same rank");
   OMEGA_REQUIRE(Arr1.size() == Arr2.size(),
                 "globalSum (R4 Array product): Arrays must have same size");
   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Arr1);
   std::vector<I8> Strides(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides, Arr1,
                      IndxRange); ///< [out] true if host array

   // Compute local sum on host or device
   R8 LocalSum = 0;
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     // convert each to R8 to be sure prod is computed in R8
                     R8 DTmp1 = Arr1.data()[LinearAdd];
                     R8 DTmp2 = Arr2.data()[LinearAdd];
                     LocalSum += DTmp1 * DTmp2;
                  }
               }
            }
         }
      }
   } else { // on device
      // Transfer some info on device
      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArr1, Arr1);
      OMEGA_SCOPE(LocArr2, Arr2);
      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, R8 &Accum) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {
                size_t LinearAdd = I * LocStrides[0] + J * LocStrides[1] +
                                   K * LocStrides[2] + L * LocStrides[3] +
                                   M * LocStrides[4];
                // convert each to R8 to be sure prod is computed in R8
                R8 DTmp1 = LocArr1.data()[LinearAdd];
                R8 DTmp2 = LocArr2.data()[LinearAdd];
                Accum += DTmp1 * DTmp2;
             }
          },
          LocalSum);
   } // end if onHost
   // Compute final sum by adding local sums from each MPI task
   R8 GlobalTmp;
   int Err = MPI_Allreduce(&LocalSum, &GlobalTmp, 1, MPI_DOUBLE, MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (R4 array product): Error in MPI_Allreduce");
   R4 GlobalSum = GlobalTmp;
   return GlobalSum;
}
//*** R8
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<R8, typename Kokkos::View<T>::value_type>, R8>
globalSum(const Kokkos::View<T, ML, MS> Arr1, // [in] first  array in product
          const Kokkos::View<T, ML, MS> Arr2, // [in] second array in product
          const MPI_Comm Comm,                // [in] MPI Communicator
          const std::vector<I4> *IndxRange = nullptr ///< [in] opt index range
) {
   // initialize reproducible MPI_SUMDD operator
   if (R8SumNotInitialized)
      globalSumInit();

   // Some error checks
   OMEGA_REQUIRE(Arr1.rank == Arr2.rank,
                 "globalSum (R8 Array product): Arrays must have same rank");
   OMEGA_REQUIRE(Arr1.size() == Arr2.size(),
                 "globalSum (R8 Array product): Arrays must have same size");
   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Arr1);
   std::vector<I8> Strides(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides, Arr1,
                      IndxRange); ///< [out] true if host array

   // Compute local sum on host or device
   complex<double> DDTmp; // Sum and residual for DD algorithm
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     R8 ProdTmp =
                         Arr1.data()[LinearAdd] * Arr2.data()[LinearAdd];
                     sumDDLocal(DDTmp, ProdTmp);
                  }
               }
            }
         }
      }
   } else { // on device
      // Kokkos sums not reproducible so transfer data to host and compute
      // reproducible sum there
      auto Arr1H = createHostMirrorCopy(Arr1);
      auto Arr2H = createHostMirrorCopy(Arr2);
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     R8 ProdTmp =
                         Arr1H.data()[LinearAdd] * Arr2H.data()[LinearAdd];
                     sumDDLocal(DDTmp, ProdTmp);
                  }
               }
            }
         }
      }
      // R8 LocalSum = 0;
      //  Transfer some info on device
      // Array1DI4 DevRange("IRange", 10);
      // Array1DI8 DevStrides("Strides", 5);
      // copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides);
      // OMEGA_SCOPE(LocStrides, DevStrides);
      // OMEGA_SCOPE(LocRange, DevRange);
      // OMEGA_SCOPE(LocArr1, Arr1);
      // OMEGA_SCOPE(LocArr2, Arr2);
      // parallelReduce(
      //     {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
      //      IRange[9] + 1},
      //     KOKKOS_LAMBDA(int I, int J, int K, int L, int M, R8 &Accum) {
      //        if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4)
      //        and
      //            L >= LocRange(6) and M >= LocRange(8)) {
      //           size_t LinearAdd = I * LocStrides[0] + J * LocStrides[1] +
      //                              K * LocStrides[2] + L * LocStrides[3] +
      //                              M * LocStrides[4];
      //           Accum += LocArr1.data()[LinearAdd] *
      //           LocArr2.data()[LinearAdd];
      //        }
      //     },
      //     LocalSum);
      // DDTmp = complex<double>(LocalSum, 0.0);
   } // end if onHost
   // Compute final sum by adding local sums from each MPI task
   complex<double> GlobalTmp(0.0, 0.0);
   int Err = MPI_Allreduce(&DDTmp, &GlobalTmp, 1, MPI_C_DOUBLE_COMPLEX,
                           MPI_SUMDD, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalSum (R8 array product): Error in MPI_Allreduce");
   R8 GlobalSum = real(GlobalTmp);
   return GlobalSum;
}
///-----------------------------------------------------------------------------
/// Finds the minimum value across tasks of a scalar variable.
template <typename T>
T globalMinVal(const T LocalVal,   /// Local scalar on each task
               const MPI_Comm Comm /// MPI communicator for the set of tasks
) {
   int Err; // MPI error code
   T GlobalMin;

   if (typeid(T) == typeid(I4)) {
      Err = MPI_Allreduce(&LocalVal, &GlobalMin, 1, MPI_INT32_T, MPI_MIN, Comm);
   } else if (typeid(T) == typeid(I8)) {
      Err = MPI_Allreduce(&LocalVal, &GlobalMin, 1, MPI_INT64_T, MPI_MIN, Comm);
   } else if (typeid(T) == typeid(R4)) {
      Err = MPI_Allreduce(&LocalVal, &GlobalMin, 1, MPI_FLOAT, MPI_MIN, Comm);
   } else if (typeid(T) == typeid(R8)) {
      Err = MPI_Allreduce(&LocalVal, &GlobalMin, 1, MPI_DOUBLE, MPI_MIN, Comm);
   }
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMinVal for scalars");

   return GlobalMin;
}

///-----------------------------------------------------------------------------
/// Finds the minimum values across tasks for each scalar in a vector
template <typename T>
std::vector<T> globalMinVal(
    const std::vector<T> LocalVal, /// Vector of local scalars on each task
    const MPI_Comm Comm            /// MPI communicator for the set of tasks
) {
   int Err; // MPI error code
   int NFields = LocalVal.size();
   std::vector<T> GlobalMin(NFields);

   if (typeid(T) == typeid(I4)) {
      Err = MPI_Allreduce(&LocalVal[0], &GlobalMin[0], NFields, MPI_INT32_T,
                          MPI_MIN, Comm);
   } else if (typeid(T) == typeid(I8)) {
      Err = MPI_Allreduce(&LocalVal[0], &GlobalMin[0], NFields, MPI_INT64_T,
                          MPI_MIN, Comm);
   } else if (typeid(T) == typeid(R4)) {
      Err = MPI_Allreduce(&LocalVal[0], &GlobalMin[0], NFields, MPI_FLOAT,
                          MPI_MIN, Comm);
   } else if (typeid(T) == typeid(R8)) {
      Err = MPI_Allreduce(&LocalVal[0], &GlobalMin[0], NFields, MPI_DOUBLE,
                          MPI_MIN, Comm);
   }
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMinVal for vector of scalars");

   return GlobalMin;
}

///-----------------------------------------------------------------------------
/// Finds the local minimum of a Kokkos array
template <typename T, typename IT, typename ML, typename MS>
std::enable_if_t<std::is_same_v<IT, typename Kokkos::View<T>::value_type>, void>
localMinVal(const Kokkos::View<T, ML, MS> Array, ///< [in] array to find min
            const MPI_Comm Comm,                 ///< [in] MPI Communicator
            IT &LocalMinVal,                     ///< [out] local min
            const std::vector<I4> *IndxRange = nullptr ///< [in] index range

) {
   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Array);
   std::vector<I8> Strides(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides, Array, IndxRange);

   // Compute local minimum on host or device
   IT LocalMin = std::numeric_limits<IT>::max();
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     IT TestVal       = Array.data()[LinearAdd];
                     if (TestVal < LocalMin)
                        LocalMin = TestVal;
                  }
               }
            }
         }
      }
   } else { // on device
      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArray, Array);
      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, IT &DevMin) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {
                size_t LinearAdd = I * LocStrides(0) + J * LocStrides(1) +
                                   K * LocStrides(2) + L * LocStrides(3) +
                                   M * LocStrides(4);
                IT TestVal       = LocArray.data()[LinearAdd];
                DevMin           = Math::min(TestVal, DevMin);
             }
          },
          Kokkos::Min<IT>(LocalMin));
   } // end if onHost

   LocalMinVal = LocalMin;
   return;
}

///-----------------------------------------------------------------------------
/// Finds the local minimum of a Kokkos array product (eg mask)
template <typename T, typename IT, typename ML, typename MS>
std::enable_if_t<std::is_same_v<IT, typename Kokkos::View<T>::value_type>, void>
localMinVal(const Kokkos::View<T, ML, MS> Arr1, ///< [in] 1st array in product
            const Kokkos::View<T, ML, MS> Arr2, ///< [in] 2nd array in product
            const MPI_Comm Comm,                ///< [in] MPI Communicator
            IT &LocalMinVal,                    ///< [out] local min
            const std::vector<I4> *IndxRange = nullptr ///< [in] index range

) {
   // Some error checks
   OMEGA_REQUIRE(Arr1.rank == Arr2.rank,
                 "localMinVal for Array product: Arrays must have same rank");
   OMEGA_REQUIRE(Arr1.size() == Arr2.size(),
                 "localMinVal for Array product: Arrays must have same size");
   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Arr1);
   std::vector<I8> Strides(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides, Arr1, IndxRange);

   // Compute local minimum on host or device
   IT LocalMin = std::numeric_limits<IT>::max();
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     IT TestVal =
                         Arr1.data()[LinearAdd] * Arr2.data()[LinearAdd];
                     if (TestVal < LocalMin)
                        LocalMin = TestVal;
                  }
               }
            }
         }
      }
   } else { // on device
      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArr1, Arr1);
      OMEGA_SCOPE(LocArr2, Arr2);
      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, IT &DevMin) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {
                size_t LinearAdd = I * LocStrides(0) + J * LocStrides(1) +
                                   K * LocStrides(2) + L * LocStrides(3) +
                                   M * LocStrides(4);
                IT TestVal =
                    LocArr1.data()[LinearAdd] * LocArr2.data()[LinearAdd];
                DevMin = Math::min(TestVal, DevMin);
             }
          },
          Kokkos::Min<IT>(LocalMin));
   } // end if onHost

   LocalMinVal = LocalMin;
   return;
}

///-----------------------------------------------------------------------------
/// Computes the minimum value of entries in a distributed array.
/// The optional IndxRange argument is a vector that supplies the
/// min and max local indices along each dimension over which the minimum is
/// computed. If not provided, the minimum is computed over the full array.
/// Specific I4 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<I4, typename Kokkos::View<T>::value_type>, I4>
globalMinVal(const Kokkos::View<T, ML, MS> Array, ///< [in] array to find min
             const MPI_Comm Comm,                 ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local min
   I4 LocalMin;
   localMinVal(Array, Comm, LocalMin, IndxRange);

   // Compute final minimum across MPI tasks
   I4 GlobalMin;
   int Err =
       MPI_Allreduce(&LocalMin, &GlobalMin, 1, MPI_INT32_T, MPI_MIN, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMinVal for I4 arrays");

   return GlobalMin;
}
/// Specific I8 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<I8, typename Kokkos::View<T>::value_type>, I8>
globalMinVal(const Kokkos::View<T, ML, MS> Array, ///< [in] array to find min
             const MPI_Comm Comm,                 ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local min
   I8 LocalMin;
   localMinVal(Array, Comm, LocalMin, IndxRange);

   // Compute final minimum across MPI tasks
   I8 GlobalMin;
   int Err =
       MPI_Allreduce(&LocalMin, &GlobalMin, 1, MPI_INT64_T, MPI_MIN, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMinVal for I8 arrays");

   return GlobalMin;
}
/// Specific R4 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<R4, typename Kokkos::View<T>::value_type>, R4>
globalMinVal(const Kokkos::View<T, ML, MS> Array, ///< [in] array to find min
             const MPI_Comm Comm,                 ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local min
   R4 LocalMin;
   localMinVal(Array, Comm, LocalMin, IndxRange);

   // Compute final minimum across MPI tasks
   R4 GlobalMin;
   int Err = MPI_Allreduce(&LocalMin, &GlobalMin, 1, MPI_FLOAT, MPI_MIN, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMinVal for R4 arrays");

   return GlobalMin;
}
/// Specific R8 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<R8, typename Kokkos::View<T>::value_type>, R8>
globalMinVal(const Kokkos::View<T, ML, MS> Array, ///< [in] array to find min
             const MPI_Comm Comm,                 ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local min
   R8 LocalMin;
   localMinVal(Array, Comm, LocalMin, IndxRange);

   // Compute final minimum across MPI tasks
   R8 GlobalMin;
   int Err = MPI_Allreduce(&LocalMin, &GlobalMin, 1, MPI_DOUBLE, MPI_MIN, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMinVal for R8 arrays");

   return GlobalMin;
}
///-----------------------------------------------------------------------------
/// Computes the minimum value of a product of distributed arrays.
/// The optional IndxRange argument is a vector that supplies the
/// min and max local indices along each dimension over which the minimum is
/// computed. If not provided, the minimum is computed over the full array.
/// Specific I4 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<I4, typename Kokkos::View<T>::value_type>, I4>
globalMinVal(const Kokkos::View<T, ML, MS> Arr1, ///< [in] 1st array in product
             const Kokkos::View<T, ML, MS> Arr2, ///< [in] 2nd array in product
             const MPI_Comm Comm,                ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local min (also performs error checks)
   I4 LocalMin;
   localMinVal(Arr1, Arr2, Comm, LocalMin, IndxRange);

   // Compute final minimum across MPI tasks
   I4 GlobalMin;
   int Err =
       MPI_Allreduce(&LocalMin, &GlobalMin, 1, MPI_INT32_T, MPI_MIN, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMinVal for I4 array product");

   return GlobalMin;
}
/// Specific I8 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<I8, typename Kokkos::View<T>::value_type>, I8>
globalMinVal(const Kokkos::View<T, ML, MS> Arr1, ///< [in] 1st array in product
             const Kokkos::View<T, ML, MS> Arr2, ///< [in] 2nd array in product
             const MPI_Comm Comm,                ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local min (also performs error checks)
   I8 LocalMin;
   localMinVal(Arr1, Arr2, Comm, LocalMin, IndxRange);

   // Compute final minimum across MPI tasks
   I8 GlobalMin;
   int Err =
       MPI_Allreduce(&LocalMin, &GlobalMin, 1, MPI_INT64_T, MPI_MIN, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMinVal for I8 array product");

   return GlobalMin;
}
/// Specific R4 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<R4, typename Kokkos::View<T>::value_type>, R4>
globalMinVal(const Kokkos::View<T, ML, MS> Arr1, ///< [in] 1st array in product
             const Kokkos::View<T, ML, MS> Arr2, ///< [in] 2nd array in product
             const MPI_Comm Comm,                ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local min (also performs error checks)
   R4 LocalMin;
   localMinVal(Arr1, Arr2, Comm, LocalMin, IndxRange);

   // Compute final minimum across MPI tasks
   R4 GlobalMin;
   int Err = MPI_Allreduce(&LocalMin, &GlobalMin, 1, MPI_FLOAT, MPI_MIN, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMinVal for R4 array product");

   return GlobalMin;
}
/// Specific R8 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<R8, typename Kokkos::View<T>::value_type>, R8>
globalMinVal(const Kokkos::View<T, ML, MS> Arr1, ///< [in] 1st array in product
             const Kokkos::View<T, ML, MS> Arr2, ///< [in] 2nd array in product
             const MPI_Comm Comm,                ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local min (also performs error checks)
   R8 LocalMin;
   localMinVal(Arr1, Arr2, Comm, LocalMin, IndxRange);

   // Compute final minimum across MPI tasks
   R8 GlobalMin;
   int Err = MPI_Allreduce(&LocalMin, &GlobalMin, 1, MPI_DOUBLE, MPI_MIN, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMinVal for R8 array product");

   return GlobalMin;
}
///-----------------------------------------------------------------------------
/// Finds the local maximum of a Kokkos array
template <typename T, typename IT, typename ML, typename MS>
std::enable_if_t<std::is_same_v<IT, typename Kokkos::View<T>::value_type>, void>
localMaxVal(const Kokkos::View<T, ML, MS> Array, ///< [in] array to find max
            const MPI_Comm Comm,                 ///< [in] MPI Communicator
            IT &LocalMaxVal,                     ///< [out] local max
            const std::vector<I4> *IndxRange = nullptr ///< [in] index range

) {
   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Array);
   std::vector<I8> Strides(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides, Array, IndxRange);

   // Compute local maximum on host or device
   IT LocalMax = -std::numeric_limits<IT>::max();
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     IT TestVal       = Array.data()[LinearAdd];
                     if (TestVal > LocalMax)
                        LocalMax = TestVal;
                  }
               }
            }
         }
      }
   } else { // on device
      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArray, Array);
      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, IT &DevMax) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {
                size_t LinearAdd = I * LocStrides(0) + J * LocStrides(1) +
                                   K * LocStrides(2) + L * LocStrides(3) +
                                   M * LocStrides(4);
                IT TestVal       = LocArray.data()[LinearAdd];
                DevMax           = Math::max(TestVal, DevMax);
             }
          },
          Kokkos::Max<IT>(LocalMax));
   } // end if onHost

   LocalMaxVal = LocalMax;
   MPI_Barrier(MPI_COMM_WORLD);
   return;
}

///-----------------------------------------------------------------------------
/// Finds the local maximum of a Kokkos array product
template <typename T, typename IT, typename ML, typename MS>
std::enable_if_t<std::is_same_v<IT, typename Kokkos::View<T>::value_type>, void>
localMaxVal(const Kokkos::View<T, ML, MS> Arr1, ///< [in] 1st array in product
            const Kokkos::View<T, ML, MS> Arr2, ///< [in] 2nd array in product
            const MPI_Comm Comm,                ///< [in] MPI Communicator
            IT &LocalMaxVal,                    ///< [out] local max
            const std::vector<I4> *IndxRange = nullptr ///< [in] index range

) {
   // Some error checks
   OMEGA_REQUIRE(Arr1.rank == Arr2.rank,
                 "localMinVal for Array product: Arrays must have same rank");
   OMEGA_REQUIRE(Arr1.size() == Arr2.size(),
                 "localMinVal for Array product: Arrays must have same size");
   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Arr1);
   std::vector<I8> Strides(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides, Arr1, IndxRange);

   // Compute local maximum on host or device
   IT LocalMax = -std::numeric_limits<IT>::max();
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t LinearAdd = I * Strides[0] + J * Strides[1] +
                                        K * Strides[2] + L * Strides[3] +
                                        M * Strides[4];
                     IT TestVal =
                         Arr1.data()[LinearAdd] * Arr2.data()[LinearAdd];
                     if (TestVal > LocalMax)
                        LocalMax = TestVal;
                  }
               }
            }
         }
      }
   } else { // on device
      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArr1, Arr1);
      OMEGA_SCOPE(LocArr2, Arr2);
      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, IT &DevMax) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {
                size_t LinearAdd = I * LocStrides(0) + J * LocStrides(1) +
                                   K * LocStrides(2) + L * LocStrides(3) +
                                   M * LocStrides(4);
                IT TestVal =
                    LocArr1.data()[LinearAdd] * LocArr2.data()[LinearAdd];
                DevMax = Math::max(TestVal, DevMax);
             }
          },
          Kokkos::Max<IT>(LocalMax));
   } // end if onHost

   LocalMaxVal = LocalMax;
   MPI_Barrier(MPI_COMM_WORLD);
   return;
}

///-----------------------------------------------------------------------------
/// Finds the maximum value across tasks of a scalar variable.
template <typename T>
T globalMaxVal(const T LocalVal,   /// Local scalar on each task
               const MPI_Comm Comm /// MPI communicator for the set of tasks
) {
   int Err; // MPI error code
   T GlobalMax;

   if (typeid(T) == typeid(I4)) {
      Err = MPI_Allreduce(&LocalVal, &GlobalMax, 1, MPI_INT32_T, MPI_MAX, Comm);
   } else if (typeid(T) == typeid(I8)) {
      Err = MPI_Allreduce(&LocalVal, &GlobalMax, 1, MPI_INT64_T, MPI_MAX, Comm);
   } else if (typeid(T) == typeid(R4)) {
      Err = MPI_Allreduce(&LocalVal, &GlobalMax, 1, MPI_FLOAT, MPI_MAX, Comm);
   } else if (typeid(T) == typeid(R8)) {
      Err = MPI_Allreduce(&LocalVal, &GlobalMax, 1, MPI_DOUBLE, MPI_MAX, Comm);
   }
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMaxVal for scalars");

   return GlobalMax;
}

///-----------------------------------------------------------------------------
/// Finds the maximum values across tasks for each scalar in a vector
template <typename T>
std::vector<T> globalMaxVal(
    const std::vector<T> LocalVal, /// Vector of local scalars on each task
    const MPI_Comm Comm            /// MPI communicator for the set of tasks
) {
   int Err; // MPI error code
   int NFields = LocalVal.size();
   std::vector<T> GlobalMax(NFields);

   if (typeid(T) == typeid(I4)) {
      Err = MPI_Allreduce(&LocalVal[0], &GlobalMax[0], NFields, MPI_INT32_T,
                          MPI_MAX, Comm);
   } else if (typeid(T) == typeid(I8)) {
      Err = MPI_Allreduce(&LocalVal[0], &GlobalMax[0], NFields, MPI_INT64_T,
                          MPI_MAX, Comm);
   } else if (typeid(T) == typeid(R4)) {
      Err = MPI_Allreduce(&LocalVal[0], &GlobalMax[0], NFields, MPI_FLOAT,
                          MPI_MAX, Comm);
   } else if (typeid(T) == typeid(R8)) {
      Err = MPI_Allreduce(&LocalVal[0], &GlobalMax[0], NFields, MPI_DOUBLE,
                          MPI_MAX, Comm);
   }
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMaxVal for vector of scalars");

   return GlobalMax;
}

///-----------------------------------------------------------------------------
/// Computes the maximum value of entries in a distributed array.
/// The optional IndxRange argument is a vector that supplies the
/// min and max local indices along each dimension over which the maximum is
/// computed. If not provided, the maximum is computed over the full array.
/// Specific I4 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<I4, typename Kokkos::View<T>::value_type>, I4>
globalMaxVal(const Kokkos::View<T, ML, MS> Array, ///< [in] array to find max
             const MPI_Comm Comm,                 ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local max
   I4 LocalMax;
   localMaxVal(Array, Comm, LocalMax, IndxRange);

   // Compute final maximum across MPI tasks
   I4 GlobalMax;
   int Err =
       MPI_Allreduce(&LocalMax, &GlobalMax, 1, MPI_INT32_T, MPI_MAX, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMaxVal for I4 arrays");

   return GlobalMax;
}
/// Specific I8 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<I8, typename Kokkos::View<T>::value_type>, I8>
globalMaxVal(const Kokkos::View<T, ML, MS> Array, ///< [in] array to find max
             const MPI_Comm Comm,                 ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local max
   I8 LocalMax;
   localMaxVal(Array, Comm, LocalMax, IndxRange);

   // Compute final maximum across MPI tasks
   I8 GlobalMax;
   int Err =
       MPI_Allreduce(&LocalMax, &GlobalMax, 1, MPI_INT64_T, MPI_MAX, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMaxVal for I8 arrays");

   return GlobalMax;
}
/// Specific R4 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<R4, typename Kokkos::View<T>::value_type>, R4>
globalMaxVal(const Kokkos::View<T, ML, MS> Array, ///< [in] array to find max
             const MPI_Comm Comm,                 ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local max
   R4 LocalMax;
   localMaxVal(Array, Comm, LocalMax, IndxRange);

   // Compute final maximum across MPI tasks
   R4 GlobalMax;
   int Err = MPI_Allreduce(&LocalMax, &GlobalMax, 1, MPI_FLOAT, MPI_MAX, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMaxVal for R4 arrays");

   return GlobalMax;
}
/// Specific R8 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<R8, typename Kokkos::View<T>::value_type>, R8>
globalMaxVal(const Kokkos::View<T, ML, MS> Array, ///< [in] array to find max
             const MPI_Comm Comm,                 ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local max
   R8 LocalMax;
   localMaxVal(Array, Comm, LocalMax, IndxRange);

   // Compute final maximum across MPI tasks
   R8 GlobalMax;
   int Err = MPI_Allreduce(&LocalMax, &GlobalMax, 1, MPI_DOUBLE, MPI_MAX, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMaxVal for R8 arrays");

   return GlobalMax;
}

///-----------------------------------------------------------------------------
/// Computes the maximum value of a product of distributed arrays.
/// The optional IndxRange argument is a vector that supplies the
/// min and max local indices along each dimension over which the maximum is
/// computed. If not provided, the maximum is computed over the full array.
/// Specific I4 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<I4, typename Kokkos::View<T>::value_type>, I4>
globalMaxVal(const Kokkos::View<T, ML, MS> Arr1, ///< [in] 1st array in product
             const Kokkos::View<T, ML, MS> Arr2, ///< [in] 2nd array in product
             const MPI_Comm Comm,                ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local max (also performs error checks)
   I4 LocalMax;
   localMaxVal(Arr1, Arr2, Comm, LocalMax, IndxRange);

   // Compute final maximum across MPI tasks
   I4 GlobalMax;
   int Err =
       MPI_Allreduce(&LocalMax, &GlobalMax, 1, MPI_INT32_T, MPI_MAX, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMaxVal for I4 array product");

   return GlobalMax;
}
/// Specific I8 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<I8, typename Kokkos::View<T>::value_type>, I8>
globalMaxVal(const Kokkos::View<T, ML, MS> Arr1, ///< [in] 1st array in product
             const Kokkos::View<T, ML, MS> Arr2, ///< [in] 2nd array in product
             const MPI_Comm Comm,                ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local max (also performs error checks)
   I8 LocalMax;
   localMaxVal(Arr1, Arr2, Comm, LocalMax, IndxRange);

   // Compute final maximum across MPI tasks
   I8 GlobalMax;
   int Err =
       MPI_Allreduce(&LocalMax, &GlobalMax, 1, MPI_INT64_T, MPI_MAX, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMaxVal for I8 array product");

   return GlobalMax;
}
/// Specific R4 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<R4, typename Kokkos::View<T>::value_type>, R4>
globalMaxVal(const Kokkos::View<T, ML, MS> Arr1, ///< [in] 1st array in product
             const Kokkos::View<T, ML, MS> Arr2, ///< [in] 2nd array in product
             const MPI_Comm Comm,                ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local max (also performs error checks)
   R4 LocalMax;
   localMaxVal(Arr1, Arr2, Comm, LocalMax, IndxRange);

   // Compute final maximum across MPI tasks
   R4 GlobalMax;
   int Err = MPI_Allreduce(&LocalMax, &GlobalMax, 1, MPI_FLOAT, MPI_MAX, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMaxVal for R4 array product");

   return GlobalMax;
}
/// Specific R8 interface
template <typename T, typename ML, typename MS>
std::enable_if_t<std::is_same_v<R8, typename Kokkos::View<T>::value_type>, R8>
globalMaxVal(const Kokkos::View<T, ML, MS> Arr1, ///< [in] 1st array in product
             const Kokkos::View<T, ML, MS> Arr2, ///< [in] 2nd array in product
             const MPI_Comm Comm,                ///< [in] MPI Communicator
             const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local max (also performs error checks)
   R8 LocalMax;
   localMaxVal(Arr1, Arr2, Comm, LocalMax, IndxRange);

   // Compute final maximum across MPI tasks
   R8 GlobalMax;
   int Err = MPI_Allreduce(&LocalMax, &GlobalMax, 1, MPI_DOUBLE, MPI_MAX, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("MPI Error in GlobalMaxVal for R8 array product");

   return GlobalMax;
}
///-----------------------------------------------------------------------------
/// Sums a product of two arrays (eg a mask), where the two arrays need not
/// be the same shape and type. The Mask array (Arr2) is either a 1D array
/// (based on the horizontal index) or a 2D array (1st index: horiz, 2nd index:
/// vertical) An optional index range can be specified through a vector of min,
/// max indices for each dimension of the arrays.
/// I4 specific interface
template <typename T1, typename ML1, typename MS1, typename T2, typename ML2,
          typename MS2>
std::enable_if_t<
    std::is_same_v<I4, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    I4>
globalMaskedSum(const Kokkos::View<T1, ML1, MS1> Arr1,
                const Kokkos::View<T2, ML2, MS2> Arr2, const MPI_Comm Comm,
                const std::vector<I4> *IndxRange = nullptr) {

   // Error checks
   OMEGA_REQUIRE(Arr2.rank == 1 || Arr2.rank == 2,
                 "globalMaskedSum: Arr2 must be 1D or 2D");
   OMEGA_REQUIRE(Arr1.rank >= Arr2.rank,
                 "globalMaskedSum: Arr1 rank must be >= Arr2 rank");
   // Verify dimension matching
   if (Arr2.rank == 1) {
      int HorizDim1 = (Arr1.rank == 1) ? 0 : Arr1.rank - 2;
      OMEGA_REQUIRE(Arr1.extent(HorizDim1) == Arr2.extent(0),
                    "globalMaskedSum: Horizontal dimensions must match");
   } else { // Arr2.rank == 2
      OMEGA_REQUIRE(
          Arr1.rank >= 2,
          "globalMaskedSum: Arr1 must be at least 2D when Arr2 is 2D");
      OMEGA_REQUIRE(Arr1.extent(Arr1.rank - 2) == Arr2.extent(0),
                    "globalMaskedSum: Horizontal dimensions must match");
      OMEGA_REQUIRE(Arr1.extent(Arr1.rank - 1) == Arr2.extent(1),
                    "globalMaskedSum: Vertical dimensions must match");
   }

   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Arr1);
   std::vector<I8> Strides1(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides1, Arr1,
                      IndxRange); ///< [out] true if host array

   // Compute Arr2 strides
   I8 Stride2H = (Arr2.rank == 1) ? 1 : Arr2.extent(1);
   I8 Stride2V = 1;

   // Compute local sum on host or device
   I4 LocalSum = 0;
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t Addr1 = I * Strides1[0] + J * Strides1[1] +
                                    K * Strides1[2] + L * Strides1[3] +
                                    M * Strides1[4];

                     size_t Addr2              = 0;
                     std::array<I4, 5> Indices = {I, J, K, L, M};

                     if (Arr2.rank == 1) {
                        int HorizIdx1 = (Arr1.rank == 1) ? 0 : Arr1.rank - 2;
                        Addr2         = Indices[HorizIdx1];
                     } else {
                        int HorizIdx = Indices[Arr1.rank - 2];
                        int VertIdx  = Indices[Arr1.rank - 1];
                        Addr2        = HorizIdx * Stride2H + VertIdx * Stride2V;
                     }

                     LocalSum += Arr1.data()[Addr1] * Arr2.data()[Addr2];
                  }
               }
            }
         }
      }
   } else { // on device
      const int Arr1Rank = Arr1.rank;
      const int Arr2Rank = Arr2.rank;

      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides1);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArr1, Arr1);
      OMEGA_SCOPE(LocArr2, Arr2);

      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, I4 &Lsum) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {

                size_t Addr1 = I * LocStrides(0) + J * LocStrides(1) +
                               K * LocStrides(2) + L * LocStrides(3) +
                               M * LocStrides(4);

                size_t Addr2   = 0;
                int Indices[5] = {I, J, K, L, M};
                if (Arr2Rank == 1) {
                   int HorizIdx1 = (Arr1Rank == 1) ? 0 : Arr1Rank - 2;
                   Addr2         = Indices[HorizIdx1];
                } else {
                   int HorizIdx = Indices[Math::max(0, Arr1Rank - 2)];
                   int VertIdx  = Indices[Arr1Rank - 1];
                   Addr2        = HorizIdx * LocArr2.extent(1) + VertIdx;
                }

                Lsum += LocArr1.data()[Addr1] * LocArr2.data()[Addr2];
             }
          },
          LocalSum);
   } // end if onHost
   // Compute final sum by adding local sums from each MPI task
   I4 GlobalSum;
   int Err =
       MPI_Allreduce(&LocalSum, &GlobalSum, 1, MPI_INT32_T, MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalMaskedSum: Error in MPI_Allreduce");
   return GlobalSum;
}

/// I8 specific interface
template <typename T1, typename ML1, typename MS1, typename T2, typename ML2,
          typename MS2>
std::enable_if_t<
    std::is_same_v<I8, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    I8>
globalMaskedSum(const Kokkos::View<T1, ML1, MS1> Arr1,
                const Kokkos::View<T2, ML2, MS2> Arr2, const MPI_Comm Comm,
                const std::vector<I4> *IndxRange = nullptr) {

   // Error checks
   OMEGA_REQUIRE(Arr2.rank == 1 || Arr2.rank == 2,
                 "globalMaskedSum: Arr2 must be 1D or 2D");
   OMEGA_REQUIRE(Arr1.rank >= Arr2.rank,
                 "globalMaskedSum: Arr1 rank must be >= Arr2 rank");
   // Verify dimension matching
   if (Arr2.rank == 1) {
      int HorizDim1 = (Arr1.rank == 1) ? 0 : Arr1.rank - 2;
      OMEGA_REQUIRE(Arr1.extent(HorizDim1) == Arr2.extent(0),
                    "globalMaskedSum: Horizontal dimensions must match");
   } else { // Arr2.rank == 2
      OMEGA_REQUIRE(
          Arr1.rank >= 2,
          "globalMaskedSum: Arr1 must be at least 2D when Arr2 is 2D");
      OMEGA_REQUIRE(Arr1.extent(Arr1.rank - 2) == Arr2.extent(0),
                    "globalMaskedSum: Horizontal dimensions must match");
      OMEGA_REQUIRE(Arr1.extent(Arr1.rank - 1) == Arr2.extent(1),
                    "globalMaskedSum: Vertical dimensions must match");
   }

   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Arr1);
   std::vector<I8> Strides1(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides1, Arr1,
                      IndxRange); ///< [out] true if host array

   // Compute Arr2 strides
   I8 Stride2H = (Arr2.rank == 1) ? 1 : Arr2.extent(1);
   I8 Stride2V = 1;

   // Compute local sum on host or device
   I8 LocalSum = 0;
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t Addr1 = I * Strides1[0] + J * Strides1[1] +
                                    K * Strides1[2] + L * Strides1[3] +
                                    M * Strides1[4];

                     size_t Addr2              = 0;
                     std::array<I4, 5> Indices = {I, J, K, L, M};

                     if (Arr2.rank == 1) {
                        int HorizIdx1 = (Arr1.rank == 1) ? 0 : Arr1.rank - 2;
                        Addr2         = Indices[HorizIdx1];
                     } else {
                        int HorizIdx = Indices[Arr1.rank - 2];
                        int VertIdx  = Indices[Arr1.rank - 1];
                        Addr2        = HorizIdx * Stride2H + VertIdx * Stride2V;
                     }

                     LocalSum += Arr1.data()[Addr1] * Arr2.data()[Addr2];
                  }
               }
            }
         }
      }
   } else { // on device
      const int Arr1Rank = Arr1.rank;
      const int Arr2Rank = Arr2.rank;

      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides1);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArr1, Arr1);
      OMEGA_SCOPE(LocArr2, Arr2);

      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, I8 &Lsum) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {

                size_t Addr1 = I * LocStrides(0) + J * LocStrides(1) +
                               K * LocStrides(2) + L * LocStrides(3) +
                               M * LocStrides(4);

                size_t Addr2   = 0;
                int Indices[5] = {I, J, K, L, M};
                if (Arr2Rank == 1) {
                   int HorizIdx1 = (Arr1Rank == 1) ? 0 : Arr1Rank - 2;
                   Addr2         = Indices[HorizIdx1];
                } else {
                   int HorizIdx = Indices[Math::max(0, Arr1Rank - 2)];
                   int VertIdx  = Indices[Arr1Rank - 1];
                   Addr2        = HorizIdx * LocArr2.extent(1) + VertIdx;
                }

                Lsum += LocArr1.data()[Addr1] * LocArr2.data()[Addr2];
             }
          },
          LocalSum);
   } // end if onHost
   // Compute final sum by adding local sums from each MPI task
   I8 GlobalSum;
   int Err =
       MPI_Allreduce(&LocalSum, &GlobalSum, 1, MPI_INT64_T, MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalMaskedSum: Error in MPI_Allreduce");
   return GlobalSum;
}

/// R4 specific interface
template <typename T1, typename ML1, typename MS1, typename T2, typename ML2,
          typename MS2>
std::enable_if_t<
    std::is_same_v<R4, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    R4>
globalMaskedSum(const Kokkos::View<T1, ML1, MS1> Arr1,
                const Kokkos::View<T2, ML2, MS2> Arr2, const MPI_Comm Comm,
                const std::vector<I4> *IndxRange = nullptr) {

   // Error checks
   OMEGA_REQUIRE(Arr2.rank == 1 || Arr2.rank == 2,
                 "globalMaskedSum: Arr2 must be 1D or 2D");
   OMEGA_REQUIRE(Arr1.rank >= Arr2.rank,
                 "globalMaskedSum: Arr1 rank must be >= Arr2 rank");
   // Verify dimension matching
   if (Arr2.rank == 1) {
      int HorizDim1 = (Arr1.rank == 1) ? 0 : Arr1.rank - 2;
      OMEGA_REQUIRE(Arr1.extent(HorizDim1) == Arr2.extent(0),
                    "globalMaskedSum: Horizontal dimensions must match");
   } else { // Arr2.rank == 2
      OMEGA_REQUIRE(
          Arr1.rank >= 2,
          "globalMaskedSum: Arr1 must be at least 2D when Arr2 is 2D");
      OMEGA_REQUIRE(Arr1.extent(Arr1.rank - 2) == Arr2.extent(0),
                    "globalMaskedSum: Horizontal dimensions must match");
      OMEGA_REQUIRE(Arr1.extent(Arr1.rank - 1) == Arr2.extent(1),
                    "globalMaskedSum: Vertical dimensions must match");
   }

   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Arr1);
   std::vector<I8> Strides1(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides1, Arr1,
                      IndxRange); ///< [out] true if host array

   // Compute Arr2 strides
   I8 Stride2H = (Arr2.rank == 1) ? 1 : Arr2.extent(1);
   I8 Stride2V = 1;

   // Compute local sum on host or device
   R8 LocalSum = 0;
   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {
                     size_t Addr1 = I * Strides1[0] + J * Strides1[1] +
                                    K * Strides1[2] + L * Strides1[3] +
                                    M * Strides1[4];

                     size_t Addr2              = 0;
                     std::array<I4, 5> Indices = {I, J, K, L, M};

                     if (Arr2.rank == 1) {
                        int HorizIdx1 = (Arr1.rank == 1) ? 0 : Arr1.rank - 2;
                        Addr2         = Indices[HorizIdx1];
                     } else {
                        int HorizIdx = Indices[Arr1.rank - 2];
                        int VertIdx  = Indices[Arr1.rank - 1];
                        Addr2        = HorizIdx * Stride2H + VertIdx * Stride2V;
                     }

                     // convert each to R8 to be sure prod is computed in R8
                     R8 DTmp1 = Arr1.data()[Addr1];
                     R8 DTmp2 = Arr2.data()[Addr2];
                     LocalSum += DTmp1 * DTmp2;
                  }
               }
            }
         }
      }
   } else { // on device
      const int Arr1Rank = Arr1.rank;
      const int Arr2Rank = Arr2.rank;

      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides1);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArr1, Arr1);
      OMEGA_SCOPE(LocArr2, Arr2);

      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, R8 &Lsum) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {

                size_t Addr1 = I * LocStrides(0) + J * LocStrides(1) +
                               K * LocStrides(2) + L * LocStrides(3) +
                               M * LocStrides(4);

                size_t Addr2   = 0;
                int Indices[5] = {I, J, K, L, M};
                if (Arr2Rank == 1) {
                   int HorizIdx1 = (Arr1Rank == 1) ? 0 : Arr1Rank - 2;
                   Addr2         = Indices[HorizIdx1];
                } else {
                   int HorizIdx = Indices[Math::max(0, Arr1Rank - 2)];
                   int VertIdx  = Indices[Arr1Rank - 1];
                   Addr2        = HorizIdx * LocArr2.extent(1) + VertIdx;
                }

                // convert each to R8 to be sure prod is computed in R8
                R8 DTmp1 = LocArr1.data()[Addr1];
                R8 DTmp2 = static_cast<R8>(LocArr2.data()[Addr2]);
                Lsum += DTmp1 * DTmp2;
             }
          },
          LocalSum);
   } // end if onHost
   // Compute final sum by adding local sums from each MPI task
   R8 GlobalTmp;
   int Err = MPI_Allreduce(&LocalSum, &GlobalTmp, 1, MPI_DOUBLE, MPI_SUM, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalMaskedSum: Error in MPI_Allreduce");
   R4 GlobalSum = GlobalTmp;
   return GlobalSum;
}

/// R8 specific interface
template <typename T1, typename ML1, typename MS1, typename T2, typename ML2,
          typename MS2>
std::enable_if_t<
    std::is_same_v<R8, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    R8>
globalMaskedSum(const Kokkos::View<T1, ML1, MS1> Arr1,
                const Kokkos::View<T2, ML2, MS2> Arr2, const MPI_Comm Comm,
                const std::vector<I4> *IndxRange = nullptr) {

   // initialize reproducible MPI_SUMDD operator
   if (R8SumNotInitialized)
      globalSumInit();

   using Scalar2 = typename Kokkos::View<T2, ML2, MS2>::value_type;

   // Error checks
   OMEGA_REQUIRE(Arr2.rank == 1 || Arr2.rank == 2,
                 "globalMaskedSum: Arr2 must be 1D or 2D");
   OMEGA_REQUIRE(Arr1.rank >= Arr2.rank,
                 "globalMaskedSum: Arr1 rank must be >= Arr2 rank");

   // Verify dimension matching
   if (Arr2.rank == 1) {
      int HorizDim1 = (Arr1.rank == 1) ? 0 : Arr1.rank - 2;
      OMEGA_REQUIRE(Arr1.extent(HorizDim1) == Arr2.extent(0),
                    "globalMaskedSum: Horizontal dimensions must match");
   } else { // Arr2.rank == 2
      OMEGA_REQUIRE(
          Arr1.rank >= 2,
          "globalMaskedSum: Arr1 must be at least 2D when Arr2 is 2D");
      OMEGA_REQUIRE(Arr1.extent(Arr1.rank - 2) == Arr2.extent(0),
                    "globalMaskedSum: Horizontal dimensions must match");
      OMEGA_REQUIRE(Arr1.extent(Arr1.rank - 1) == Arr2.extent(1),
                    "globalMaskedSum: Vertical dimensions must match");
   }

   bool IsHost = isReduceArrayOnHost(Arr1);
   std::vector<I8> Strides1(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides1, Arr1, IndxRange);

   // Compute Arr2 strides
   I8 Stride2H = (Arr2.rank == 1) ? 1 : Arr2.extent(1);
   I8 Stride2V = 1;

   complex<double> DDTmp(0.0, 0.0);

   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {

                     size_t Addr1 = I * Strides1[0] + J * Strides1[1] +
                                    K * Strides1[2] + L * Strides1[3] +
                                    M * Strides1[4];

                     size_t Addr2              = 0;
                     std::array<I4, 5> Indices = {I, J, K, L, M};

                     if (Arr2.rank == 1) {
                        int HorizIdx1 = (Arr1.rank == 1) ? 0 : Arr1.rank - 2;
                        Addr2         = Indices[HorizIdx1];
                     } else {
                        int HorizIdx = Indices[Arr1.rank - 2];
                        int VertIdx  = Indices[Arr1.rank - 1];
                        Addr2        = HorizIdx * Stride2H + VertIdx * Stride2V;
                     }

                     R8 ProdTmp = Arr1.data()[Addr1] *
                                  static_cast<R8>(Arr2.data()[Addr2]);
                     sumDDLocal(DDTmp, ProdTmp);
                  }
               }
            }
         }
      }
   } else {
      R8 LocalSum = 0.0;

      const int Arr1Rank = Arr1.rank;
      const int Arr2Rank = Arr2.rank;

      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides1);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArr1, Arr1);
      OMEGA_SCOPE(LocArr2, Arr2);

      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, R8 &Lsum) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {

                size_t Addr1 = I * LocStrides(0) + J * LocStrides(1) +
                               K * LocStrides(2) + L * LocStrides(3) +
                               M * LocStrides(4);

                size_t Addr2   = 0;
                int Indices[5] = {I, J, K, L, M};
                if (Arr2Rank == 1) {
                   int HorizIdx1 = (Arr1Rank == 1) ? 0 : Arr1Rank - 2;
                   Addr2         = Indices[HorizIdx1];
                } else {
                   int HorizIdx = Indices[Math::max(0, Arr1Rank - 2)];
                   int VertIdx  = Indices[Arr1Rank - 1];
                   Addr2        = HorizIdx * LocArr2.extent(1) + VertIdx;
                }

                Lsum += LocArr1.data()[Addr1] *
                        static_cast<R8>(LocArr2.data()[Addr2]);
             }
          },
          LocalSum);

      DDTmp = complex<double>(LocalSum, 0.0);
   }

   // Compute final sum by adding local sums from each MPI task
   complex<double> GlobalTmp(0.0, 0.0);
   int Err = MPI_Allreduce(&DDTmp, &GlobalTmp, 1, MPI_C_DOUBLE_COMPLEX,
                           MPI_SUMDD, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalMaskedSum: Error in MPI_Allreduce");

   R8 GlobalSum = real(GlobalTmp);
   return GlobalSum;
}

///-----------------------------------------------------------------------------
/// Finds the local minimum of a Kokkos array product where the arrays need not
/// be the same shape and type.
template <typename T1, typename ML1, typename MS1, typename IT, typename T2,
          typename ML2, typename MS2>
std::enable_if_t<
    std::is_same_v<IT, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    void>
localMaskedMin(
    const Kokkos::View<T1, ML1, MS1> Arr1,     ///< [in] 1st array
    const Kokkos::View<T2, ML2, MS2> Arr2,     ///< [in] mask/weight (1D or 2D)
    const MPI_Comm Comm,                       ///< [in] MPI Communicator
    IT &LocalMinVal,                           ///< [out] local min
    const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   using Scalar2 = typename Kokkos::View<T2, ML2, MS2>::value_type;

   // Error checks
   OMEGA_REQUIRE(Arr2.rank == 1 || Arr2.rank == 2,
                 "localMaskedMin: Arr2 must be 1D or 2D");
   OMEGA_REQUIRE(Arr1.rank >= Arr2.rank,
                 "localMaskedMin: Arr1 rank must be >= Arr2 rank");

   // Verify dimension matching
   if (Arr2.rank == 1) {
      int horizDim1 = (Arr1.rank == 1) ? 0 : Arr1.rank - 2;
      OMEGA_REQUIRE(Arr1.extent(horizDim1) == Arr2.extent(0),
                    "localMaskedMin: Horizontal dimensions must match");
   } else { // Arr2.rank == 2
      OMEGA_REQUIRE(Arr1.rank >= 2,
                    "localMaskedMin: Arr1 must be at least 2D when Arr2 is 2D");
      OMEGA_REQUIRE(Arr1.extent(Arr1.rank - 2) == Arr2.extent(0),
                    "localMaskedMin: Horizontal dimensions must match");
      OMEGA_REQUIRE(Arr1.extent(Arr1.rank - 1) == Arr2.extent(1),
                    "localMaskedMin: Vertical dimensions must match");
   }

   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Arr1);
   std::vector<I8> Strides1(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides1, Arr1, IndxRange);

   // Compute Arr2 strides
   I8 Stride2H = (Arr2.rank == 1) ? 1 : Arr2.extent(1);
   I8 Stride2V = 1;

   // Compute local minimum on host or device
   IT LocalMin = std::numeric_limits<IT>::max();

   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {

                     size_t Addr1 = I * Strides1[0] + J * Strides1[1] +
                                    K * Strides1[2] + L * Strides1[3] +
                                    M * Strides1[4];

                     size_t Addr2              = 0;
                     std::array<I4, 5> Indices = {I, J, K, L, M};

                     if (Arr2.rank == 1) {
                        int HorizIdx1 = (Arr1.rank == 1) ? 0 : Arr1.rank - 2;
                        Addr2         = Indices[HorizIdx1];
                     } else {
                        int HorizIdx = Indices[Arr1.rank - 2];
                        int VertIdx  = Indices[Arr1.rank - 1];
                        Addr2        = HorizIdx * Stride2H + VertIdx * Stride2V;
                     }

                     R8 MaskVal = static_cast<R8>(Arr2.data()[Addr2]);
                     if (MaskVal != 0.0) {
                        IT TestVal = Arr1.data()[Addr1] * MaskVal;
                        if (TestVal < LocalMin)
                           LocalMin = TestVal;
                     }
                  }
               }
            }
         }
      }
   } else { // on device
      const int Arr1Rank = Arr1.rank;
      const int Arr2Rank = Arr2.rank;

      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides1);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArr1, Arr1);
      OMEGA_SCOPE(LocArr2, Arr2);

      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, IT &Lmin) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {

                size_t Addr1 = I * LocStrides(0) + J * LocStrides(1) +
                               K * LocStrides(2) + L * LocStrides(3) +
                               M * LocStrides(4);

                size_t Addr2   = 0;
                int Indices[5] = {I, J, K, L, M};
                if (Arr2Rank == 1) {
                   int HorizIdx1 = (Arr1Rank == 1) ? 0 : Arr1Rank - 2;
                   Addr2         = Indices[HorizIdx1];
                } else {
                   int HorizIdx = Indices[Math::max(0, Arr1Rank - 2)];
                   int VertIdx  = Indices[Arr1Rank - 1];
                   Addr2        = HorizIdx * LocArr2.extent(1) + VertIdx;
                }

                R8 MaskVal = static_cast<R8>(LocArr2.data()[Addr2]);
                if (MaskVal != 0.0) {
                   IT TestVal = LocArr1.data()[Addr1] * MaskVal;
                   Lmin       = Math::min(TestVal, Lmin);
                }
             }
          },
          Kokkos::Min<IT>(LocalMin));
   }

   LocalMinVal = LocalMin;
   return;
}

///-----------------------------------------------------------------------------
/// Global minimum of Kokkos array product with broadcasting (R8 interface)
template <typename T1, typename ML1, typename MS1, typename T2, typename ML2,
          typename MS2>
std::enable_if_t<
    std::is_same_v<R8, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    R8>
globalMaskedMin(
    const Kokkos::View<T1, ML1, MS1> Arr1,     ///< [in] 1st array
    const Kokkos::View<T2, ML2, MS2> Arr2,     ///< [in] mask/weight (1D or 2D)
    const MPI_Comm Comm,                       ///< [in] MPI Communicator
    const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local min (also performs error checks)
   R8 LocalMin;
   localMaskedMin(Arr1, Arr2, Comm, LocalMin, IndxRange);

   // Compute final minimum across MPI tasks
   R8 GlobalMin;
   int Err = MPI_Allreduce(&LocalMin, &GlobalMin, 1, MPI_DOUBLE, MPI_MIN, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalMaskedMin: Error in MPI_Allreduce");

   return GlobalMin;
}

/// Specific R4 interface
template <typename T1, typename ML1, typename MS1, typename T2, typename ML2,
          typename MS2>
std::enable_if_t<
    std::is_same_v<R4, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    R4>
globalMaskedMin(
    const Kokkos::View<T1, ML1, MS1> Arr1,     ///< [in] 1st array
    const Kokkos::View<T2, ML2, MS2> Arr2,     ///< [in] mask/weight (1D or 2D)
    const MPI_Comm Comm,                       ///< [in] MPI Communicator
    const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local min (also performs error checks)
   R4 LocalMin;
   localMaskedMin(Arr1, Arr2, Comm, LocalMin, IndxRange);

   // Compute final minimum across MPI tasks
   R4 GlobalMin;
   int Err = MPI_Allreduce(&LocalMin, &GlobalMin, 1, MPI_FLOAT, MPI_MIN, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalMaskedMin: Error in MPI_Allreduce");

   return GlobalMin;
}
/// Specific I4 interface
template <typename T1, typename ML1, typename MS1, typename T2, typename ML2,
          typename MS2>
std::enable_if_t<
    std::is_same_v<I4, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    I4>
globalMaskedMin(
    const Kokkos::View<T1, ML1, MS1> Arr1,     ///< [in] 1st array
    const Kokkos::View<T2, ML2, MS2> Arr2,     ///< [in] mask/weight (1D or 2D)
    const MPI_Comm Comm,                       ///< [in] MPI Communicator
    const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local min (also performs error checks)
   I4 LocalMin;
   localMaskedMin(Arr1, Arr2, Comm, LocalMin, IndxRange);

   // Compute final minimum across MPI tasks
   I4 GlobalMin;
   int Err =
       MPI_Allreduce(&LocalMin, &GlobalMin, 1, MPI_INT32_T, MPI_MIN, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalMaskedMin: Error in MPI_Allreduce");

   return GlobalMin;
}

/// Specific I8 interface
template <typename T1, typename ML1, typename MS1, typename T2, typename ML2,
          typename MS2>
std::enable_if_t<
    std::is_same_v<I8, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    I8>
globalMaskedMin(
    const Kokkos::View<T1, ML1, MS1> Arr1,     ///< [in] 1st array
    const Kokkos::View<T2, ML2, MS2> Arr2,     ///< [in] mask/weight (1D or 2D)
    const MPI_Comm Comm,                       ///< [in] MPI Communicator
    const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local min (also performs error checks)
   I8 LocalMin;
   localMaskedMin(Arr1, Arr2, Comm, LocalMin, IndxRange);

   // Compute final minimum across MPI tasks
   I8 GlobalMin;
   int Err =
       MPI_Allreduce(&LocalMin, &GlobalMin, 1, MPI_INT64_T, MPI_MIN, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalMaskedMin: Error in MPI_Allreduce");

   return GlobalMin;
}

///-----------------------------------------------------------------------------
/// Finds the local maximum of a Kokkos array product where the arrays need not
/// be the same shape and type.
template <typename T1, typename ML1, typename MS1, typename IT, typename T2,
          typename ML2, typename MS2>
std::enable_if_t<
    std::is_same_v<IT, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    void>
localMaskedMax(const Kokkos::View<T1, ML1, MS1> Arr1, ///< [in] 1st array
               const Kokkos::View<T2, ML2, MS2> Arr2, ///< [in] mask (1D or 2D)
               const MPI_Comm Comm,                   ///< [in] MPI Communicator
               IT &LocalMaxVal,                       ///< [out] local max
               const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   using Scalar2 = typename Kokkos::View<T2, ML2, MS2>::value_type;

   // Error checks
   OMEGA_REQUIRE(Arr2.rank == 1 || Arr2.rank == 2,
                 "localMaskedMax: Arr2 must be 1D or 2D");
   OMEGA_REQUIRE(Arr1.rank >= Arr2.rank,
                 "localMaskedMax: Arr1 rank must be >= Arr2 rank");

   // Verify dimension matching
   if (Arr2.rank == 1) {
      int horizDim1 = (Arr1.rank == 1) ? 0 : Arr1.rank - 2;
      OMEGA_REQUIRE(Arr1.extent(horizDim1) == Arr2.extent(0),
                    "localMaskedMax: Horizontal dimensions must match");
   } else { // Arr2.rank == 2
      OMEGA_REQUIRE(Arr1.rank >= 2,
                    "localMaskedMax: Arr1 must be at least 2D when Arr2 is 2D");
      OMEGA_REQUIRE(Arr1.extent(Arr1.rank - 2) == Arr2.extent(0),
                    "localMaskedMax: Horizontal dimensions must match");
      OMEGA_REQUIRE(Arr1.extent(Arr1.rank - 1) == Arr2.extent(1),
                    "localMaskedMax: Vertical dimensions must match");
   }

   // Get array and layout information
   bool IsHost = isReduceArrayOnHost(Arr1);
   std::vector<I8> Strides1(5, 0);
   std::vector<I4> IRange(10, 0);
   getReduceArrayInfo(IRange, Strides1, Arr1, IndxRange);

   // Compute Arr2 strides
   I8 Stride2H = (Arr2.rank == 1) ? 1 : Arr2.extent(1);
   I8 Stride2V = 1;

   // Compute local maximum on host or device
   IT LocalMax = std::numeric_limits<IT>::lowest();

   if (IsHost) {
      for (I4 I = IRange[0]; I <= IRange[1]; ++I) {
         for (I4 J = IRange[2]; J <= IRange[3]; ++J) {
            for (I4 K = IRange[4]; K <= IRange[5]; ++K) {
               for (I4 L = IRange[6]; L <= IRange[7]; ++L) {
                  for (I4 M = IRange[8]; M <= IRange[9]; ++M) {

                     size_t Addr1 = I * Strides1[0] + J * Strides1[1] +
                                    K * Strides1[2] + L * Strides1[3] +
                                    M * Strides1[4];

                     size_t Addr2              = 0;
                     std::array<I4, 5> Indices = {I, J, K, L, M};

                     if (Arr2.rank == 1) {
                        int HorizIdx1 = (Arr1.rank == 1) ? 0 : Arr1.rank - 2;
                        Addr2         = Indices[HorizIdx1];
                     } else {
                        int HorizIdx = Indices[Arr1.rank - 2];
                        int VertIdx  = Indices[Arr1.rank - 1];
                        Addr2        = HorizIdx * Stride2H + VertIdx * Stride2V;
                     }

                     R8 MaskVal = static_cast<R8>(Arr2.data()[Addr2]);
                     if (MaskVal != 0.0) {
                        IT TestVal = Arr1.data()[Addr1] * MaskVal;
                        if (TestVal > LocalMax)
                           LocalMax = TestVal;
                     }
                  }
               }
            }
         }
      }
   } else { // on device
      const int Arr1Rank = Arr1.rank;
      const int Arr2Rank = Arr2.rank;

      Array1DI4 DevRange("IRange", 10);
      Array1DI8 DevStrides("Strides", 5);
      copyReduceInfoToDevice(DevRange, DevStrides, IRange, Strides1);
      OMEGA_SCOPE(LocStrides, DevStrides);
      OMEGA_SCOPE(LocRange, DevRange);
      OMEGA_SCOPE(LocArr1, Arr1);
      OMEGA_SCOPE(LocArr2, Arr2);

      parallelReduce(
          {IRange[1] + 1, IRange[3] + 1, IRange[5] + 1, IRange[7] + 1,
           IRange[9] + 1},
          KOKKOS_LAMBDA(int I, int J, int K, int L, int M, IT &Lmax) {
             if (I >= LocRange(0) and J >= LocRange(2) and K >= LocRange(4) and
                 L >= LocRange(6) and M >= LocRange(8)) {

                size_t Addr1 = I * LocStrides(0) + J * LocStrides(1) +
                               K * LocStrides(2) + L * LocStrides(3) +
                               M * LocStrides(4);

                size_t Addr2   = 0;
                int Indices[5] = {I, J, K, L, M};
                if (Arr2Rank == 1) {
                   int HorizIdx1 = (Arr1Rank == 1) ? 0 : Arr1Rank - 2;
                   Addr2         = Indices[HorizIdx1];
                } else {
                   int HorizIdx = Indices[Math::max(0, Arr1Rank - 2)];
                   int VertIdx  = Indices[Arr1Rank - 1];
                   Addr2        = HorizIdx * LocArr2.extent(1) + VertIdx;
                }

                R8 MaskVal = static_cast<R8>(LocArr2.data()[Addr2]);
                if (MaskVal != 0.0) {
                   IT TestVal = LocArr1.data()[Addr1] * MaskVal;
                   Lmax       = Math::max(TestVal, Lmax);
                }
             }
          },
          Kokkos::Max<IT>(LocalMax));
   }

   LocalMaxVal = LocalMax;
   return;
}

///-----------------------------------------------------------------------------
/// Global maximum of masked Kokkos array product (R8 interface)
template <typename T1, typename ML1, typename MS1, typename T2, typename ML2,
          typename MS2>
std::enable_if_t<
    std::is_same_v<R8, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    R8>
globalMaskedMax(const Kokkos::View<T1, ML1, MS1> Arr1, ///< [in] 1st array
                const Kokkos::View<T2, ML2, MS2> Arr2, ///< [in] mask (1D or 2D)
                const MPI_Comm Comm, ///< [in] MPI Communicator
                const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local max (also performs error checks)
   R8 LocalMax;
   localMaskedMax(Arr1, Arr2, Comm, LocalMax, IndxRange);

   // Compute final maximum across MPI tasks
   R8 GlobalMax;
   int Err = MPI_Allreduce(&LocalMax, &GlobalMax, 1, MPI_DOUBLE, MPI_MAX, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalMaskedMax: Error in MPI_Allreduce");

   return GlobalMax;
}

/// Specific R4 interface
template <typename T1, typename ML1, typename MS1, typename T2, typename ML2,
          typename MS2>
std::enable_if_t<
    std::is_same_v<R4, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    R4>
globalMaskedMax(const Kokkos::View<T1, ML1, MS1> Arr1, ///< [in] 1st array
                const Kokkos::View<T2, ML2, MS2> Arr2, ///< [in] mask (1D or 2D)
                const MPI_Comm Comm, ///< [in] MPI Communicator
                const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local max (also performs error checks)
   R4 LocalMax;
   localMaskedMax(Arr1, Arr2, Comm, LocalMax, IndxRange);

   // Compute final maximum across MPI tasks
   R4 GlobalMax;
   int Err = MPI_Allreduce(&LocalMax, &GlobalMax, 1, MPI_FLOAT, MPI_MAX, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalMaskedMax: Error in MPI_Allreduce");

   return GlobalMax;
}

/// Specific I4 interface
template <typename T1, typename ML1, typename MS1, typename T2, typename ML2,
          typename MS2>
std::enable_if_t<
    std::is_same_v<I4, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    I4>
globalMaskedMax(const Kokkos::View<T1, ML1, MS1> Arr1, ///< [in] 1st array
                const Kokkos::View<T2, ML2, MS2> Arr2, ///< [in] mask (1D or 2D)
                const MPI_Comm Comm, ///< [in] MPI Communicator
                const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local max (also performs error checks)
   I4 LocalMax;
   localMaskedMax(Arr1, Arr2, Comm, LocalMax, IndxRange);

   // Compute final maximum across MPI tasks
   I4 GlobalMax;
   int Err =
       MPI_Allreduce(&LocalMax, &GlobalMax, 1, MPI_INT32_T, MPI_MAX, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalMaskedMax: Error in MPI_Allreduce");

   return GlobalMax;
}

/// Specific I8 interface
template <typename T1, typename ML1, typename MS1, typename T2, typename ML2,
          typename MS2>
std::enable_if_t<
    std::is_same_v<I8, typename Kokkos::View<T1, ML1, MS1>::value_type> &&
        std::is_arithmetic_v<typename Kokkos::View<T2, ML2, MS2>::value_type>,
    I8>
globalMaskedMax(const Kokkos::View<T1, ML1, MS1> Arr1, ///< [in] 1st array
                const Kokkos::View<T2, ML2, MS2> Arr2, ///< [in] mask (1D or 2D)
                const MPI_Comm Comm, ///< [in] MPI Communicator
                const std::vector<I4> *IndxRange = nullptr ///< [in] index range
) {
   // Call routine to find local max (also performs error checks)
   I8 LocalMax;
   localMaskedMax(Arr1, Arr2, Comm, LocalMax, IndxRange);

   // Compute final maximum across MPI tasks
   I8 GlobalMax;
   int Err =
       MPI_Allreduce(&LocalMax, &GlobalMax, 1, MPI_INT64_T, MPI_MAX, Comm);
   if (Err != MPI_SUCCESS)
      ABORT_ERROR("globalMaskedMax: Error in MPI_Allreduce");

   return GlobalMax;
}

//------------------------------------------------------------------------------
} // end namespace OMEGA

//===----------------------------------------------------------------------===//
#endif // defined OMEGA_REDUCTIONS_H
