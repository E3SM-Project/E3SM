#ifndef OMEGA_MATHUTILS_H
#define OMEGA_MATHUTILS_H

//===-- base/MathUtils.h - mathematical utilities  --------------*- C++ -*-===//
//
/// \file
/// \brief Defines mathematical functions and utilities
///
/// This header defines mathematical functions (pow, exp, sin, etc) and other
/// general mathematical utilities needed in Omega.
//
//===----------------------------------------------------------------------===//

#include "DataTypes.h"
#include <concepts>
#include <type_traits>

namespace OMEGA::Math {

// Specialized power functions for compile-time constant integer exponent

// Non-negative power case
template <int N, class T>
KOKKOS_INLINE_FUNCTION constexpr T pow(T X)
   requires(N >= 0)
{
   if constexpr (N == 0) {
      return static_cast<T>(1);
   } else if constexpr (N % 2 == 0) {
      const T Y = pow<N / 2>(X);
      return Y * Y;
   } else {
      const T Y = pow<N / 2>(X);
      return Y * Y * X;
   }
}

// Negative power case
// Only for floating-point types
template <int N, std::floating_point T>
KOKKOS_INLINE_FUNCTION constexpr T pow(T X)
   requires(N < 0)
{
   return static_cast<T>(1) / pow<-N>(X);
}

// C++ and Kokkos don't provide min/max mathematical functions
// They only provide fmin/fmax for floating-point arguments
// There are min/max *algorithms*, but they take their arguments by reference,
// which can lead to compilation issues on GPU, and to sub-optimal code
// generation Hence, we roll our own min/max functions that call fmin/fmax when
// appropriate We also provide versions with more than two arguments

// Min of two integral types
template <std::integral T> KOKKOS_INLINE_FUNCTION constexpr T min(T A, T B) {
   return B < A ? B : A;
}

// Min of two floating-point types
template <std::floating_point T>
KOKKOS_INLINE_FUNCTION constexpr T min(T A, T B) {
// fmin is usually faster on GPUs, ternary is better on CPUs.
// Kokkos::fmin is not constexpr, so constant evaluation uses the ternary
// (std::is_constant_evaluated is host-only under CUDA, so use the builtin).
#ifdef OMEGA_TARGET_DEVICE
   if (!__builtin_is_constant_evaluated()) {
      return Kokkos::fmin(A, B);
   } else {
      return B < A ? B : A;
   }
#else
   return B < A ? B : A;
#endif
}

// Min of two arbitrary types
template <class T1, class T2>
KOKKOS_INLINE_FUNCTION constexpr auto min(T1 A, T2 B) {
   using CT = std::common_type_t<T1, T2>;
   return min(static_cast<CT>(A), static_cast<CT>(B));
}

// Min of three or more arguments
template <class T, class... Ts>
   requires(sizeof...(Ts) >= 2)
KOKKOS_INLINE_FUNCTION constexpr auto min(T X0, Ts... Xs) {
   return min(X0, min(Xs...));
}

// Max of two integral types
template <std::integral T> KOKKOS_INLINE_FUNCTION constexpr T max(T A, T B) {
   return A < B ? B : A;
}

// Max of two floating-point types
template <std::floating_point T>
KOKKOS_INLINE_FUNCTION constexpr T max(T A, T B) {
// fmax is usually faster on GPUs, ternary is better on CPUs.
// Kokkos::fmax is not constexpr, so constant evaluation uses the ternary
// (std::is_constant_evaluated is host-only under CUDA, so use the builtin).
#ifdef OMEGA_TARGET_DEVICE
   if (!__builtin_is_constant_evaluated()) {
      return Kokkos::fmax(A, B);
   } else {
      return A < B ? B : A;
   }
#else
   return A < B ? B : A;
#endif
}

// Max of two arbitrary types
template <class T1, class T2>
KOKKOS_INLINE_FUNCTION constexpr auto max(T1 A, T2 B) {
   using CT = std::common_type_t<T1, T2>;
   return max(static_cast<CT>(A), static_cast<CT>(B));
}

// Max of three or more arguments
template <class T, class... Ts>
   requires(sizeof...(Ts) >= 2)
KOKKOS_INLINE_FUNCTION constexpr auto max(T X0, Ts... Xs) {
   return max(X0, max(Xs...));
}

template <class T>
constexpr auto defaultRelativeTolerance =
    Kokkos::sqrt(std::numeric_limits<T>::epsilon());

// Sadly, sqrt is not constexpr before C++26, so we add these explicit
// specializations based on precomputed sqrt(eps) values. These can be
// removed once we have a constexpr-enabled sqrt function.
template <>
inline constexpr auto defaultRelativeTolerance<double> = 1.4901161193847656e-08;
template <>
inline constexpr auto defaultRelativeTolerance<float> = 0.00034526698f;

template <class T1, class T2, class CT = std::common_type_t<T1, T2>>
KOKKOS_INLINE_FUNCTION bool
isApprox(T1 X, T2 Y, CT RTol = defaultRelativeTolerance<CT>, CT ATol = 0)
   requires(std::floating_point<T1> || std::floating_point<T2>)
{
   if (Kokkos::isnan(X) || Kokkos::isnan(Y) || Kokkos::isinf(X) ||
       Kokkos::isinf(Y)) {
      return false; // Treat NaN or Inf as failure
   }

   return Kokkos::abs(X - Y) <=
          max(ATol, RTol * max(Kokkos::abs(X), Kokkos::abs(Y)));
}

// Clamps the value X to be no lower than Lo and no higher than Hi
template <class T1, class T2, class T3>
KOKKOS_INLINE_FUNCTION constexpr auto clamp(T1 X, T2 Lo, T3 Hi) {
   return max(Lo, min(X, Hi));
}

// Linearly interpolate a function f given Y1 = f(X1) and Y2 = f(X2) to X
KOKKOS_INLINE_FUNCTION Real linearInterp(Real X, Real Y1, Real X1, Real Y2,
                                         Real X2) {
   if (X1 == X2)
      return Y1;
   const Real A = (Y1 - Y2) / (X1 - X2);
   const Real B = Y1 - A * X1;
   return A * X + B;
}

// Below is a list of mathematical functions that we take from Kokkos without
// modification See
// https://kokkos.org/kokkos-core-wiki/API/core/numerics/mathematical-functions.html
// The commented-out ones are not yet available in the Kokkos version used by
// E3SM on all supported platforms

// Basic operations
using Kokkos::abs;
using Kokkos::fdim;
using Kokkos::fma;
using Kokkos::nan;
using Kokkos::remainder;
// using Kokkos::remquo;

// Exponential functions
using Kokkos::exp;
using Kokkos::exp2;
using Kokkos::expm1;
using Kokkos::log;
using Kokkos::log10;
using Kokkos::log1p;
using Kokkos::log2;

// Power functions
using Kokkos::cbrt;
using Kokkos::hypot;
using Kokkos::pow;
using Kokkos::sqrt;

// Trigonometric functions
using Kokkos::acos;
using Kokkos::asin;
using Kokkos::atan;
using Kokkos::atan2;
using Kokkos::cos;
using Kokkos::sin;
using Kokkos::tan;

// Hyperbolic functions
using Kokkos::acosh;
using Kokkos::asinh;
using Kokkos::atanh;
using Kokkos::cosh;
using Kokkos::sinh;
using Kokkos::tanh;

// Error and gamma functions
using Kokkos::erf;
using Kokkos::erfc;
using Kokkos::lgamma;
using Kokkos::tgamma;

// Nearest integer floating point operations
using Kokkos::ceil;
using Kokkos::floor;
// using Kokkos::llrint;
// using Kokkos::llround;
// using Kokkos::lrint;
// using Kokkos::lround;
// using Kokkos::nearbyint;
// using Kokkos::rint;
using Kokkos::round;
using Kokkos::trunc;

// Floating-point manipulation functions
using Kokkos::copysign;
// using Kokkos::frexp;
// using Kokkos::ilogb;
// using Kokkos::ldexp;
using Kokkos::logb;
// using Kokkos::modf;
using Kokkos::nextafter;
// using Kokkos::nexttoward;
// using Kokkos::scalbln;
// using Kokkos::scalbn;

// Classification and comparison
// using Kokkos::fpclassify;
using Kokkos::isfinite;
// using Kokkos::isgreater;
// using Kokkos::isgreaterequal;
using Kokkos::isinf;
// using Kokkos::isless;
// using Kokkos::islessequal;
// using Kokkos::islessgreater;
using Kokkos::isnan;
// using Kokkos::isnormal;
// using Kokkos::isunordered;
using Kokkos::signbit;

// Non-standard
// using Kokkos::rcp;
using Kokkos::rsqrt;
} // namespace OMEGA::Math

#endif
