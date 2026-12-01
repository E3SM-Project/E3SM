// TEMP debug (do not merge): call the driver's dbg_print_clocks (Fortran, bind(C)) to detect and localize
// the moment the ESMF clocks become abnormal. Enabled with env DBG_CLK. The symbol is weak so that a link
// problem cannot break the build.
#ifndef HOMMEXX_DBG_CLOCK_HPP
#define HOMMEXX_DBG_CLOCK_HPP

#include <cstdlib>

extern "C" void dbg_print_clocks (int site, int seq) __attribute__((weak));

namespace Homme {
inline void dbg_clk (const int site) {
  static const bool on = std::getenv("DBG_CLK") != nullptr;
  static int seq = 0;
  if (!on) return;
  if (dbg_print_clocks) dbg_print_clocks(site, seq);
  ++seq;
}
} // namespace Homme

#endif
