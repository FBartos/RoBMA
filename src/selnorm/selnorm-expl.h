#ifndef SELNORM_EXPL_H
#define SELNORM_EXPL_H

#include <cfloat>
#include <cmath>

// The platform's long double exponential at a speed independent of code
// layout. MinGW-w64's expl (libmingwex, linked after all package objects, so
// any code change moves it) truncates between two fldcw: round toward zero,
// then the caller's control word. On AMD Zen 5 a call takes 27 ns, but 160 ns
// at 2 of every 512 byte placements, and one such placement made zplot() of
// retained-context fits twice as slow. There, equal control words, ordinary
// loads or a single fldcw are fast, so the two fldcw apparently collide in a
// per-address prediction of the control word.
//
// On GCC MinGW x86-64 with the x87 extended long double this evaluates that
// expl's x87 operations with each truncation done in the current rounding
// mode and corrected toward zero (exact, signed zeros included): no fldcw runs
// and the values and exception flags are the library's bit for bit. Other
// arguments, compilers, targets and long double formats use std::exp. Rerun
// tools/verify-selnorm-expl.cc whenever Rtools' compiler or libmingwex
// changes, to recheck this identity with the library's expl.
#if defined(__MINGW64__) && defined(__x86_64__) && defined(__GNUC__) && \
  !defined(__clang__) && LDBL_MANT_DIG == 64 && LDBL_MAX_EXP == 16384

namespace selnorm_expl_detail {

// frndint in round-toward-zero mode without the control word, for the two
// calls in selnorm_expl only: |v| rounded in the current mode is floor(|v|) or
// one more, and the sign is copied, so -0.7 gives -0 as frndint does. The
// correction is exact under every precision and rounding control while
// |v| <= 2^24 (beyond, one less than an integer can round at 24-bit
// precision); selnorm_expl passes |v| < 16385.
inline long double truncate(long double v)
{
  const long double magnitude = std::fabs(v);
  long double rounded = magnitude;
  __asm__("frndint" : "+t"(rounded));
  if (rounded > magnitude) rounded -= 1.0L;
  return std::signbit(v) ? -rounded : rounded;
}

}  // namespace selnorm_expl_detail

inline long double selnorm_expl(long double x)
{
  // libmingwex expl's overflow and underflow thresholds and its split of
  // log2(e) into c0 + c1.
  const long double upper = 0xb17217f7d1cf79acp-50L;
  const long double lower = -0xb16c8c671210eb30p-50L;
  const long double c0 = 0xb8aa000000000000p-63L;
  const long double c1 = 0xeca5705fc2eefa20p-81L;
  if (!(std::isgreaterequal(x, lower) && std::islessequal(x, upper))) return std::exp(x);
  long double log2e;
  __asm__("fldl2e" : "=t"(log2e));
  const long double n = selnorm_expl_detail::truncate(log2e * x);
  const long double whole = selnorm_expl_detail::truncate(x);
  const long double fraction = ((whole * c0 - n) + c0 * (x - whole)) + c1 * x;
  long double power = fraction;
  __asm__("f2xm1" : "+t"(power));
  power += 1.0L;
  __asm__("fscale" : "+t"(power) : "u"(n));
  return power;
}

#else

inline long double selnorm_expl(long double x)
{
  return std::exp(x);
}

#endif

#endif
