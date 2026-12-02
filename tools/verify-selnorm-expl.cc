// Identity check of selnorm_expl (src/selnorm/selnorm-expl.h) with the
// toolchain's expl. For every x87 rounding and precision control it compares
// the 10 significant bytes of each result, the x87 exception flags and stack
// top, the SSE exception flags, errno and the restored control word, over
// special values, the thresholds and their neighbours, near-integer reductions
// and random arguments. Not part of any test profile: rerun it whenever
// Rtools' compiler or libmingwex changes, at -O2 and -O0, from RoBMA/ with
// Rtools' g++ and an output path outside the repository:
//
//   g++ -std=c++17 -O2 -Wall -fno-builtin-expl -I src tools/verify-selnorm-expl.cc -o <dir>/verify-expl.exe
//   <dir>/verify-expl.exe
//
// It prints one line per control word and exits with status 1 on any difference.
#include <cerrno>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>
#include "selnorm/selnorm-expl.h"

#if !(defined(__MINGW64__) && defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && \
  LDBL_MANT_DIG == 64 && LDBL_MAX_EXP == 16384)
#error "selnorm_expl has its x87 branch only under GCC MinGW x86-64 with the x87 long double"
#endif

using real = long double;

__attribute__((noipa)) static real helper(real x) { return selnorm_expl(x); }
__attribute__((noipa)) static real library(real x) { return expl(x); }

struct Outcome {
  unsigned char bytes[10];
  unsigned short status, control;
  unsigned sse;
  int error;
};

static Outcome evaluate(real (*f)(real), real x)
{
  Outcome o{};
  unsigned sse;
  __asm__ volatile("fnclex; stmxcsr %0" : "=m"(sse) : : "memory");
  sse &= ~0x3fU;
  __asm__ volatile("ldmxcsr %0" : : "m"(sse) : "memory");
  errno = 0;
  const real y = f(x);
  std::memcpy(o.bytes, &y, 10);
  __asm__ volatile("fnstsw %0; fnstcw %1; stmxcsr %2" : "=m"(o.status), "=m"(o.control), "=m"(o.sse) : : "memory");
  o.error = errno;
  return o;
}

static real make(std::uint64_t mantissa, unsigned short sign_exponent)
{
  real v = 0;
  unsigned char b[sizeof(real)] = {};
  std::memcpy(b, &mantissa, 8);
  std::memcpy(b + 8, &sign_exponent, 2);
  std::memcpy(&v, b, sizeof(real));
  return v;
}

static void around(std::vector<real> &xs, real center, int radius)
{
  real below = center, above = center;
  xs.push_back(center);
  for (int i = 0; i < radius; ++i) {
    xs.push_back(below = std::nextafter(below, -INFINITY));
    xs.push_back(above = std::nextafter(above, INFINITY));
  }
}

int main()
{
  const real upper = 0xb17217f7d1cf79acp-50L, lower = -0xb16c8c671210eb30p-50L;
  const real ln2 = 0.693147180559945309417232121458176568L, log2e = 1.44269504088896340735992468100189214L;
  std::vector<real> xs = {0.0L, -0.0L, 0.5L, -0.5L, 1.0L, -1.0L, LDBL_TRUE_MIN, -LDBL_TRUE_MIN, LDBL_MIN,
    -LDBL_MIN, LDBL_MAX, -LDBL_MAX, INFINITY, -INFINITY,
    make(0xc000000000000000ULL, 0x7fff), make(0xc000000000000000ULL, 0xffff),   // quiet NaNs
    make(0xc000000000001234ULL, 0x7fff), make(0xc000000000001234ULL, 0xffff),
    make(0xa000000000001234ULL, 0x7fff), make(0xa000000000001234ULL, 0xffff)};  // signaling NaNs
  around(xs, lower, 64);
  around(xs, upper, 64);
  for (int k = -16446; k <= 16385; ++k) {
    around(xs, k, 1);
    around(xs, k * ln2, 1);
    around(xs, (k + 0.5L) * ln2, 1);
  }
  for (int k = -16382; k <= 16384; ++k) around(xs, k / log2e, 2);  // log2(e) x near an integer
  std::mt19937_64 rng(20261202);
  std::uniform_real_distribution<double> wide(-11400.0, 11400.0), usual(-800.0, 50.0), unit(-1.0, 1.0);
  for (int i = 0; i < 50000; ++i) {
    xs.push_back(wide(rng));
    xs.push_back(usual(rng));
    xs.push_back(unit(rng));
    xs.push_back(make(rng() | 0x8000000000000000ULL, static_cast<unsigned short>((16383 - 80 + rng() % 95) |
      (rng() & 0x8000))));  // |x| from 2^-80 to 2^14
  }

  unsigned short initial;
  __asm__ volatile("fnstcw %0" : "=m"(initial));
  long differences = 0;
  for (int precision : {0, 2, 3}) {
    for (int rounding = 0; rounding <= 3; ++rounding) {
      const unsigned short control = (initial & ~0x0f00U) | 0x003fU | (precision << 8) | (rounding << 10);
      __asm__ volatile("fldcw %0" : : "m"(control) : "memory");
      long values = 0, flags = 0, other = 0;
      for (real x : xs) {
        const Outcome a = evaluate(helper, x), b = evaluate(library, x);
        const bool value = std::memcmp(a.bytes, b.bytes, 10) != 0;
        const bool flag = ((a.status ^ b.status) & 0x387f) != 0;  // exception flags and stack top
        values += value;
        flags += flag;
        other += ((a.sse ^ b.sse) & 0x3f) != 0 || a.error != b.error || a.control != control ||
          b.control != control;
        if ((value || flag) && values + flags <= 4) {
          std::printf("  x=%La helper=%La (status %04x) library=%La (status %04x)\n", x,
            helper(x), a.status, library(x), b.status);
        }
      }
      std::printf("control %04x: %zu arguments, differences: %ld values, %ld x87 flags, %ld other\n",
        control, xs.size(), values, flags, other);
      differences += values + flags + other;
    }
  }
  __asm__ volatile("fldcw %0" : : "m"(initial) : "memory");
  std::printf("%s\n", differences ? "DIFFERENT" : "identical");
  return differences != 0;
}
