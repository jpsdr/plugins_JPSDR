// Avisynth+
// https://avs-plus.net
//
// This file is part of Avisynth+ which is released under GPL2+ with exception.

// VS 2013
#if _MSC_VER >= 1800
#define AVX2_BUILD_POSSIBLE
#endif

// VS 2017 v15.3
#if _MSC_VER >= 1911
  #define AVX512_BUILD_POSSIBLE
#endif

#include "convert_float16.h"
#ifdef AVX2_BUILD_POSSIBLE
#include "convert_float16_avx2.h"
#ifdef AVX512_BUILD_POSSIBLE
#include "convert_float16_avx512.h"
#endif
#endif
#include "float16.h"
#include "avs/cpuid.h"

void convert_half_to_float_row_c(const uint16_t* src, float* dst, int n)
{
  for (int x = 0; x < n; x++)
    dst[x] = half_to_float(src[x]);
}

void convert_float_to_half_row_c(const float* src, uint16_t* dst, int n)
{
  for (int x = 0; x < n; x++)
    dst[x] = float_to_half(src[x]);
}

void get_float16_row_functions(int64_t cpuflags, HalfToFloatRowFn& to_float, FloatToHalfRowFn& to_half)
{
  to_float = convert_half_to_float_row_c;
  to_half = convert_float_to_half_row_c;
#ifdef AVX2_BUILD_POSSIBLE
  // F16C came with Ivy Bridge (Intel) and Piledriver (AMD), before AVX2; the code is in the AVX2 file,
  // so both flags are needed. CPUs with F16C but no AVX2 use the C code.
  if ((cpuflags & CPUF_AVX2) && (cpuflags & CPUF_F16C))
  {
    to_float = convert_half_to_float_row_avx2;
    to_half = convert_float_to_half_row_avx2;
  }
#ifdef AVX512_BUILD_POSSIBLE
  if ((cpuflags & CPUF_AVX512_BASE) == CPUF_AVX512_BASE)
  { // group flag; every AVX-512 CPU has F16C
    to_float = convert_half_to_float_row_avx512;
    to_half = convert_float_to_half_row_avx512;
  }
#endif
#endif
  (void)cpuflags;
}

void get_float16_range_functions(int64_t cpuflags, Float16RangeFn& h2h, Float16RangeFn& h2f, Float16RangeFn& f2h)
{
  h2h = h2f = f2h = nullptr;
#ifdef AVX2_BUILD_POSSIBLE
  if ((cpuflags & CPUF_AVX2) && (cpuflags & CPUF_F16C))
  {
    h2h = convert_range_h2h_avx2;
    h2f = convert_range_h2f_avx2;
    f2h = convert_range_f2h_avx2;
  }
#ifdef AVX512_BUILD_POSSIBLE
  if ((cpuflags & CPUF_AVX512_BASE) == CPUF_AVX512_BASE)
  {
    h2h = convert_range_h2h_avx512;
    h2f = convert_range_h2f_avx512;
    f2h = convert_range_f2h_avx512;
  }
#endif
#endif
  (void)cpuflags;
}
