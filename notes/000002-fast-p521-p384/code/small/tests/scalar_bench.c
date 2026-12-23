/* Latency-chain benchmark of the P-521 order arithmetic; also checks the
 * optimized routines against the original full-carry CIOS implementation. */
#include "machine.h"
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint64_t n[10] = {
  UINT64_C(0xbb6fb71e91386409), UINT64_C(0x3bb5c9b8899c47ae), UINT64_C(0x7fcc0148f709a5d0),
  UINT64_C(0x51868783bf2f966b), UINT64_C(0xfffffffffffffffa), UINT64_MAX, UINT64_MAX, UINT64_MAX,
  511, UINT64_C(0x1d2f5ccd79a995c7)
};

static void reference(uint64_t *z, const uint64_t *y) {
  uint64_t t[10] = {0};
  for (int i = 0; i < 9; i++) {
    u128 c = 0;
    for (int j = 0; j < 9; j++, c >>= 64) t[j] = (uint64_t)(c += (u128)z[j] * y[i] + t[j]);
    u128 high = c + t[9];
    uint64_t q = t[0] * n[9];
    c = ((u128)n[0] * q + t[0]) >> 64;
    for (int j = 1; j < 9; j++, c >>= 64) t[j - 1] = (uint64_t)(c += (u128)n[j] * q + t[j]);
    t[8] = (uint64_t)(c += high);
    t[9] = (uint64_t)(c >> 64);
  }
  fastp_reduce(z, t, n);
}

static void square(uint64_t *z) {
#ifdef FASTP_SCALAR_BASELINE
  fastp_mul(z, z, n, 9);
#else
  fastp_square(z, n, 9);
#endif
}

static uint64_t random_word(void) {
  static uint64_t state = UINT64_C(0x3c6ef372fe94f82b);
  state ^= state << 13;
  state ^= state >> 7;
  state ^= state << 17;
  return state;
}

static void operand(uint64_t *z) {
  for (int j = 0; j < 9; j++) z[j] = random_word();
  z[8] &= 511;
  fastp_reduce(z, z, n);
}

static void check(void) {
  uint64_t x[9], y[9], want[9], got[9];
  for (int i = 0; i < 10000; i++) {
    operand(x);
    operand(y);
    if (i == 0) memset(x, 0, sizeof(x));
    if (i == 1) memcpy(x, n, sizeof(x)), x[0]--;
    if (i == 2) memcpy(x, n, sizeof(x)), x[0]--, memcpy(y, x, sizeof(y));
    memcpy(want, x, sizeof(x));
    memcpy(got, x, sizeof(x));
    reference(want, y);
    fastp_mul(got, y, n, 9);
    if (memcmp(want, got, sizeof(got))) abort();
    memcpy(want, x, sizeof(x));
    memcpy(got, x, sizeof(x));
    reference(want, x);
    square(got);
    if (memcmp(want, got, sizeof(got))) abort();
  }
}

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec * 1e9 + t.tv_nsec;
}

int main(void) {
  check();
  enum { calls = 3000000 };
  uint64_t x[9], y[9], sink = 0;
  for (int i = 0; i < 7; i++) {
    operand(x);
    operand(y);
    double start = now();
    for (int j = 0; j < calls; j++) fastp_mul(x, y, n, 9);
    double mul = (now() - start) / calls;
    sink ^= x[0];
    operand(x);
    start = now();
    for (int j = 0; j < calls; j++) square(x);
    double sqr = (now() - start) / calls;
    sink ^= x[0];
    printf("Mul %.2f ns/op  Square %.2f ns/op\n", mul, sqr);
  }
  printf("check passed (%" PRIx64 ")\n", sink);
  return 0;
}
