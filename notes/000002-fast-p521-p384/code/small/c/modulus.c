/* Numbers of nine words, and arithmetic modulo p or n. All runs in constant time unless it says otherwise. */
#include "machine.h"
#include <string.h>

void fastp_set_bytes(uint64_t *w, const uint8_t *b, int n) {
  for (int i = 0; i < 9; i++) { /* whole words: a part of one could pass for an address */
    uint64_t x = 0;
    for (int j = 8 * i; j < 8 * i + 8 && j < n; j++) x |= (uint64_t)b[n - 1 - j] << j % 8 * 8;
    w[i] = x;
  }
}

uint64_t fastp_add(uint64_t *w, const uint64_t *x, const uint64_t *y) {
  u128 c = 0;
  UNROLL for (int i = 0; i < 9; i++, c >>= 64) w[i] = (uint64_t)(c += (u128)x[i] + y[i]);
  return (uint64_t)c;
}

/* sub returns the borrow: 1 if x < y. */
uint64_t fastp_sub(uint64_t *w, const uint64_t *x, const uint64_t *y) {
  u128 c = 0;
  UNROLL for (int i = 0; i < 9; i++, c = c >> 64 & 1) w[i] = (uint64_t)(c = (u128)x[i] - y[i] - c);
  return (uint64_t)c;
}

/* in_range returns 1 if 0 < x < m and 0 if not. */
uint64_t fastp_in_range(const uint64_t *x, const uint64_t *m) {
  uint64_t t[9], or = 0;
  UNROLL for (int i = 0; i < 9; i++) or |= x[i];
  return fastp_sub(t, x, m) & (or | -or) >> 63;
}

void fastp_reduce(uint64_t *z, const uint64_t *x, const uint64_t *m) {
  uint64_t t[9], keep = opaque(-fastp_sub(t, x, m));
  UNROLL for (int i = 0; i < 9; i++) z[i] = t[i] ^ ((t[i] ^ x[i]) & keep);
}

/* A modulus has four slots: m, with −1/m modulo 2^64 in word 9; m, −m and 64·scale modulo m in limbs. */
enum { LIMBS = SLOT, NEGATED = 2 * SLOT, START = 3 * SLOT }; /* where the last three begin */

/* mul sets z = z·y/2^(64·size) modulo m (Montgomery), for z, y < m < 2^(64·size) and m < 2^575. */
static void mul_generic(uint64_t *z, const uint64_t *y, const uint64_t *m, int size) {
  uint64_t t[10] = {0};
  for (int i = 0; i < size; i++) {
    u128 c = 0;
    for (int j = 0; j < size; j++, c >>= 64) t[j] = (uint64_t)(c += (u128)z[j] * y[i] + t[j]);
    u128 high = c + t[size];
    uint64_t q = t[0] * m[9];
    c = ((u128)m[0] * q + t[0]) >> 64;
    for (int j = 1; j < size; j++, c >>= 64) t[j - 1] = (uint64_t)(c += (u128)m[j] * q + t[j]);
    t[size - 1] = (uint64_t)(c += high);
    t[size] = (uint64_t)(c >> 64);
  }
  fastp_reduce(z, t, m); /* t < 2m < 2^576 */
}

/* Nine-word CIOS with two spare bits (El Housni and Botrel, TCHES 2023(3),
 * Algorithm 2). The high halves of the product and
 * reduction rows can be added directly at the end of each iteration. */
static void mul_nocarry(uint64_t *z, const uint64_t *y, const uint64_t *m) {
  uint64_t t[9] = {0};
  for (int i = 0; i < 9; i++) {
    u128 c = (u128)z[0] * y[i] + t[0];
    uint64_t q = (uint64_t)c * m[9];
    u128 d = (u128)m[0] * q + (uint64_t)c;
    UNROLL for (int j = 1; j < 9; j++) {
      c = (u128)z[j] * y[i] + t[j] + (c >> 64);
      d = (u128)m[j] * q + (uint64_t)c + (d >> 64);
      t[j - 1] = (uint64_t)d;
    }
    t[8] = (uint64_t)(c >> 64) + (uint64_t)(d >> 64);
  }
  fastp_reduce(z, t, m);
}

/* Integrated triangular square (Appendix A of the same paper): each diagonal product occurs once and each
 * off-diagonal product twice. All row carries fit in a word because m < 2^574. */
static void square_nocarry(uint64_t *z, const uint64_t *m) {
  uint64_t t[9] = {0};
  UNROLL for (int i = 0; i < 9; i++) {
    uint64_t lo[9], hi[9];
    UNROLL for (int j = i; j < 9; j++) {
      u128 p = (u128)z[i] * z[j];
      lo[j] = (uint64_t)p;
      hi[j] = (uint64_t)(p >> 64);
    }
    u128 c = 0;
    UNROLL for (int j = i + 1; j < 9; j++, c >>= 64) lo[j] = (uint64_t)(c += (u128)lo[j] * 2);
    uint64_t high = (uint64_t)c;
    c = 0;
    UNROLL for (int j = i; j < 9; j++, c >>= 64) t[j] = (uint64_t)(c += (u128)t[j] + lo[j]);
    high += (uint64_t)c;
    c = 0;
    UNROLL for (int j = i + 1; j < 9; j++, c >>= 64) t[j] = (uint64_t)(c += (u128)t[j] + hi[j - 1]);
    high += hi[8] + (uint64_t)c;
    if (i < 8) {
      c = 0;
      UNROLL for (int j = i + 2; j < 9; j++, c >>= 64) t[j] = (uint64_t)(c += (u128)t[j] + hi[j - 1]);
      high += hi[8] + (uint64_t)c;
    }
    uint64_t q = t[0] * m[9];
    c = ((u128)m[0] * q + t[0]) >> 64;
    UNROLL for (int j = 1; j < 9; j++, c >>= 64) t[j - 1] = (uint64_t)(c += (u128)m[j] * q + t[j]);
    t[8] = high + (uint64_t)c;
  }
  fastp_reduce(z, t, m);
}

void fastp_mul(uint64_t *z, const uint64_t *y, const uint64_t *m, int size) {
  if (size == 9 && m[8] < (UINT64_C(1) << 62)) mul_nocarry(z, y, m);
  else mul_generic(z, y, m, size);
}

void fastp_square(uint64_t *z, const uint64_t *m, int size) {
  if (size == 9 && m[8] < (UINT64_C(1) << 62)) square_nocarry(z, m);
  else mul_generic(z, z, m, size);
}

/* Limbs are a signed number in radix 2^60: all in use but the last lie in [0, 2^60). */
#define MASK60 (((uint64_t)1 << 60) - 1)

static void set_limbs(uint64_t *l, const uint64_t *w, uint64_t veil) {
  UNROLL for (int i = 0; i < 9; i++)
    l[i] = ((w[60 * i / 64] >> 60 * i % 64 | w[60 * i / 64 + 1] << 1 << (63 - 60 * i % 64)) & MASK60) ^ veil;
}

/* A matrix of k steps has 2^k·f' = u·f + v·g and 2^k·g' = q·f + r·g, with |u| + |v| ≤ 2^k and |q| + |r| ≤ 2^k. Signed
 * words are held unsigned, so that they wrap. */
typedef struct { uint64_t u, v, q, r; } matrix;

static uint64_t sar(uint64_t x, int k) { return (uint64_t)((int64_t)x >> k); }
/* smul multiplies signed words. Build without -ftrapv: under it gcc makes this a call that branches. */
static u128 smul(uint64_t x, uint64_t y) { return (u128)((__int128)(int64_t)x * (int64_t)y); }

/* divsteps runs 30 half-delta steps, which depend on the low 30 bits of f and g, from the counter t = −1 − c. A marker
 * added to g comes out as the column (v, r); the column (u, q) follows by a division modulo 2^32 (chapter 7, the step
 * of twelve operations; c is the counter there, and f comes negated). */
static matrix divsteps(uint64_t f, uint64_t g, uint64_t *counter) {
  f &= (1 << 30) - 1, g &= (1 << 30) - 1;
  uint64_t inv = 3 * f ^ 2, t = *counter; /* 1/f modulo 2^5, then 2^10, 2^20 and 2^40 */
  for (int i = 0; i < 3; i++) inv *= 2 - f * inv;
  uint64_t x = f >> 1, y = g + ((uint64_t)1 << 61); /* x = (f − 1)/2 */
  for (int i = 0; i < 30; i++) {
    uint64_t neg = opaque(sar(t, 63)), odd = opaque(-(y & 1)), swap = neg & odd;
    y = sar(y, 1) - ((x ^ neg) & odd);
    x -= y & swap;
    t = (t ^ swap) - 1;
  }
  matrix m;
  m.v = sar(x + (1 << 29), 30), m.r = sar(y + (1 << 30), 31);
  m.u = sar((((2 * x + 1) << 30) - m.v * g) * inv << 32, 32);
  m.q = sar(((y << 30) - m.r * g) * inv << 32, 32);
  *counter = t;
  return m;
}

/* update sets a = (u·a + v·b + j·m)/2^60 and b = (q·a + r·b + k·m)/2^60 for a matrix of 60 steps, with the j and k in
 * [0, 2^60) that make the divisions exact if modulo is 1. If it is 0, they have to be exact without j and k. The
 * limbs of a and b are stored with the bits of veil flipped. */
static inline __attribute__((always_inline)) void update(uint64_t *a, uint64_t *b, matrix t, const uint64_t *m,
    int modulo, int count, uint64_t veil) {
  uint64_t inv = m[9], a0 = a[0] ^ veil, b0 = b[0] ^ veil;
  uint64_t j = (t.u * a0 + t.v * b0) * inv & MASK60, k = (t.q * a0 + t.r * b0) * inv & MASK60, ac = 0, bc = 0;
  for (int i = 0; i < count; i++) {
    uint64_t ai = a[i] ^ veil, bi = b[i] ^ veil;
    u128 x = smul(t.u, ai) + smul(t.v, bi) + smul(ac, 1), y = smul(t.q, ai) + smul(t.r, bi) + smul(bc, 1);
    if (modulo) x += (u128)j * m[LIMBS + i], y += (u128)k * m[LIMBS + i];
    if (i > 0) a[i - 1] = ((uint64_t)x & MASK60) ^ veil, b[i - 1] = ((uint64_t)y & MASK60) ^ veil;
    ac = (uint64_t)(x >> 60), bc = (uint64_t)(y >> 60);
  }
  a[count - 1] = ac ^ veil, b[count - 1] = bc ^ veil;
}

static int all_zero(const uint64_t *g, int count, uint64_t veil) {
  uint64_t or = 0;
  for (int i = 0; i < count; i++) or |= g[i] ^ veil;
  return !or;
}

/* inverse sets z = scale/x modulo m for x < m prime to m, or 0 if x is 0, by divsteps (chapter 7). f and d are held
 * negated. If x is public, it stops as soon as it can. count limbs hold 32m and a sign. Limbs are often small, so they
 * are stored under an alternating-bit mask (veil), and pass for no address (see digit in machine.h). new_modulus
 * prepares m, and fastp_init shows how count and passes follow from its size: with too few passes it is wrong. */
void fastp_inverse(uint64_t *z, const uint64_t *x, const uint64_t *m, int count, int passes, int public) {
  uint64_t f[9], g[9], d[9], e[9], t = -1, veil = opaque(0x5555555555555555);
  set_limbs(g, x, veil);
  /* f·start ≡ d·x, g·start ≡ e·x */
  UNROLL for (int i = 0; i < 9; i++) f[i] = m[NEGATED + i] ^ veil, d[i] = veil, e[i] = m[START + i] ^ veil;
  while (passes--) {
    uint64_t f0 = f[0] ^ veil, g0 = g[0] ^ veil;
    matrix a = divsteps(f0, g0, &t);
    matrix b = divsteps((a.u * f0 + a.v * g0) >> 30, (a.q * f0 + a.r * g0) >> 30, &t);
    matrix c = {b.u * a.u + b.v * a.q, b.u * a.v + b.v * a.r, b.q * a.u + b.r * a.q, b.q * a.v + b.r * a.r};
    update(f, g, c, m, 0, count, veil);
    update(d, e, c, m, 1, count, veil);
    if (public && all_zero(g, count, veil)) break;
  }
  /* Now f = ±1, or d = 0, and |d| < (passes + 1)·m ≤ 32m. So (f·d + 32m)/64 modulo m comes out in [0, 2m). */
  matrix last = {(1 - ((f[0] ^ veil) & 2)) << 54, (uint64_t)1 << 59, 0, 0};
  UNROLL for (int i = 0; i < 9; i++) e[i] = m[LIMBS + i] ^ veil, f[i] = 0;
  update(d, e, last, m, 1, count, veil);
  UNROLL for (int i = 0; i < 9; i++)
    f[60 * i / 64] |= (d[i] ^ veil) << 60 * i % 64, f[60 * i / 64 + 1] |= (d[i] ^ veil) >> 1 >> (63 - 60 * i % 64);
  fastp_reduce(z, f, m);
}

void fastp_power_of_two(uint64_t *z, int k, const uint64_t *m) {
  memset(z, 0, 72);
  for (z[0] = 1; k > 0; k--) fastp_add(z, z, z), fastp_reduce(z, z, m);
}

/* new_modulus fills the slots behind the odd number m, for the scale 2^scale. */
void fastp_new_modulus(uint64_t *m, int scale, int count) {
  uint64_t inv = m[0], zero[9] = {0}, start[9];
  for (int i = 0; i < 5; i++) inv *= 2 - m[0] * inv;
  m[9] = -inv;
  set_limbs(m + LIMBS, m, 0);
  memcpy(m + NEGATED, m + LIMBS, 72);
  update(m + NEGATED, zero, (matrix){-((uint64_t)1 << 60), 0, 0, 0}, m, 0, count, 0);
  fastp_power_of_two(start, scale + 6, m);
  set_limbs(m + START, start, 0);
}
