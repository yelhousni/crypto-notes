/* The code that handles secrets is a small machine. curve.c and the files below it write programs for it, which depend
 * on no key, point or signature. words.h runs them in C, and the assembly runs them faster. The reasons:
 *
 * - No compiled code stands between two steps on secrets. Compilers spill secrets and reload pointers, and time has
 *   followed both: reloaded words on Ice Lake, words loaded as addresses on Zen 3 and 4 (chapter 13). An operation is
 *   one call of the assembly on the key or nonce, which also sets the processor's mode and clears what it used.
 *   (Calls before it read the digest, or make ECDH's table or check its point; C copies the seed and the table.)
 * - The group law is written once, in formulas.c, and the assembly is one unit for each instruction. TWICE, STEP,
 *   CHORD and the routines of BASE and TIMES have formulas again, which tests compare with it. (On AArch64 a product
 *   may also run the first products of the next instructions beside its last.)
 * - A program has no branch on data, so one reading checks it for all inputs (tests/program_test.c; make listing shows
 *   them).
 *
 * The price is the loop that decodes instructions. */
#ifndef FASTP_MACHINE_H
#define FASTP_MACHINE_H
#include <stdint.h>

#ifndef __has_attribute
#define __has_attribute(x) 0
#endif

#ifndef __SIZEOF_INT128__
#error "this code needs GNU C (gcc or clang) for a 64-bit target"
#endif
#ifndef __has_feature
#define __has_feature(x) 0
#endif
#if __has_feature(safe_stack) /* burn in machine.c would miss the second stack */
#error "build this code without -fsanitize=safe-stack"
#endif
#ifndef __has_builtin
#define __has_builtin(x) 0
#endif
/* Where the assembly runs. MemorySanitizer does not see its stores. asm/ has the same conditions but the last. */
#if defined(__LP64__) && (defined(__ELF__) || defined(__APPLE__)) && !defined(FASTP_NO_ASM) \
    && !__has_feature(memory_sanitizer)
#if defined(__x86_64__)
#define FASTP_X86
#elif defined(__AARCH64EL__)
#define FASTP_ARM
#endif
#endif
/* A field whose assembly is left out (asm/abi.h) has no machine. */
#ifdef FASTP_NO_IFMA
#define IF_IFMA(run) 0
#else
#define IF_IFMA(run) run
#endif
#ifdef FASTP_NO_AVX2
#define IF_AVX2(run) 0
#else
#define IF_AVX2(run) run
#endif
#ifdef FASTP_NO_MULX
#define IF_MULX(run) 0
#else
#define IF_MULX(run) run
#endif
#ifdef FASTP_NO_SVE
#define IF_SVE(run) 0
#else
#define IF_SVE(run) run
#endif
#ifdef FASTP_NO_ASM384
#define IF_ASM384(run) 0
#else
#define IF_ASM384(run) run
#endif
#ifdef FASTP_NO_ASM521
#define IF_ASM521(run) 0
#else
#define IF_ASM521(run) run
#endif
#pragma GCC visibility push(hidden)

typedef unsigned __int128 u128;

/* An instruction has a code and a count n in 8 bits each, then operands d, a, b in 16 bits each, which count words from
 * the start of the memory. [x] is a number of nine words, lowest first, and x[i] an element of the field, for i < n. A
 * modulus m takes four slots (modulus.c). */
enum code {
  END,    /* stop with status 1 if a check has failed and 0 if not; unless n is 0, clear the registers, the
             slots, digits and scratch, and 16 KiB of stack, or for n > 1, if that is more, 4 KiB times byte n − 2 of CHOICE */
  CHECK,  /* fails unless 0 < [a] < [b]; the program goes on */
  LOAD,   /* [d] = the n bytes of input number a (0 or 1) from byte b on, big-endian */
  STORE,  /* n bytes of the output from byte d on = [a], big-endian, or zeros if a check has failed */
  WADD,   /* [d] = [a] + [b] */
  REDUCE, /* [d] = [a] mod [b], for [a] < 2[b] */
  WMUL,   /* [d] = [d]·[a]/2^(64n) mod [b], for [d], [a] < [b] < 2^(64n), n ≤ 9, [b] < 2^575 */
  INVERT, /* [d] = scale/[a] mod [b]; n has the limbs in 4 bits, and then 1 if [a] is public; d's top 5 bits count
             passes of 60 steps (modulus.c), from which gen/invert52.go and a64invert.go make their own counts; an INVERT behind
             another does not read its d */
  DIGITS, /* n digits from digit d on = those of [a] in n columns, for the teeth from b & 255 to b >> 8; the digits
             behind them in the last word may be lost */
  SET,    /* d[0] = [a], for [a] < p; n is 1. Outside their domains WMUL and SET differ by machine, after a check
             has failed */
  GET,    /* [d] = a[0], below p */
  MUL,    /* d[i] = a[i]·b[i] */
  MULBY,  /* d[i] = a[i]·b[0] */
  SQR,    /* d[i] = a[i]² */
  ADD,    /* d[i] = a[i] + b[i] */
  SUB,    /* d[i] = a[i] − b[i] */
  MOV,    /* d[i] = a[i] */
  FILL,   /* d[i] = a[0], where a is moved up by b words for each turn of a loop that is still to come */
  SCAN,   /* (d[i], a[i]) = the entry for digit b + i, in constant time; the next word has the table's offset in words
             in its low half and the number of entries, a multiple of least up to 64, in its high half */
  REPEAT, /* run what follows up to NEXT n times, n > 0 as for all from MUL on but NEXT; loops do not nest */
  NEXT,
  /* Loops of comb.c in rounds of four products, up to the last that a field has. comb.c writes them out for the others,
   * and that is their reference. Their inputs at d are zero, one or fresh products, sums or differences. */
  TWICE,  /* plane_double n times on d[4] to d[7]; the rest up to d[15] is scratch */
  STEP,   /* step on d[15] to d[19] for the columns (a[i], b[i]) from i = n − 1 down, with a[−1] and b[n] as their
             neighbours; the a[i] are fresh too, d[17] is not afterwards; the rest up to d[27] is scratch */
  CHORD,  /* the end of chords in formulas.c for n pairs, a multiple of four: d = x1, a = m, b = W, and in the next word
             n1, x2, n2 and C; it uses up x2 and n2 */
  CHORDBY, /* the same with one W and one C for all pairs */
  UNUSED1, UNUSED2, UNUSED3, /* no machine knows these */
  PLUS,    /* ADD and SUB without a carry, for two terms, or zero less a PLUS; the result serves as a of MUL and MULBY */
  MINUS,
  LESS,   /* SUB without a carry, on elements as a product or a sum leaves them; the result is as a negated entry */
  /* Whole multiplications by the routine of routines.h that byte n of CHOICE names. The coordinates go to the slots from
   * d on, below 2p. A point P on the curve is in the slots from b on. If a check has failed, 1 stands for [a]. */
  BASE,   /* [a]G, for 0 < [a] < n */
  TIMES,  /* [a]P, likewise */
  /* Divisions, forms of INVERT with IFMA: [d] = [b]/[a] mod p for [a], [b] < p and [a] > 0. With d' and b' the next slots: */
  DIVIDE,
  PAIR,   /* also INVERT of [b'] modulo n, to [d'] */
  ASK     /* prefetches the code of DIVIDE if n is 1, else of PAIR */
};

/* The memory, in words: slots for numbers, 16-bit digits, scratch for the units, then the elements of the field. */
enum { SLOT = 10, SLOTS = 25, DIGITS_AT = SLOT * SLOTS, SCRATCH_AT = DIGITS_AT + 54, FIELD_AT = SCRATCH_AT + 200,
       CAPACITY = 600, MEMORY = FIELD_AT + 12 * CAPACITY };
/* The slots: constants of the curve first, among them the offsets of three shapes, and BARE, that of PUBLIC without the
 * start (comb.h). In WORK and the next slot sums keep the signs that DIGITS reads; INVERT may overwrite WORK. */
enum { P = 0, N = 4, HALF = 8, RR, ONE, ZERO, HALF_Y, OFFSET, BARE = OFFSET + 3, CONSTANTS,
       T0 = CONSTANTS, T1, T2, T3, WORK };

/* The spare word of a slot holds the bits of fastp.h that say what the processor offers. */
enum { CPU = SLOT * ONE + 9, MODE = SLOT * HALF_Y + 9, PACE = SLOT * ZERO + 9, CHOICE = SLOT * BARE + 9 };
/* MODE has the bits of CPU that the AArch64 assembly reads: FASTP_DIT, FASTP_SB and FASTP_PAIRS. */
/* CHOICE has in its bytes the pages of stack to clear behind BASE and TIMES, the routines for them, two zeros, that for
 * BASE on fastp_run_open384, and the KiB that BASE loads from the place of tables, where it finds its own text. */
/* PACE tells the x86-64 assembly how to run this call: bits named as in fastp.h, which curve.c sets for each call, and
 * COLD until a first run has asked for the code, and PAIRED if two secret INVERTs in a row run as one. WIDE_PAIR has
 * that and PAIR run in 512 bits. */
enum { PACED = 1, WIDE = 2, COLD = 4, SPACED = 8, PAIRED = 16, NO_LOOPS = 32, NO_INVERT = 64, WIDE_PAIR = 128, RUNS = 256 };
/* NO_: code not to ask for. RUNS spaces the products of TIMES on P-521. */

typedef int machine(const uint64_t *program, uint64_t *memory, const uint64_t *tables, const uint8_t *in0,
    const uint8_t *in1, uint8_t *out);

/* A vec names n consecutive elements of the field. */
typedef struct { int at, n; } vec;

/* A field is a machine with its layout of elements and tables. A result may take the place of an operand, but not
 * overlap it in part. Sums need not carry: an element has a weight, ADD adds the weights, MOV and FILL keep them, all
 * else gives 1, and no weight may exceed MAX_WEIGHT (tests/program_test.c). */
typedef struct fastp_field {
  const char *name;
  machine *run;
  int unit;  /* words from one element to the next */
  int entry; /* words of a point in a table */
  int least; /* entries of the smallest table that SCAN takes */
  int last;  /* the last instruction that run knows (see knows) */
  /* In C, on no key or nonce: table writes the points (x[i], n[i]) as entries first + i of a table of size entries, for
   * SCAN if secret and for pick if not. pick is SCAN in variable time. */
  void (*table)(uint64_t *memory, vec x, vec n, uint64_t *t, int first, int size, int secret);
  void (*pick)(uint64_t *memory, vec x, vec n, const uint64_t *t, int size, int first);
} field;
enum { MAX_WEIGHT = 7 };
/* For the instructions between STEP and PLUS, of which a machine with PLUS has none. */
static inline int knows(const field *f, int code) { return code <= f->last && f->last < PLUS; }

machine fastp_run_open384; /* for public numbers: no elements, and routines in floating point */
extern const field fastp_field384, fastp_field521, fastp_mulx384, fastp_mulx521, fastp_avx2384, fastp_avx2521,
    fastp_ifma384, fastp_ifma521, fastp_neon384, fastp_neon521, fastp_sve384, fastp_sve521, fastp_words384,
    fastp_narrow384, fastp_narrow521;

void fastp_table384w(uint64_t *memory, vec x, vec n, uint64_t *t, int first, int size, int secret); /* neon.c */

/* machine.c */
void fastp_digits(uint64_t *w, int d, const uint64_t *u, int columns, int lo, int top);
uint64_t fastp_check(uint64_t ok, const uint64_t *a, const uint64_t *m);
void fastp_store(uint8_t *out, const uint64_t *a, int n, uint64_t ok);
uint64_t fastp_enter(uint64_t cpu);
void fastp_leave(uint64_t was, uint64_t *memory, int clear);
#if defined(__aarch64__) && __has_attribute(zero_call_used_regs)
void fastp_clear_x18(void);
#else
static inline void fastp_clear_x18(void) {}
#endif

/* modulus.c */
void fastp_set_bytes(uint64_t *w, const uint8_t *b, int n);
uint64_t fastp_add(uint64_t *w, const uint64_t *x, const uint64_t *y);
uint64_t fastp_sub(uint64_t *w, const uint64_t *x, const uint64_t *y);
uint64_t fastp_in_range(const uint64_t *x, const uint64_t *m);
void fastp_reduce(uint64_t *z, const uint64_t *x, const uint64_t *m);
void fastp_mul(uint64_t *z, const uint64_t *y, const uint64_t *m, int size);
void fastp_square(uint64_t *z, const uint64_t *m, int size);
void fastp_inverse(uint64_t *z, const uint64_t *x, const uint64_t *m, int count, int passes, int public);
void fastp_power_of_two(uint64_t *z, int k, const uint64_t *m);
void fastp_new_modulus(uint64_t *m, int scale, int count);

/* opaque keeps the compiler from seeing that x is a mask (chapter 13). */
static inline uint64_t opaque(uint64_t x) {
  __asm__("" : "+r"(x));
  return x;
}

/* A digit has 15 bits. Where Apple's cores may run, DIGITS sets the bit above: four small digits in a word could pass
 * for an address, which the M2 would load from. */
static inline uint64_t digit(const uint64_t *memory, int i) { return memory[DIGITS_AT + i / 4] >> i % 4 * 16 & 32767; }

#define UNROLL _Pragma("GCC unroll 16")

#pragma GCC visibility pop
#endif
