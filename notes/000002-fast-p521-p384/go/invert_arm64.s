//go:build !purego

#include "textflag.h"

// divideNEON interleaves two streams that are independent within a group: 30 steps of divsteps (modulus.go) in general
// registers, and in NEON the update of f, g, d and e by the matrix of the group before. invert_arm64.go says why.

// Forms that Go's assembler lacks, on numbers of registers: products of two words of 32 bits in n by word i of m, to 64
// bits or modulo 2^32, and a sum with n shifted down by 30. TestForms compares them with LLVM's assembler.
#define SMULL(m, i, n, d) WORD $(0x0f80a000 | (i&1)<<21 | m<<16 | (i&2)<<10 | n<<5 | d) // smull vd.2d, vn.2s, vm.s[i]
#define SMLAL(m, i, n, d) WORD $(0x0f802000 | (i&1)<<21 | m<<16 | (i&2)<<10 | n<<5 | d) // smlal vd.2d, vn.2s, vm.s[i]
#define MUL2S(m, i, n, d) WORD $(0x0f808000 | (i&1)<<21 | m<<16 | (i&2)<<10 | n<<5 | d) // mul vd.2s, vn.2s, vm.s[i]
#define MLA2S(m, i, n, d) WORD $(0x2f800000 | (i&1)<<21 | m<<16 | (i&2)<<10 | n<<5 | d) // mla vd.2s, vn.2s, vm.s[i]
#define SSRA30(n, d) WORD $(0x4f621400 | n<<5 | d)                                     // ssra vd.2d, vn.2d, #30

// t, x, y, inv and the matrix u, v, q, r are those of divsteps, and f0, g0 its f and g. s and half are scratch. at and
// atm step through l and the modulus, n counts turns.
#define limbs R0
#define m R1
#define groups R2
#define early R3
#define t R4
#define x R5
#define y R6
#define s R7
#define half R8
#define inv R9
#define f0 R10
#define g0 R11
#define u R12
#define v R13
#define q R14
#define r R15
#define at R16
#define atm R17
#define n R19
#define minus2 R20

// The columns (u, q) and (v, r) of the matrix are in V26 and V27, the factors (j, k) of m in V28. V0 holds a limb of
// (f, g, d, e), V1 words of m, V2 to V7 sums. V25 is the veil (secrets.go), V29 the mask of 30 bits, V30 −1/m, and V31
// collects the new limbs by OR.
#define UQ 26
#define VR 27
#define JK 28

// A step of divsteps. CCMP compares t with 0 if y is odd and else clears the flags, so PL fails exactly on a swap. Then
// x − y' is the complement of y >> 1, and the next counter −2 − t. u and v are scratch: the matrix is in V26 and V27.
#define STEP \
	EOR   t->63, x, s    \
	TST   $1, y          \
	ASR   $1, y, half    \
	CSEL  NE, s, ZR, s   \
	CCMP  NE, t, $0, $0  \
	SUB   $1, t, u       \
	SUB   t, minus2, v   \
	SUB   s, half, y     \
	CSEL  PL, u, v, t    \
	CSINV PL, x, half, x

// A limb of the update: fg = (u·f + v·g, q·f + r·g) and de likewise, plus (j, k) times word i of V1, and the carries of
// the limb below. fg and FG name one register, as a number and by name. As |u| + |v| ≤ 2^30 and limbs are read as
// signed words of 32 bits, these products stay within 2^61, j·m within 2^60 and the sums within 2^62. Their low 30 bits
// go one place down, which divides by 2^30, and place 0 takes the zeros.
#define LIMB(i, fg, de, FG, DE, lastFG, lastDE) \
	FMOVQ   16(at), F0                \
	VEOR    V25.B16, V0.B16, V0.B16   \
	SMULL(0, 0, UQ, fg)               \
	SMULL(0, 2, UQ, de)               \
	SMLAL(0, 1, VR, fg)               \
	SMLAL(0, 3, VR, de)               \
	SMLAL(1, i, JK, de)               \
	SSRA30(lastFG, fg)                \
	SSRA30(lastDE, de)                \
	VUZP1   DE.S4, FG.S4, V0.S4       \
	VAND    V29.B16, V0.B16, V0.B16   \
	PUT

#define PUT \
	VORR    V0.B16, V31.B16, V31.B16 \
	VEOR    V25.B16, V0.B16, V0.B16  \
	FMOVQ.P F0, 16(at)

// NEXT puts 30 bits of (a·f + b·g)/2^30 in to, for 60 bits of f and g in x and y. So the steps need not wait for NEON.
#define NEXT(a, b, to) MUL a, x, to; MADD b, to, y, to; UBFX $30, to, $30, to

// inv *= 2 − f·inv, with 2 in half.
#define NEWTON MSUB inv, half, f0, s; MUL s, inv

// func divideNEON(l *lanes30, modulus *[19]uint32, inverse uint64, count int, public bool)
TEXT ·divideNEON(SB), NOSPLIT|NOFRAME, $0-33
	LDP   l+0(FP), (limbs, m)
	FMOVD inverse+16(FP), F30
	MOVD  count+24(FP), groups
	MOVBU public+32(FP), early
	VMOVI $0x55, V25.B16
	MOVW  $(1<<30-1), s
	VDUP  s, V29.S4
	MOVD  $-2, minus2
	MOVD  $-1, t
	// the first matrix is 2^30 times the identity
	MOVD  $(1<<30), u
	MOVD  ZR, v
	MOVD  ZR, q
	MOVD  u, r

group:
	// the low limbs of f and g after this update, read as whole words
	MOVD  16(limbs), x
	MOVD  32(limbs), s
	EOR   $0x5555555555555555, x
	EOR   $0x5555555555555555, s
	LSR   $32, x, y
	LSR   $32, s, half
	MOVWU x, x
	MOVWU s, s
	ORR   s<<30, x
	ORR   half<<30, y
	NEXT(u, v, f0)
	NEXT(q, r, g0)

	// the factors of m that make the divisions of d and e exact
	FMOVQ 16(limbs), F0
	VEOR  V25.B16, V0.B16, V0.B16
	VDUP  u, V26.S2
	VMOV  q, V26.S[1]
	VDUP  v, V27.S2
	VMOV  r, V27.S[1]
	MUL2S(0, 2, UQ, JK)
	MLA2S(0, 3, VR, JK)
	MUL2S(30, 0, JK, JK)
	VAND  V29.B8, V28.B8, V28.B8
	// no carry below limb 0
	VMOVI $0, V6.B16
	VMOVI $0, V7.B16
	VMOVI $0, V31.B16
	MOVD  limbs, at
	MOVD  m, atm

	// as in divsteps: 30 steps on x = f >> 1 and y = g with the marker in bit 61, and 1/f modulo 2^32 by Newton's steps
	LSR   $1, f0, x
	ORR   $(1<<61), g0, y
	ADD   f0<<1, f0, inv
	EOR   $2, inv
	MOVD  $2, half
	NEWTON
	NEWTON
	NEWTON
	MOVD  $6, n

	// Six turns of five steps and three limbs. A turn loads four words of m and uses three, so m has a 19th.
five:
	FMOVQ (atm), F1
	ADD   $12, atm
	STEP
	LIMB(0, 2, 3, V2, V3, 6, 7)
	STEP
	LIMB(1, 4, 5, V4, V5, 2, 3)
	STEP
	LIMB(2, 6, 7, V6, V7, 4, 5)
	STEP
	STEP
	SUB   $1, n
	CBNZ  n, five

	VUSHR $30, V6.D2, V6.D2 // the top limbs
	VUSHR $30, V7.D2, V7.D2
	VUZP1 V7.S4, V6.S4, V0.S4
	PUT

	// the matrix: v and r from what the marker has become, u and q from u·f + v·g = 2^30·f' and q·f + r·g = 2^30·g',
	// modulo 2^32, where only two bits of f' = 2x + 1 and of g' = y count
	MOVD  $(1<<30), s
	ADD   x<<1, s, v
	ADD   y, s, r
	ORR   $1, v, x // 2x + 1 in the bits that count
	ASR   $31, v
	ASR   $31, r
	LSL   $30, x, u
	LSL   $30, y, q
	MSUB  v, u, g0, u
	MSUB  r, q, g0, q
	MULW  inv, u
	MULW  inv, q
	SXTW  u, u
	SXTW  q, q
	SUB   $1, groups
	CBZ   groups, done
	CBZ   early, group
	VMOV  V31.S[1], s // a public g may end it
	CBNZ  s, group

done:
	RET

#define THREE_MINUS \
 ASR $1, y, half \
 SUB x, half, s \
 TST $1, y \
 CSEL NE, s, half, y \
 CCMP NE, t, $0, $8 \
 ADD $1, t, u \
 CSNEG MI, u, t, t \
 CSEL PL, half, x, x

#define THREE_PLUS \
 ASR $1, y, half \
 ADD $1, x, s \
 ADD s, half, s \
 TST $1, y \
 CSEL NE, s, half, y \
 CCMP NE, t, $0, $8 \
 CSNEG MI, t, t, t \
 CSEL PL, half, x, x

// Five divsteps and three vector limbs. The arguments specify the signs of
// the five steps, preserving the period-three sequence across groups.
#define THREE_FIVE(a, b, c, d, e) \
 FMOVQ (atm), F1 \
 ADD $12, atm \
 a \
 LIMB(0, 2, 3, V2, V3, 6, 7) \
 b \
 LIMB(1, 4, 5, V4, V5, 2, 3) \
 c \
 LIMB(2, 6, 7, V6, V7, 4, 5) \
 d \
 e

// divideThreeNEON is a public-only period-three inversion. As in divideNEON,
// the marker in g tracks the second matrix column, and the first follows from
// division modulo 2^32. The short update uses 14 limbs for P-384.
TEXT ·divideThreeNEON(SB), NOSPLIT|NOFRAME, $0-40
	LDP   l+0(FP), (limbs, m)
	FMOVD inverse+16(FP), F30
	MOVD  count+24(FP), groups
	MOVD limbsCount+32(FP), early
	VMOVI $0x55, V25.B16
	MOVW  $(1<<30-1), s
	VDUP  s, V29.S4
	MOVD  ZR, t
	// the first matrix is 2^30 times the identity
	MOVD  $(1<<30), u
	MOVD  ZR, v
	MOVD  ZR, q
	MOVD  u, r

threegroup:
	// the low limbs of f and g after this update, read as whole words
	MOVD  16(limbs), x
	MOVD  32(limbs), s
	EOR   $0x5555555555555555, x
	EOR   $0x5555555555555555, s
	LSR   $32, x, y
	LSR   $32, s, half
	MOVWU x, x
	MOVWU s, s
	ORR   s<<30, x
	ORR   half<<30, y
	NEXT(u, v, f0)
	NEXT(q, r, g0)

	// the factors of m that make the divisions of d and e exact
	FMOVQ 16(limbs), F0
	VEOR  V25.B16, V0.B16, V0.B16
	VDUP  u, V26.S2
	VMOV  q, V26.S[1]
	VDUP  v, V27.S2
	VMOV  r, V27.S[1]
	MUL2S(0, 2, UQ, JK)
	MLA2S(0, 3, VR, JK)
	MUL2S(30, 0, JK, JK)
	VAND  V29.B8, V28.B8, V28.B8
	// no carry below limb 0
	VMOVI $0, V6.B16
	VMOVI $0, V7.B16
	VMOVI $0, V31.B16
	MOVD  limbs, at
	MOVD  m, atm

	// Pack the marker and compute 1/f modulo 2^32 for matrix recovery.
	LSR   $1, f0, x
	ORR   $(1<<61), g0, y
	ADD   f0<<1, f0, inv
	EOR   $2, inv
	MOVD  $2, half
	NEWTON
	NEWTON
	NEWTON


	THREE_FIVE(THREE_MINUS, THREE_MINUS, THREE_PLUS, THREE_MINUS, THREE_MINUS)
	THREE_FIVE(THREE_PLUS, THREE_MINUS, THREE_MINUS, THREE_PLUS, THREE_MINUS)
	THREE_FIVE(THREE_MINUS, THREE_PLUS, THREE_MINUS, THREE_MINUS, THREE_PLUS)
	THREE_FIVE(THREE_MINUS, THREE_MINUS, THREE_PLUS, THREE_MINUS, THREE_MINUS)
	CMP $14, early
	BEQ threeshort
	THREE_FIVE(THREE_PLUS, THREE_MINUS, THREE_MINUS, THREE_PLUS, THREE_MINUS)
	THREE_FIVE(THREE_MINUS, THREE_PLUS, THREE_MINUS, THREE_MINUS, THREE_PLUS)
	B threeend
threeshort:
	FMOVQ (atm), F1
	THREE_PLUS
	LIMB(0, 2, 3, V2, V3, 6, 7)
	THREE_MINUS
	LIMB(1, 4, 5, V4, V5, 2, 3)
	THREE_MINUS
	THREE_PLUS
	THREE_MINUS
	THREE_MINUS
	THREE_PLUS
	THREE_MINUS
	THREE_MINUS
	THREE_PLUS
	VMOV V4.B16, V6.B16
	VMOV V5.B16, V7.B16
threeend:

	VUSHR $30, V6.D2, V6.D2 // the top limbs
	VUSHR $30, V7.D2, V7.D2
	VUZP1 V7.S4, V6.S4, V0.S4
	PUT

	// the matrix: v and r from what the marker has become, u and q from u·f + v·g = 2^30·f' and q·f + r·g = 2^30·g',
	// modulo 2^32, where only two bits of f' = 2x + 1 and of g' = y count
	MOVD  $(1<<30), s
	ADD   x<<1, s, v
	ADD   y, s, r
	ORR   $1, v, x // 2x + 1 in the bits that count
	ASR   $31, v
	ASR   $31, r
	LSL   $30, x, u
	LSL   $30, y, q
	MSUB  v, u, g0, u
	MSUB  r, q, g0, q
	MULW  inv, u
	MULW  inv, q
	SXTW  u, u
	SXTW  q, q
	SUB   $1, groups
	CBZ   groups, threedone
		VMOV  V31.S[1], s // a public g may end it
	CBNZ  s, threegroup

threedone:
	RET
