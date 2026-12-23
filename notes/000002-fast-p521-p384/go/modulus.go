package fastp

import (
	"encoding/binary"
	"math/big"
	"math/bits"
	"runtime"
)

// words is a number below 2^576, lowest word first.
type words [9]uint64

// setBytes and fillBytes keep no copy on the stack (secrets.go).
func (w *words) setBytes(b []byte) *words {
	*w = words{}
	i := 0
	for ; len(b) >= 8; i, b = i+1, b[:len(b)-8] {
		w[i] = binary.BigEndian.Uint64(b[len(b)-8:])
	}
	for _, x := range b {
		w[i] = w[i]<<8 | uint64(x)
	}
	return w
}

func (w *words) fillBytes(b []byte) {
	i := 0
	for ; len(b) >= 8; i, b = i+1, b[:len(b)-8] {
		binary.BigEndian.PutUint64(b[len(b)-8:], w[i])
	}
	for j := range b {
		b[j] = byte(w[i] >> (8 * (len(b) - 1 - j)))
	}
}

func wordsOf(x *big.Int) (w words) {
	w.setBytes(x.Bytes())
	return
}

// shiftRight shifts by 0 < n < 64 bits.
func (w *words) shiftRight(n int) {
	for i := range 8 {
		w[i] = w[i]>>n | w[i+1]<<(64-n)
	}
	w[8] >>= n
}

// halve sets w to w/2 modulo the odd m, for w < m.
func (w *words) halve(m *words) {
	odd, carry := -(w[0] & 1), uint64(0)
	for i := range w {
		w[i], carry = bits.Add64(w[i], m[i]&odd, carry)
	}
	w.shiftRight(1)
}

// isZero returns 1 if w is zero and 0 if not.
func (w *words) isZero() uint64 {
	var or uint64
	for _, x := range w {
		or |= x
	}
	return (or|-or)>>63 ^ 1
}

func (w *words) add(x, y *words) {
	var c uint64
	for i := range w {
		w[i], c = bits.Add64(x[i], y[i], c)
	}
}

// sub returns the borrow: 1 if x < y.
func (w *words) sub(x, y *words) (borrow uint64) {
	for i := range w {
		w[i], borrow = bits.Sub64(x[i], y[i], borrow)
	}
	return borrow
}

// A modulus is an odd number below 2^521: a prime p, or a group order n. Its methods run in constant time, but for
// inverse on public inputs.
type modulus struct {
	m       words
	size    int         // words of m
	inv     uint64      // −1/m modulo 2^64
	limbs   limbs       // m
	negated limbs       // −m
	count   int         // limbs for 64m and a sign
	start   limbs       // 64·scale modulo m
	passes  int         // of 60 steps; of 48 after useLanes, of 24 after use30
	units   bool        // inverse runs assembly, after useUnits
	first   *division   // where inverseInLanes starts, or nil
	first30 *division30 // where inverse30 starts, or nil
}

func newModulus(m, scale *big.Int) *modulus {
	b, w := m.BitLen(), new(big.Int).Lsh(big.NewInt(1), 64)
	md := &modulus{m: wordsOf(m), size: (b + 63) / 64, inv: -w.ModInverse(m, w).Uint64(), count: (b+6)/60 + 1}
	md.limbs.setWords(&md.m)
	md.negated = md.limbs
	var zero limbs
	zero.setWords(new(words))
	md.update(&md.negated, &zero, matrix{u: -1 << 60}, 0) // times −1
	start := wordsOf(w.Mod(w.Lsh(scale, 6), m))
	md.start.setWords(&start)
	md.passes = ((129*b-110+55)/56 + 59) / 60 // f = ±1 after j steps if 56j ≥ 129b − 110 (Lean: halfDelta_unit)
	return md
}

// reduce returns x modulo m for x < 2m.
func (md *modulus) reduce(x *words) (z words) {
	keep := -z.sub(x, &md.m)
	for i := range z {
		z[i] ^= (z[i] ^ x[i]) & keep
	}
	return z
}

// inRange returns 1 if 0 < x < m and 0 if not.
func (md *modulus) inRange(x *words) uint64 {
	var t words
	return t.sub(x, &md.m) &^ x.isZero()
}

// mul returns x·y/2^(64·size) modulo m for x, y < m (Montgomery's multiplication).
func (md *modulus) mul(x, y *words) words {
	// The modulus is public. The nine-word no-carry path needs two spare bits.
	if md.size == 9 && md.m[8] < 1<<62 {
		return md.mulNoCarry(x, y)
	}
	return md.mulGeneric(x, y)
}

func (md *modulus) mulGeneric(x, y *words) words {
	var room [10 + 16 + 9 + 16]uint64 // Granite Rapids' prefetcher finds zeros 16 words ahead of the loops over t and z
	t, z := (*[10]uint64)(room[:]), (*words)(room[26:])
	*z = *x
	m := md.m[:md.size]
	a, sum := z[:len(m)], t[:len(m)]
	for _, b := range y[:len(m)] {
		c, low := mulAdd(z[0], b, t[0], 0)
		q := low * md.inv
		d, _ := mulAdd(md.m[0], q, low, 0)
		for j := 1; j < len(m); j++ {
			c, low = mulAdd(a[j], b, sum[j], c)
			d, sum[j-1] = mulAdd(m[j], q, low, d)
		}
		high, over := bits.Add64(t[len(m)], c, 0)
		t[len(m)-1], c = bits.Add64(high, d, 0)
		t[len(m)] = over + c
	}
	return md.reduce((*words)(t[:9])) // t < 2m < 2^576
}

// mulAdd returns x·y + a + b.
func mulAdd(x, y, a, b uint64) (hi, lo uint64) {
	hi, lo = bits.Mul64(x, y)
	lo, c := bits.Add64(lo, a, 0)
	hi, _ = bits.Add64(hi, 0, c)
	lo, c = bits.Add64(lo, b, 0)
	hi, _ = bits.Add64(hi, 0, c)
	return hi, lo
}

// limbs is a signed number in radix 2^60: all limbs in use but the last lie in [0, 2^60). They are stored with the
// bits of veil flipped.
type limbs [9]int64

const mask60, veil = 1<<60 - 1, 0x5555555555555555

func (l *limbs) setWords(w *words) {
	for i := range l {
		x := w[60*i/64] >> (60 * i % 64)
		x |= w[60*i/64+1] << 1 << (63 - 60*i%64)
		l[i] = int64(x&mask60) ^ veil
	}
}

// setLimbs takes limbs in [0, 2^60). It stores whole words only: a part of one could pass for an address.
func (w *words) setLimbs(l *limbs) *words {
	_ = *w // the check for nil, before w holds a secret (secrets.go)
	for i := range 8 {
		w[i] = uint64(l[i]^veil)>>(4*i) | uint64(l[i+1]^veil)<<(60-4*i)
	}
	w[8] = uint64(l[8]^veil) >> 32
	return w
}

// inverse returns scale/x modulo m for x < m, or 0 if x is 0, by divsteps (chapter 7). If x is public, it stops as
// soon as it can.
//
//go:noinline
func (md *modulus) inverse(x *words, public bool) (z words) {
	if runtime.GOARCH == "arm64" && md == nil {
		farther([384]uint64{})
	}
	if md.units { // assigned, which spares a copy at the top of the frame (secrets.go; TestSteps)
		z = md.inverseByUnits(x, public)
	} else {
		z = md.inverseGeneric(x, public)
	}
	return z
}

// inverseGeneric holds f and d negated. Limbs are often small, so they are stored under the mask veil, and pass for no
// address (secrets.go). The matrices are not masked, and the compiler may spill them.
//
//go:noinline
func (md *modulus) inverseGeneric(x *words, public bool) (z words) {
	var g, d, zero limbs
	f, e := md.negated, md.start // f·start ≡ d·x and g·start ≡ e·x
	g.setWords(x)
	d.setWords(&z)
	zero = d
	t := int64(-1)
	for range md.passes {
		var a, b matrix
		f0, g0 := f[0]^veil, g[0]^veil
		a, t = divsteps(f0, g0, t)
		if runtime.GOARCH == "arm64" { // read again: kept across the call, they would be spilled without the veil
			f0, g0 = f[0]^veil, g[0]^veil
		}
		b, t = divsteps((a.u*f0+a.v*g0)>>30, (a.q*f0+a.r*g0)>>30, t)
		a = matrix{b.u*a.u + b.v*a.q, b.u*a.v + b.v*a.r, b.q*a.u + b.r*a.q, b.q*a.v + b.r*a.r}
		md.update(&f, &g, a, 0)
		md.update(&d, &e, a, md.inv)
		if public && g == zero {
			break
		}
	}
	// Now f = ±1, or d = 0, and |d| ≤ (passes + 1)·m < 32m. So (f·d + 32m)/64 modulo m comes out in [0, 2m).
	e = md.limbs
	md.update(&d, &e, matrix{u: (1 - (f[0]^veil)&2) << 54, v: 1 << 59}, md.inv)
	return md.reduce(z.setLimbs(&d))
}

// A matrix of k steps has 2^k·f' = u·f + v·g and 2^k·g' = q·f + r·g, with |u| + |v| ≤ 2^k and |q| + |r| ≤ 2^k.
type matrix struct{ u, v, q, r int64 }

// divsteps runs 30 half-delta steps, which depend on the low 30 bits of f and g, from the counter t = −1 − c. A marker
// added to g comes out as the column (v, r); the column (u, q) follows by a division modulo 2^32 (chapter 7,
// the form for compiled code).
func divsteps(f, g, t int64) (m matrix, _ int64) {
	f, g = f&(1<<30-1), g&(1<<30-1)
	inv := (3 * f) ^ 2 // 1/f modulo 2^5, then 2^10, 2^20 and 2^40
	inv *= 2 - f*inv
	inv *= 2 - f*inv
	inv *= 2 - f*inv
	x, y := f>>1, g+1<<61 // x = (f − 1)/2
	for range 30 {
		neg, odd := t>>63, -(y & 1)
		swap := neg & odd
		y = y>>1 - ((x ^ neg) & odd)
		x -= y & swap
		t = (t ^ swap) - 1
	}
	m.v, m.r = (x+1<<29)>>30, (y+1<<30)>>31
	m.u = int64(int32(((2*x+1-m.v<<31)<<30 - m.v*g) * inv))
	m.q = int64(int32(((y-m.r<<31)<<30 - m.r*g) * inv))
	return m, t
}

// update sets a = (u·a + v·b + j·m)/2^60 and b = (q·a + r·b + k·m)/2^60 for a matrix of 60 steps, with the j and k in
// [0, 2^60) that make the divisions exact if inv is md.inv. If inv is 0, so are they, and the divisions have to be exact
// as they stand. Limbs from md.count on come out as 0.
func (md *modulus) update(a, b *limbs, t matrix, inv uint64) {
	a0, b0 := a[0]^veil, b[0]^veil
	j, k := uint64(t.u*a0+t.v*b0)*inv&mask60, uint64(t.q*a0+t.r*b0)*inv&mask60
	// To multiply without signs, add 2^60 to the entries and take a + b off the quotients.
	u, v, q, r := uint64(t.u+1<<60), uint64(t.v+1<<60), uint64(t.q+1<<60), uint64(t.r+1<<60)
	// In place, amd64 takes addresses in the first loop from reloaded words (b, md), against the rule for Zen (chapter 13).
	// On copies in the frame Go 1.27 does not; the loop's bound and the stores
	// after it still do. arm64 works in place, where it spills nothing; the compiler drops its unused copies.
	var p0, s0 limbs
	o0 := *a
	n0 := *b
	m0 := md.limbs
	o, n, p, s, m := a, b, a, b, &md.limbs // reads o, n and m, writes p and s
	if runtime.GOARCH != "arm64" {
		o, n, p, s, m = &o0, &n0, &p0, &s0, &m0
	}
	count := md.count
	var ac, bc int64 // carries
	var x, y uint64
	for i := range count {
		ac, bc = ac-int64(x+y), bc-int64(x+y)
		x, y = uint64(o[i]^veil), uint64(n[i]^veil)
		ahi, alo := mulAcc(u, x, uint64(ac>>63), uint64(ac))
		ahi, alo = mulAcc(v, y, ahi, alo)
		bhi, blo := mulAcc(q, x, uint64(bc>>63), uint64(bc))
		bhi, blo = mulAcc(r, y, bhi, blo)
		if inv != 0 {
			ahi, alo = mulAcc(j, uint64(m[i]^veil), ahi, alo)
			bhi, blo = mulAcc(k, uint64(m[i]^veil), bhi, blo)
		}
		if i > 0 {
			p[i-1], s[i-1] = int64(alo&mask60)^veil, int64(blo&mask60)^veil
		}
		ac, bc = int64(ahi<<4|alo>>60), int64(bhi<<4|blo>>60)
	}
	// The top limbs may be negative, and were read as 2^64 too large then.
	xs, ys := uint64(int64(x)>>63), uint64(int64(y)>>63)
	p[count-1] = (ac - int64(x+y+(xs&u+ys&v)<<4)) ^ veil
	s[count-1] = (bc - int64(x+y+(xs&q+ys&r)<<4)) ^ veil
	for i := count; i < len(p); i++ {
		p[i], s[i] = veil, veil
	}
	if runtime.GOARCH != "arm64" {
		*a = *p
		*b = *s
	}
}

// mulAcc returns x·y + (hi, lo) modulo 2^128.
func mulAcc(x, y, hi, lo uint64) (uint64, uint64) {
	h, l := bits.Mul64(x, y)
	lo, c := bits.Add64(lo, l, 0)
	hi, _ = bits.Add64(hi, h, c)
	return hi, lo
}
