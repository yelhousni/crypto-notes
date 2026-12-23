// Variable-time divstep batching adapted from libsecp256k1.
// Copyright (c) 2020 Peter Dettman
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in
// all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
// THE SOFTWARE.

package fastp

import "math/bits"

// publicDivsteps computes 60 divsteps using the variable-time batching strategy
// of libsecp256k1 (Peter Dettman, src/modinv64_impl.h).
// Unlike the half-delta rule, eta = -delta starts at -1. The low bits suffice
// to compute the matrix; runs of even g and additions are combined.
func publicDivsteps(f, g uint64, eta int) (matrix, int) {
	u, v, q, r := uint64(1), uint64(0), uint64(0), uint64(1)
	for remaining := 60; ; {
		zeros := bits.TrailingZeros64(g | ^uint64(0)<<remaining)
		g >>= zeros
		u <<= zeros
		v <<= zeros
		eta -= zeros
		remaining -= zeros
		if remaining == 0 {
			return matrix{int64(u), int64(v), int64(q), int64(r)}, eta
		}
		var w uint64
		if eta < 0 {
			eta = -eta
			f, g = g, -f
			u, q = q, -u
			v, r = r, -v
			mask := uint64(1)<<min(remaining, eta+1, 6) - 1
			w = f * g * (f*f - 2) & mask
		} else {
			mask := uint64(1)<<min(remaining, eta+1, 4) - 1
			w = -(f + ((f+1)&4)<<1) * g & mask
		}
		g += f * w
		q += u * w
		r += v * w
	}
}

// publicUpdateFG applies a matrix to signed radix-2^60 GCD operands. The
// cofactor update still uses the full modulus, but the GCD operands can shrink.
func publicUpdateFG(f, g *limbs, t matrix, count int) {
	var fc, gc int64
	for i := range count {
		x, y := f[i]^veil, g[i]^veil
		fh, fl := publicMulAcc(t.u, x, uint64(fc>>63), uint64(fc))
		fh, fl = publicMulAcc(t.v, y, fh, fl)
		gh, gl := publicMulAcc(t.q, x, uint64(gc>>63), uint64(gc))
		gh, gl = publicMulAcc(t.r, y, gh, gl)
		if i > 0 {
			f[i-1], g[i-1] = int64(fl&mask60)^veil, int64(gl&mask60)^veil
		}
		fc, gc = int64(fh<<4|fl>>60), int64(gh<<4|gl>>60)
	}
	f[count-1], g[count-1] = fc^veil, gc^veil
}

func publicMulAcc(x, y int64, hi, lo uint64) (uint64, uint64) {
	hi, lo = mulAcc(uint64(x), uint64(y), hi, lo)
	hi -= uint64(x>>63&y) + uint64(y>>63&x)
	return hi, lo
}

// inversePublic is only for public values. It uses the same initial cofactor
// and final scale as inverseGeneric, including the scalar field's R/2 factor.
func (md *modulus) inversePublic(x *words) (z words) {
	if x.isZero() != 0 {
		return z
	}
	f, e := md.limbs, md.start
	var g, d limbs
	g.setWords(x)
	d.setWords(&z)
	count, eta := md.count, -1
	// At most 30 batches keeps the cofactor bound used by the final update.
	// The existing fixed-time inversion is also a fallback for unusual inputs.
	for range 30 {
		t, next := publicDivsteps(uint64(f[0]^veil), uint64(g[0]^veil), eta)
		eta = next
		publicUpdateFG(&f, &g, t, count)
		md.update(&d, &e, t, md.inv)
		for count > 1 {
			fn, gn := f[count-1]^veil, g[count-1]^veil
			if fn != fn>>63 || gn != gn>>63 {
				break
			}
			f[count-2] = ((f[count-2] ^ veil) | fn<<60) ^ veil
			g[count-2] = ((g[count-2] ^ veil) | gn<<60) ^ veil
			count--
		}
		if count == 1 && g[0] == veil {
			if f[0]^veil != 1 && f[0]^veil != -1 {
				break
			}
			e = md.limbs
			md.update(&d, &e, matrix{u: (1 - (f[0]^veil)&2) << 54, v: 1 << 59}, md.inv)
			return md.reduce(z.setLimbs(&d))
		}
	}
	return md.inverse(x, false)
}

// finishPublic normalizes a signed cofactor in two's complement, optionally
// negates it according to f, and divides by 64 modulo m. The caller has
// |d| < 32*m, so adding j*m with 32 <= j < 96 gives a value in [0, 128*m).
func (md *modulus) finishPublic(d words, negativeF bool) words {
	if negativeF {
		var zero words
		d.sub(&zero, &d)
	}
	j := (d[0]*md.inv-32)&63 + 32
	var carry uint64
	for i := range d {
		carry, d[i] = mulAdd(md.m[i], j, d[i], carry)
	}
	d.shiftRight(6)
	return md.reduce(&d)
}
