package fastp

import "math/bits"

// mulNoCarry is nine-word CIOS for moduli below 2^574, following
// El Housni and Botrel, TCHES 2023(3), Algorithm 2.
// The final two carries of each iteration sum to one word. The fixed
// inner schedule leaves the multiplication and reduction carry chains independent.
func (md *modulus) mulNoCarry(x, y *words) words {
	var room [10 + 16 + 9 + 16]uint64
	t, a := (*words)(room[:9]), (*words)(room[26:])
	*a = *x
	for _, b := range y {
		c, low := mulAdd(a[0], b, t[0], 0)
		q := low * md.inv
		d, _ := mulAdd(md.m[0], q, low, 0)
		c, low = mulAdd(a[1], b, t[1], c)
		d, t[0] = mulAdd(md.m[1], q, low, d)
		c, low = mulAdd(a[2], b, t[2], c)
		d, t[1] = mulAdd(md.m[2], q, low, d)
		c, low = mulAdd(a[3], b, t[3], c)
		d, t[2] = mulAdd(md.m[3], q, low, d)
		c, low = mulAdd(a[4], b, t[4], c)
		d, t[3] = mulAdd(md.m[4], q, low, d)
		c, low = mulAdd(a[5], b, t[5], c)
		d, t[4] = mulAdd(md.m[5], q, low, d)
		c, low = mulAdd(a[6], b, t[6], c)
		d, t[5] = mulAdd(md.m[6], q, low, d)
		c, low = mulAdd(a[7], b, t[7], c)
		d, t[6] = mulAdd(md.m[7], q, low, d)
		c, low = mulAdd(a[8], b, t[8], c)
		d, t[7] = mulAdd(md.m[8], q, low, d)
		t[8] = c + d
	}
	return md.reduce(t)
}

// square returns the Montgomery square, using the symmetry of the product
// for the nine-word no-carry case. All indices depend only on the public modulus.
func (md *modulus) square(x *words) words {
	if md.size == 9 && md.m[8] < 1<<62 {
		return md.squareNoCarry(x)
	}
	return md.mulGeneric(x, x)
}

// squareNoCarry integrates the triangular square rows with Montgomery
// reduction, as in the squaring algorithm of Appendix A of the same paper.
// The unrolled row helpers add the low and high halves in separate chains.
func (md *modulus) squareNoCarry(x *words) words {
	var room [10 + 16 + 9 + 16]uint64
	t, a := (*words)(room[:9]), (*words)(room[26:])
	*a = *x
	md.reduceSquareRow(t, squareRow0(t, a))
	md.reduceSquareRow(t, squareRow1(t, a))
	md.reduceSquareRow(t, squareRow2(t, a))
	md.reduceSquareRow(t, squareRow3(t, a))
	md.reduceSquareRow(t, squareRow4(t, a))
	md.reduceSquareRow(t, squareRow5(t, a))
	md.reduceSquareRow(t, squareRow6(t, a))
	md.reduceSquareRow(t, squareRow7(t, a))
	md.reduceSquareRow(t, squareRow8(t, a))
	return md.reduce(t)
}

func (md *modulus) reduceSquareRow(t *words, high uint64) {
	q := t[0] * md.inv
	d, _ := mulAdd(md.m[0], q, t[0], 0)
	d, t[0] = mulAdd(md.m[1], q, t[1], d)
	d, t[1] = mulAdd(md.m[2], q, t[2], d)
	d, t[2] = mulAdd(md.m[3], q, t[3], d)
	d, t[3] = mulAdd(md.m[4], q, t[4], d)
	d, t[4] = mulAdd(md.m[5], q, t[5], d)
	d, t[5] = mulAdd(md.m[6], q, t[6], d)
	d, t[6] = mulAdd(md.m[7], q, t[7], d)
	d, t[7] = mulAdd(md.m[8], q, t[8], d)
	t[8] = high + d
}

// squareRow0 adds the diagonal and twice the off-diagonal products of row 0.
func squareRow0(t, a *words) uint64 {
	h0, l0 := bits.Mul64(a[0], a[0])
	h1, l1 := bits.Mul64(a[0], a[1])
	h2, l2 := bits.Mul64(a[0], a[2])
	h3, l3 := bits.Mul64(a[0], a[3])
	h4, l4 := bits.Mul64(a[0], a[4])
	h5, l5 := bits.Mul64(a[0], a[5])
	h6, l6 := bits.Mul64(a[0], a[6])
	h7, l7 := bits.Mul64(a[0], a[7])
	h8, l8 := bits.Mul64(a[0], a[8])
	var c, high uint64
	l1, c = bits.Add64(l1, l1, 0)
	l2, c = bits.Add64(l2, l2, c)
	l3, c = bits.Add64(l3, l3, c)
	l4, c = bits.Add64(l4, l4, c)
	l5, c = bits.Add64(l5, l5, c)
	l6, c = bits.Add64(l6, l6, c)
	l7, c = bits.Add64(l7, l7, c)
	l8, c = bits.Add64(l8, l8, c)
	high = c
	t[0], c = bits.Add64(t[0], l0, 0)
	t[1], c = bits.Add64(t[1], l1, c)
	t[2], c = bits.Add64(t[2], l2, c)
	t[3], c = bits.Add64(t[3], l3, c)
	t[4], c = bits.Add64(t[4], l4, c)
	t[5], c = bits.Add64(t[5], l5, c)
	t[6], c = bits.Add64(t[6], l6, c)
	t[7], c = bits.Add64(t[7], l7, c)
	t[8], c = bits.Add64(t[8], l8, c)
	high += c
	t[1], c = bits.Add64(t[1], h0, 0)
	t[2], c = bits.Add64(t[2], h1, c)
	t[3], c = bits.Add64(t[3], h2, c)
	t[4], c = bits.Add64(t[4], h3, c)
	t[5], c = bits.Add64(t[5], h4, c)
	t[6], c = bits.Add64(t[6], h5, c)
	t[7], c = bits.Add64(t[7], h6, c)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	t[2], c = bits.Add64(t[2], h1, 0)
	t[3], c = bits.Add64(t[3], h2, c)
	t[4], c = bits.Add64(t[4], h3, c)
	t[5], c = bits.Add64(t[5], h4, c)
	t[6], c = bits.Add64(t[6], h5, c)
	t[7], c = bits.Add64(t[7], h6, c)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	return high
}

// squareRow1 adds the diagonal and twice the off-diagonal products of row 1.
func squareRow1(t, a *words) uint64 {
	h1, l1 := bits.Mul64(a[1], a[1])
	h2, l2 := bits.Mul64(a[1], a[2])
	h3, l3 := bits.Mul64(a[1], a[3])
	h4, l4 := bits.Mul64(a[1], a[4])
	h5, l5 := bits.Mul64(a[1], a[5])
	h6, l6 := bits.Mul64(a[1], a[6])
	h7, l7 := bits.Mul64(a[1], a[7])
	h8, l8 := bits.Mul64(a[1], a[8])
	var c, high uint64
	l2, c = bits.Add64(l2, l2, 0)
	l3, c = bits.Add64(l3, l3, c)
	l4, c = bits.Add64(l4, l4, c)
	l5, c = bits.Add64(l5, l5, c)
	l6, c = bits.Add64(l6, l6, c)
	l7, c = bits.Add64(l7, l7, c)
	l8, c = bits.Add64(l8, l8, c)
	high = c
	t[1], c = bits.Add64(t[1], l1, 0)
	t[2], c = bits.Add64(t[2], l2, c)
	t[3], c = bits.Add64(t[3], l3, c)
	t[4], c = bits.Add64(t[4], l4, c)
	t[5], c = bits.Add64(t[5], l5, c)
	t[6], c = bits.Add64(t[6], l6, c)
	t[7], c = bits.Add64(t[7], l7, c)
	t[8], c = bits.Add64(t[8], l8, c)
	high += c
	t[2], c = bits.Add64(t[2], h1, 0)
	t[3], c = bits.Add64(t[3], h2, c)
	t[4], c = bits.Add64(t[4], h3, c)
	t[5], c = bits.Add64(t[5], h4, c)
	t[6], c = bits.Add64(t[6], h5, c)
	t[7], c = bits.Add64(t[7], h6, c)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	t[3], c = bits.Add64(t[3], h2, 0)
	t[4], c = bits.Add64(t[4], h3, c)
	t[5], c = bits.Add64(t[5], h4, c)
	t[6], c = bits.Add64(t[6], h5, c)
	t[7], c = bits.Add64(t[7], h6, c)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	return high
}

// squareRow2 adds the diagonal and twice the off-diagonal products of row 2.
func squareRow2(t, a *words) uint64 {
	h2, l2 := bits.Mul64(a[2], a[2])
	h3, l3 := bits.Mul64(a[2], a[3])
	h4, l4 := bits.Mul64(a[2], a[4])
	h5, l5 := bits.Mul64(a[2], a[5])
	h6, l6 := bits.Mul64(a[2], a[6])
	h7, l7 := bits.Mul64(a[2], a[7])
	h8, l8 := bits.Mul64(a[2], a[8])
	var c, high uint64
	l3, c = bits.Add64(l3, l3, 0)
	l4, c = bits.Add64(l4, l4, c)
	l5, c = bits.Add64(l5, l5, c)
	l6, c = bits.Add64(l6, l6, c)
	l7, c = bits.Add64(l7, l7, c)
	l8, c = bits.Add64(l8, l8, c)
	high = c
	t[2], c = bits.Add64(t[2], l2, 0)
	t[3], c = bits.Add64(t[3], l3, c)
	t[4], c = bits.Add64(t[4], l4, c)
	t[5], c = bits.Add64(t[5], l5, c)
	t[6], c = bits.Add64(t[6], l6, c)
	t[7], c = bits.Add64(t[7], l7, c)
	t[8], c = bits.Add64(t[8], l8, c)
	high += c
	t[3], c = bits.Add64(t[3], h2, 0)
	t[4], c = bits.Add64(t[4], h3, c)
	t[5], c = bits.Add64(t[5], h4, c)
	t[6], c = bits.Add64(t[6], h5, c)
	t[7], c = bits.Add64(t[7], h6, c)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	t[4], c = bits.Add64(t[4], h3, 0)
	t[5], c = bits.Add64(t[5], h4, c)
	t[6], c = bits.Add64(t[6], h5, c)
	t[7], c = bits.Add64(t[7], h6, c)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	return high
}

// squareRow3 adds the diagonal and twice the off-diagonal products of row 3.
func squareRow3(t, a *words) uint64 {
	h3, l3 := bits.Mul64(a[3], a[3])
	h4, l4 := bits.Mul64(a[3], a[4])
	h5, l5 := bits.Mul64(a[3], a[5])
	h6, l6 := bits.Mul64(a[3], a[6])
	h7, l7 := bits.Mul64(a[3], a[7])
	h8, l8 := bits.Mul64(a[3], a[8])
	var c, high uint64
	l4, c = bits.Add64(l4, l4, 0)
	l5, c = bits.Add64(l5, l5, c)
	l6, c = bits.Add64(l6, l6, c)
	l7, c = bits.Add64(l7, l7, c)
	l8, c = bits.Add64(l8, l8, c)
	high = c
	t[3], c = bits.Add64(t[3], l3, 0)
	t[4], c = bits.Add64(t[4], l4, c)
	t[5], c = bits.Add64(t[5], l5, c)
	t[6], c = bits.Add64(t[6], l6, c)
	t[7], c = bits.Add64(t[7], l7, c)
	t[8], c = bits.Add64(t[8], l8, c)
	high += c
	t[4], c = bits.Add64(t[4], h3, 0)
	t[5], c = bits.Add64(t[5], h4, c)
	t[6], c = bits.Add64(t[6], h5, c)
	t[7], c = bits.Add64(t[7], h6, c)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	t[5], c = bits.Add64(t[5], h4, 0)
	t[6], c = bits.Add64(t[6], h5, c)
	t[7], c = bits.Add64(t[7], h6, c)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	return high
}

// squareRow4 adds the diagonal and twice the off-diagonal products of row 4.
func squareRow4(t, a *words) uint64 {
	h4, l4 := bits.Mul64(a[4], a[4])
	h5, l5 := bits.Mul64(a[4], a[5])
	h6, l6 := bits.Mul64(a[4], a[6])
	h7, l7 := bits.Mul64(a[4], a[7])
	h8, l8 := bits.Mul64(a[4], a[8])
	var c, high uint64
	l5, c = bits.Add64(l5, l5, 0)
	l6, c = bits.Add64(l6, l6, c)
	l7, c = bits.Add64(l7, l7, c)
	l8, c = bits.Add64(l8, l8, c)
	high = c
	t[4], c = bits.Add64(t[4], l4, 0)
	t[5], c = bits.Add64(t[5], l5, c)
	t[6], c = bits.Add64(t[6], l6, c)
	t[7], c = bits.Add64(t[7], l7, c)
	t[8], c = bits.Add64(t[8], l8, c)
	high += c
	t[5], c = bits.Add64(t[5], h4, 0)
	t[6], c = bits.Add64(t[6], h5, c)
	t[7], c = bits.Add64(t[7], h6, c)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	t[6], c = bits.Add64(t[6], h5, 0)
	t[7], c = bits.Add64(t[7], h6, c)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	return high
}

// squareRow5 adds the diagonal and twice the off-diagonal products of row 5.
func squareRow5(t, a *words) uint64 {
	h5, l5 := bits.Mul64(a[5], a[5])
	h6, l6 := bits.Mul64(a[5], a[6])
	h7, l7 := bits.Mul64(a[5], a[7])
	h8, l8 := bits.Mul64(a[5], a[8])
	var c, high uint64
	l6, c = bits.Add64(l6, l6, 0)
	l7, c = bits.Add64(l7, l7, c)
	l8, c = bits.Add64(l8, l8, c)
	high = c
	t[5], c = bits.Add64(t[5], l5, 0)
	t[6], c = bits.Add64(t[6], l6, c)
	t[7], c = bits.Add64(t[7], l7, c)
	t[8], c = bits.Add64(t[8], l8, c)
	high += c
	t[6], c = bits.Add64(t[6], h5, 0)
	t[7], c = bits.Add64(t[7], h6, c)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	t[7], c = bits.Add64(t[7], h6, 0)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	return high
}

// squareRow6 adds the diagonal and twice the off-diagonal products of row 6.
func squareRow6(t, a *words) uint64 {
	h6, l6 := bits.Mul64(a[6], a[6])
	h7, l7 := bits.Mul64(a[6], a[7])
	h8, l8 := bits.Mul64(a[6], a[8])
	var c, high uint64
	l7, c = bits.Add64(l7, l7, 0)
	l8, c = bits.Add64(l8, l8, c)
	high = c
	t[6], c = bits.Add64(t[6], l6, 0)
	t[7], c = bits.Add64(t[7], l7, c)
	t[8], c = bits.Add64(t[8], l8, c)
	high += c
	t[7], c = bits.Add64(t[7], h6, 0)
	t[8], c = bits.Add64(t[8], h7, c)
	high += h8 + c
	t[8], c = bits.Add64(t[8], h7, 0)
	high += h8 + c
	return high
}

// squareRow7 adds the diagonal and twice the off-diagonal products of row 7.
func squareRow7(t, a *words) uint64 {
	h7, l7 := bits.Mul64(a[7], a[7])
	h8, l8 := bits.Mul64(a[7], a[8])
	var c, high uint64
	l8, c = bits.Add64(l8, l8, 0)
	high = c
	t[7], c = bits.Add64(t[7], l7, 0)
	t[8], c = bits.Add64(t[8], l8, c)
	high += c
	t[8], c = bits.Add64(t[8], h7, 0)
	high += h8 + c
	high += h8
	return high
}

// squareRow8 adds the diagonal and twice the off-diagonal products of row 8.
func squareRow8(t, a *words) uint64 {
	h8, l8 := bits.Mul64(a[8], a[8])
	var c, high uint64
	t[8], c = bits.Add64(t[8], l8, 0)
	high += c
	high += h8
	return high
}
