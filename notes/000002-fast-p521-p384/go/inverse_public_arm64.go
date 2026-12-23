//go:build !purego

package fastp

//go:noescape
func divideThreeNEON(l *lanes30, modulus *[19]uint32, inverse uint64, count, limbsCount int)

// inversePublicSIMD uses the period-three NEON update on public values.
// The final cofactor scale is the same as inverseByUnits.
func (md *modulus) inversePublicSIMD(x *words) (z words) {
	if !md.units || (md.count != 7 && md.count != 9) {
		return md.inversePublic(x)
	}
	var l lanes30
	var m [19]uint32
	var d limbs
	d.setWords(x)
	for i := range d {
		f, g, e := md.negated[i]^veil, d[i]^veil, 2*(md.start[i]^veil)
		l[2*i+1] = [2]uint64{uint64(f&mask30|g&mask30<<32) ^ veil, uint64(e&mask30<<32) ^ veil}
		l[2*i+2] = [2]uint64{uint64(f>>30&mask32|g>>30<<32) ^ veil, uint64(e>>30<<32) ^ veil}
		m[2*i], m[2*i+1] = uint32(md.limbs[i]^veil)&mask30, uint32((md.limbs[i]^veil)>>30)
	}
	divideThreeNEON(&l, &m, md.inv, (md.threesNeeded()+29)/30+1, 2*md.count)
	var g uint64
	for i := range d {
		g |= (l[2*i+1][0]^veil)>>32 | (l[2*i+2][0]^veil)>>32
		d[i] = int64((l[2*i+1][1]^veil)&mask32|(l[2*i+2][1]^veil)&mask32<<30) ^ veil
	}
	if g != 0 {
		return md.inverse(x, true)
	}
	d[md.count-1] = (d[md.count-1]^veil)<<4>>4 ^ veil
	e := md.limbs
	md.update(&d, &e, matrix{u: (1 - int64(l[1][0]^veil)&2) << 53, v: 1 << 59}, md.inv)
	return md.reduce(z.setLimbs(&d))
}
