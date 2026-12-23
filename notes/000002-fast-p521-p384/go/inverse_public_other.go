//go:build !arm64 || purego

package fastp

// inversePublicSIMD avoids applying the pending matrix when the public divide
// loop has already reached g=0. In that case further divsteps leave f and d
// unchanged. If the fixed pass limit was reached first, apply it as usual.
func (md *modulus) inversePublicSIMD(x *words) words {
	if md.first != nil {
		s := *md.first
		setLane(&s.x, laneG, x)
		divide(&s, md.passes, 1)
		var g uint64
		for _, limb := range s.x {
			g |= limb[laneG]
		}
		if g != 0 {
			update(&s, 0)
		}
		var d words
		s.d(&d)
		if int64(s.x[11][laneD]) < 0 {
			d[8] |= ^uint64(1<<16 - 1)
		}
		return md.finishPublic(d, s.x[0][laneF]>>4&2 != 0)
	}
	if md.first30 != nil {
		s := *md.first30
		setLane30(&s.x, laneG, x)
		divide30(&s, md.passes, 1)
		var g uint64
		for _, limb := range s.x {
			g |= limb[laneG]
		}
		if g != 0 {
			update30(&s, 0)
		}
		return md.end30(&s)
	}
	return md.inversePublic(x)
}
