package fastp

import "testing"

func TestNoCarrySquare(t *testing.T) {
	for _, md := range []*modulus{p521().n, p521().p} {
		for _, x := range residues(t, md.m.big()) {
			w := wordsOf(x)
			if got, want := md.square(&w), md.mulGeneric(&w, &w); got != want {
				t.Fatalf("square(%x) = %x, want %x", w, got, want)
			}
		}
	}
}

var scalarResult words

func BenchmarkScalarMontgomery(b *testing.B) {
	md := p521().n
	x, y := p521().rr, p521().half
	for _, op := range []struct {
		name string
		f    func(*words, *words) words
	}{
		{"Mul/Original", md.mulGeneric},
		{"Mul/NoCarry", md.mul},
		{"Square/Original", func(x, _ *words) words { return md.mulGeneric(x, x) }},
		{"Square/NoCarry", func(x, _ *words) words { return md.square(x) }},
	} {
		b.Run(op.name, func(b *testing.B) {
			w := x
			for b.Loop() {
				w = op.f(&w, &y)
			}
			scalarResult = w
		})
	}
}
