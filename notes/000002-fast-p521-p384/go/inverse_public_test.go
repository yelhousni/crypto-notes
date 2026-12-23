package fastp

import (
	"math/big"
	"math/rand"
	"testing"
)

func publicInverseInputs(m *modulus) []words {
	q := m.m.big()
	rng := rand.New(rand.NewSource(42))
	inputs := make([]words, 1024)
	for i := range inputs {
		inputs[i] = wordsOf(new(big.Int).Rand(rng, q))
	}
	return inputs
}

func TestPublicInverse(t *testing.T) {
	for _, c := range subjects() {
		for _, m := range []*modulus{c.p, c.n} {
			inputs := append(publicInverseInputs(m), words{}, words{1}, words{2}, wordsOf(new(big.Int).Sub(m.m.big(), big.NewInt(1))))
			// Long runs of zero bits exercise the trailing-zero skip and
			// sign extension when the GCD operands shrink.
			q := m.m.big()
			for bit := 0; bit < q.BitLen(); bit++ {
				x := new(big.Int).Lsh(big.NewInt(1), uint(bit))
				if x.Cmp(q) < 0 {
					inputs = append(inputs, wordsOf(x), wordsOf(new(big.Int).Sub(q, x)))
				}
			}
			for i, x := range inputs {
				want := m.inverse(&x, false)
				if got := m.inversePublic(&x); got != want {
					t.Fatalf("%s modulus %x input %d (%x): got %x want %x", c.name, m.m, i, x, got, want)
				}
				if got := m.inversePublicSIMD(&x); got != want {
					t.Fatalf("%s SIMD modulus %x input %d (%x): got %x want %x", c.name, m.m, i, x, got, want)
				}
			}
		}
	}
}

func BenchmarkPublicInverse(b *testing.B) {
	for _, c := range []*curve{p384(), p521()} {
		for i, m := range []*modulus{c.p, c.n} {
			inputs := publicInverseInputs(m)
			name := c.Params().Name + "/" + "pn"[i:i+1]
			b.Run(name+"/baseline", func(b *testing.B) {
				for i := 0; b.Loop(); i++ {
					_ = m.inverse(&inputs[i&1023], true)
				}
			})
			b.Run(name+"/optimized", func(b *testing.B) {
				for i := 0; b.Loop(); i++ {
					_ = m.inversePublicSIMD(&inputs[i&1023])
				}
			})
			b.Run(name+"/batched", func(b *testing.B) {
				for i := 0; b.Loop(); i++ {
					_ = m.inversePublic(&inputs[i&1023])
				}
			})
		}
	}
}
