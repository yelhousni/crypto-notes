// Package fastp implements ECDSA, ECDH and key generation on P-384 and P-521.
//
// Public keys come as the types of crypto/ecdsa and crypto/ecdh, or as bytes in the uncompressed form of SEC 1, which
// are checked here. A raw signature is r followed by s, each big-endian in 48 bytes (P-384) or 66 bytes (P-521), as in
// JWS. In FIPS 140-3 mode, with BoringCrypto, and if a later Go saves the state of SHA-512 in another form, the standard
// library generates keys, signs, verifies and computes ECDH.
//
// The methods are those of note 000002, "Fast P-384 and P-521", to whose chapters the comments refer.
// README.md has the speeds, the reasons for assembly, and what happens to secrets.
package fastp

import (
	"crypto"
	"crypto/ecdh"
	"crypto/ecdsa"
	"crypto/elliptic"
	"crypto/fips140"
	"crypto/rand"
	"crypto/subtle"
	"errors"
	"io"
	"math/big"
	"sync"
)

type curve struct {
	elliptic.Curve
	ecdh       ecdh.Curve
	bits, size int // bits and bytes of a scalar
	hash       crypto.Hash
	p, n       *modulus // n.inverse(x) is half/x
	half, rr   words    // R/2 and R² modulo n, for the R by which n.mul divides
	b          words
	first      [2]state // of HMAC under the key of zeros with which RFC 6979 starts
	// The layouts (shapes) of combs for public and for secret scalars, under points that are kept and points that are seen once.
	public, secret, publicOnce, secretOnce *shape
	scratch                                *sync.Pool // of portable fields, for newComb
}

// A config is a field for a curve. The first is portable. Files with assembly append theirs if the processor runs it;
// the last is used.
type config struct {
	name     string
	newField func(capacity int) field
	// for public and secret scalars with kept tables, if these need others
	public, secret func(capacity int) field
	units          bool // the inversion runs assembly too (useUnits)
}

var configs384 = []config{{name: "go", newField: newField384}}
var configs521 = []config{{name: "go", newField: newField521}}

// shapes gives the columns and the number of tables that suit a config, for points that are kept. A point seen once has
// one table of six teeth.
var shapes = map[string]struct{ public, secret dimensions }{
	"P-384/go":    {dimensions{5, 8}, dimensions{4, 16}},
	"P-384/ifma":  {dimensions{8, 5}, dimensions{8, 8}},
	"P-384/avx2":  {dimensions{8, 5}, dimensions{8, 7}},
	"P-384/words": {dimensions{5, 8}, dimensions{4, 16}},
	"P-384/neon":  {dimensions{4, 12}, dimensions{4, 14}},
	"P-384/sve2":  {dimensions{4, 12}, dimensions{4, 14}},
	"P-521/go":    {dimensions{7, 8}, dimensions{6, 16}},
	"P-521/ifma":  {dimensions{8, 7}, dimensions{8, 10}},
	"P-521/avx2":  {dimensions{8, 7}, dimensions{8, 10}},
	"P-521/neon":  {dimensions{6, 10}, dimensions{6, 13}},
	"P-521/sve2":  {dimensions{6, 10}, dimensions{6, 13}},
}

type dimensions struct{ columns, count int }

var p384 = sync.OnceValue(func() *curve { return newCurve(elliptic.P384(), ecdh.P384(), crypto.SHA384, configs384) })
var p521 = sync.OnceValue(func() *curve { return newCurve(elliptic.P521(), ecdh.P521(), crypto.SHA512, configs521) })

func newCurve(c elliptic.Curve, dh ecdh.Curve, h crypto.Hash, configs []config) *curve {
	params, use := c.Params(), configs[len(configs)-1]
	dims := shapes[params.Name+"/"+use.name]
	r := new(big.Int).Lsh(big.NewInt(1), uint(params.BitSize+63)/64*64)
	half := new(big.Int).Rsh(r, 1)
	cv := &curve{Curve: c, ecdh: dh, bits: params.BitSize, size: (params.BitSize + 7) / 8, hash: h,
		p: newModulus(params.P, big.NewInt(1)), n: newModulus(params.N, half),
		half: wordsOf(half.Mod(half, params.N)), rr: wordsOf(r.Mod(r.Mul(r, r), params.N)), b: wordsOf(params.B)}
	if use.units {
		cv.p.useUnits(use.name)
		cv.n.useUnits(use.name)
	}
	if !standard {
		zeros := generator{h: newHash(h)}
		zeros.setKey()
		cv.first = zeros.pads
	}
	cv.scratch = &sync.Pool{New: func() any { return configs[0].newField(4200) }} // for tables of up to 512 entries
	g := append([]byte{4}, params.Gx.FillBytes(make([]byte, cv.size))...)
	g = append(g, params.Gy.FillBytes(make([]byte, cv.size))...)
	newShape := func(d dimensions, secret, once bool) *shape {
		s := &shape{columns: d.columns, teeth: (cv.bits + d.columns - 1) / d.columns, count: d.count, secret: secret, once: once}
		o := new(big.Int).Lsh(big.NewInt(1), uint(s.columns*s.teeth))
		s.offset = wordsOf(o.Rsh(o.Sub(o, params.N), 1))
		s.started = wordsOf(o.Sub(o, new(big.Int).Lsh(big.NewInt(1), uint(s.columns))))
		// Trees take up to room elements, a table in another layout twice its entries, and one for a point seen once 336.
		// TestWeights fails if a shape takes more.
		room := func(columns, rows int) int { return 9*columns*rows/2 + 4*columns + 56 }
		capacity := max(room(s.columns, s.count), 2<<((s.teeth-1)/s.count)+2)
		switch {
		case once && secret:
			capacity = 336
		case once: // with the columns of G
			capacity = max(336, 2*s.columns+room(dims.public.columns, dims.public.count)+16)
		case !secret: // of two combs
			capacity = max(capacity, room(s.columns, 2*s.count))
		}
		newField := use.newField
		if !once && use.public != nil {
			if newField = use.public; secret {
				newField = use.secret
			}
		}
		s.work.New = func() any {
			w := &work{field: newField(capacity), generator: generator{h: newHash(h)}}
			if secret && !once { // it signs
				w.placeHash(h)
			}
			if n := 1 << (s.teeth - 1); once {
				t := w.table(nil, vec{0, n}, vec{n, n}, order(s.teeth), secret)
				w.once = comb{shape: s, tables: [][]uint64{t}, entry: len(t) / n}
			}
			return w
		}
		s.base = sync.OnceValue(func() *comb { return cv.newComb(s, g, nil) })
		return s
	}
	cv.public, cv.secret = newShape(dims.public, false, false), newShape(dims.secret, true, false)
	once := dimensions{(cv.bits + 5) / 6, 1}
	cv.publicOnce, cv.secretOnce = newShape(once, false, true), newShape(once, true, true)
	return cv
}

func curveOf(c elliptic.Curve) (*curve, error) {
	switch c {
	case elliptic.P384():
		return p384(), nil
	case elliptic.P521():
		return p521(), nil
	}
	return nil, errCurve
}

var errCurve = errors.New("fastp: the curve must be elliptic.P384() or elliptic.P521()")

// digest returns ECDSA's integer for a digest, modulo n: its leftmost bits, as many as n has.
func (c *curve) digest(digest []byte) (e words) {
	return c.n.reduce(c.leftmost(&e, digest))
}

// leftmost is bits2int of RFC 6979.
func (c *curve) leftmost(e *words, b []byte) *words {
	b = b[:min(len(b), c.size)]
	e.setBytes(b)
	if excess := 8*len(b) - c.bits; excess > 0 {
		e.shiftRight(excess)
	}
	return e
}

// secretly runs first and then f with DIT set on arm64, and clears the stack and the registers that they used. Calls
// must not nest.
//
// Once f starts, the goroutine is not stopped until all is cleared: a dump of stopped goroutines prints
// words of their stacks, which could be secret. So all that can wait belongs in first, or before the call:
// random bytes, pools, the base point's tables, crypto/ecdsa. So does at least one allocation a call: only
// outside f can it start a collection or take up a request to stop that came during an earlier f.
func secretly(first, f func()) {
	subtle.WithDataIndependentTiming(func() {
		var around func(bool)
		wipeNear() // the frame of unpin
		erasing(func() {
			first()
			around = pin()
			f()
		})
		unpin(around)
	})
}

// secretly runs first and do under the function secretly, on a workspace from the pool of s. A pool can wait, and so
// belongs outside the pin: the workspace is taken before first and do read a secret, and returned after the stack is
// cleared.
func (s *shape) secretly(first, do func(f *work)) {
	var f *work
	secretly(func() {
		f = s.work.Get().(*work)
		first(f)
	}, func() { do(f) })
	s.work.Put(f)
}

// clearRegisters zeroes the registers that Go code may change, once a file with assembly has replaced it. Copies and
// hashes leave whole secrets in vector registers, which signals save. So it follows them within calls too.
var clearRegisters = func() {}

// standard says whether all work on points is left to the standard library. init in nonce.go can set it too.
var standard = boring || fips140.Enabled()

// Implementation names the code that runs for P-521: "ifma", "avx2", "sve2", "neon" or "go", or "standard" if all work
// on points is left to the standard library.
func Implementation() string {
	if standard {
		return "standard"
	}
	return configs521[len(configs521)-1].name
}

// PublicKey is a key with per-key tables, for many signatures. It is safe for concurrent use.
//
// It holds up to 455 KB of tables, which take as long to make as tens of calls of [VerifyASN1] or [VerifyRaw]. These
// functions suit keys that are seen once or that a peer chooses.
type PublicKey struct {
	c     *curve
	q     []byte // SEC 1
	shape *shape
	comb  *comb // nil if standard, or if the key is seen once
}

// NewPublicKey prepares key, which has to be a point of P-384 or P-521.
func NewPublicKey(key *ecdsa.PublicKey) (*PublicKey, error) {
	c, err := curveOf(key.Curve)
	if err != nil {
		return nil, err
	}
	return c.newPublicKey(key, c.public)
}

// VerifyASN1 is [ecdsa.VerifyASN1], which it calls for other curves. On its own curves it refuses an empty digest.
func VerifyASN1(key *ecdsa.PublicKey, digest, signature []byte) bool {
	c, err := curveOf(key.Curve)
	if err != nil {
		return ecdsa.VerifyASN1(key, digest, signature)
	}
	return VerifyRaw(key, digest, raw(c.size, signature))
}

// VerifyRaw verifies one signature under a key that is not kept, as the method of [PublicKey] does. It refuses other
// curves.
func VerifyRaw(key *ecdsa.PublicKey, digest, signature []byte) bool {
	c, err := curveOf(key.Curve)
	if err != nil || len(signature) != 2*c.size {
		return false
	}
	k, err := c.newPublicKey(key, c.publicOnce)
	return err == nil && k.VerifyRaw(digest, signature)
}

// VerifyBytes is [VerifyRaw] for a key in the uncompressed form of SEC 1. It spares the passage through crypto/ecdsa,
// and refuses points that are not on the curve.
func VerifyBytes(curve elliptic.Curve, key, digest, signature []byte) bool {
	c, err := curveOf(curve)
	return err == nil && (&PublicKey{c: c, q: key, shape: c.publicOnce}).VerifyRaw(digest, signature)
}

func (c *curve) newPublicKey(key *ecdsa.PublicKey, s *shape) (*PublicKey, error) {
	q, err := key.Bytes() // refuses points that are not on the curve
	if err != nil {
		return nil, err
	}
	k := &PublicKey{c: c, q: q, shape: s}
	if !s.once && !standard {
		k.comb = c.newComb(s, q, nil)
	}
	return k, nil
}

// VerifyASN1 is VerifyRaw for a signature in ASN.1 DER.
func (k *PublicKey) VerifyASN1(digest, signature []byte) bool {
	return k.VerifyRaw(digest, raw(k.c.size, signature))
}

// VerifyRaw verifies a signature r ‖ s of digest. Its inputs are taken to be public: its time depends on them. The
// holder of the private key can make signatures that are passed on to crypto/ecdsa, and take as long as there.
func (k *PublicKey) VerifyRaw(digest, signature []byte) bool {
	c := k.c
	if len(digest) == 0 || len(signature) != 2*c.size {
		return false
	}
	if standard {
		return k.standardVerify(digest, signature)
	}
	var r, s words
	r.setBytes(signature[:c.size])
	s.setBytes(signature[c.size:])
	if c.n.inRange(&r)&c.n.inRange(&s) == 0 {
		return false
	}
	e := c.digest(digest)
	var w words
	if c.n.units || usePublicDivsteps {
		w = c.n.inversePublicSIMD(&s)
	} else {
		w = c.n.inverse(&s, true)
	}
	u1, u2 := c.n.mul(&e, &w), c.n.mul(&r, &w) // e/2s and r/2s, which the sums double
	g, f := c.public.base(), k.shape.work.Get().(*work)
	defer k.shape.work.Put(f)
	var x, t, z vec
	if k.shape.once {
		u1.add(&u1, &g.offset)
		u2.add(&u2, &k.shape.started)
		if !c.seen(f, k.q, &words{1}) {
			return false
		}
		x, t, z = sumOnce(f, side{&f.once, &u2}, side{g, &u1})
	} else {
		u1.add(&u1, &g.started)
		u2.add(&u2, &g.offset)
		x, t, z = sum(f, side{g, &u1}, side{k.comb, &u2})
	}
	if zz := f.get(z.at); zz.isZero() == 1 {
		// Inconclusive (chapter 8). Only someone who knows the private key can get here.
		return k.standardVerify(digest, signature)
	}
	// Compare the x-coordinate with r, and with r + n if that is below p.
	for c.p.inRange(&r) == 1 {
		f.set(t.at, r)
		f.mul(t, t, z.elem(0))
		if f.get(t.at) == f.get(x.at) {
			return true
		}
		r.add(&r, &c.n.m)
	}
	return false
}

func (k *PublicKey) standardVerify(digest, signature []byte) bool {
	r, s := new(big.Int).SetBytes(signature[:k.c.size]), new(big.Int).SetBytes(signature[k.c.size:])
	key, err := ecdsa.ParseUncompressedPublicKey(k.c.Curve, k.q)
	return err == nil && ecdsa.Verify(key, digest, r, s)
}

// PrivateKey is a key for signing and for ECDH. It implements [crypto.Signer], and is safe for concurrent use.
type PrivateKey struct {
	c *curve // first, where checks for nil load from (secrets.go)
	// The scalar, and R times it modulo n. Granite Rapids' prefetcher can take a plain word for an address, but no limb.
	x, d     limbs
	q        []byte // the public point, once made
	key      *ecdsa.PublicKey
	made     [2]sync.Once // q and key
	standard *ecdsa.PrivateKey
	dh       func() (*ecdh.PrivateKey, error) // if standard
}

// NewPrivateKey copies the scalar of key, on P-384 or P-521. The public key has to be a point of the curve, and is not
// kept. Reading passes through math/big, whose time follows the length of the scalar; [ParsePrivateKey] does not.
func NewPrivateKey(key *ecdsa.PrivateKey) (*PrivateKey, error) {
	c, err := curveOf(key.Curve)
	if err != nil {
		return nil, err
	}
	if _, err := key.PublicKey.Bytes(); err != nil { // refuses points that are not on the curve
		return nil, err
	}
	d := make([]byte, c.size)
	defer clear(d)
	secretly(func() {
		if key.D.Sign() > 0 && key.D.BitLen() <= c.bits { //nolint:SA1019 // D is only read
			key.D.FillBytes(d) //nolint:SA1019
		}
	}, func() {})
	return c.parsePrivateKey(d) // refuses the zeros that other scalars leave
}

// ParsePrivateKey copies the scalar d, in the form of the Bytes methods of private keys here, in crypto/ecdsa and in
// crypto/ecdh.
func ParsePrivateKey(curve elliptic.Curve, d []byte) (*PrivateKey, error) {
	c, err := curveOf(curve)
	if err != nil {
		return nil, err
	}
	return c.parsePrivateKey(d)
}

func (c *curve) parsePrivateKey(d []byte) (k *PrivateKey, err error) {
	secretly(func() {
		k = &PrivateKey{c: c}
		if standard {
			err = k.parseStandard(d) // takes the same range
		}
	}, func() {
		if len(d) != c.size || !k.set(d) {
			k, err = nil, errors.New("fastp: invalid private key")
		}
	})
	return k, err
}

// set takes the scalar d if it lies in [1, n − 1].
func (k *PrivateKey) set(d []byte) bool {
	var x words
	if k.c.n.inRange(x.setBytes(d)) == 0 {
		return false
	}
	k.x.setWords(&x)
	clearRegisters()
	x = k.c.n.mul(&x, &k.c.rr)
	k.d.setWords(&x)
	return true
}

// scalar writes the scalar to b and returns b.
func (k *PrivateKey) scalar(b []byte) []byte {
	var x words
	x.setLimbs(&k.x).fillBytes(b)
	clear(x[:])
	return b
}

// Sign is SignRaw with a result in ASN.1 DER. It does not read its first argument. If that is nil, the signature is the
// deterministic one of [ecdsa.PrivateKey.Sign]. Unless the hash function is SHA-384 on P-384 or SHA-512 on P-521, that
// method makes it, after the key has been parsed again, so the call takes longer than there. The rare error of SignRaw
// recurs at every try of a deterministic signature that is made here.
func (k *PrivateKey) Sign(random io.Reader, digest []byte, opts crypto.SignerOpts) (der []byte, err error) {
	if opts != nil && opts.HashFunc() == 0 {
		return nil, errors.New("fastp: Sign takes a digest, and opts has to name its hash function")
	}
	if opts != nil && opts.HashFunc().Size() != len(digest) {
		return nil, errors.New("fastp: the digest does not have the size of the hash function")
	}
	var rs []byte
	switch {
	case random != nil:
		rs, err = k.SignRaw(digest)
	case k.standard != nil:
		return k.signStandard(digest, opts)
	case opts != nil && opts.HashFunc() == k.c.hash:
		rs, err = k.sign(digest, 0)
	default:
		secretly(func() {
			defer letGo(hold())
			var key *ecdsa.PrivateKey
			d := k.scalar(make([]byte, k.c.size))
			defer clear(d)
			if key, err = ecdsa.ParseRawPrivateKey(k.c.Curve, d); err == nil {
				der, err = key.Sign(nil, digest, opts)
			}
		}, func() {})
		return der, err
	}
	if err != nil {
		return nil, err
	}
	return toDER(rs), nil
}

// SignRaw returns a signature r ‖ s of digest. The nonce comes from the key, the digest and 32 bytes of crypto/rand, by
// RFC 6979, section 3.6, with SHA-384 on P-384 and SHA-512 on P-521. Where that takes a second candidate, less than once
// in 2^190 calls, it returns an error, and another call will do.
func (k *PrivateKey) SignRaw(digest []byte) (signature []byte, err error) {
	if len(digest) == 0 {
		return nil, errors.New("fastp: the digest is empty")
	}
	if k.standard != nil {
		return k.signRawStandard(digest)
	}
	return k.sign(digest, 32)
}

// sign draws n random bytes into the place where nonce wants them, and which it clears.
func (k *PrivateKey) sign(digest []byte, n int) (signature []byte, err error) {
	g, e, room := k.c.secret.base(), k.c.digest(digest), make([]byte, 2*k.c.size)
	var random []byte
	k.c.secret.secretly(func(f *work) {
		if random = f.data[k.c.start()+1+2*k.c.size:][:n]; n > 0 {
			rand.Read(random)
		}
	}, func(f *work) {
		var nonce words
		f.nonce(&nonce, k, &e, random)
		clearRegisters()
		signature, err = k.signWith(f, g, &nonce, &e, room)
	})
	return signature, err
}

// signWith fills signature and returns it; g is the base point's comb. It fails if the nonce is out of range or r or s is
// zero, which happens less than once in 2^190 calls. A zero denominator in sum, which is excluded, would give r = 0.
//
// mul divides by R, and inverse(x) is R/2x. So half = k/2, which multiple doubles, mul(r, R·d) = r·d, inverse(half) = R/k,
// and the last product is (e + r·d)/k.
func (k *PrivateKey) signWith(f *work, g *comb, nonce, e *words, signature []byte) ([]byte, error) {
	c := k.c
	if c.n.inRange(nonce) == 0 {
		return nil, errors.New("fastp: signing failed: the nonce is out of range")
	}
	half := c.n.mul(nonce, &c.half)
	wipeNear()
	x, _ := c.multiple(f, g, &half, nil, false)
	r := c.n.reduce(&x)
	var d words
	s := c.n.mul(&r, d.setLimbs(&k.d))
	clear(d[:]) // as x in times
	s.add(&s, e)
	s, inv := c.n.reduce(&s), c.n.inverse(&half, false)
	clear(half[:]) // as x in times
	s = c.n.mul(&s, &inv)
	if r.isZero()|s.isZero() == 1 {
		return nil, errors.New("fastp: signing failed: r or s is zero")
	}
	r.fillBytes(signature[:c.size])
	s.fillBytes(signature[c.size:])
	return signature, nil
}
