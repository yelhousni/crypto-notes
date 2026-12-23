# Variable-time divsteps experiment

This report records the scalar experiment at commit `985af2e6`. The follow-up [native SIMD inversion experiment](PUBLIC_SIMD_INVERSE.md) changes the verification backend selection and supersedes the native results below. Use that earlier commit to reproduce the original tagged ECDSA measurements.

This Go experiment adapts the public inversion strategy in [libsecp256k1](https://github.com/bitcoin-core/secp256k1/blob/master/src/modinv64_impl.h) to both moduli of P-384 and P-521. It batches 60 ordinary divsteps, skips successive even steps using trailing-zero counts, cancels up to six low bits at once and shrinks the signed GCD operands when their leading limbs become redundant. It reuses the existing radix-2^60 modular cofactor update and preserves the curve's inversion scale, including R/2 for the scalar field.

The experiment is slower than the native SIMD inversion. The `publicdivsteps` build tag enables it in ECDSA verification for experimentation. Signing still uses the existing constant-time inversion. The port has been checked against the existing inversion on randomized inputs, zero, one, two, modulus minus one, powers of two and their negatives modulo each prime. This code has not been incorporated into the Lean proofs.

## Inversion latency

Go 1.26.0, one Go processor, 1,024 pseudorandom inputs per modulus, median of repeated runs. Times are ns/op. Positive percentages denote reduced latency relative to the corresponding baseline.

| CPU | Backend | Curve | Modulus | Baseline | Port | Reduction |
|---|---|---|---|---:|---:|---:|
| Apple M5 | NEON | P-384 | p | 823.5 | 1263 | -53.4% |
| Apple M5 | NEON | P-384 | n | 815.8 | 1271 | -55.8% |
| Apple M5 | NEON | P-521 | p | 1085 | 1781 | -64.1% |
| Apple M5 | NEON | P-521 | n | 1085 | 1802 | -66.1% |
| Apple M5 | pure Go | P-384 | p | 1377 | 1209 | 12.2% |
| Apple M5 | pure Go | P-384 | n | 1390 | 1234 | 11.2% |
| Apple M5 | pure Go | P-521 | p | 1971 | 1743 | 11.6% |
| Apple M5 | pure Go | P-521 | n | 1985 | 1754 | 11.6% |
| AMD EPYC 9R14 | IFMA | P-384 | p | 902.8 | 2514 | -178.5% |
| AMD EPYC 9R14 | IFMA | P-384 | n | 903.4 | 2511 | -177.9% |
| AMD EPYC 9R14 | IFMA | P-521 | p | 1149 | 3698 | -221.8% |
| AMD EPYC 9R14 | IFMA | P-521 | n | 1150 | 3680 | -220.0% |
| AMD EPYC 9R14 | pure Go | P-384 | p | 2660 | 2515 | 5.5% |
| AMD EPYC 9R14 | pure Go | P-384 | n | 2655 | 2513 | 5.3% |
| AMD EPYC 9R14 | pure Go | P-521 | p | 3930 | 3681 | 6.3% |
| AMD EPYC 9R14 | pure Go | P-521 | n | 3928 | 3676 | 6.4% |

## ECDSA verification latency

Median of five runs, µs/op, 256 randomized signatures. The curve's usual native field backend was used for the native rows. The build tag only changes the scalar inversion.

| CPU | Backend | Curve | Baseline | Port |
|---|---|---|---:|---:|
| Apple M5 | Go field | P-384 | 13.377 | 13.013 |
| Apple M5 | words | P-384 | 10.202 | 10.575 |
| Apple M5 | Go field | P-521 | 22.280 | 21.826 |
| Apple M5 | NEON | P-521 | 15.047 | 15.366 |
| AMD EPYC 9R14 | IFMA | P-384 | 9.629 | 11.143 |
| AMD EPYC 9R14 | IFMA | P-521 | 15.542 | 18.268 |

## Reproduction

```sh
go test -run '^TestPublicInverse$' -bench '^BenchmarkPublicInverse$' -benchtime 250ms -count 5 -cpu 1
go test -tags purego -run '^TestPublicInverse$' -bench '^BenchmarkPublicInverse$' -benchtime 250ms -count 5 -cpu 1
go test -tags publicdivsteps -run '^(TestPublicInverse|TestAgainstCryptoECDSA|TestEdges|TestAllocations)$'
go test -run '^$' -bench '^Benchmark$/^P-(384|521)$/./^Verify$' -benchtime 250ms -count 5 -cpu 1
go test -tags publicdivsteps -run '^$' -bench '^Benchmark$/^P-(384|521)$/./^Verify$' -benchtime 250ms -count 5 -cpu 1
```

The native implementations hide the cost of modular cofactor updates behind a regular divstep chain. The scalar port reduces the number of loop iterations and the GCD operand sizes, but has branch-dependent work and sequential multiword updates. The portable timings show a modest benefit from the batching strategy. The SIMD timings favor keeping the original public inversion in the default configuration.
