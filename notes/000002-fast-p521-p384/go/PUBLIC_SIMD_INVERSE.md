# Improving the native public inversion

The Go implementation now selects the optimized public inversion for native SIMD backends in ECDSA verification. The `publicdivsteps` tag also enables the previous scalar batching experiment for portable Go. Signing continues to use the existing fixed-time inversion.

## Implementations

- AArch64: use the period-three divstep rule in the Go NEON inversion, which previously used half-delta. The new loop packs the matrix marker in the same way, computes both candidate values without branches, interleaves each group of five divsteps with three NEON limb updates, and uses 14 limbs on P-384 and 18 on P-521. The public exit tests the full GCD operand for zero. If the pass limit is exhausted before convergence, the existing public inversion supplies the result.
- x86-64 IFMA: skip the pending matrix update when the public divstep loop already returned with g=0. In that case the pending matrix leaves f and d unchanged. Convert the signed cofactor directly to words, negate if f is negative, and add j times the modulus with 32 <= j < 96 to make it divisible by 64. The cofactor bound is |d| < 32m, so the quotient is below 2m and requires at most one final subtraction.
- x86-64 AVX2: skip the redundant update after g=0 and retain the existing final normalization.

The libsecp256k1-style variable-time cancellation was also tested with interleaved NEON updates, as was a packed half-delta variant that skips runs of zero bits. Both were slower than the original NEON implementation. Computing 48-step libsecp256k1-style matrices in Go and using the existing IFMA update reduced the cost of the scalar-only port but was still substantially slower than the native interleaved IFMA inversion. The successful changes retain the regular SIMD schedules.

## Inversion latency

Go 1.26.0, one Go processor, 1,024 pseudorandom inputs per modulus. Median of five runs, ns/op. The benchmark compares the original public inversion directly with the optimized implementation in the same test binary.

| CPU | Curve | Modulus | Original | Optimized | Latency reduction |
|---|---|---|---:|---:|---:|
| Apple M5 | P-384 | p | 822.6 | 739.3 | 10.1% |
| Apple M5 | P-384 | n | 813.8 | 740.7 | 9.0% |
| Apple M5 | P-521 | p | 1091 | 975.0 | 10.6% |
| Apple M5 | P-521 | n | 1087 | 985.2 | 9.4% |
| AMD EPYC 9R14 | P-384 | p | 902.9 | 869.3 | 3.7% |
| AMD EPYC 9R14 | P-384 | n | 902.8 | 870.2 | 3.6% |
| AMD EPYC 9R14 | P-521 | p | 1148 | 1116 | 2.8% |
| AMD EPYC 9R14 | P-521 | n | 1149 | 1116 | 2.9% |

## ECDSA verification latency

Median of seven runs on M5 and five on AWS, with the existing benchmark's 256 randomized signatures. Times in µs/op. The original comparison binary uses the previous public inversion in verification.

| CPU | Curve | Original | Optimized | Latency reduction |
|---|---|---:|---:|---:|
| Apple M5 | P-384 | 10.222 | 10.156 | 0.6% |
| Apple M5 | P-521 | 14.964 | 14.723 | 1.6% |
| AMD EPYC 9R14 | P-384 | 9.566 | 9.617 | -0.5% |
| AMD EPYC 9R14 | P-521 | 15.597 | 15.625 | -0.2% |

The AWS end-to-end results are consistent with benchmark variation at this magnitude. The isolated inversion improvements are reproducible. The Go implementation's existing Lean proofs have not been extended to the new public paths.

## Reproduction

```sh
go test -run '^(TestPublicInverse|TestAgainstCryptoECDSA|TestEdges|TestAllocations)$' -cpu 1
go test -run '^TestPublicInverse$' -bench '^BenchmarkPublicInverse$' -benchtime 250ms -count 5 -cpu 1
go test -run '^$' -bench '^Benchmark$/^P-(384|521)$/./^Verify$' -benchtime 500ms -count 7 -cpu 1
```

For the original verification benchmark, use commit `985af2e6` without the `publicdivsteps` build tag. The correctness tests cover every configured Go backend, with 1,024 randomized inputs and edge cases for each modulus, including powers of two and their negatives. ECDSA verification is additionally checked against the Go standard library.
