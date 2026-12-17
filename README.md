# Divisor Sum v3 — sigma(n) for 128 big numbers

[![Rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/banggipalok-coder/divisor-sum-v3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![Reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/banggipalok-coder/divisor-sum-v3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![Last commit](https://img.shields.io/github/last-commit/banggipalok-coder/divisor-sum-v3)](https://github.com/banggipalok-coder/divisor-sum-v3)

Entry for the make.fun bounty
[128 Big Numbers Divisor Sum — Fastest](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063):
compute `sigma(n)` (sum of all positive divisors) for up to 128 integers
with `2 <= X < 2^62`, as fast as possible, in pure Python (standard library
only, strictly serial — no fork/multiprocessing).

## Method

All factoring works on **packs of 6 remainders** sharing one packed modulus
`M = product of the pack`, so a single big-integer operation advances six
numbers at once (the iteration modulo `M` projects onto each component):

1. **Small-prime strip** — one `gcd(n, primorial)` against the product of
   all primes `<= 1000`, extracting multiplicities only for primes dividing
   that gcd.
2. **Deterministic Miller-Rabin** for `< 2^64` with the 7 known bases
   `(2, 325, 9375, 28178, 450775, 9780504, 1795265022)`.
3. **Exact perfect-power detection** over prime exponents, verified with
   integer `pow()` (squares via `isqrt`).
4. **Packed Pollard p-1** — stage 1 with `B1 = 5000` as a single
   `pow(2, E1, M)` per pack; stage 2 BSGS up to `B2 = 200000` on the first
   factoring round only (baby steps `a^j`, giant steps `a^(iS)`, batch-gcd
   product of `giant - baby[j]` over the primes `q = iS - j`).
5. **Packed Brent rho** — pack-6, batch gcd 128, step-by-step batch replay
   for remainders captured whole, seed `M % 1000 + 2`, restart cap
   `r > 2^17` with rotating `c in (1, 3, 5, 7, 11)` and a fresh `y`, plus a
   per-number Brent fallback. Components split mid-run are extracted and
   the run continues on the reduced modulus.

`sigma` is computed from the full factorisation with multiplicities;
duplicate inputs are factored once.

## I/O

- If `/input/*.in` files exist, each is solved into `/output/<id>.out`.
- Otherwise stdin is read and stdout written.
- Input format: first integer `N`, then `N` integers. Paths are absolute
  (cwd-independent); an unreadable `/input` falls back to stdin.

## Benchmark (honest numbers)

Suite: 128 numbers with known construction factorisations — 32 balanced
31-bit semiprimes, 32 primes near `2^62`, 32 products of three primes
(21/21/20-bit), 32 squares of 31-bit primes (`tests/suite128.in`, expected
sigma derived from the construction factorisations in `tests/suite128.json`).

Method: `taskset -c 0` (single core), child CPU time from `rusage` of
children (user+system, includes interpreter startup), best of 5.
Machine: shared vCPU VM, CPython 3.12.3.

| Trial | Child CPU (s) | Wall (s) |
|------:|--------------:|---------:|
| 1 | 0.3620 | 0.3626 |
| 2 | 0.3597 | 0.3653 |
| 3 | 0.3630 | 0.3635 |
| 4 | 0.3602 | 0.3608 |
| 5 | 0.3598 | 0.3603 |

- **Best-of-5 child CPU: 0.3597 s** — the 0.32 s target is **not met** on
  this machine under this measurement (child CPU includes ~0.045 s of
  interpreter startup and module initialisation).
- Pure in-process solve time (same suite, `process_time`, best of 5):
  **0.3135 s**.
- Previously measured references on an equivalent suite: v1 serial 0.377 s,
  v2 serial 0.513 s. v3 (0.3597 s child CPU) beats both but misses the
  0.32 s target; the remaining cost is dominated by packed Brent iterations
  on the hardest semiprimes and the single stage-1 `pow()` per pack.

Correctness: suite128 128/128, robustness suite 19/19 (semiprimes with
`p-1 = 2 * prime ~2^30`, `p-1` 5000-smooth semiprimes, `p^3`/`p^5` prime
powers, primes near `2^62`, `2^62 - 2`, `n = 1`), edge cases (duplicates,
`n = 1`), brute-force check for `n = 1..300`, file-mode `/input` → `/output`
check, and a read-only run as user `nobody` — all pass. Reproduce with:

```sh
python3 tests/generate_suite.py   # deterministic, seed 20261217
python3 tests/benchmark.py        # correctness + best-of-5 CPU timing
```

## License

MIT — see [LICENSE](LICENSE).
