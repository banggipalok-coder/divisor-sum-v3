#!/usr/bin/env python3
"""Generate test suites with known construction factorisations.

Suite 128 (benchmark):
  - 32 balanced semiprimes, both factors 31-bit
  - 32 primes near 2^62
  - 32 products of three primes (21/21/20-bit)
  - 32 squares of 31-bit primes

Robustness suite:
  - semiprimes with a factor p where p-1 = 2 * prime (~2^30)
  - semiprimes with a ~2^31 factor whose p-1 is 5000-smooth
  - prime powers p^3 and p^5
  - primes near 2^62, 2^62 - 2, and n = 1

Every expected sigma is computed from the construction factorisation
and cross-checked against the constructed n. Deterministic seed.
"""

import json
import math
import os
import random
import sys

SEED = 20261217
HERE = os.path.dirname(os.path.abspath(__file__))
LIMIT = 1 << 62

MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def random_prime(rng, bits):
    lo = 1 << (bits - 1)
    hi = 1 << bits
    while True:
        cand = rng.randrange(lo, hi) | 1
        while cand < hi:
            if is_prime(cand):
                return cand
            cand += 2


def prime_near(rng, hi, span_bits=41):
    lo = hi - (1 << span_bits)
    while True:
        cand = rng.randrange(lo, hi) | 1
        while cand < hi:
            if is_prime(cand):
                return cand
            cand += 2


def sigma_from_factors(factors):
    """factors: list of (p, e)."""
    result = 1
    for p, e in factors:
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def make_entry(category, factors):
    n = 1
    for p, e in factors:
        assert is_prime(p), (category, p)
        n *= pow(p, e)
    assert 1 <= n < LIMIT, (category, n)
    return {
        "category": category,
        "n": n,
        "factors": [[p, e] for p, e in factors],
        "sigma": sigma_from_factors(factors),
    }


def gen_suite128(rng):
    entries = []
    for _ in range(32):
        p = random_prime(rng, 31)
        q = random_prime(rng, 31)
        while q == p:
            q = random_prime(rng, 31)
        entries.append(make_entry("semiprime31", [(p, 1), (q, 1)]))
    for _ in range(32):
        p = prime_near(rng, LIMIT)
        entries.append(make_entry("prime62", [(p, 1)]))
    for _ in range(32):
        p = random_prime(rng, 21)
        q = random_prime(rng, 21)
        r = random_prime(rng, 20)
        while len({p, q, r}) < 3:
            q = random_prime(rng, 21)
            r = random_prime(rng, 20)
        entries.append(make_entry("triple21", [(p, 1), (q, 1), (r, 1)]))
    for _ in range(32):
        p = random_prime(rng, 31)
        entries.append(make_entry("square31", [(p, 2)]))
    rng.shuffle(entries)
    return entries


def gen_robustness(rng):
    entries = []
    # Semiprime: p - 1 = 2 * r with r prime ~2^30 (r in [2^30, 2^31)),
    # so p is 32-bit; partner q 30-bit keeps the product < 2^62.
    made = 0
    while made < 4:
        r = random_prime(rng, 31)
        p = 2 * r + 1
        if p >= (1 << 32) or not is_prime(p):
            continue
        q = random_prime(rng, 30)
        entries.append(make_entry("semiprime_pm1_2prime", [(p, 1), (q, 1)]))
        made += 1
    # Semiprime: p ~2^31 with p-1 built from small prime powers only
    # (5000-smooth, in fact 13-smooth), partner q 31-bit.
    small = [2, 3, 5, 7, 11, 13]
    made = 0
    while made < 4:
        m = 2
        while m < (1 << 30):
            m *= rng.choice(small)
        if m >= (1 << 31):
            continue
        p = m + 1
        if p.bit_length() != 31 or not is_prime(p):
            continue
        # Confirm p-1 is 5000-smooth.
        rest = p - 1
        for sp in range(2, 5001):
            while rest % sp == 0:
                rest //= sp
        assert rest == 1
        q = random_prime(rng, 31)
        if q == p:
            continue
        entries.append(make_entry("semiprime_pm1_smooth", [(p, 1), (q, 1)]))
        made += 1
    # Prime powers.
    for _ in range(3):
        p = random_prime(rng, 20)
        entries.append(make_entry("prime_power3", [(p, 3)]))
    for _ in range(3):
        p = random_prime(rng, 12)
        entries.append(make_entry("prime_power5", [(p, 5)]))
    # Primes near 2^62.
    for _ in range(3):
        p = prime_near(rng, LIMIT)
        entries.append(make_entry("prime62", [(p, 1)]))
    # 2^62 - 2 = 2 * (2^61 - 1); 2^61 - 1 is prime (Mersenne).
    mersenne = (1 << 61) - 1
    assert is_prime(mersenne)
    entries.append(make_entry("two62_minus_2", [(2, 1), (mersenne, 1)]))
    # n = 1 (sigma = 1 by convention: empty product).
    entries.append({"category": "one", "n": 1, "factors": [], "sigma": 1})
    return entries


def write_suite(entries, stem):
    in_path = os.path.join(HERE, stem + ".in")
    exp_path = os.path.join(HERE, stem + ".expected")
    json_path = os.path.join(HERE, stem + ".json")
    with open(in_path, "w", encoding="utf-8") as fh:
        fh.write(str(len(entries)) + "\n")
        for e in entries:
            fh.write(str(e["n"]) + "\n")
    with open(exp_path, "w", encoding="utf-8") as fh:
        for e in entries:
            fh.write(str(e["sigma"]) + "\n")
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(entries, fh, indent=1)
    print(f"{stem}: {len(entries)} numbers -> {in_path}")


def main():
    rng = random.Random(SEED)
    suite = gen_suite128(rng)
    # Cross-check every entry against its construction factorisation.
    for e in suite:
        rebuilt = 1
        for p, exp in e["factors"]:
            rebuilt *= pow(p, exp)
        assert rebuilt == e["n"]
    write_suite(suite, "suite128")
    robust = gen_robustness(rng)
    for e in robust:
        rebuilt = 1
        for p, exp in e["factors"]:
            rebuilt *= pow(p, exp)
        assert rebuilt == e["n"]
    write_suite(robust, "suite_robust")


if __name__ == "__main__":
    sys.exit(main())
