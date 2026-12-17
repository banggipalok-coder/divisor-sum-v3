#!/usr/bin/env python3
"""Divisor Sum v3: sigma(n) for up to 128 integers with 2 <= X < 2^62.

Pure Python standard library, strictly serial (no fork/multiprocessing).

Method
------
1. Strip small primes <= 1000 with a single gcd against the primorial,
   extracting multiplicities only for primes dividing that gcd.
2. Deterministic Miller-Rabin for < 2^64 (7 known bases).
3. Exact integer perfect-power detection over prime exponents.
4. Packed Pollard p-1 over packs of 6 remainders sharing one modulus
   M = product of the pack:
   - stage 1, B1 = 5000, a single pow() per pack;
   - stage 2, BSGS up to B2 = 200000, first factoring round only.
5. Packed Brent rho over packs of 6 with batch gcd 128, batch replay
   for remainders captured whole, restart cap r > 2^17 with rotating
   c in (1, 3, 5, 7, 11) and a fresh y, plus a per-number fallback.

sigma is computed from the full factorisation with multiplicities.
Duplicate inputs are factored once.

I/O
---
If /input/*.in files exist, each is solved into /output/<id>.out.
Otherwise stdin is read and stdout written. Input format: first
integer N, then N integers. Paths are absolute (cwd-independent).
"""

import gc
import itertools
import math
import os
import sys
from collections import Counter

# Short-lived solver process with no reference cycles to collect;
# disabling cyclic GC avoids collection pauses during factoring.
gc.disable()

# ---------------------------------------------------------------- sieve

def _sieve(limit):
    """Odd-only sieve; returns all primes <= limit."""
    half = (limit + 1) // 2
    bs = bytearray(b"\x01") * half
    bs[0] = 0
    for i in range(3, int(limit ** 0.5) + 1, 2):
        if bs[i // 2]:
            start = i * i // 2
            bs[start:half:i] = b"\x00" * ((half - 1 - start) // i + 1)
    return [2] + list(itertools.compress(range(3, limit + 1, 2), bs[1:]))


B1 = 5000
B2 = 200000
PACK_SIZE = 6
BATCH = 128
BSGS_S = 448
C_CYCLE = (1, 3, 5, 7, 11)
R_CAP = 1 << 17

_PRIMES_200K = _sieve(B2)
SMALL_PRIMES = [p for p in _PRIMES_200K if p <= 1000]
PRIMORIAL = math.prod(SMALL_PRIMES)

# Stage-1 exponent: product of p^floor(log_p B1) over primes p <= B1.
def _prime_power(p):
    q = p
    while q * p <= B1:
        q *= p
    return q


E1 = math.prod(_prime_power(p) for p in _PRIMES_200K if p <= B1)

# Stage-2 BSGS groups: prime q in (B1, B2] written as q = i*S - j.
_group_lists = [[] for _ in range(B2 // BSGS_S + 2)]
for _q in _PRIMES_200K:
    if _q > B1:
        _i = (_q + BSGS_S - 1) // BSGS_S
        _group_lists[_i].append(_i * BSGS_S - _q)
STAGE2_GROUPS = [(i, js) for i, js in enumerate(_group_lists) if js]

# ------------------------------------------------------------ primality

MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = 0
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


# ---------------------------------------------------------- perfect power

_PRIME_EXPONENTS = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43,
                    47, 53, 59, 61)


def perfect_power(n):
    """Return (root, e) with root**e == n and e prime, or None.

    Exact: candidate roots are verified with integer pow().
    """
    if n < 4:
        return None
    r = math.isqrt(n)
    if r * r == n:
        return (r, 2)
    for e in _PRIME_EXPONENTS[1:]:
        if (1 << e) > n:
            break
        root = int(round(n ** (1.0 / e)))
        if root < 2:
            continue
        p = pow(root, e)
        while p > n:
            root -= 1
            p = pow(root, e)
        while True:
            p_next = pow(root + 1, e)
            if p_next > n:
                break
            root += 1
            p = p_next
        if p == n:
            return (root, e)
    return None


# -------------------------------------------------------- small stripping

def strip_small_primes(n):
    """One primorial gcd; returns (Counter of small factors, remainder)."""
    counts = Counter()
    if n <= 1:
        return counts, n
    g = math.gcd(n, PRIMORIAL)
    if g == 1:
        return counts, n
    rest = g
    for p in SMALL_PRIMES:
        if rest == 1:
            break
        if rest % p == 0:
            while n % p == 0:
                counts[p] += 1
                n //= p
            rest //= p
    return counts, n


# ----------------------------------------------------- packed Pollard p-1

def pminus1_packed(pack, first_round):
    """Packed Pollard p-1. pack: list of composite remainders.

    Returns {pack_index: nontrivial_factor} for components split here.
    Components whose gcd comes back whole are left to Brent rho.
    """
    results = {}
    # Cost gate: for packs whose remainders are all below 2^44 (the
    # proper-divisor remainders of later rounds), packed Brent needs
    # only ~2^11 steps, cheaper than one 7211-bit-exponent pow().
    # First-round packs are all far above this gate.
    if max(pack) < (1 << 44):
        return results
    modulus = 1
    for n in pack:
        modulus *= n
    # Stage 1: one pow() for the whole pack.
    a = pow(2, E1, modulus)
    active = []
    for idx, n in enumerate(pack):
        g = math.gcd(a - 1, n)
        if g == 1:
            active.append((idx, n))
        elif g == n:
            pass  # captured whole at stage 1 -> Brent
        else:
            results[idx] = g
    if not first_round or not active:
        return results

    # Stage 2 (first round only): BSGS up to B2.
    # Detect a1^q == 1 (mod p) for prime q in (B1, B2], q = i*S - j,
    # i.e. giant a1^(i*S) == baby a1^j (mod p).
    items = active
    modulus = 1
    for _, n in items:
        modulus *= n
    a1 = a % modulus
    baby = [1] * BSGS_S
    for j in range(1, BSGS_S):
        baby[j] = (baby[j - 1] * a1) % modulus
    a_step = (baby[BSGS_S - 1] * a1) % modulus  # a1^S
    giant = 1
    current_i = 0
    gcd = math.gcd
    for i, js in STAGE2_GROUPS:
        if not items:
            break
        while current_i < i:
            giant = (giant * a_step) % modulus
            current_i += 1
        # Batch product of (giant - baby[j]) over this group.
        prod = 1
        for j in js:
            prod = prod * (giant - baby[j]) % modulus
        if gcd(prod, modulus) == 1:
            continue
        # Replay this group per component. The group product's gcd
        # against each component first tells us which components this
        # group can possibly split, so untouched components skip the
        # per-j replay entirely.
        remaining = []
        for idx, n in items:
            if gcd(prod, n) == 1:
                remaining.append((idx, n))
                continue
            found = None
            captured = False
            for j in js:
                g = math.gcd(giant - baby[j], n)
                if g == 1:
                    continue
                if g == n:
                    captured = True
                else:
                    found = g
                break
            if found is not None:
                results[idx] = found
            elif captured:
                pass  # captured whole -> Brent
            else:
                remaining.append((idx, n))
        items = remaining
        if items:
            modulus = 1
            for _, n in items:
                modulus *= n
            baby = [b % modulus for b in baby]
            giant %= modulus
            a_step %= modulus
    return results


# ------------------------------------------------------------ Brent rho

def brent_single(n):
    """Per-number Brent rho fallback. Returns a nontrivial factor."""
    if n % 2 == 0:
        return 2
    gcd = math.gcd
    seed = n % 1000 + 2
    restart = 0
    while True:
        c = C_CYCLE[restart % len(C_CYCLE)]
        y = (seed + restart * 7919) % n
        if y < 2:
            y += 2
        r = 1
        g = 1
        x = y
        ys = y
        restart_needed = False
        while g == 1:
            x = y
            # Advance loop, unrolled by 4 (same iterates, less loop
            # overhead per step).
            left = r
            while left >= 4:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                left -= 4
            while left:
                y = (y * y + c) % n
                left -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                batch = min(BATCH, r - k)
                prod = 1
                left = batch
                while left >= 4:
                    y = (y * y + c) % n
                    prod = prod * (x - y) % n
                    y = (y * y + c) % n
                    prod = prod * (x - y) % n
                    y = (y * y + c) % n
                    prod = prod * (x - y) % n
                    y = (y * y + c) % n
                    prod = prod * (x - y) % n
                    left -= 4
                while left:
                    y = (y * y + c) % n
                    prod = prod * (x - y) % n
                    left -= 1
                g = gcd(prod, n)
                k += batch
                if g == n:
                    # Replay the batch step by step.
                    y = ys
                    g = 1
                    for _ in range(batch):
                        y = (y * y + c) % n
                        g = math.gcd(x - y, n)
                        if g > 1:
                            break
                    if g == n or g == 1:
                        restart_needed = True  # captured whole / stuck
                        g = 0
                        break
            if restart_needed:
                break
            if g > 1:
                return g
            r <<= 1
            if r > R_CAP:
                restart_needed = True
                break
        restart += 1


def brent_packed(pack):
    """Packed Brent rho over a pack of composite remainders.

    One shared modulus M = product of the pack; the iteration modulo M
    projects onto the per-component iterations, so components can be
    extracted mid-run and the run continues on the reduced modulus.
    Returns {pack_index: nontrivial_factor} covering every component.
    """
    results = {}
    gcd = math.gcd
    items = list(enumerate(pack))  # (pack_index, n)
    if not items:
        return results
    modulus = 1
    for _, n in items:
        modulus *= n
    seed = modulus % 1000 + 2
    restart = 0

    def replay_batch(ys, x, batch, c, modulus, items):
        """Step-by-step replay; returns (modulus, items, x, ys_proj).

        Extracts proper factors; remainders captured whole are sent to
        the per-number fallback.
        """
        y = ys
        for _ in range(batch):
            if not items:
                break
            y = (y * y + c) % modulus
            gg = gcd(x - y, modulus)
            if gg == 1:
                continue
            remaining = []
            captured = []
            for idx, n in items:
                gk = gcd(gg, n)
                if gk == 1:
                    remaining.append((idx, n))
                elif gk == n:
                    captured.append((idx, n))
                else:
                    results[idx] = gk
            for idx, n in captured:
                results[idx] = brent_single(n)
            items = remaining
            if items:
                modulus = 1
                for _, n in items:
                    modulus *= n
                x %= modulus
                y %= modulus
        return modulus, items, x, y

    while items:
        c = C_CYCLE[restart % len(C_CYCLE)]
        y = (seed + restart * 7919) % modulus
        if y < 2:
            y += 2
        r = 1
        g = 1
        x = y
        capped = False
        while g == 1 and items:
            x = y
            # Advance loop, unrolled by 8 (same iterates, less loop
            # overhead per step).
            left = r
            while left >= 8:
                y = (y * y + c) % modulus
                y = (y * y + c) % modulus
                y = (y * y + c) % modulus
                y = (y * y + c) % modulus
                y = (y * y + c) % modulus
                y = (y * y + c) % modulus
                y = (y * y + c) % modulus
                y = (y * y + c) % modulus
                left -= 8
            while left:
                y = (y * y + c) % modulus
                left -= 1
            k = 0
            while k < r and g == 1 and items:
                ys = y
                batch = min(BATCH, r - k)
                prod = 1
                left = batch
                while left >= 8:
                    y = (y * y + c) % modulus
                    prod = prod * (x - y) % modulus
                    y = (y * y + c) % modulus
                    prod = prod * (x - y) % modulus
                    y = (y * y + c) % modulus
                    prod = prod * (x - y) % modulus
                    y = (y * y + c) % modulus
                    prod = prod * (x - y) % modulus
                    y = (y * y + c) % modulus
                    prod = prod * (x - y) % modulus
                    y = (y * y + c) % modulus
                    prod = prod * (x - y) % modulus
                    y = (y * y + c) % modulus
                    prod = prod * (x - y) % modulus
                    y = (y * y + c) % modulus
                    prod = prod * (x - y) % modulus
                    left -= 8
                while left:
                    y = (y * y + c) % modulus
                    prod = prod * (x - y) % modulus
                    left -= 1
                g = gcd(prod, modulus)
                k += batch
                if g > 1:
                    per = [gcd(g, n) for _, n in items]
                    if any(gk == n for gk, (_, n) in zip(per, items)):
                        # Some remainder may be captured whole (or the
                        # batch product split it across steps): replay.
                        # The replay walks every batch step under the
                        # shrinking modulus, so its final y is the
                        # batch-end value projected onto what remains.
                        modulus, items, x, y = replay_batch(
                            ys, x, batch, c, modulus, items)
                    else:
                        remaining = []
                        for (idx, n), gk in zip(items, per):
                            if gk == 1:
                                remaining.append((idx, n))
                            else:
                                results[idx] = gk
                        items = remaining
                        if items:
                            modulus = 1
                            for _, n in items:
                                modulus *= n
                            x %= modulus
                            y %= modulus
                    g = 1
            if not items:
                break
            r <<= 1
            if r > R_CAP:
                capped = True
                break
        if capped:
            restart += 1
            seed = modulus % 1000 + 2
    return results


# ------------------------------------------------------------ factorising

def factorize_unique(values):
    """Factor each distinct value; returns a list of Counters."""
    counters = [Counter() for _ in values]
    pending = []

    def classify(value, mult, origin, already_stripped=False):
        # Factors of a primorial-coprime remainder are themselves
        # primorial-coprime, so children skip the strip gcd.
        if already_stripped:
            rest = value
        else:
            counts, rest = strip_small_primes(value)
            for p, e in counts.items():
                counters[origin][p] += e * mult
        if rest == 1:
            return
        if is_prime(rest):
            counters[origin][rest] += mult
            return
        pp = perfect_power(rest)
        if pp is not None:
            root, e = pp
            classify(root, mult * e, origin, already_stripped=True)
            return
        pending.append((rest, mult, origin))

    for origin, value in enumerate(values):
        if value > 1:
            classify(value, 1, origin)

    first_round = True
    while pending:
        batch = pending
        pending = []
        factors = {}
        # Packed Pollard p-1.
        for start in range(0, len(batch), PACK_SIZE):
            pack = batch[start:start + PACK_SIZE]
            res = pminus1_packed([v for v, _, _ in pack], first_round)
            for local_idx, f in res.items():
                factors[start + local_idx] = f
        # Packed Brent rho for whatever p-1 did not split.
        remaining = [i for i in range(len(batch)) if i not in factors]
        for start in range(0, len(remaining), PACK_SIZE):
            idxs = remaining[start:start + PACK_SIZE]
            res = brent_packed([batch[i][0] for i in idxs])
            for local_idx, f in res.items():
                factors[idxs[local_idx]] = f
        for i, (value, mult, origin) in enumerate(batch):
            f = factors[i]
            classify(f, mult, origin, already_stripped=True)
            classify(value // f, mult, origin, already_stripped=True)
        first_round = False
    return counters


def sigma_from_counter(counter):
    result = 1
    for p, e in counter.items():
        if e == 1:
            result *= p + 1
        else:
            result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def solve_values(values):
    unique = list(dict.fromkeys(values))
    counters = factorize_unique(unique)
    sigma_map = {}
    for value, counter in zip(unique, counters):
        sigma_map[value] = sigma_from_counter(counter) if value > 1 else 1
    return [sigma_map[v] for v in values]


# --------------------------------------------------------------------- I/O

def parse_input(text):
    ints = [int(tok) for tok in text.split()]
    if not ints:
        return []
    n = ints[0]
    values = ints[1:1 + n]
    if len(values) < n:
        values = ints[1:]
    return values


def main():
    try:
        input_files = sorted(
            os.path.join("/input", name)
            for name in os.listdir("/input")
            if name.endswith(".in"))
    except OSError:
        # No readable /input directory: fall back to stdin mode.
        input_files = []
    if input_files:
        os.makedirs("/output", exist_ok=True)
        for path in input_files:
            with open(path, "r", encoding="utf-8") as fh:
                values = parse_input(fh.read())
            answers = solve_values(values)
            stem = os.path.splitext(os.path.basename(path))[0]
            out_path = os.path.join("/output", stem + ".out")
            with open(out_path, "w", encoding="utf-8") as fh:
                fh.write("\n".join(str(a) for a in answers))
                if answers:
                    fh.write("\n")
    else:
        values = parse_input(sys.stdin.read())
        answers = solve_values(values)
        sys.stdout.write("\n".join(str(a) for a in answers))
        if answers:
            sys.stdout.write("\n")


if __name__ == "__main__":
    main()
