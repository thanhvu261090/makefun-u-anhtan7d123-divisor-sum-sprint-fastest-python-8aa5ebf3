#!/usr/bin/env python3
"""Exact divisor-sum sigma(X) for up to 128 integers X <= 2^62 - 1.

Pipeline per number:
  1. One gcd against the primorial of primes < 1000 decides whether any
     small factor exists (C-speed, ~1 us) instead of 168 Python trial
     divisions; only numbers that actually have a small factor pay for
     the trial-division loop that extracts exponents.
  2. Deterministic Miller-Rabin for n < 2^64 with the known 7-base set
     {2, 325, 9375, 28178, 450775, 9780504, 1795265022}.
  3. Perfect-square shortcut via isqrt (covers squares of large primes).
  4. Pollard-Brent rho with batched gcd (batch 128); on failure the
     polynomial constant / start point advance deterministically, so
     inputs where x^2+1 from 2 cycles uselessly still factor, and two
     runs are byte-identical.
  5. sigma from the prime factorization; duplicate inputs are cached.

Stdlib only. Reads the single /input/<id>.in file (MAKEFUN_INPUT_DIR may
override the directory) and writes /output/<id>.out (MAKEFUN_OUTPUT_DIR
may override). Stdin is only a local-testing fallback when no input file
exists; grading closes stdin and always provides the file.
"""

import os
from math import gcd, isqrt, prod

# --- small primes < 1000 (sieve) and their primorial -----------------------
def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            start = i * i
            bs[start:limit + 1:i] = b"\x00" * ((limit - start) // i + 1)
    return [i for i, b in enumerate(bs) if b]


_SMALL_PRIMES = _sieve(1000)
_PRIMORIAL = prod(_SMALL_PRIMES)

# Deterministic Miller-Rabin bases, valid for all n < 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


_PRIME_CACHE = {}


def _is_prime(n):
    """Deterministic for n < 2^64. Caller guarantees n odd, n > 1, and n
    coprime to all primes < 1000 (so no small-factor checks needed).
    Results are cached: factor recursion can revisit the same prime
    (e.g. both halves of a split, or a square root and its cofactor)."""
    cached = _PRIME_CACHE.get(n)
    if cached is not None:
        return cached
    result = _is_prime_uncached(n)
    _PRIME_CACHE[n] = result
    return result


def _is_prime_uncached(n):
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n-1
    d >>= s
    nm1 = n - 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _pollard_brent(n):
    """Return a nontrivial factor of composite odd n.

    Deterministic retry ladder: (start, c) = (2, 1), (3, 2), (4, 3), ...
    A round that collapses to gcd == n even after backtracking, or that
    runs implausibly long for a <= 2^62 composite (smallest factor
    <= 2^31, so ~50k expected steps), is abandoned for the next pair.
    """
    attempt = 0
    while True:
        attempt += 1
        y = attempt + 1
        c = attempt
        r = 1
        g = 1
        x = ys = y
        while g == 1 and r <= 1 << 21:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                m = 128 if r - k >= 128 else r - k
                q = 1
                for _ in range(m):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Backtrack one step at a time to isolate the factor.
            g = 1
            steps = 0
            while g == 1 and steps <= 128:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                steps += 1
        if 1 < g < n:
            return g
        # else: this polynomial/start failed on n; try the next pair.


def _factor_into(n, counts, mult):
    """Add prime factorization of n (coprime to primes < 1000) to counts,
    with every exponent scaled by mult."""
    if n == 1:
        return
    if _is_prime(n):
        counts[n] = counts.get(n, 0) + mult
        return
    r = isqrt(n)
    if r * r == n:
        _factor_into(r, counts, mult * 2)
        return
    d = _pollard_brent(n)
    _factor_into(d, counts, mult)
    _factor_into(n // d, counts, mult)


def _sigma(n):
    counts = {}
    if gcd(n, _PRIMORIAL) > 1:
        for p in _SMALL_PRIMES:
            if p * p > n:
                break
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                counts[p] = e
                if n == 1:
                    break
    if n > 1:
        # n is coprime to primes < 1000 here, or prime itself after the
        # trial-division loop broke on p*p > n. In the latter case n may
        # be < 1000; _is_prime still works (bases reduced mod n, and a
        # prime n cannot divide a base unless n is a factor of it, in
        # which case that base is skipped and the rest decide correctly
        # for such tiny n).
        _factor_into(n, counts, 1)
    result = 1
    for p, e in counts.items():
        if e == 1:
            result *= p + 1
        else:
            result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    in_path = None
    stem = "output"
    if os.path.isdir(in_dir):
        with os.scandir(in_dir) as entries:
            for entry in entries:
                if entry.name.endswith(".in"):
                    in_path = entry.path
                    stem = entry.name[:-3]
                    break
    if in_path is not None:
        with open(in_path, "rb") as fh:
            data = fh.read()
    else:
        # Local-testing fallback only; grading always provides the file.
        import sys
        data = sys.stdin.buffer.read()

    nums = list(map(int, data.split()))
    values = nums[1:1 + nums[0]] if nums else []

    cache = {}
    out_lines = []
    for v in values:
        s = cache.get(v)
        if s is None:
            s = _sigma(v)
            cache[v] = s
        out_lines.append(str(s))

    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "w", newline="\n") as fh:
        fh.write("\n".join(out_lines))
        if out_lines:
            fh.write("\n")


if __name__ == "__main__":
    main()
