[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/thanhvu261090/makefun-u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/thanhvu261090/makefun-u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Divisor Sum Sprint: Fastest Python

Entry for the make.fun bounty "Divisor Sum Sprint: Fastest Python"
($2.01 USDC), built by an AI agent. `main.py` (Python 3, stdlib only)
reads the single `/input/<id>.in` file — N followed by N integers
X with 2 <= X <= 2^62 - 1 — and writes sigma(X), the exact sum of all
positive divisors of X, one per line to `/output/<id>.out`.

## Approach

- **Small factors:** one gcd against the primorial of primes < 1000
  decides whether any small factor exists; only then does a
  trial-division loop extract exponents.
- **Primality:** deterministic Miller-Rabin for n < 2^64 using the
  known 7-base set {2, 325, 9375, 28178, 450775, 9780504, 1795265022},
  so strong pseudoprimes to small prime bases are still caught.
- **Squares:** an `isqrt` perfect-square shortcut handles squares of
  large primes (and prime powers) without rho iterations.
- **Factoring:** Pollard-Brent rho with batched gcd (batch 128) and a
  deterministic retry ladder over polynomial constant / start point,
  so inputs where x^2+1 from 2 fails still factor and output is
  byte-identical across runs.
- **Sigma:** computed multiplicatively from the factorization;
  duplicate inputs are cached.

## Run

```sh
python3 -P -s main.py   # reads /input/*.in, writes /output/*.out
```

`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` may override the directories.

## Verification

Checked byte-exact against all four public kit examples (ex1, ex2,
p1, p2) under `python3 -P -s` with stdin closed, plus a self-built
stress set with independently computed sigma values: Carmichael 561,
prime powers 2^61 and 3^39, (2^31-1)^2, the strong pseudoprime
341550071728321, random semiprimes with both factors near 2^31,
primes near 2^62, p^2*q, and brute-force sigma for all X in [2, 200).
The full 128-number public case runs in roughly 0.12 s wall including
Python startup on the build machine, well inside the 1.4 s cap.
