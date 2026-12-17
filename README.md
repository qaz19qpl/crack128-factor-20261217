# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/qaz19qpl/crack128-factor-20261217/rank.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/qaz19qpl/crack128-factor-20261217/reward.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the [make.fun bounty](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
write the prime factors of up to 128 integers below 2^62, as fast as possible
in Python.

`main.py` reads the single `.in` file from `MAKEFUN_INPUT_DIR` (falling back
to `/input`) and writes the matching `.out` file to `MAKEFUN_OUTPUT_DIR`
(falling back to `/output`), one line of space-separated prime factors per
input number, in non-decreasing order.

Approach:

- One gcd against the product of all primes below 1000 detects and strips
  small factors without a trial-division loop.
- Deterministic Miller-Rabin with the seven bases proven for numbers below
  2^64 decides primality (built-in modular `pow` does the work in C).
- Composite leftovers are split by Pollard's rho with Brent's cycle search
  and batched gcds, paused at growing window sizes to try Pollard's p-1
  method (smoothness bounds 1000, then 5000) via a single built-in `pow`
  each, then resumed where it left off.
- Perfect squares are split with `isqrt`; repeated inputs are cached.

MIT licensed.
