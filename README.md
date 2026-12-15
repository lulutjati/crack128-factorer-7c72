# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/lulutjati/crack128-factorer-7c72/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/lulutjati/crack128-factorer-7c72/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty "Crack 128 Big Numbers: Fastest Python
Factorer": factor up to 128 integers below 2^62, fastest CPU wins.

`main.py` reads the single case file from `MAKEFUN_INPUT_DIR`
(falling back to `/input`) and writes the prime factors of each
number, in non-decreasing order, to the matching file in
`MAKEFUN_OUTPUT_DIR` (falling back to `/output`).

## How it is fast

- One C-implemented `gcd` against the product of all primes up to
  1000 replaces 168 Python-level trial divisions per number; small
  factors are then extracted with full multiplicity.
- Exact deterministic Miller-Rabin (Sinclair's seven bases for
  n < 2^64, smaller proven sets below that), so strong pseudoprimes
  and Carmichael numbers are still split.
- Perfect squares are caught with `isqrt` before any rho search.
- Composite residuals are cracked in groups by a single Pollard-Brent
  rho search run modulo the product of the group's moduli: one
  Python loop iterates the polynomial modulo every member at once
  through CPython's C big-integer arithmetic, members leave the
  group as their factors surface, and the state is reduced modulo
  the remaining product. A bounded Fermat search along the way
  catches products of two close primes immediately.
- Duplicates are factored once; start points and polynomials are
  derived from the numbers themselves, so runs are deterministic.

Standard library only, single file.
