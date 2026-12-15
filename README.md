# Crack 128 Big Numbers — primorial-chunk Brent factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/nindafahila/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/nindafahila/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty "Crack 128 Big Numbers: Fastest Python
Factorer" (`u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb`):
factor up to 128 integers, each between 2 and 2^62 - 1, writing each
number's prime factors in non-decreasing order. Every hidden case must
finish under 0.75 s; the lowest CPU time wins.

## Strategy

`main.py` (Python standard library only, deterministic) layers cheap
C-level tests in front of Pollard-Brent so the expensive rho search only
runs on genuinely hard remainders:

- **Small trial division** by the primes up to 100.
- **Primorial-chunk gcd scan.** An embedded base64 table (56 KB decoded)
  holds the products of the primes 101..100000 in ~10000-bit chunks,
  plus the prime list as uint32s. One `gcd(m, chunk_product)` per chunk reveals every
  distinct prime factor of `m` in that chunk's range — much faster in
  CPython than trial-dividing by each prime, while a single gcd against
  the whole primorial would be far too slow. Chunks scan in ascending
  order with Miller-Rabin checkpoints after 10000 and 31623 so a prime
  remainder stops early; past 31623 the scan continues only while
  `m < 2^44` or a factor above 10000 was already found, where it beats
  the expected rho cost.
- **Deterministic Miller-Rabin for < 2^64** — bases (2, 7, 61) below
  4,759,123,141, (2, 3, 5, 7, 11) below 2,152,302,898,747, and Jim
  Sinclair's seven bases above that — so strong pseudoprimes and
  Carmichael numbers are rejected, not passed as prime.
- **Perfect square/cube checks**, making prime powers essentially free.
- **Pollard's rho with Brent's cycle search** for what remains:
  segment snapshots at powers of two, differences batched into one
  product with a gcd every 128 steps, and the inner loop unrolled by
  four with the batch product reduced every four steps.

Duplicate inputs are answered from a cache. The table ships as source
text (base64, decoded by `binascii` in C) because entries must be
source; a sieve fallback rebuilds the same chunks if it is truncated.

## Run

The grader runs `python3 -P -s main.py`; the program reads the single
`/input/<id>.in` file and writes `/output/<id>.out` (honouring
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` when set). With no input
file it reads stdin and writes stdout, so the public sample works:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

## License

MIT — see `LICENSE`.
