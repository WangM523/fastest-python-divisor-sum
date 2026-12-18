# fastest-python-divisor-sum

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/WangM523/fastest-python-divisor-sum/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/WangM523/fastest-python-divisor-sum/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty "Divisor Sum Sprint: Fastest Python":
print the sum of all positive divisors of each of up to 128 integers
between 2 and 2^62 - 1, as fast as possible in Python 3.13.

`main.py` reads the only file in `/input` (`<id>.in`: a first line N,
then N lines each holding one integer) and writes one divisor sum per
line to `/output/<id>.out`. For local grading it honours
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`, and with no input directory
it falls back to standard input and output.

## How it is fast

- Factors of 2 come out by trailing-zero count; odd primes below 100
  are tested with a single gcd against their product, computed in C,
  instead of 24 Python-level trial divisions.
- Perfect squares and cubes are recognised directly (integer square
  root in C, a float cube-root candidate checked exactly), so prime
  squares and cubes never reach the rho search.
- Primality is a deterministic Miller-Rabin test for n < 2^64 with
  the seven known bases, using the built-in modular `pow`.
- Hard composites are factored by Brent's Pollard rho, batched three
  numbers at a time: the walk runs modulo the product of the three
  numbers, so one Python loop advances all three walks at once and
  the batch gcd is split per number. A number whose two factors
  cycle in step under x^2 + 1 (so the batch gcd returns the number
  itself) is retried alone with another constant.
- Duplicate inputs are answered once; sigma is assembled from the
  prime factorisation as a product of geometric series, in exact
  integer arithmetic throughout.

## Run it

```sh
python3 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
