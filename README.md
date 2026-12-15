# primorial-brent-crack128

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/sadiomonro-boop/primorial-brent-crack128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/sadiomonro-boop/primorial-brent-crack128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A fast Python prime factorer for up to 128 integers below 2^62. Each
remaining cofactor meets, in order: trial division by the primes up to
47, an exact square check, deterministic Miller-Rabin with base sets
proven for the size, one gcd against the primorial of the primes up to
5000 (stripping every small factor in a single C-level call), an exact
cube check, and Pollard-Brent rho with batched gcd and a four-step
unrolled inner loop. If rho has not split a number by the time its
window reaches 4096, one Pollard p-1 attempt runs before rho resumes.
Duplicate inputs are factored once and cached.

## Run it

```sh
python3 -P -s main.py
```

The program reads the single `/input/<id>.in` file (first line N, then
N integers) and writes the prime factors of each, in non-decreasing
order with multiplicity, one line per integer, to `/output/<id>.out`.
`MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` override those directories
for local grading. Python 3.13 standard library only, no network.

## Measured locally

All four public examples pass byte-for-byte. On the build machine the
full 128-number example runs in about 88 ms wall including Python
start-up, and a synthetic worst-case batch (5 semiprimes with both
factors near 2^31, 11 more with a factor near 2^24, 56 primes near
2^62, and 56 uniform draws below 2^62) factors in about 229 ms of
in-process time, well inside the 0.75 s per-test cap. Correctness was
checked against an independent 12-base Miller-Rabin on fixed edge
cases (strong pseudoprimes, Carmichael numbers, prime powers, 2^61,
2^62 - 1, the largest prime below 2^62) and 300 random numbers of
mixed kinds.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
