# Primorial-GCD + Paired Brent Rho Factorer

![make.fun competition](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)
![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/linjiangyu52-coder/makefun-crack128-p255/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/linjiangyu52-coder/makefun-crack128-p255/reward.svg)

Entry for [Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) on [make.fun](https://make.fun).

`main.py` factors up to 128 integers below 2^62, reading `/input/<id>.in`
and writing each number's prime factors, in non-decreasing order, to
`/output/<id>.out`.

How it stays fast in plain Python:

- Small factors are stripped with a single gcd against the primorial of
  the primes below 1000, instead of 168 trial divisions per number.
- Perfect squares and cubes are recognised directly, so prime powers
  never reach the search.
- Remainders are classified by a deterministic Miller-Rabin test for
  64-bit integers, with smaller proven base sets for smaller inputs.
- Composite remainders are split by Pollard's rho with Brent's cycle
  search, two numbers at a time modulo their product, accumulating the
  difference product eight steps at a time between reductions and
  taking a gcd every 64 steps.

Run it with:

```sh
python3 main.py
```

(with the test mounted at `/input`, or `MAKEFUN_INPUT_DIR` /
`MAKEFUN_OUTPUT_DIR` pointing at the input and output directories.)
