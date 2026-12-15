# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/daviddika/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/daviddika/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A fast exact prime factorer in a single Python 3 file
([`main.py`](main.py), standard library only, no network), built for the
make.fun bounty **Crack 128 Big Numbers: Fastest Python Factorer**.
It factors up to 128 integers below 2^62, writing each number's prime
factors in non-decreasing order, with multiplicity, one line per number.

## How it works

1. Factors of two are stripped by bit tricks. Odd prime factors below
   1000 are stripped with one gcd against their primorial; the dividing
   primes are located through three chunk gcds, so a large prime or a
   hard semiprime pays a single gcd instead of 167 trial divisions.
2. Perfect powers are split directly (exact integer square root, plus
   float-seeded cube and fifth roots that are always verified exactly),
   and a few Fermat steps split products of two close primes.
3. Primality is deterministic Miller-Rabin with size-tiered base sets:
   2, 7, 61 below 2^32; the first five prime bases below
   2152302898747; and the seven bases
   2, 325, 9375, 28178, 450775, 9780504, 1795265022 above that, which
   decide every integer below 2^64. Strong pseudoprimes and Carmichael
   numbers are therefore classified correctly.
4. Remaining composites are split with Pollard's rho (Brent's cycle
   search, a gcd every 128 steps, fixed polynomial x^2 + 1 from 2, with
   x^2 + 2, x^2 + 3, ... on the rare retry, so the output bytes are
   deterministic). The largest few composites are walked simultaneously
   modulo their product: by the Chinese remainder theorem one walk
   modulo the product is a walk modulo each factor at once, a batched
   gcd reveals whichever component collided first, and the modulus
   shrinks as numbers are split. That turns the sum of several hard
   rho walks into roughly the longest one.

Duplicate inputs are factored once.

## I/O modes

- **File mode (the graded mode):** the batch is read from the single
  `<id>.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`) and answers
  go to `<id>.out` in `$MAKEFUN_OUTPUT_DIR` (default `/output`), one
  line of space-separated prime factors per input number.
- **stdin/stdout fallback:** when no `.in` file is present, the program
  reads stdin and writes stdout (the brief's sample check:
  `python3 main.py < sample.txt` prints `2 2 2 3 3 5`, `999999937`,
  `1000000007 1000000009` for the sample).

The program is deterministic: the same input always produces the same
output bytes. It uses no Python 3.13-only features.

## Verification (local, Python 3.12)

- All 4 public examples from the kit (brief sample, edge cases,
  practice batch, full batch) match their reference outputs
  byte-for-byte, in both file mode and stdin/stdout mode.
- Thousands of small and random numbers match trial-division reference
  factorisation; constructed cases (primes up to 2^62, prime squares /
  cubes / fifth powers, semiprimes with factors from 2^12 to 2^31,
  products of three and four primes, smooth numbers, close prime
  pairs, duplicates) all match their known factorisations.
- Adversarial numbers (Carmichael numbers, published strong
  pseudoprimes to small base sets, 2^62 - 1, 2^62 - 2, the largest
  prime below 2^62, 2^61, 3^39) factor correctly.
- Cold-process runs on synthetic hidden-shaped batches (a few hard
  semiprimes among primes, smooth and uniform numbers) finish well
  inside the 0.75 s per-test cap on this machine.

## License

MIT — see [LICENSE](LICENSE).
