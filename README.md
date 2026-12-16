# Divisor Sum Sprint: Fastest Python

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rorkyendo/divisor-sum-sprint/rank.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rorkyendo/divisor-sum-sprint/reward.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact divisor sums sigma(X) for up to 128 integers below 2^62, entered in
the make.fun bounty
[Divisor Sum Sprint: Fastest Python](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3),
where passing entries are ranked by CPU time.

## How it works

sigma needs the prime factorisation, so each distinct X goes through the
cheapest test that can settle it first:

1. Strip factors of 2 by trailing zeros, then odd primes up to 97 by trial
   division. Smooth numbers and prime powers finish here.
2. A perfect-square check with `isqrt` splits squares (including squares of
   large primes) by factoring the root instead.
3. Deterministic Miller-Rabin, with the base set chosen by size: the first
   five primes below 2.2e12, the first six below 3.5e12, and Sinclair's
   seven bases above that, which are proven for everything below 2^64.
   Strong pseudoprimes and Carmichael numbers are judged correctly.
4. Remaining composites get a few Fermat steps (products of two close
   primes split immediately), then Brent's Pollard rho with batched gcd.
   If a polynomial collapses to the whole number, it retries with another
   constant, so numbers that defeat x^2 + 1 from 2 are handled.

Factorisations are cached, so repeated inputs and repeated cofactors are
factored once. Answers are exact Python integers, well past 2^64.

## Run

The grader mounts one case at `/input/<id>.in` and reads `/output/<id>.out`;
locally the directories can be overridden:

```sh
mkdir -p in out
printf '3\n12\n999999937\n4611686018427387903\n' > in/demo.in
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 -P -s main.py
cat out/demo.out   # 28, 999999938, 6148914702689763328
```

No dependencies, no network. Python 3.13, standard library only.

Verified against all four public examples from the bounty kit (exact match),
brute force for every X below 3000, and constructed cases with known
factorisations: semiprimes with both factors near 2^31, prime powers,
squares of large primes, strong pseudoprimes, and Carmichael numbers.

## Layout

```
main.py                 entrypoint: reads /input/<id>.in, writes /output/<id>.out
.makefun/owner.json     make.fun wallet claim for this repository
LICENSE                 MIT
```
