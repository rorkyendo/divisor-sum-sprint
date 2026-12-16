#!/usr/bin/env python3
"""Divisor Sum Sprint: exact sigma(X) for up to 128 integers below 2^62.

Pipeline per distinct X: strip prime factors up to 100 (2s via trailing
zeros), recognise perfect squares with isqrt, test primality with a
deterministic Miller-Rabin base set for the size of the number, and split
remaining composites with Brent's Pollard rho (batched gcd, retrying with a
different polynomial constant if a run collapses to the whole number).
Factorisations are cached, so repeated inputs and repeated cofactors are
only factored once. Standard library only, no network.
"""

import os
from math import gcd, isqrt

_SMALL = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
          61, 67, 71, 73, 79, 83, 89, 97)
# Deterministic Miller-Rabin bases by size: first primes below their proven
# bounds, Sinclair's seven bases for everything below 2^64.
_BASES_SMALL = (2, 3, 5, 7, 11)              # n < 2,152,302,898,747
_BASES_MID = (2, 3, 5, 7, 11, 13)            # n < 3,474,749,660,383
_BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

_cache = {}


def _is_prime(n):
    """Deterministic primality for odd n not divisible by a prime <= 97."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 2152302898747:
        bases = _BASES_SMALL
    elif n < 3474749660383:
        bases = _BASES_MID
    else:
        bases = _BASES_BIG
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard(n):
    """A nontrivial factor of composite n via Brent's Pollard rho."""
    for c in (7, 11, 13, 17, 19, 23, 29, 31):
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = r - k
                if step > 128:
                    step = 128
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            # The batch caught both factors at once; replay it step by step.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # This polynomial collapsed; try another constant.
    raise ArithmeticError("pollard rho failed")


def sigma(x):
    """Sum of all positive divisors of x."""
    hit = _cache.get(x)
    if hit is None:
        out = {}
        _factor(x, out)
        hit = tuple(out.items())
        _cache[x] = hit
    total = 1
    for p, e in hit:
        if e == 1:
            total *= p + 1
        else:
            total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def _factor(m, out):
    hit = _cache.get(m)
    if hit is not None:
        for p, e in hit:
            out[p] = out.get(p, 0) + e
        return
    sub = {}
    e = (m & -m).bit_length() - 1
    rest = m
    if e:
        sub[2] = e
        rest >>= e
    for p in _SMALL:
        if p * p > rest:
            break
        if rest % p == 0:
            e = 1
            rest //= p
            while rest % p == 0:
                e += 1
                rest //= p
            sub[p] = e
            if rest == 1:
                break
    if rest == 1:
        pass
    elif rest < 9409:  # 97^2: no factor <= 97 left, so rest is prime
        sub[rest] = sub.get(rest, 0) + 1
    else:
        r = isqrt(rest)
        if r * r == rest:
            inner = {}
            _factor(r, inner)
            for p, e in inner.items():
                sub[p] = sub.get(p, 0) + 2 * e
        elif _is_prime(rest):
            sub[rest] = sub.get(rest, 0) + 1
        else:
            a = r
            d = 0
            for _ in range(24):
                a += 1
                b2 = a * a - rest
                b = isqrt(b2)
                if b * b == b2:
                    d = a - b
                    break
            if not d:
                d = _pollard(rest)
            _factor(d, sub)
            _factor(rest // d, sub)
    _cache[m] = tuple(sub.items())
    for p, e in sub.items():
        out[p] = out.get(p, 0) + e


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read().split()
    answers = [str(sigma(int(tok))) for tok in data[1:]]
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "wb") as f:
        f.write(("\n".join(answers) + "\n").encode())


if __name__ == "__main__":
    main()
