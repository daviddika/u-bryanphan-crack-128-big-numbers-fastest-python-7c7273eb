"""Fast exact prime factorisation for up to 128 integers below 2^62.

Pipeline per number: strip factors of two by bit tricks, strip odd prime
factors below 1000 with one gcd against their primorial (the dividing
primes are then located through three chunk gcds, so a large prime or a
hard semiprime pays a single gcd instead of 167 trial divisions), then
classify the remainder.  Perfect powers (exact integer square root, and
float-seeded cube / fifth roots verified exactly) and a few Fermat steps
for close prime pairs are split directly.  Primality is deterministic
Miller-Rabin: bases 2, 7, 61 below 2^32, the first five prime bases
below 2152302898747, and the seven bases
2, 325, 9375, 28178, 450775, 9780504, 1795265022 above that, which
decide every integer below 2^64.

Remaining composites are split with Pollard's rho (Brent's cycle search,
a gcd every 128 steps, fixed polynomial x^2 + 1 from 2, then x^2 + 2,
... on the rare retry, so output bytes are deterministic).  The largest
few composites are walked simultaneously modulo their product: by the
Chinese remainder theorem one walk modulo the product is a walk modulo
each factor at once, a batched gcd reveals whichever component collided
first, and the modulus shrinks as numbers are split.  That turns the
sum of several hard rho walks into roughly the longest one, at the cost
of wider multiplications while several numbers remain.
"""

import os
import sys
from math import gcd, isqrt, prod

# Odd primes below 1000.
_SMALL = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
    61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227,
    229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313,
    317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419,
    421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509,
    521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617,
    619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727,
    733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947,
    953, 967, 971, 977, 983, 991, 997,
)
_PRIMORIAL = prod(_SMALL)
_CHUNKS = tuple(
    (_SMALL[i:i + 56], prod(_SMALL[i:i + 56]))
    for i in range(0, len(_SMALL), 56)
)

# Composites walked together modulo their product.  Four at a time was
# fastest on synthetic hidden-shaped mixes: wider products make each
# multiplication cost more than the extra parallelism saves, and below
# 2^52 the largest composite is cheap enough to walk alone.
_BATCH_SIZE = 4
_BATCH_MIN = 1 << 52
_RHO_R_CAP = 1 << 18   # Brent block cap before retrying with x^2 + c, c += 1


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, no factor < 1000)."""
    if n < 4294967296:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def _perfect_power_split(n):
    """Return a tuple of equal roots if n is a perfect power, else None.

    Only exponents 2, 3 and 5 need checking: the base has no prime factor
    below 1000, so an exponent of 7 or more would exceed 2^62, and
    exponents 4 and 6 are caught by the square / cube root.  Float roots
    only seed the search; every candidate is verified exactly, so close
    prime squares above 2^53 are handled by isqrt, never by floats.
    """
    r = isqrt(n)
    if r * r == n:
        return (r, r)
    r = round(n ** (1.0 / 3.0))
    while (r + 1) ** 3 <= n:
        r += 1
    while r ** 3 > n:
        r -= 1
    if r > 1 and r ** 3 == n:
        return (r, r, r)
    r = round(n ** 0.2)
    while (r + 1) ** 5 <= n:
        r += 1
    while r ** 5 > n:
        r -= 1
    if r > 1 and r ** 5 == n:
        return (r, r, r, r, r)
    return None


def _fermat_split(n):
    """A few Fermat steps: splits a product of two close primes cheaply."""
    a = isqrt(n) + 1
    for _ in range(16):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2 and a - b > 1:
            return (a - b, a + b)
        a += 1
    return None


def _rho(n, c=1):
    """A proper divisor of composite n, by Pollard-Brent rho.

    Deterministic: polynomial x^2 + c from y = 2, c = 1, 2, 3, ... on
    retry (a block-size cap, or both factors colliding in one step).
    """
    while True:
        y = 2
        r = 1
        g = 1
        x = ys = 0
        lim = 0
        while g == 1 and r <= _RHO_R_CAP:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            q = 1
            while k < r and g == 1:
                ys = y
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == 1:
            c += 1
            continue
        if g == n:
            # Both prime factors divided the batched product: replay the
            # last batch step by step to isolate one of them.
            g = 1
            for _ in range(lim):
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
            if g == 1 or g == n:
                c += 1
                continue
        return g


def _batch_rho(ns):
    """Split several composites with one rho walk modulo their product.

    Returns {n: proper divisor or None}.  None means this walk did not
    isolate a factor (both factors of n collided in one step, or the
    block cap was hit); the caller retries those individually with the
    next polynomial.  The walk state (anchor, block size) is kept while
    the modulus shrinks as numbers are split, so no progress is lost.
    """
    remaining = list(ns)
    out = {}
    mod = prod(remaining)
    y = 2
    r = 1
    while remaining and r <= _RHO_R_CAP:
        x = y
        for _ in range(r):
            y = (y * y + 1) % mod
        k = 0
        while k < r and remaining:
            ys = y
            lim = 128 if r - k > 128 else r - k
            q = 1
            for _ in range(lim):
                y = (y * y + 1) % mod
                q = q * (x - y) % mod
            g = gcd(q, mod)
            k += 128
            if g > 1:
                # Replay the batch to see which numbers collided, and
                # isolate a proper divisor of each where possible.
                yy = ys
                splits = {}
                suspects = set()
                for _ in range(lim):
                    yy = (yy * yy + 1) % mod
                    d = gcd(x - yy, mod)
                    if d > 1:
                        for n in remaining:
                            if n in splits:
                                continue
                            dd = gcd(d, n)
                            if 1 < dd < n:
                                splits[n] = dd
                            elif dd == n:
                                suspects.add(n)
                new_remaining = []
                for n in remaining:
                    if n in splits:
                        out[n] = splits[n]
                    elif n in suspects:
                        out[n] = None
                    else:
                        new_remaining.append(n)
                remaining = new_remaining
                if remaining:
                    mod = prod(remaining)
                    y %= mod
                    x %= mod
        r <<= 1
    for n in remaining:
        out[n] = None
    return out


def factor_all(xs):
    """Prime factors (with multiplicity, sorted) of each x in xs."""
    uniq = list(dict.fromkeys(xs))
    fac = [[] for _ in uniq]
    pool = {}  # composite remainder -> [indices into uniq needing it]

    def add_part(idx, m):
        # m > 1 with no prime factor below 1000.
        split = _perfect_power_split(m)
        if split is not None:
            for sub in split:
                add_part(idx, sub)
            return
        if _is_prime(m):
            fac[idx].append(m)
            return
        split = _fermat_split(m)
        if split is not None:
            add_part(idx, split[0])
            add_part(idx, split[1])
            return
        pool.setdefault(m, []).append(idx)

    for idx, x in enumerate(uniq):
        if x < 2:
            continue  # 1 has no prime factors (outside the spec's range)
        tz = (x & -x).bit_length() - 1
        if tz:
            fac[idx].extend([2] * tz)
            m = x >> tz
        else:
            m = x
        if m > 1:
            g = gcd(m, _PRIMORIAL)
            if g > 1:
                for primes, chunk in _CHUNKS:
                    cg = gcd(g, chunk)
                    if cg > 1:
                        for p in primes:
                            if cg % p == 0:
                                while m % p == 0:
                                    fac[idx].append(p)
                                    m //= p
                                cg //= p
                                if cg == 1:
                                    break
                    if m == 1:
                        break
            if m > 1:
                add_part(idx, m)

    while pool:
        ms = sorted(pool, reverse=True)
        if len(ms) >= 3 and ms[0] >= _BATCH_MIN:
            batch = ms[:_BATCH_SIZE]
            splits = _batch_rho(batch)
        else:
            batch = ms[:1]
            splits = {batch[0]: _rho(batch[0])}
        for m in batch:
            idxs = pool.pop(m)
            d = splits[m]
            if d is None:
                d = _rho(m, c=2)
            e = m // d
            for idx in idxs:
                add_part(idx, d)
                add_part(idx, e)

    done = {}
    for idx, x in enumerate(uniq):
        done[x] = sorted(fac[idx])
    return [done[x] for x in xs]


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    xs = nums[1:1 + nums[0]]
    lines = [" ".join(map(str, factors)) for factors in factor_all(xs)]
    return "\n".join(lines) + ("\n" if lines else "")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        pass
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(result)
    else:
        # Fallback for the brief's sample check: stdin to stdout.
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
