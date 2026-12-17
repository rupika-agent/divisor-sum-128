"""sigma(X): sum of all positive divisors of X, for up to 128 X < 2^62.

Factoring pipeline: trial division by primes below 1000, deterministic
Miller-Rabin with the seven bases that decide every n < 2^64, and
Pollard rho with Brent's cycle search (gcd batched every 128 steps),
retrying with a new constant when a cycle closes without a factor.
Exact integer arithmetic throughout, so sums past 2^64 stay exact.
Deterministic: no randomness anywhere.
"""
import os
import sys
from math import gcd, isqrt


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i : limit : i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return [i for i in range(limit) if sieve[i]]


SMALL_PRIMES = _primes_below(1000)
# Deterministic Miller-Rabin bases for n < 2^64 (Jim Sinclair's set).
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_witness(a, d, s, n):
    """True if base a proves n composite (n - 1 = d * 2**s, d odd)."""
    x = pow(a, d, n)
    if x == 1 or x == n - 1:
        return False
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1:
            return False
    return True


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
        a %= n
        if a and _is_witness(a, d, s, n):
            return False
    return True


def _pollard_rho(n):
    """A non-trivial factor of odd composite n (small factors removed)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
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
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y if x >= y else y - x) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
            if r > 1 << 21:  # cycle closed without a factor: new constant
                g = n
                break
        if g == n:
            # Backtrack one step at a time from the last batch start.
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys if x >= ys else ys - x, n)
                if g > 1:
                    break
            if g == n:
                c += 1
                continue
        return g


def _strip_small(n, fac):
    """Divide out primes below 1000; return the unfactored remainder."""
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = fac.get(p, 0) + e
            if n == 1:
                break
    return n


def _factor(n, fac):
    if n == 1:
        return
    n = _strip_small(n, fac)
    if n == 1:
        return
    if is_prime(n):
        fac[n] = fac.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:  # square of a prime (or of a composite): halve the work
        sub = {}
        _factor(r, sub)
        for p, e in sub.items():
            fac[p] = fac.get(p, 0) + 2 * e
        return
    d = _pollard_rho(n)
    _factor(d, fac)
    _factor(n // d, fac)


def _sigma_from_factors(fac):
    s = 1
    for p, e in fac.items():
        s *= (pow(p, e + 1) - 1) // (p - 1)
    return s


def sigma(n):
    fac = {}
    _factor(n, fac)
    return _sigma_from_factors(fac)


def _read_input():
    """Return (input bytes, output path or None) for this run."""
    if os.path.isdir("/input"):
        names = sorted(os.listdir("/input"))
        if names:
            os.makedirs("/output", exist_ok=True)
            path = os.path.join("/input", names[0])
            outp = os.path.join(
                "/output", os.path.splitext(names[0])[0] + ".out"
            )
            return open(path, "rb").read(), outp
    return sys.stdin.buffer.read(), None


def _solve(data):
    nums = list(map(int, data.split()))
    xs = nums[1 : 1 + nums[0]] if nums else []
    cache = {}
    res = []
    for x in xs:
        if x not in cache:
            cache[x] = sigma(x)
        res.append(str(cache[x]))
    return "\n".join(res) + "\n"


def main():
    data, outp = _read_input()
    text = _solve(data)
    if outp:
        with open(outp, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


main()
