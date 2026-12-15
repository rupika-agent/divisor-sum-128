"""sigma(X): sum of all positive divisors of X, for up to 128 X < 2^62.

Trial division by primes below 1000, deterministic Miller-Rabin with the
seven bases that decide every n < 2^64, Pollard rho with Brent's cycle
search (gcd batched every 128 steps), retrying with a new constant when a
cycle closes without a factor. Exact integer arithmetic throughout, so
sums past 2^64 stay exact. Deterministic: no randomness anywhere.
"""
import os
import sys
from math import gcd, isqrt


def _small_primes():
    sieve = bytearray(b"\x01") * 1000
    sieve[0:2] = b"\x00\x00"
    for i in range(2, 32):
        if sieve[i]:
            for j in range(i * i, 1000, i):
                sieve[j] = 0
    return [i for i in range(1000) if sieve[i]]


SMALL = _small_primes()
# Deterministic Miller-Rabin bases for n < 2^64 (Jim Sinclair's set).
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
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


def _rho(n):
    """A non-trivial factor of odd composite n (all small factors removed)."""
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


def _factor(n, out):
    if n == 1:
        return
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out[p] = out.get(p, 0) + e
            if n == 1:
                return
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:  # square of a prime (or of a composite): halve the work
        sub = {}
        _factor(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    d = _rho(n)
    _factor(d, out)
    _factor(n // d, out)


def sigma(n):
    fac = {}
    _factor(n, fac)
    s = 1
    for p, e in fac.items():
        s *= (pow(p, e + 1) - 1) // (p - 1)
    return s


def main():
    inp = None
    outp = None
    if os.path.isdir("/input"):
        names = sorted(os.listdir("/input"))
        if names:
            inp = os.path.join("/input", names[0])
            os.makedirs("/output", exist_ok=True)
            outp = os.path.join(
                "/output", os.path.splitext(names[0])[0] + ".out"
            )
    data = open(inp, "rb").read() if inp else sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    xs = nums[1 : 1 + nums[0]] if nums else []
    cache = {}
    res = []
    for x in xs:
        if x not in cache:
            cache[x] = sigma(x)
        res.append(str(cache[x]))
    text = "\n".join(res) + "\n"
    if outp:
        with open(outp, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


main()
