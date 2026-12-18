"""Sum of divisors for up to 128 integers below 2^62, fast.

Reads one test case (N then N integers) from /input/<id>.in and writes
sigma(X) per line to /output/<id>.out.  Outside a container the kit's
grade-local passes the directories as MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR.

Factoring: trial division by tiny primes, a deterministic Miller-Rabin for
64-bit numbers, then Pollard's rho in Brent's form with batched gcds and a
fresh constant on every restart.  The divisor sum is exact Python int math,
(2^64 overflow is impossible), and 1 is no special case of the formula.
"""
import math
import os

_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_GCD = math.gcd
_SQRT = math.isqrt


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (the seven magic bases)."""
    if n < 2:
        return False
    for p in _SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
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
    """A non-trivial factor of a composite n: Pollard's rho, Brent's search."""
    if n & 1 == 0:
        return 2
    r = _SQRT(n)
    if r * r == n:
        return r
    c = 1
    while True:
        y = 2
        g = 1
        q = 1
        r = 1
        x = ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = _GCD(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _GCD(x - ys, n)
        if g != n:
            return g
        c += 1


def _factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = _rho(n)
    _factor(d, out)
    _factor(n // d, out)


def sigma(n):
    """Sum of every positive divisor of n, 1 and n included."""
    if n == 1:
        return 1
    parts = []
    for p in _SMALL:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            parts.append((p, e))
        if p * p > n:
            break
    if n > 1:
        rest = []
        _factor(n, rest)
        rest.sort()
        i = 0
        while i < len(rest):
            j = i + 1
            while j < len(rest) and rest[j] == rest[i]:
                j += 1
            parts.append((rest[i], j - i))
            i = j
    total = 1
    for p, e in parts:
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = next(f for f in sorted(os.listdir(in_dir)) if f.endswith('.in'))
    with open(os.path.join(in_dir, name)) as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    for tok in data[1:1 + count]:
        x = int(tok)
        if x not in cache:
            cache[x] = sigma(x)
        lines.append(str(cache[x]))
    with open(os.path.join(out_dir, name[:-3] + '.out'), 'w', newline='\n') as fh:
        fh.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
