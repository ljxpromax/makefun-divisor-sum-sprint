import os
import sys
from math import gcd, isqrt


def _primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, v in enumerate(sieve) if v]


SMALL = _primes()


def is_prime(n, trial=True):
    if n < 2:
        return False
    if trial:
        for p in SMALL:
            if p * p > n:
                return True
            if n % p == 0:
                return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    # Deterministic Miller-Rabin bases for n < 2^64.
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    # Brent's Pollard rho with deterministic restarts.
    for c in range(1, 100):
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r *= 2
            if r > 1 << 22:
                break
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if 1 < g < n:
            return g
    return n


def _factor(n, out):
    # n has no prime factor <= 1000 here: sigma() trial-divided those out,
    # and every divisor of such an n inherits that property.
    if n == 1:
        return
    if is_prime(n, trial=False):
        out.append(n)
        return
    s = isqrt(n)
    if s * s == n:
        _factor(s, out)
        _factor(s, out)
        return
    d = _rho(n)
    _factor(d, out)
    _factor(n // d, out)


def sigma(n):
    if n <= 1:
        return n
    out = []
    x = n
    for p in SMALL:
        if p * p > x:
            break
        while x % p == 0:
            out.append(p)
            x //= p
    if x > 1:
        _factor(x, out)
    out.sort()
    total = 1
    i = 0
    while i < len(out):
        p = out[i]
        s = 1
        pw = 1
        while i < len(out) and out[i] == p:
            pw *= p
            s += pw
            i += 1
        total *= s
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    if len(nums) > 1 and nums[0] == len(nums) - 1:
        xs = nums[1:]
    else:
        xs = nums
    cache = {}
    lines = []
    for x in xs:
        v = cache.get(x)
        if v is None:
            v = str(sigma(x))
            cache[x] = v
        lines.append(v)
    return "\n".join(lines)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in sorted(names):
            with open(os.path.join(in_dir, name), "rb") as f:
                result = solve(f.read())
            out_name = name[:-3] + ".out"
            with open(os.path.join(out_dir, out_name), "w") as f:
                if result:
                    f.write(result + "\n")
        return
    result = solve(sys.stdin.buffer.read())
    if result:
        sys.stdout.write(result + "\n")


if __name__ == "__main__":
    main()
