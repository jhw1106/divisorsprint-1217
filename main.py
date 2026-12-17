import os
from math import gcd, isqrt

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def _primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit + 1) if sieve[i]]


TRIAL = _primes(1000)


def is_prime(n):
    for p in SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d & 1 == 0:
        d >>= 1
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


def rho(n):
    """Brent's Pollard rho: return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = c + 1
        r = 1
        g = 1
        m = 256  # larger gcd batches: fewer gcd calls on hard semiprimes
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n, fac):
    if n == 1:
        return
    if is_prime(n):
        fac[n] = fac.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, fac)
        factor(r, fac)
        return
    d = rho(n)
    factor(d, fac)
    factor(n // d, fac)


def sigma(x):
    fac = {}
    n = x
    for p in TRIAL:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
            if n == 1:
                break
    if n > 1:
        factor(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    idir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    odir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = [f for f in os.listdir(idir) if f.endswith(".in")][0]
    with open(os.path.join(idir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    xs = nums[1 : 1 + nums[0]] if nums else []
    cache = {}
    out = []
    for x in xs:
        v = cache.get(x)
        if v is None:
            v = cache[x] = sigma(x)
        out.append(str(v))
    os.makedirs(odir, exist_ok=True)
    with open(os.path.join(odir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


main()
