# Divisor Sum Sprint: sigma(X) for up to 128 integers X <= 2^62-1.
# Trial division by the primes below 1000 is done as one gcd against
# their primorial; the cofactor is tested with deterministic
# Miller-Rabin (size-adaptive base sets, the seven bases that decide
# every n < 2^64 for large n) and split with Pollard's rho in Brent's
# form with batched gcd. Perfect squares are split by isqrt first.
# sigma is the product of (p^(e+1)-1)/(p-1) over the factorisation.
from os import listdir, environ
from math import gcd, isqrt


def _primes(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:limit:i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return [i for i in range(limit) if sieve[i]]


PRIMES = _primes(1000)
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p

# Deterministic Miller-Rabin base sets by size (strong pseudoprime
# thresholds); the last set decides every n < 2^64.
BASES = (
    (25326001, (2, 3, 5)),
    (3215031751, (2, 3, 5, 7)),
    (4759123141, (2, 7, 61)),
    (1152302898747, (2, 3, 5, 7, 11)),
    (3474749660383, (2, 3, 5, 7, 11, 13, 17)),
    (1 << 64, (2, 325, 9375, 28178, 450775, 9780504, 1795265022)),
)


def is_prime(n):
    # Caller guarantees n > 1 and no prime factor below 1000.
    if n < 1000000:
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for limit, bases in BASES:
        if n < limit:
            break
    for a in bases:
        if a % n == 0:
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
    # Pollard-Brent; returns a nontrivial factor of composite n.
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor_into(n, out):
    # Append the prime factors of n (with multiplicity) to out.
    # n has no prime factor below 1000.
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        factor_into(r, out)
        factor_into(r, out)
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor_into(d, out)
    factor_into(n // d, out)


def sigma(x, cache):
    hit = cache.get(x)
    if hit is not None:
        return hit
    n = x
    result = 1
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                result *= (p ** (e + 1) - 1) // (p - 1)
                while g % p == 0:
                    g //= p
                if g == 1 or n == 1:
                    break
        if g > 1 and n > 1:
            # g is now a single prime below 1000.
            e = 0
            while n % g == 0:
                n //= g
                e += 1
            result *= (g ** (e + 1) - 1) // (g - 1)
    if n > 1:
        factors = []
        factor_into(n, factors)
        factors.sort()
        i = 0
        while i < len(factors):
            j = i + 1
            while j < len(factors) and factors[j] == factors[i]:
                j += 1
            p = factors[i]
            result *= (p ** (j - i + 1) - 1) // (p - 1)
            i = j
    cache[x] = result
    return result


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = listdir(in_dir)[0]
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read().split()
    cache = {}
    lines = [str(sigma(int(tok), cache)) for tok in data[1:]]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(out_dir + "/" + out_name, "w") as fh:
        fh.write("\n".join(lines) + "\n")


main()
