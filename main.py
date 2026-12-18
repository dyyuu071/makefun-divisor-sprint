# Divisor Sum Sprint: sigma(X) for up to 128 integers X <= 2^62-1.
#
# Trial division by the primes below 1000 is one gcd against their
# primorial. Cofactors are tested with deterministic Miller-Rabin
# (size-adaptive base sets; the seven bases that decide every n < 2^64
# for large n), perfect squares split by isqrt, and hard composites
# are split with Pollard's rho in Brent's form.
#
# Rho walks for several moduli at once are packed into one integer:
# running y -> y^2 + c modulo M = product of the moduli advances every
# lane's walk at once (the packed residue mod each n is that lane's
# walk), and gcd(Q, M) > 1 for the batched difference product Q says
# some lane found a factor, which gcd(G, n) then identifies. Finished
# lanes drop out with the remaining lanes' Brent state preserved by
# reducing Y, X and Q modulo the smaller product. Groups of four or
# five measured fastest; a lone hard cofactor uses the same Brent
# loop unpacked. The difference product is reduced only every four
# steps (unrolled), which is cheaper than a mod per step.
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


def is_prime(n):
    # Caller guarantees n > 1 and no prime factor below 1000.
    if n < 1000000:
        return True
    if n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 1152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13, 17)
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


def rho(n, c=1):
    # Pollard-Brent on one composite n; returns a nontrivial factor.
    if n % 2 == 0:
        return 2
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = min(128, r - k)
                for _ in range(step // 4):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                for _ in range(step % 4):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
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


def rho_packed(ns):
    # One nontrivial factor for each composite in ns (len >= 2),
    # from Brent walks packed modulo the product of the moduli.
    lanes = list(ns)
    found = {}
    modulus = 1
    for n in lanes:
        modulus *= n
    c = 1
    y = 2
    r = 1
    q = 1
    while lanes:
        x = y
        for _ in range(r):
            y = (y * y + c) % modulus
        k = 0
        while k < r and lanes:
            ys = y
            step = min(128, r - k)
            for _ in range(step // 4):
                y = (y * y + c) % modulus
                q *= x - y
                y = (y * y + c) % modulus
                q *= x - y
                y = (y * y + c) % modulus
                q *= x - y
                y = (y * y + c) % modulus
                q *= x - y
                q %= modulus
            for _ in range(step % 4):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            g = gcd(q, modulus)
            if g > 1:
                rest = []
                for n in lanes:
                    d = gcd(g, n)
                    if d == 1:
                        rest.append(n)
                    elif d < n:
                        found[n] = d
                    else:
                        # This lane's batch collapsed: replay it alone
                        # from the batch snapshot, else restart it.
                        yy = ys % n
                        xx = x % n
                        dd = 1
                        while dd == 1:
                            yy = (yy * yy + c) % n
                            dd = gcd(abs(xx - yy), n)
                        found[n] = dd if dd < n else rho(n, c + 1)
                lanes = rest
                if lanes:
                    modulus = 1
                    for n in lanes:
                        modulus *= n
                    y %= modulus
                    x %= modulus
                    q %= modulus
            k += 128
        r <<= 1
    return found


FACTOR_CACHE = {}


def factors(n):
    # Prime factors of n with multiplicity; n has no factor below 1000.
    hit = FACTOR_CACHE.get(n)
    if hit is not None:
        return hit
    if n == 1:
        result = ()
    else:
        r = isqrt(n)
        if r * r == n:
            sub = factors(r)
            result = sub + sub
        elif is_prime(n):
            result = (n,)
        else:
            d = rho(n)
            result = factors(d) + factors(n // d)
    FACTOR_CACHE[n] = result
    return result


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = listdir(in_dir)[0]
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read().split()

    # First pass: strip small factors, classify the cofactor.
    jobs = []          # [x, sigma of small part, cofactor]
    hard = []          # distinct hard composite cofactors
    seen = {}
    for tok in data[1:]:
        x = int(tok)
        if x in seen:
            jobs.append(seen[x])
            continue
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
                e = 0
                while n % g == 0:
                    n //= g
                    e += 1
                result *= (g ** (e + 1) - 1) // (g - 1)
        job = [result, n]
        seen[x] = job
        jobs.append(job)
        if n > 1:
            r = isqrt(n)
            if r * r != n and not is_prime(n) and n not in hard:
                hard.append(n)

    # Split hard cofactors, packed four or five lanes at a time;
    # seeding the factor cache makes factors() finish each split.
    hard.sort(key=int.bit_length)
    i = 0
    while i < len(hard):
        group = hard[i:i + 5]
        if len(group) == 1:
            splits = {group[0]: rho(group[0])}
        else:
            splits = rho_packed(group)
        for n, d in splits.items():
            FACTOR_CACHE[n] = factors(d) + factors(n // d)
        i += 5

    lines = []
    for result, n in jobs:
        if n > 1:
            fac = sorted(factors(n))
            j = 0
            while j < len(fac):
                k = j + 1
                while k < len(fac) and fac[k] == fac[j]:
                    k += 1
                p = fac[j]
                result *= (p ** (k - j + 1) - 1) // (p - 1)
                j = k
        lines.append(str(result))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(out_dir + "/" + out_name, "w") as fh:
        fh.write("\n".join(lines) + "\n")


main()
