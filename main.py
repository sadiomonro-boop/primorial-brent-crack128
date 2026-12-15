# Fast prime factorer for up to 128 integers below 2^62.
#
# Method, in the order each remaining cofactor meets it:
#   1. trial division by the primes up to 47;
#   2. an exact square check (prime squares never reach rho);
#   3. deterministic Miller-Rabin (base sets proven for the size);
#   4. one gcd against the primorial of the primes up to 5000, which
#      strips every small factor in a single C-level call;
#   5. an exact cube check;
#   6. Pollard-Brent rho with the gcd batched every 64 steps and the
#      inner loop unrolled four steps at a time.  If rho has not split
#      the number by the time its window reaches 4096, the smallest
#      factor is probably large, so one Pollard p-1 attempt (a single
#      C-level modular exponentiation) is tried before rho resumes.
#
# Everything is deterministic: the same input always produces the
# same output bytes.  Standard library only, no network.

import os
from itertools import compress
from math import gcd, isqrt, prod

SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
TABLE_BOUND = 5000

_tables = None


def build_tables():
    """Primes up to TABLE_BOUND, their product, and the p-1 exponent.

    Built lazily on the first composite that needs them, so a test of
    nothing but primes never pays for the sieve.  The p-1 exponent is
    the product of the largest prime powers not exceeding the bound,
    i.e. lcm(1..TABLE_BOUND) written as one integer.
    """
    global _tables
    if _tables is None:
        bound = TABLE_BOUND
        sieve = bytearray(b"\x01") * (bound + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, isqrt(bound) + 1):
            if sieve[i]:
                sieve[i * i:bound + 1:i] = (
                    b"\x00" * ((bound - i * i) // i + 1)
                )
        primes = list(compress(range(bound + 1), sieve))
        prime_powers = []
        for p in primes:
            q = p
            while q * p <= bound:
                q *= p
            prime_powers.append(q)
        _tables = (primes, prod(primes), prod(prime_powers))
    return _tables


def is_prime(n):
    """Deterministic Miller-Rabin for n below 2^64.

    The caller guarantees n is odd, above 47, and has no prime factor
    up to 47.  Smaller sizes use the smaller proven base sets; the
    full range uses the seven bases known to decide every n < 2^64,
    so strong pseudoprimes and Carmichael numbers are still caught.
    """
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
        if a >= n:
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


def p_minus_one_factor(n):
    """One Pollard p-1 attempt; return a proper factor or 0.

    Costs one modular exponentiation in C.  It splits n whenever
    p - 1 is TABLE_BOUND-smooth for exactly one of its prime factors
    p, which is common enough for large factors to be worth trying
    once rho has shown the factor is not small.
    """
    exponent = build_tables()[2]
    g = gcd(pow(2, exponent, n) - 1, n)
    if 1 < g < n:
        return g
    return 0


def rho_factor(n):
    """Split composite n with Pollard-Brent; return a proper factor.

    Brent's cycle search with the difference product accumulated over
    batches of 64 steps between gcd calls.  The batch loop is
    unrolled four steps at a time and the product is reduced modulo
    n once per four steps, which measured faster than reducing every
    step or letting the product grow for the whole batch.  A batch
    may overshoot its window by up to three steps; that only adds
    checked differences and keeps the loop branch-free.
    """
    c = 1
    while True:
        y = 2
        g = 1
        r = 1
        q = 1
        tried_p_minus_one = False
        x = y
        ys = y
        while g == 1:
            if r == 4096 and not tried_p_minus_one:
                tried_p_minus_one = True
                g = p_minus_one_factor(n)
                if g:
                    return g
                g = 1
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                limit = 64 if r - k > 64 else r - k
                i = 0
                while i < limit:
                    y = (y * y + c) % n
                    d1 = x - y
                    y = (y * y + c) % n
                    d2 = x - y
                    y = (y * y + c) % n
                    d3 = x - y
                    y = (y * y + c) % n
                    d4 = x - y
                    q = q * (d1 * d2 * d3 * d4) % n
                    i += 4
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g < n:
            return g
        # The batch caught both factors at once (or y met x exactly).
        # Replay the last batch one step at a time to separate them.
        for _ in range(72):
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if 1 < g < n:
                return g
            if g == n:
                break
        # Degenerate polynomial for this n; retry with the next one.
        c += 2


def factor_into(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    for p in SMALL_PRIMES:
        if n % p == 0:
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                return
    if n < 2209:
        # No factor up to 47 and below 47^2: what is left is prime.
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        part = []
        factor_into(root, part)
        out.extend(part)
        out.extend(part)
        return
    if is_prime(n):
        out.append(n)
        return
    primes, primorial, _ = build_tables()
    g = gcd(n, primorial)
    if g > 1:
        # Every prime factor of g is at most TABLE_BOUND.  Trial-divide
        # g itself (stopping at its square root), dividing each prime
        # out of n with its full multiplicity.
        rest = g
        for p in primes:
            if p * p > rest:
                break
            if rest % p == 0:
                rest //= p
                while n % p == 0:
                    out.append(p)
                    n //= p
        if rest > 1:
            while n % rest == 0:
                out.append(rest)
                n //= rest
        if n == 1:
            return
        factor_into(n, out)
        return
    # Exact cube check: a float cube root lands within a step or two,
    # and integer adjustment makes the test exact.
    root = int(n ** (1.0 / 3.0)) + 1
    while root * root * root > n:
        root -= 1
    while (root + 1) * (root + 1) * (root + 1) <= n:
        root += 1
    if root * root * root == n:
        part = []
        factor_into(root, part)
        out.extend(part)
        out.extend(part)
        out.extend(part)
        return
    d = rho_factor(n)
    factor_into(d, out)
    factor_into(n // d, out)


def factor_line(n, cache):
    line = cache.get(n)
    if line is None:
        factors = []
        factor_into(n, factors)
        factors.sort()
        line = " ".join(map(str, factors))
        cache[n] = line
    return line


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(input_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(input_dir, name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))
    count = numbers[0]
    cache = {}
    lines = [factor_line(value, cache) for value in numbers[1:1 + count]]
    os.makedirs(output_dir, exist_ok=True)
    output_name = name[:-3] + ".out"
    with open(os.path.join(output_dir, output_name), "w") as handle:
        handle.write("\n".join(lines))
        handle.write("\n")


if __name__ == "__main__":
    main()
