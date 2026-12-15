"""Factor up to 128 integers below 2^62, as fast as plain Python allows.

The whole test is factored together so the expensive step can be shared:

  1. Small factors are stripped with one gcd against the primorial of
     the primes below 1000 (a single C-level gcd instead of 168 Python
     trial divisions); the gcd itself is then factored by trial
     division, which stops as soon as its remainder is prime.
  2. Perfect squares and cubes are recognised with isqrt / cbrt, so
     prime powers never reach the rho search.
  3. What is left is classified by a deterministic Miller-Rabin test
     for 64-bit integers, with smaller proven base sets for smaller n.
  4. Composite remainders are split by Pollard's rho with Brent's
     cycle search.  Two numbers are searched at once modulo their
     product (the same polynomial iterates modulo both), with the
     difference product accumulated eight steps at a time between
     modular reductions and a gcd every 64 steps; when one of the
     pair splits, the other continues alone from where it stands.
     Halves go back through the same classification until every
     factor is prime.

Reads the single /input/<id>.in file (MAKEFUN_INPUT_DIR overrides the
directory, as the local grader sets it) and writes /output/<id>.out.
"""

import os
from math import cbrt, gcd, isqrt


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, is_p in enumerate(sieve) if is_p]


PRIMES = small_primes()

PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p

# Below this, a remainder with no prime factor under 1000 must be prime
# (the next prime after 997 is 1009, and 1009^2 = 1018081).
PRIME_BELOW = 1018081

# Deterministic Miller-Rabin base sets (strong pseudoprime thresholds):
#   n < 4759123141          -> bases 2, 7, 61
#   n < 2152302898747       -> first five primes
#   otherwise (n < 2^64)    -> Sinclair's seven bases
MR_SMALL = (2, 7, 61)
MR_MID = (2, 3, 5, 7, 11)
MR_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic for n < 2^64; assumes no factor below 1000."""
    if n < 4759123141:
        bases = MR_SMALL
    elif n < 2152302898747:
        bases = MR_MID
    else:
        bases = MR_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def strip_small(n, out):
    """Remove every prime factor below 1000 from n, appending to out."""
    g = gcd(n, PRIMORIAL)
    if g == 1:
        return n
    # g is the squarefree product of the small primes dividing n.
    # Factor g by trial division; once p*p passes what is left of g,
    # the remainder of g is itself prime.
    for p in PRIMES:
        if p * p > g:
            break
        if g % p == 0:
            while n % p == 0:
                out.append(p)
                n //= p
            g //= p
            if g == 1:
                return n
    if g > 1:
        while n % g == 0:
            out.append(g)
            n //= g
    return n


def brent_split(n, c=1):
    """Return a nontrivial divisor of composite n (Brent's rho)."""
    y = 2
    g = 1
    r = 1
    q = 1
    while g == 1:
        x = y
        for _ in range(r // 8):
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
        for _ in range(r % 8):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            m = 64 if r - k > 64 else r - k
            for _ in range(m // 8):
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q = q * (x - y) % n
            for _ in range(m % 8):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += m
        r <<= 1
        if r > 1 << 24:
            return brent_split(n, c + 1)
    if g == n:
        # The batch caught the whole number; replay it step by step.
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
        if g == n:
            return brent_split(n, c + 1)
    return g


def split_pair(n1, n2):
    """Split two composites at once, iterating modulo n1 * n2.

    Returns (d1, d2) with each di a nontrivial divisor of ni, or None
    for a side whose batch caught the whole number (the caller then
    splits that side on its own with a different polynomial).
    """
    pending = [0, 1]
    ns = (n1, n2)
    found = [None, None]
    mod = n1 * n2
    y = 2
    c = 1
    q = 1
    r = 1
    while pending:
        x = y
        for _ in range(r // 8):
            y = (y * y + c) % mod
            y = (y * y + c) % mod
            y = (y * y + c) % mod
            y = (y * y + c) % mod
            y = (y * y + c) % mod
            y = (y * y + c) % mod
            y = (y * y + c) % mod
            y = (y * y + c) % mod
        for _ in range(r % 8):
            y = (y * y + c) % mod
        k = 0
        restart = False
        while k < r:
            m = 64 if r - k > 64 else r - k
            for _ in range(m // 8):
                y = (y * y + c) % mod
                q *= x - y
                y = (y * y + c) % mod
                q *= x - y
                y = (y * y + c) % mod
                q *= x - y
                y = (y * y + c) % mod
                q *= x - y
                y = (y * y + c) % mod
                q *= x - y
                y = (y * y + c) % mod
                q *= x - y
                y = (y * y + c) % mod
                q *= x - y
                y = (y * y + c) % mod
                q = q * (x - y) % mod
            for _ in range(m % 8):
                y = (y * y + c) % mod
                q = q * (x - y) % mod
            g = gcd(q, mod)
            k += m
            if g > 1:
                still = []
                for i in pending:
                    d = gcd(g, ns[i])
                    if 1 < d < ns[i]:
                        found[i] = d
                    elif d == ns[i]:
                        found[i] = None  # whole number caught; retry solo
                    else:
                        still.append(i)
                pending = still
                if not pending:
                    return found[0], found[1]
                # Continue with whoever is left, from the current
                # iterate reduced modulo their product.
                mod = 1
                for i in pending:
                    mod *= ns[i]
                y %= mod
                q = 1
                r = 1
                restart = True
                break
        if restart:
            continue
        r <<= 1
        if r > 1 << 24:
            return found[0], found[1]
    return found[0], found[1]


def factor_all(values):
    """Prime factorisations (sorted lists) for every value, in order."""
    results = [[] for _ in values]
    stack = []
    for i, n in enumerate(values):
        stack.append((i, strip_small(n, results[i])))
    prime_cache = {}
    while stack:
        to_split = []
        while stack:
            i, n = stack.pop()
            if n == 1:
                continue
            if n < PRIME_BELOW:
                results[i].append(n)
                continue
            root = isqrt(n)
            if root * root == n:
                stack.append((i, root))
                stack.append((i, root))
                continue
            guess = round(cbrt(n))
            for cand in (guess - 2, guess - 1, guess, guess + 1, guess + 2):
                if cand > 1 and cand * cand * cand == n:
                    stack.append((i, cand))
                    stack.append((i, cand))
                    stack.append((i, cand))
                    break
            else:
                prime = prime_cache.get(n)
                if prime is None:
                    prime = is_prime(n)
                    prime_cache[n] = prime
                if prime:
                    results[i].append(n)
                else:
                    to_split.append((i, n))
        if not to_split:
            break
        # Pair the largest remainders together for the shared search.
        to_split.sort(key=lambda item: -item[1])
        for j in range(0, len(to_split), 2):
            pair = to_split[j : j + 2]
            if len(pair) == 1:
                i, n = pair[0]
                d = brent_split(n)
                stack.append((i, d))
                stack.append((i, n // d))
            else:
                (i1, n1), (i2, n2) = pair
                if n1 == n2:
                    d = brent_split(n1)
                    for i, n in pair:
                        stack.append((i, d))
                        stack.append((i, n // d))
                    continue
                d1, d2 = split_pair(n1, n2)
                for (i, n), d in zip(pair, (d1, d2)):
                    if d is None:
                        d = brent_split(n, c=2)
                    stack.append((i, d))
                    stack.append((i, n // d))
    for factors in results:
        factors.sort()
    return results


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read().split()
    count = int(data[0])
    values = [int(token) for token in data[1 : 1 + count]]
    # Factor each distinct value once; repeats reuse the answer.
    unique = list(dict.fromkeys(values))
    factored = dict(zip(unique, factor_all(unique)))
    lines = [" ".join(map(str, factored[n])) for n in values]
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
