"""Factor up to 128 integers below 2^62, fastest in pure Python.

Strategy, tuned by benchmark against a reference-style implementation
(trial division by primes < 1000, 7-base Miller-Rabin, solo Pollard-Brent):

* Small factors are stripped with ONE gcd against the primorial of the
  primes <= 251 (a single C call), instead of 168 trial divisions.
* Primality is deterministic Miller-Rabin with size-tiered base sets
  (proven bounds), so smaller primes pay for fewer, smaller bases.
* Perfect squares are caught with isqrt before Miller-Rabin, cubes
  after it, so prime powers never reach rho.
* Composite leftovers are split by Pollard's rho with Brent's cycle
  search, batched gcd every 96 steps.  Several numbers are run at
  once inside one CRT-packed modulus N = product of their values:
  iterating y = y*y + c (mod N) advances every component's rho walk
  simultaneously, one gcd(q, N) checks them all, and a component is
  dropped from the modulus as soon as it splits, so the packed walk
  costs roughly 0.7x the sum of solo walks.  A component whose walk
  collides modulo both its factors is restarted with the next c.
* Duplicate inputs are answered from a cache.

Reads the sole file in $MAKEFUN_INPUT_DIR (default /input), writes the
matching .out file in $MAKEFUN_OUTPUT_DIR (default /output).

Tuned constants (benchmarked): strip bound 251, CRT pack width 6,
rho gcd batch 96.  On the kit examples this runs at roughly
0.66-0.73x the CPU of the reference-style baseline.
"""

import os
from math import gcd, isqrt, prod

# Primes up to 1000; only those <= STRIP are used for stripping.
_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
    211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277,
    281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359,
    367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439,
    443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521,
    523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607,
    613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683,
    691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773,
    787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863,
    877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967,
    971, 977, 983, 991, 997,
)

STRIP = 251                 # strip prime factors <= STRIP via one gcd
PACK = 6                    # numbers per CRT-packed rho modulus
BATCH = 96                  # rho steps between gcd checks
_R_CAP = 1 << 18            # Brent phase cap; restart with next c past it

_STRIP_PRIMES = tuple(p for p in _PRIMES if p <= STRIP)
_PRIMORIAL = prod(_STRIP_PRIMES)
# After stripping, a leftover below this has no factor <= STRIP and is
# too small to be a product of two larger primes: it is prime.
_SMALL_PRIME = next((p for p in _PRIMES if p > STRIP), 1009) ** 2


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62 (n odd, no factor <= 251).

    Base sets are the proven ones for each size tier: first-k-prime sets
    below their smallest strong pseudoprime, {2, 7, 61} below
    4,759,123,141, and Sinclair's seven bases below 2^64.
    """
    if n < 4759123141:
        bases = (2, 7, 61) if n >= 1373653 else (2, 3)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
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


def _rho_pack(jobs, c, parts, failed):
    """Split every (root, n) in jobs with one packed Brent rho walk.

    Appends (root, part) split pieces to parts; appends jobs whose walk
    failed (collision modulo the whole n, or phase cap) to failed, to
    be retried with a different polynomial constant.
    """
    active = jobs
    modulus = prod(n for _, n in active)
    y = 2
    q = 1
    r = 1
    while active:
        x = y
        for _ in range(r):
            y = (y * y + c) % modulus
        k = 0
        while k < r and active:
            batch = BATCH if r - k > BATCH else r - k
            ys = y
            for _ in range(batch):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            k += batch
            g_all = gcd(q, modulus)
            if g_all == 1:
                continue
            remaining = []
            for root, n in active:
                g = gcd(g_all, n)
                if g == 1:
                    remaining.append((root, n))
                elif g < n:
                    parts.append((root, g))
                    parts.append((root, n // g))
                else:
                    # q vanished modulo all of n: replay this batch
                    # step by step to find a proper factor, if any.
                    xi = x % n
                    yi = ys % n
                    found = 0
                    for _ in range(batch):
                        yi = (yi * yi + c) % n
                        g = gcd(xi - yi, n)
                        if g > 1:
                            if g < n:
                                found = g
                            break
                    if found:
                        parts.append((root, found))
                        parts.append((root, n // found))
                    else:
                        failed.append((root, n))
            active = remaining
            if active:
                # Drop solved/failed components from the modulus; the
                # residues of the rest are unchanged by reducing mod
                # the smaller product.
                modulus = prod(n for _, n in active)
                y %= modulus
                x %= modulus
                q %= modulus
        r <<= 1
        if r > _R_CAP and active:
            failed.extend(active)
            active = []


def _factor_distinct(values):
    """Map each distinct input value to its sorted prime factor list."""
    factors = {v: [] for v in values}
    stack = [(v, v) for v in values]   # (root, part) awaiting classify
    jobs = []                          # (root, n) composite, needs rho
    while stack or jobs:
        while stack:
            root, n = stack.pop()
            out = factors[root]
            # Strip small prime factors with one primorial gcd.
            g = gcd(n, _PRIMORIAL)
            if g > 1:
                # g is the squarefree product of the stripped primes
                # dividing n; peel them off smallest first.
                for p in _STRIP_PRIMES:
                    if p * p > g:
                        break
                    if g % p == 0:
                        g //= p
                        while n % p == 0:
                            n //= p
                            out.append(p)
                if g > 1:  # last stripped prime factor
                    while n % g == 0:
                        n //= g
                        out.append(g)
            if n == 1:
                continue
            if n < _SMALL_PRIME:
                out.append(n)
                continue
            root_n = isqrt(n)
            if root_n * root_n == n:
                stack.append((root, root_n))
                stack.append((root, root_n))
                continue
            if _is_prime(n):
                out.append(n)
                continue
            if n > 10 ** 9:
                # Perfect cube?  Float cube root is within 1 here;
                # verify by cubing, so rounding can only cost time.
                t = round(n ** (1.0 / 3.0))
                for cand in (t, t - 1, t + 1):
                    if cand > 1 and cand * cand * cand == n:
                        stack.append((root, cand))
                        stack.append((root, cand))
                        stack.append((root, cand))
                        break
                else:
                    jobs.append((root, n))
            else:
                jobs.append((root, n))
        if jobs:
            parts = []
            # Largest first: similar-difficulty jobs pack together,
            # so components finish (and drop out) in sync.
            pending = sorted(jobs, key=lambda t: -t[1])
            jobs = []
            c = 1
            while pending:
                failed = []
                for i in range(0, len(pending), PACK):
                    _rho_pack(pending[i:i + PACK], c, parts, failed)
                pending = failed
                c += 1
            stack.extend(parts)
    for out in factors.values():
        out.sort()
    return factors


def solve_bytes(data):
    """Input bytes -> output bytes (one factor line per number)."""
    nums = list(map(int, data.split()))
    values = nums[1:1 + nums[0]]
    factors = _factor_distinct(set(values))
    lines = {v: " ".join(map(str, f)) for v, f in factors.items()}
    return ("\n".join(lines[v] for v in values) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "wb") as fh:
        fh.write(solve_bytes(data))


if __name__ == "__main__":
    main()
