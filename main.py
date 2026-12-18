# Crack 128 Big Numbers - fastest Python factorer (fresh rewrite, 18 Dec 2026)
#
# Reads N then N integers X (2 <= X <= 2^62-1) from the single file in
# /input (or MAKEFUN_INPUT_DIR), writes each X's prime factors in
# non-decreasing order, space separated, one line per X, to
# /output/<id>.out (or MAKEFUN_OUTPUT_DIR).  With no input file it falls
# back to stdin/stdout so the public sample can be piped in.
#
# Layered strategy, cheapest C-level work first so Pollard-Brent only
# runs on genuinely hard remainders:
#   1. trial division by the primes up to 100 (multiplicities stripped);
#   2. deterministic Miller-Rabin for < 2^64 (Sinclair bases at the top
#      end) - planted strong pseudoprimes / Carmichael numbers fail it;
#   3. a gcd scan over chunked primorial products of the primes
#      101..100000, built at start-up: one math.gcd per ~6000-bit chunk
#      reveals every distinct prime factor in that chunk's range, far
#      cheaper in CPython than trial-dividing by each prime;
#   4. perfect square / cube checks (prime powers are then free);
#   5. Pollard's rho with Brent's cycle search and batched gcds.
# Duplicate inputs are answered from a cache.  Standard library only,
# fully deterministic (fixed rho seeds derived from n).

import os
import sys
from math import gcd, isqrt


def _sieve(limit):
    """All primes <= limit via an odd-only bytearray sieve."""
    size = (limit + 1) // 2
    flags = bytearray(b"\x01") * size
    flags[0] = 0
    for i in range(3, isqrt(limit) + 1, 2):
        if flags[i // 2]:
            step = i
            start = (i * i) // 2
            flags[start::step] = b"\x00" * ((size - 1 - start) // step + 1)
    return [2] + [2 * i + 1 for i in range(1, size) if flags[i]]


_PRIMES = _sieve(100000)
_SMALL = [p for p in _PRIMES if p <= 100]

# Chunked primorial products for primes 101..100000.  Each chunk is a
# (product, [primes in chunk]) pair; chunks are capped near 6000 bits
# so a gcd against a 62-bit remainder stays a cheap C-level reduction,
# while the whole scan is only a few dozen gcds.
_CHUNKS = []
_prod = 1
_bits = 0
_group = []
for _p in _PRIMES:
    if _p <= 100:
        continue
    _prod *= _p
    _bits += _p.bit_length()
    _group.append(_p)
    if _bits >= 6000:
        _CHUNKS.append((_prod, _group))
        _prod = 1
        _bits = 0
        _group = []
if _group:
    _CHUNKS.append((_prod, _group))
del _prod, _bits, _group, _p


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        # Jim Sinclair's seven bases, exact below 2^64.
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent(n):
    """One non-trivial factor of composite n via Pollard-Brent rho."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = (n % 1000003) + 2 + c
        m = 128
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # unlucky polynomial; retry with the next constant


def _split(m, out):
    """Append the prime factors of m (m > 1, no factor <= 100) to out."""
    stack = [m]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        if is_prime(n):
            out.append(n)
            continue
        root = isqrt(n)
        if root * root == n:
            stack.append(root)
            stack.append(root)
            continue
        # Cube check: float seed, then exact adjustment.
        cbrt = round(n ** (1.0 / 3.0))
        for cand in (cbrt - 1, cbrt, cbrt + 1):
            if cand > 1 and cand * cand * cand == n:
                stack.extend((cand, cand, cand))
                break
        else:
            d = _brent(n)
            stack.append(d)
            stack.append(n // d)


def factor(x):
    """Sorted prime factors of x, with multiplicity."""
    out = []
    m = x
    for p in _SMALL:
        if p * p > m:
            break
        while m % p == 0:
            out.append(p)
            m //= p
        if m == 1:
            return out
    if m == 1:
        return out
    if is_prime(m):
        out.append(m)
        return out
    # Gcd scan over the primorial chunks, ascending.  A chunk whose
    # smallest prime already exceeds sqrt(m) cannot hold a factor of a
    # composite m other than m itself, and is_prime above has ruled
    # that out, so the scan can stop there and hand over to rho.
    for product, group in _CHUNKS:
        if m == 1:
            break
        if group[0] * group[0] > m:
            break
        g = gcd(m, product)
        if g == 1:
            continue
        # Every distinct prime factor of m inside this chunk divides g;
        # trial-divide only this chunk's primes to strip them fully.
        for p in group:
            if p * p > m:
                break
            while m % p == 0:
                out.append(p)
                m //= p
            if m == 1:
                break
        if m > 1 and is_prime(m):
            out.append(m)
            m = 1
            break
    if m > 1:
        _split(m, out)
    out.sort()
    return out


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    count = nums[0]
    values = nums[1:1 + count]
    cache = {}
    lines = []
    for v in values:
        line = cache.get(v)
        if line is None:
            line = " ".join(map(str, factor(v)))
            cache[v] = line
        lines.append(line)
    return ("\n".join(lines) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        result = solve(fh.read())
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "wb") as fh:
        fh.write(result)
    try:
        os.chmod(out_path, 0o644)
    except OSError:
        pass


if __name__ == "__main__":
    main()
