"""Fastest Python factorer for integers 2 <= X <= 2^62 - 1.

Strategy (pure standard library, deterministic):
  1. Trial-divide by the primes up to 100.
  2. Scan primorial chunks: table.bin holds the products of the primes
     101..100000 in ~10000-bit chunks.  One C-level gcd(m, chunk_product)
     per chunk reveals every distinct prime factor of m inside that
     chunk's range, far faster than trial-dividing by each prime.
     Chunks are scanned in ascending order with Miller-Rabin checkpoints
     (after the chunks covering 10000 and 31623, and at the end) so a
     prime remainder stops the scan early.  Past 31623 the scan only
     continues while m < 2^44 or a factor above 10000 was already found;
     otherwise Pollard-Brent is expected to be cheaper than more gcds.
  3. Deterministic Miller-Rabin for < 2^64: bases (2, 7, 61) below
     4,759,123,141, bases (2, 3, 5, 7, 11) below 2,152,302,898,747,
     and Jim Sinclair's seven bases above that.  This rejects the
     strong pseudoprimes / Carmichael numbers a weak test would pass.
  4. Perfect-square and perfect-cube checks (prime powers are free).
  5. Pollard's rho with Brent's cycle search for the remaining
     composite: segment snapshots at powers of two, differences batched
     into one product with a gcd every 128 steps, inner loop unrolled
     by four with the batch product reduced every four steps.

Reads /input/<id>.in and writes /output/<id>.out as the grader does;
with no /input file it falls back to stdin/stdout (the public sample).
Duplicate inputs are answered from a cache.
"""

import os
import sys
from array import array
from math import cbrt, gcd, isqrt

# (lo, hi, table_offset, table_length, prime_idx_lo, prime_idx_hi, mr_point)
# prime indices refer to the uint32 prime list stored after the chunk
# products in table.bin (all primes <= 100000, little-endian).
_CHUNK_META = (
    (101, 6827, 0, 1198, 25, 878, 0),
    (6829, 13537, 1198, 1204, 878, 1603, 1),
    (13553, 20261, 2402, 1206, 1603, 2290, 0),
    (20269, 26953, 3608, 1211, 2290, 2957, 0),
    (26959, 33769, 4819, 1229, 2957, 3617, 1),
    (33773, 40471, 6048, 1186, 3617, 4242, 0),
    (40483, 47161, 7234, 1205, 4242, 4867, 0),
    (47189, 53899, 8439, 1221, 4867, 5492, 0),
    (53917, 60679, 9660, 1235, 5492, 6117, 0),
    (60689, 67559, 10895, 1226, 6117, 6731, 0),
    (67567, 74197, 12121, 1187, 6731, 7320, 0),
    (74201, 80803, 13308, 1196, 7320, 7909, 0),
    (80809, 87541, 14504, 1205, 7909, 8498, 0),
    (87547, 94207, 15709, 1213, 8498, 9087, 0),
    (94219, 99991, 16922, 1046, 9087, 9592, 1),
)
_PRIMES_OFFSET = 17968
_PRIMES_COUNT = 9592
_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
          53, 59, 61, 67, 71, 73, 79, 83, 89, 97)


def _load_table():
    """Return (chunks, primes); chunks carry the product as an int."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        'table.bin')
    try:
        with open(path, 'rb') as fh:
            blob = fh.read()
    except OSError:
        blob = None
    if blob is not None and len(blob) >= _PRIMES_OFFSET + 4 * _PRIMES_COUNT:
        chunks = [(lo, hi, int.from_bytes(blob[off:off + ln], 'big'),
                   pi, pj, mr)
                  for lo, hi, off, ln, pi, pj, mr in _CHUNK_META]
        primes = array('I')
        primes.frombytes(blob[_PRIMES_OFFSET:
                              _PRIMES_OFFSET + 4 * _PRIMES_COUNT])
        if sys.byteorder != 'little':
            primes.byteswap()
        return chunks, primes
    # Fallback (table.bin missing): sieve and rebuild the same chunks.
    from itertools import compress
    n = 100000
    sieve = bytearray(b'\x01') * (n + 1)
    sieve[0:2] = b'\x00\x00'
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i::i] = b'\x00' * (((n - i * i) // i) + 1)
    primes = list(compress(range(n + 1), sieve))
    chunks = []
    for lo, hi, _off, _ln, pi, pj, mr in _CHUNK_META:
        prod = 1
        for idx in range(pi, pj):
            prod *= primes[idx]
        chunks.append((lo, hi, prod, pi, pj, mr))
    return chunks, primes


_CHUNKS, _PRIMES = _load_table()


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, n > 100)."""
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def _brent(n):
    """Return a nontrivial divisor of composite odd n (Pollard-Brent)."""
    c = 1
    while True:
        y = 2
        q = 1
        g = 1
        r = 1
        while g == 1:
            x = y
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 128 if r - k > 128 else r - k
                if lim & 3 == 0:
                    for _ in range(lim >> 2):
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        q %= n
                else:
                    for _ in range(lim):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                g = gcd(q, n)
                k += lim
            r <<= 1
        if g == n:
            # Both factors landed in the last batch: redo it step by step.
            g = 1
            y = ys
            while g == 1:
                y = (y * y + c) % n
                g = gcd(x - y, n)
            if g == n:
                c += 2  # exact cycle modulo n; retry another polynomial
                continue
        return g


def _factor_hard(m, out, known_composite=False):
    """Append the prime factors of m (no prime factor <= 100000)."""
    stack = [(m, known_composite)]
    while stack:
        m, known = stack.pop()
        if m == 1:
            continue
        if not known and is_prime(m):
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append((r, False))
            stack.append((r, False))
            continue
        r = round(cbrt(m))
        for rr in (r - 1, r, r + 1):
            if rr > 1 and rr * rr * rr == m:
                stack.append((rr, False))
                stack.append((rr, False))
                stack.append((rr, False))
                break
        else:
            d = _brent(m)
            stack.append((d, False))
            stack.append((m // d, False))


def factor(x):
    """Return the sorted list of prime factors of x with multiplicity."""
    out = []
    m = x
    for p in _SMALL:
        if p * p > m:
            break
        if m % p == 0:
            while m % p == 0:
                out.append(p)
                m //= p
            if m == 1:
                return out
    if m < 10201:  # no factor <= 100 and m < 101^2, so m is prime
        out.append(m)
        return out
    changed = True          # m not yet Miller-Rabin checked
    known_composite = False
    extracted_big = False   # a factor above 10000 was found by scanning
    for lo, hi, prod, pi, pj, mr_point in _CHUNKS:
        if lo > 31623 and m >= (1 << 44) and not extracted_big:
            break
        if m < lo * lo:
            out.append(m)
            return sorted(out)
        g = gcd(m, prod)
        if g > 1:
            changed = True
            known_composite = False
            if lo > 10000:
                extracted_big = True
            if g < lo * lo:
                # g's prime factors all lie in [lo, hi]; a composite g
                # would be at least lo^2, so g itself is prime.
                p = g
                while m % p == 0:
                    out.append(p)
                    m //= p
            else:
                gg = g
                for idx in range(pi, pj):
                    p = _PRIMES[idx]
                    if p * p > gg:
                        break
                    if gg % p == 0:
                        while gg % p == 0:
                            gg //= p
                        while m % p == 0:
                            out.append(p)
                            m //= p
                    if gg == 1:
                        break
                if gg > 1:
                    p = gg
                    while m % p == 0:
                        out.append(p)
                        m //= p
            if m == 1:
                return sorted(out)
        if m <= hi * hi:
            # Every prime <= hi was scanned; a composite m would have a
            # prime factor <= sqrt(m) <= hi, contradiction.  m is prime.
            out.append(m)
            return sorted(out)
        if mr_point and changed:
            changed = False
            if is_prime(m):
                out.append(m)
                return sorted(out)
            known_composite = True
            r = isqrt(m)
            if r * r == m:
                _factor_hard(r, out)
                _factor_hard(r, out)
                return sorted(out)
    if known_composite:
        _factor_hard(m, out, known_composite=True)
    elif is_prime(m):
        out.append(m)
    else:
        _factor_hard(m, out, known_composite=True)
    return sorted(out)


def main():
    in_path = None
    out_path = None
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    for name in names:
        if name.endswith('.in'):
            in_path = os.path.join(in_dir, name)
            out_path = os.path.join(out_dir, name[:-3] + '.out')
            break
    if in_path is not None:
        with open(in_path, 'rb') as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        line = cache.get(x)
        if line is None:
            line = ' '.join(map(str, factor(x)))
            cache[x] = line
        lines.append(line)
    text = '\n'.join(lines) + '\n'
    if out_path is not None:
        fd = os.open(out_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
        try:
            os.write(fd, text.encode())
        finally:
            os.close(fd)
        os.chmod(out_path, 0o644)
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()
