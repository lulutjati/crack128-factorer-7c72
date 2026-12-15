import os
from math import gcd, isqrt

# Small primes up to 1000, sieved once at start-up (a few hundred
# operations) together with their product.  One C-implemented gcd
# against that product tells whether a number has any prime factor
# <= 1000 at all, which replaces 168 Python-level trial divisions
# for the many inputs that have none.
def _sieve():
    limit = 1000
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0] = flags[1] = 0
    for i in range(2, 32):
        if flags[i]:
            flags[i * i:limit + 1:i] = b"\x00" * ((limit - i * i) // i + 1)
    primes = [i for i in range(2, limit + 1) if flags[i]]
    product = 1
    for p in primes:
        product *= p
    return primes, product


_SMALL, _PRIMORIAL = _sieve()

# Deterministic Miller-Rabin bases for n < 2**64 (Sinclair's set).
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
# Smaller proven sets for smaller n, so easy cases pay for fewer
# modular exponentiations.
_BASES_SMALL = (2, 3, 5, 7, 11)              # n < 1_152_302_898_747
_BASES_MID = (2, 3, 5, 7, 11, 13, 17)        # n < 3_474_749_660_383


def _is_prime(n):
    """Exact primality for odd n with no prime factor <= 1000, n > 1000."""
    nm1 = n - 1
    s = ((nm1 & -nm1).bit_length()) - 1
    d = nm1 >> s
    if n < 1152302898747:
        bases = _BASES_SMALL
    elif n < 3474749660383:
        bases = _BASES_MID
    else:
        bases = _BASES_64
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def _fermat(n, limit):
    """A factor of n if it is a product of two close factors, else None.

    Bounded search downward from sqrt(n): the brief's own sample
    (1000000007 * 1000000009) falls out on the first step.
    """
    a = isqrt(n) + 1
    for _ in range(limit):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2:
            return a - b
        a += 1
    return None


def _seeded(n):
    """Deterministic start and polynomial constant derived from n."""
    seed = (n * 0x9E3779B97F4A7C15) >> 32
    return 2 + seed % (n - 3), 1 + (seed >> 20) % 100000


def _rho(n):
    """A nontrivial factor of composite n (no factor <= 1000).

    Brent's cycle search with the differences batched into one
    product per block, so a gcd is paid only every block instead of
    every step.  The product is reduced modulo n only every eight
    steps: letting it grow for a short run trades several modular
    reductions for plain multiplications, which CPython does faster
    at these sizes.  Start and polynomial are derived from n itself,
    so runs are byte-identical; a failed polynomial retries with the
    next constant.
    """
    attempt = 0
    while True:
        attempt += 1
        seed = (n * 0x9E3779B97F4A7C15 + attempt * 0x2545F4914F6CDD1D) >> 32
        y = 2 + seed % (n - 3)
        c = 1 + (seed >> 20) % 100000
        m = 256
        g = 1
        r = 1
        q = 1
        x = y
        ys = y
        while g == 1:
            x = y
            i = r
            while i:
                y = (y * y + c) % n
                i -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                block = r - k
                if block > m:
                    block = m
                i = block
                while i >= 8:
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
                    q *= x - y
                    q %= n
                    i -= 8
                while i:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i -= 1
                g = gcd(q, n)
                k += m
            r <<= 1
            if r == 2048 and g == 1:
                # No factor in the first rounds, so the smallest
                # factor is probably large.  Spend a bounded Fermat
                # search here: close-factor products fall out at
                # once, while for a genuinely hard semiprime this
                # costs a fraction of a percent of the rho search
                # still ahead.
                d = _fermat(n, 1024)
                if d is not None:
                    return d
        if g == n:
            # The collision was inside the last block; walk it again
            # one step at a time to isolate the factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Whole modulus collided at once; try another polynomial.


def _batch_rho(jobs):
    """Split several composite residuals with one rho search.

    jobs is a list of (n, out) pairs.  Returns (splits, failed):
    splits holds (n, out, d) with d a nontrivial factor of n, and
    failed holds jobs whose polynomial degenerated (the caller
    retries those one at a time).

    The search runs modulo the product N of the active moduli:
    iterating y -> y*y + c modulo N iterates it modulo every n at
    once, and CPython's C arithmetic on the wider modulus costs far
    less than running a Python-level loop per number, so a group of
    hard semiprimes is cracked in about the step count of its
    hardest member.  When a block's gcd exposes a factor of some
    members, those leave the group and the state is reduced modulo
    the remaining product, so easy members stop slowing the rest.
    """
    active = list(jobs)
    splits = []
    failed = []
    modulus = 1
    for n, _ in active:
        modulus *= n
    y, c = _seeded(modulus)
    m = 256
    r = 1
    q = 1
    x = y
    while active:
        x = y
        i = r
        while i:
            y = (y * y + c) % modulus
            i -= 1
        k = 0
        while k < r and active:
            ys = y
            block = r - k
            if block > m:
                block = m
            i = block
            if len(active) == 1:
                # Back to a single modulus: the short unreduced
                # product run is again the faster inner loop.
                while i >= 8:
                    y = (y * y + c) % modulus
                    q *= x - y
                    y = (y * y + c) % modulus
                    q *= x - y
                    y = (y * y + c) % modulus
                    q *= x - y
                    y = (y * y + c) % modulus
                    q *= x - y
                    y = (y * y + c) % modulus
                    q *= x - y
                    y = (y * y + c) % modulus
                    q *= x - y
                    y = (y * y + c) % modulus
                    q *= x - y
                    y = (y * y + c) % modulus
                    q *= x - y
                    q %= modulus
                    i -= 8
                while i:
                    y = (y * y + c) % modulus
                    q = q * (x - y) % modulus
                    i -= 1
            else:
                while i:
                    y = (y * y + c) % modulus
                    q = q * (x - y) % modulus
                    i -= 1
            g = gcd(q, modulus)
            k += m
            if g > 1:
                remaining = []
                for n, out in active:
                    gi = gcd(g, n)
                    if gi == 1:
                        remaining.append((n, out))
                    elif gi < n:
                        splits.append((n, out, gi))
                    else:
                        # The whole of n collided inside this block;
                        # walk the block again modulo n alone.
                        t = ys % n
                        xx = x % n
                        d = 1
                        while d == 1:
                            t = (t * t + c) % n
                            d = gcd(xx - t, n)
                        if d < n:
                            splits.append((n, out, d))
                        else:
                            failed.append((n, out))
                if len(remaining) < len(active):
                    active = remaining
                    if not active:
                        break
                    modulus = 1
                    for n, _ in active:
                        modulus *= n
                    x %= modulus
                    y %= modulus
                    q = 1
                else:
                    q = 1
        r <<= 1
        if r == 2048 and active:
            # As in _rho: a bounded Fermat search per surviving
            # member, cheap against the rho search still ahead.
            remaining = []
            for n, out in active:
                d = _fermat(n, 1024)
                if d is None:
                    remaining.append((n, out))
                else:
                    splits.append((n, out, d))
            if len(remaining) < len(active):
                active = remaining
                if active:
                    modulus = 1
                    for n, _ in active:
                        modulus *= n
                    y %= modulus
                    q = 1
    return splits, failed


def _solve(numbers):
    """Map each distinct input to its sorted prime factors."""
    factors = {x: [] for x in numbers}
    queue = [(x, factors[x]) for x in factors]
    pending = []
    small = _SMALL
    primorial = _PRIMORIAL
    while queue or pending:
        while queue:
            n, out = queue.pop()
            while n > 1:
                g = gcd(n, primorial)
                if g > 1:
                    # Extract every small prime dividing n, with its
                    # full multiplicity.  g is squarefree, so once
                    # it is exhausted no small factor remains.
                    for p in small:
                        if g % p == 0:
                            while n % p == 0:
                                out.append(p)
                                n //= p
                            g //= p
                            if g == 1:
                                break
                    continue
                if _is_prime(n):
                    out.append(n)
                    break
                root = isqrt(n)
                if root * root == n:
                    queue.append((root, out))
                    queue.append((root, out))
                    break
                pending.append((n, out))
                break
        if pending:
            # Largest residuals first: they are the likeliest to be
            # hard, and grouping similar sizes keeps the shared
            # search from being paced by one outlier among easy
            # numbers (easy ones still leave as soon as they split).
            pending.sort(key=lambda job: job[0], reverse=True)
            group, pending = pending[:6], pending[6:]
            if len(group) == 1:
                n, out = group[0]
                d = _rho(n)
                queue.append((d, out))
                queue.append((n // d, out))
            else:
                splits, failed = _batch_rho(group)
                for n, out, d in splits:
                    queue.append((d, out))
                    queue.append((n // d, out))
                for n, out in failed:
                    d = _rho(n)
                    queue.append((d, out))
                    queue.append((n // d, out))
    for out in factors.values():
        out.sort()
    return factors


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    numbers = [int(token) for token in data[1:1 + count]]
    factors = _solve(numbers)
    lines = [" ".join(map(str, factors[x])) for x in numbers]
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


main()
