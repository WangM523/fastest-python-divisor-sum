import os
from math import gcd, isqrt

# Odd primes below 100 and their product, for one-gcd trial division.
_SMALL = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
          53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p

# Deterministic Miller-Rabin bases for n < 2**64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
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


def _pollard_one(n, c=1):
    """A nontrivial factor of composite n, by Brent's rho."""
    while True:
        y = 2
        r = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                q = 1
                ys = y
                lim = r - k
                if lim > 256:
                    lim = 256
                rem = lim
                while rem >= 16:
                    for _ in range(16):
                        y = (y * y + c) % n
                        q *= x - y
                    q %= n
                    rem -= 16
                for _ in range(rem):
                    y = (y * y + c) % n
                    q *= x - y
                q %= n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _pollard_batch(ns):
    """One nontrivial factor of each composite in ns.

    Brent's rho runs once modulo the product of the numbers, so a
    single Python loop advances the walk modulo every number at
    once; the batch gcd is then split per number.  Numbers that
    resist (both factors hit in the same step) fall back to the
    single-number search with a different constant.
    """
    result = {}
    fallback = []
    pending = list(ns)
    modulus = 1
    for n in pending:
        modulus *= n
    y = 2
    r = 1
    while pending and r <= 1 << 21:
        x = y
        for _ in range(r):
            y = (y * y + 1) % modulus
        k = 0
        while k < r and pending:
            q = 1
            ys = y
            lim = r - k
            if lim > 256:
                lim = 256
            rem = lim
            while rem >= 4:
                for _ in range(4):
                    y = (y * y + 1) % modulus
                    q *= x - y
                q %= modulus
                rem -= 4
            for _ in range(rem):
                y = (y * y + 1) % modulus
                q *= x - y
            q %= modulus
            if gcd(q, modulus) != 1:
                still = []
                for n in pending:
                    gn = gcd(q, n)
                    if gn == 1:
                        still.append(n)
                    elif gn == n:
                        xx = x % n
                        yy = ys % n
                        found = None
                        for _ in range(lim):
                            yy = (yy * yy + 1) % n
                            gg = gcd(xx - yy, n)
                            if gg != 1:
                                if gg != n:
                                    found = gg
                                break
                        if found is not None:
                            result[n] = found
                        else:
                            # x**2 + 1 from 2 cycles in step modulo
                            # both factors of n; retry it alone with
                            # another constant instead of letting it
                            # stall the whole batch.
                            fallback.append(n)
                    else:
                        result[n] = gn
                if len(still) < len(pending):
                    pending = still
                    if not pending:
                        break
                    modulus = 1
                    for n in pending:
                        modulus *= n
                    y %= modulus
                    x %= modulus
            k += 256
        r <<= 1
    for n in pending + fallback:
        result[n] = _pollard_one(n, 2)
    return result


def _cube_root(n):
    """Exact cube root of n, or None if n is not a perfect cube."""
    r = round(n ** (1.0 / 3.0))
    for cand in (r - 2, r - 1, r, r + 1, r + 2):
        if cand > 1 and cand * cand * cand == n:
            return cand
    return None


def _factor_all(roots):
    """Map each root to a tuple of its prime factors, with multiplicity."""
    memo = {1: ()}
    deps = {}
    pending = set(roots)
    while pending:
        hard = []
        for m in list(pending):
            if m in memo:
                pending.discard(m)
                continue
            if m in deps:
                children = deps[m]
                if all(child in memo for child in children):
                    factors = ()
                    for child in children:
                        factors += memo[child]
                    memo[m] = factors
                    pending.discard(m)
                else:
                    pending.update(c for c in children if c not in memo)
                continue
            root = isqrt(m)
            if root * root == m:
                deps[m] = (root, root)
                pending.add(root)
            elif _is_prime(m):
                memo[m] = (m,)
                pending.discard(m)
            else:
                cube = _cube_root(m)
                if cube is not None:
                    deps[m] = (cube, cube, cube)
                    pending.add(cube)
                else:
                    hard.append(m)
        if hard:
            # Batch similar-sized hard composites three at a time.
            hard.sort(key=int.bit_length, reverse=True)
            for i in range(0, len(hard), 3):
                group = hard[i:i + 3]
                if len(group) == 1:
                    splits = {group[0]: _pollard_one(group[0])}
                else:
                    splits = _pollard_batch(group)
                for m, d in splits.items():
                    deps[m] = (d, m // d)
                    pending.add(d)
                    pending.add(m // d)
    return memo


def _sigma_from_factors(factors, result):
    factors = sorted(factors)
    i = 0
    nf = len(factors)
    while i < nf:
        p = factors[i]
        term = 1
        power = 1
        while i < nf and factors[i] == p:
            power *= p
            term += power
            i += 1
        result *= term
    return result


def _answers(values):
    # Strip factors of 2 and odd primes below 100 from each value,
    # keeping the sigma multiplier those factors contribute.
    jobs = {}  # value -> (multiplier, remaining)
    for v in values:
        if v in jobs:
            continue
        n = v
        result = 1
        e = (n & -n).bit_length() - 1
        if e:
            result = (1 << (e + 1)) - 1
            n >>= e
        if n > 1:
            g = gcd(n, _PRIMORIAL)
            if g > 1:
                for p in _SMALL:
                    if g % p == 0:
                        term = 1
                        power = 1
                        while n % p == 0:
                            n //= p
                            power *= p
                            term += power
                        result *= term
                        g //= p
                        if g == 1:
                            break
        jobs[v] = (result, n)
    roots = [n for _, n in jobs.values() if n >= 10201]
    memo = _factor_all(roots) if roots else {1: ()}
    answers = {}
    for v, (result, n) in jobs.items():
        if n == 1:
            answers[v] = result
        elif n < 10201:
            # No factor below 100, so a remainder this small is prime.
            answers[v] = result * (n + 1)
        else:
            answers[v] = _sigma_from_factors(memo[n], result)
    return answers


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        import sys
        data = sys.stdin.buffer.read()
        name = None
    nums = list(map(int, data.split()))
    if not nums:
        return
    values = nums[1:1 + nums[0]]
    answers = _answers(values)
    text = "\n".join(str(answers[v]) for v in values) + "\n"
    if name is not None:
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)
    else:
        import sys
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
