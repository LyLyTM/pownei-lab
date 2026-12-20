"""Exact small-scale simulation of arXiv:2612.28145.

Powerful neighbours and a divisor-count obstruction for consecutive
integers (Qi-Yang Zheng, submitted 17 Dec 2026).

Everything here is exact integer arithmetic (standard library only):
sieve divisor counts, powerful / k-full oracles, the Section 5 finite
enumeration replicated at reduced (and, for the counts, full) ranges,
the Lemma 3.2 gain constants, and the Section 6 elementary families.
The spectral height input (Input 3.1 of the paper) is *not* verified
here; the finite classification of Lemma 5.1 and the counts of
Section 5 are independent of it, exactly as the paper states.
"""

from __future__ import annotations

import bisect
import math
import random
from collections import Counter
from fractions import Fraction

# ---------------------------------------------------------------- primes

def primes_upto(n: int) -> list[int]:
    if n < 2:
        return []
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:n + 1:i] = b"\x00" * (((n - i * i) // i) + 1)
    return [i for i in range(n + 1) if sieve[i]]


def iroot(n: int, k: int) -> int:
    """floor(n ** (1/k)) for n >= 0, exact."""
    if n <= 0:
        return 0
    if k == 1:
        return n
    x = int(round(n ** (1.0 / k))) + 2 if n < 10 ** 300 else 1 << (n.bit_length() // k + 2)
    while x ** k > n:
        x -= 1
    while (x + 1) ** k <= n:
        x += 1
    return x


def is_square(n: int) -> bool:
    if n < 0:
        return False
    r = math.isqrt(n)
    return r * r == n


def is_cube(n: int) -> bool:
    if n < 0:
        return False
    c = iroot(n, 3)
    return c ** 3 == n


# ------------------------------------------------------- factorisation

_SMALL_PRIMES = primes_upto(1000)


def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin for n < 3.3e24 (first 13 prime bases
    are in fact deterministic far beyond the ranges used here)."""
    if n < 2:
        return False
    for p in _SMALL_PRIMES[:25]:
        if n % p == 0:
            return n == p
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_rho(n: int, rng: random.Random) -> int:
    """Brent's variant of Pollard rho; returns a nontrivial factor."""
    if n % 2 == 0:
        return 2
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
        m = 128
        g, r, q = 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g


def factorize(n: int) -> dict[int, int]:
    """Exact prime factorisation {p: exponent} for n >= 1."""
    if n < 1:
        raise ValueError("n must be positive")
    out: dict[int, int] = {}
    for p in _SMALL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
    rng = random.Random(1234567)

    def rec(m: int) -> None:
        if m == 1:
            return
        if is_prime(m):
            out[m] = out.get(m, 0) + 1
            return
        d = _pollard_rho(m, rng)
        rec(d)
        rec(m // d)

    rec(n)
    return dict(sorted(out.items()))


def tau_of_factors(fac: dict[int, int]) -> int:
    t = 1
    for e in fac.values():
        t *= e + 1
    return t


def tau(n: int) -> int:
    return tau_of_factors(factorize(n))


def tau_sieve(n: int) -> list[int]:
    """tau(m) for all m <= n by a linear sieve."""
    tau_arr = [0] * (n + 1)
    if n >= 1:
        tau_arr[1] = 1
    spf = [0] * (n + 1)
    primes: list[int] = []
    exp = [0] * (n + 1)
    for i in range(2, n + 1):
        if spf[i] == 0:
            spf[i] = i
            primes.append(i)
            exp[i] = 1
            tau_arr[i] = 2
        for p in primes:
            if p > spf[i] or i * p > n:
                break
            spf[i * p] = p
            if p == spf[i]:
                exp[i * p] = exp[i] + 1
                tau_arr[i * p] = tau_arr[i] // (exp[i] + 1) * (exp[i] + 2)
                break
            exp[i * p] = 1
            tau_arr[i * p] = tau_arr[i] * 2
    return tau_arr


# ------------------------------------------------- powerful / k-full

def is_powerful(n: int) -> bool:
    """Every prime exponent >= 2 (1 included, as in the paper)."""
    return all(e >= 2 for e in factorize(n).values())


def is_k_full(n: int, k: int) -> bool:
    return all(e >= k for e in factorize(n).values())


def odd_part(n: int) -> int:
    while n % 2 == 0:
        n //= 2
    return n


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


def odd_min_exponent(n: int) -> int | None:
    """Minimum exponent among odd prime factors; None if odd part is 1."""
    exps = [e for p, e in factorize(n).items() if p > 2]
    return min(exps) if exps else None


def odd_part_k_full(n: int, k: int = 4) -> bool:
    return all(e >= k for p, e in factorize(n).items() if p > 2)


def r_y(n: int) -> int:
    """R_y of Section 4: product of odd primes with exponent >= 5."""
    r = 1
    for p, e in factorize(n).items():
        if p > 2 and e >= 5:
            r *= p
    return r


def squarefree_upto(n: int) -> bytearray:
    sf = bytearray(b"\x01") * (n + 1)
    if n >= 0:
        sf[0] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if sf[i]:
            step = i * i
            sf[step:n + 1:step] = b"\x00" * (((n - step) // step) + 1)
    return sf


def powerful_upto(x: int) -> list[int]:
    """All powerful <= x via the unique form a^2 b^3, b squarefree."""
    bmax = iroot(x, 3)
    sf = squarefree_upto(bmax)
    s: set[int] = set()
    for b in range(1, bmax + 1):
        if not sf[b]:
            continue
        b3 = b ** 3
        amax = math.isqrt(x // b3)
        for a in range(1, amax + 1):
            s.add(a * a * b3)
    return sorted(s)


def consecutive_powerful(x: int) -> list[tuple[int, int]]:
    pw = powerful_upto(x)
    return [(pw[i], pw[i + 1]) for i in range(len(pw) - 1)
            if pw[i + 1] - pw[i] == 1]


def is_powerful_strip(x: int, cutoff: int, primes: list[int]) -> bool:
    """The paper's Section 5 test: strip prime factors <= cutoff,
    reject an exponent exactly one; the remainder (at most four prime
    factors with multiplicity when cutoff = bound^(1/5)) must be a
    square or a cube (including 1)."""
    n = x
    for p in primes:
        if p > cutoff or p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            if e == 1:
                return False
    return n == 1 or is_square(n) or is_cube(n)


# ------------------------------------------- enumeration of k-full odds

def enum_odd_full(x: int, k: int = 4) -> list[int]:
    """All odd k-full integers <= x (including 1), by prime recursion."""
    ps = [p for p in primes_upto(iroot(x, k) + 1) if p > 2]
    out: list[int] = []

    def rec(i: int, val: int) -> None:
        out.append(val)
        for j in range(i, len(ps)):
            p = ps[j]
            v = val * p ** k
            if v > x:
                break
            while v <= x:
                rec(j + 1, v)
                if v > x // p:
                    break
                v *= p

    rec(0, 1)
    return sorted(out)


def count_odd_full(x: int, k: int = 4) -> int:
    """Exact count of odd k-full integers <= x.

    Same recursion as enum_odd_full, but a tail of large primes that
    can each appear only once, with exponent exactly k and with no
    room for a second prime, is counted by prime counting (bisect)
    instead of one recursive call per prime.  This reproduces the
    paper's counts at 2^93 / 2^99 in seconds.
    """
    ps = [p for p in primes_upto(iroot(x, k) + 1) if p > 2]

    def rec(i: int, val: int) -> int:
        total = 1
        rem = x // val
        j = i
        while j < len(ps):
            p = ps[j]
            pk = p ** k
            if pk > rem:
                break
            if p ** (k + 1) > rem and pk * pk > rem:
                lim = iroot(rem, k)
                total += bisect.bisect_right(ps, lim) - j
                break
            v = val * pk
            while v <= x:
                total += rec(j + 1, v)
                if v > x // p:
                    break
                v *= p
            j += 1
        return total

    return rec(0, 1)


def count_square_case(d: int, a: int) -> int:
    """Count of y = 2^a h^4 b^6 < 2^d with h, b odd, b squarefree
    (the first enumeration of Section 5, odd part a square)."""
    lim = 1 << (d - a)
    bmax = iroot(lim - 1, 6)
    sf = squarefree_upto(bmax)
    cnt = 0
    for b in range(1, bmax + 1, 2):
        if not sf[b]:
            continue
        hmax = iroot((lim - 1) // b ** 6, 4)
        cnt += (hmax + 1) // 2
    return cnt


def theorem14_search(d: int) -> tuple[int, list[tuple[int, int]]]:
    """Replicate Lemma 5.1 at bound y < 2^d: every y whose odd part is
    4-full, both neighbours tested powerful by the strip test.
    Returns (number of y values, [(x, y)] hits with x > 1 powerful)."""
    odd = enum_odd_full((1 << d) - 1)
    cutoff = 1 << (d // 5)
    primes = primes_upto(cutoff)
    hits: list[tuple[int, int]] = []
    total = 0
    for a in range(d):
        for o in odd:
            y = o << a
            if y >= 1 << d:
                break
            total += 1
            for x in (y - 1, y + 1):
                if x > 1 and is_powerful_strip(x, cutoff, primes):
                    hits.append((x, y))
    return total, sorted(set(hits))


def prop52_search(d: int) -> list[tuple[int, int]]:
    """|2X^2 - y| = 1 with y odd 4-full, y < 2^d, X > 1."""
    hits = []
    for y in enum_odd_full((1 << d) - 1):
        for t in (y - 1, y + 1):
            if t % 2 == 0:
                x = math.isqrt(t // 2)
                if x > 1 and 2 * x * x == t:
                    hits.append((x, y))
    return hits


# ------------------------------------------------- divisor-count runs

def run_table(n: int) -> tuple[dict[int, tuple[int, int]], dict[int, int]]:
    """For tau values seen up to n: (longest run, first start) and
    first start of a run of length >= 3."""
    taus = tau_sieve(n)
    best: dict[int, tuple[int, int]] = {}
    first_triple: dict[int, int] = {}
    run_k, run_len, run_start = None, 0, 1
    for m in range(1, n + 1):
        k = taus[m]
        if k == run_k:
            run_len += 1
        else:
            run_k, run_len, run_start = k, 1, m
        if run_len > best.get(k, (0, 0))[0]:
            best[k] = (run_len, run_start)
        if run_len >= 3 and k not in first_triple:
            first_triple[k] = run_start
    return best, first_triple


def exponent_pattern_ok_2k(m: int) -> bool:
    """Section 2: if tau(m) = 2K with (K, 6) = 1 then exactly one
    exponent is odd (1 or >= 9) and every even exponent is >= 4 and
    0 or 4 mod 6.  Returns True when the pattern holds (vacuously
    checked only for such m by the caller)."""
    exps = list(factorize(m).values())
    odd = [e for e in exps if e % 2 == 1]
    if len(odd) != 1 or not (odd[0] == 1 or odd[0] >= 9):
        return False
    return all(e >= 4 and e % 6 in (0, 4) for e in exps if e % 2 == 0)


# ------------------------------------------------ Lemma 3.2 constants

def gain_g(c: float, d: float, w: float, s: float) -> float:
    """G(c, d, w, S) of (3.1), integrated exactly piecewise.

    min(wz, d, 2c - wz) on [1, 3]: breakpoints z1 = d/w and
    z2 = (2c - d)/w; antiderivative of wz/z^2 is w ln z, of d/z^2 is
    -d/z, of (2c - wz)/z^2 is -2c/z - w ln z.
    """
    if w == 0:
        return 0.75 * (d * (1 - 1 / 3) - 0.0) if d <= 0 else 0.75 * d * (2 / 3)

    def anti(z: float) -> float:
        # integral_1^z min(...) / t^2 dt by splitting at breakpoints
        pts = [1.0] + sorted(p for p in (d / w, (2 * c - d) / w) if 1 < p < z) + [z]
        tot = 0.0
        for lo, hi in zip(pts, pts[1:]):
            mid = (lo + hi) / 2
            vals = (w * mid, d, 2 * c - w * mid)
            which = min(range(3), key=lambda i: vals[i])
            if which == 0:
                tot += w * (math.log(hi) - math.log(lo))
            elif which == 1:
                tot += d * (1 / lo - 1 / hi)
            else:
                tot += -2 * c * (1 / hi - 1 / lo) - w * (math.log(hi) - math.log(lo))
        return tot

    return 0.75 * (anti(3.0) - s * w)


def lemma32_constants() -> dict[str, float]:
    s1 = math.log(2) / 2
    w0 = math.sqrt(5) / 4
    w1 = w0 * math.exp(-s1 / 2)
    g0 = 1.5 * (w0 - 1 / 3)
    g1 = 1.5 * (w1 - 1 / 3)
    rho = (g0 + g1) / 4
    eta = (math.sqrt(72 / 25) * (1 + 2 ** -0.25) - 2) / 8
    phi = 1.5 * math.log(3) - 1.25 * math.log(2) - 0.5 * (
        0.5772156649015328606 + math.log(2 * math.pi))
    return {"w0": w0, "w1": w1, "g0": g0, "g1": g1, "rho": rho,
            "eta": eta, "phi": phi, "margin": rho - 1 / 8}


# loss table of Section 4: a -> lower bound for av_U(G_v + D_v)
LOSS_BOUNDS = {0: Fraction(-9, 8), 1: Fraction(-21, 16), 2: Fraction(-1, 2),
               3: Fraction(-11, 16), 4: Fraction(-1, 4), 5: Fraction(-5, 16)}


def prop41_bound_exponent(a: int) -> float:
    """Largest log2(y) not excluded by the Section 4 inequality
    (rho - 1/8) log2 y < L_a + 1/4 + Phi/log 2 (archimedean error
    E_y neglected, as in the paper's rounding to 2^40/70/80/100)."""
    const = lemma32_constants()
    rho, phi = const["rho"], const["phi"]
    if a >= 6:
        la = 6 * rho - 1 / 8
    else:
        la = rho * a - float(LOSS_BOUNDS[a])
    return (la + 0.25 + phi / math.log(2)) / (rho - 0.125)


# --------------------------------------------------- Section 6 families

def primitive_divisor_count(z: int, l: int, j: int, sign: int) -> int:
    """Distinct odd prime factors of z^(l^j) + sign (Lemma 6.1)."""
    return sum(1 for p in factorize(z ** (l ** j) + sign) if p > 2)


def crt(pairs: list[tuple[int, int]]) -> tuple[int, int]:
    """Solve x = r (mod m); moduli need not be coprime, but the system
    must be consistent (as the Theorem 6.3 progressions are)."""
    x, mod = 0, 1
    for r, m in pairs:
        g = math.gcd(mod, m)
        if (r - x) % g:
            raise ValueError("inconsistent congruences")
        lcm = mod // g * m
        t = ((r - x) // g * pow(mod // g, -1, m // g)) % (m // g)
        x = (x + mod * t) % lcm
        mod = lcm
    return x, mod


def first_prime_in_progression(r: int, mod: int, start: int = 2) -> int:
    x = r % mod
    while x < start:
        x += mod
    while not is_prime(x):
        x += mod
    return x


def theorem62_example(s: int = 3) -> dict:
    """Construct K = p_1 p_2 p_3 as in Theorem 6.2 with l = (5, 7, 11):
    p_i = 3 (mod 4), p_i = 3 (mod l_i^s), p_i = 1 (mod l_j^s), j != i,
    then verify condition (6.1) for every divisor f > 1 of K."""
    ls = [5, 7, 11][:s]
    ps = []
    for i, li in enumerate(ls):
        pairs = [(3, 4), (3, li ** s)] + [(1, lj ** s)
                                          for j, lj in enumerate(ls) if j != i]
        r, mod = crt(pairs)
        ps.append(first_prime_in_progression(r, mod, start=100))
    k = math.prod(ps)
    # verify (6.1): for each f | K, f > 1, some odd prime l with
    # l^s | f - 3 and l^s | r - 1 for every prime r | K/f
    ok = True
    divisors = [math.prod(ps[i] for i in range(s) if mask >> i & 1)
                for mask in range(1, 1 << s)]
    for f in divisors:
        rest = [p for p in ps if (k // f) % p == 0]
        found = False
        for l in ls:
            if (f - 3) % l ** s == 0 and all((r - 1) % l ** s == 0 for r in rest):
                found = True
        ok = ok and found
    g = 0
    for p in ps:
        g = math.gcd(g, p - 1)
    return {"primes": ps, "K": k, "condition_61": ok, "gcd_p_minus_1": g}


# Theorem 6.3 displayed progressions and the paper's example pair.
# (residue, modulus) pairs, as in crt()
THM63_P = [(1, 72), (1, 11), (3, 125), (13, 58), (1, 343), (5, 19 ** 3)]
THM63_Q = [(11, 72), (1, 125), (1, 58), (3, 343), (29, 66)]
THM63_EXAMPLE = (13952963083753, 6200526251)


def counter_summary(counter: Counter) -> list[tuple]:
    return sorted(counter.items())
