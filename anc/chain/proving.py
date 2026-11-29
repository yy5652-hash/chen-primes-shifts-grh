"""Primality proofs and small sieves for the checkers. Standard library only, exact integers only. Shares no code with the searches.

BLS N-1 test, cube-root form (Brillhart-Lehmer-Selfridge 1975; Crandall-Pomerance, Thm 4.1.5). Let N be odd, N-1 = F*R with gcd(F,R) = 1
and F^3 >= N. Suppose that for every prime q | F some w has w^(N-1) = 1 (mod N) and gcd(w^((N-1)/q) - 1, N) = 1. Then every prime
factor of N is 1 mod F (the order of w modulo a prime factor is divisible by the full power of q in N-1). If F^2 > N, N is prime.
Otherwise suppose N is composite. Each prime factor is > F >= N^(1/3), so N has exactly two, and N = (uF+1)(vF+1) with u, v >= 1.
Since uvF^2 < N <= F^3, uv <= F-1. Also u+v <= uv+1 <= F, and u+v = F would give uv = F-1, so {u,v} = {1,F-1} and
N = (F+1)((F-1)F+1) = F^3+1 > F^3, a contradiction. So u+v < F and uv < F are the base-F digits of N = c2*F^2 + c1*F + 1, and
c1^2 - 4*c2 = (u-v)^2 is a square. So N is prime if c1^2 - 4*c2 is not a square (a negative number is not a square).
"""
import gzip
import sys
from fractions import Fraction
from math import gcd, isqrt


def need(ok, msg):
    if not ok:
        print("REJECTED:", msg)
        sys.exit(1)


def trial_prime(n):
    if n < 4:
        return n >= 2
    if n % 2 == 0 or n % 3 == 0:
        return False
    i, r = 5, isqrt(n)
    while i <= r:
        if n % i == 0 or n % (i+2) == 0:
            return False
        i += 6
    return True


_prime = {}


def small_prime(q):
    if q not in _prime:
        _prime[q] = 1 < q < 1 << 24 and trial_prime(q)
    return _prime[q]


def bls(N, wit):
    """wit: list of (q, w) with distinct primes q | N-1. F is the product of the full powers of these q in N-1."""
    if N < 5 or N % 2 == 0 or len({q for q, _ in wit}) != len(wit):
        return False
    F = 1
    for q, w in wit:
        if not small_prime(q) or (N-1) % q or not 1 < w < N:
            return False
        m = N-1
        while m % q == 0:
            m //= q
            F *= q
        y = pow(w, (N-1)//q, N)
        if pow(y, q, N) != 1 or gcd(y-1, N) != 1:
            return False
    if F**3 < N:
        return False
    if F*F > N:
        return True
    c2, rest = divmod(N, F*F)
    c1, c0 = divmod(rest, F)
    if c0 != 1:
        return False
    d = c1*c1-4*c2
    return d < 0 or isqrt(d)**2 != d


def parse(cert):
    return [tuple(int(v) for v in item.split(":")) for item in cert.split(",")]


def read_pairs(path, g, up, down):
    """Read the lines 'p(hex) cert(p) cert(p+g)'. Prove that p and p+g are prime and down*p' <= up*p for consecutive entries. Return the p."""
    out = []
    with gzip.open(path, "rt", encoding="ascii") as f:
        for i, line in enumerate(f):
            h, c1, c2 = line.split()
            p = int(h, 16)
            need(not out or (out[-1] < p and down*p <= up*out[-1]), f"{path}: step {i} is too long or not increasing")
            need(bls(p, parse(c1)), f"{path}: p not proved prime in line {i}")
            need(bls(p+g, parse(c2)), f"{path}: p+{g} not proved prime in line {i}")
            out.append(p)
    return out


def self_test():
    """The BLS routine must reject every odd composite below 6000, whatever witnesses are offered (and find some primes)."""
    good = 0
    for N in range(5, 6000, 2):
        qs = [q for q in range(2, N) if (N-1) % q == 0 and trial_prime(q)]
        hits = False
        for q in qs+[0]:
            sub = [q] if q else qs[:3]
            for w in range(2, 8):
                if w < N and bls(N, [(r, w) for r in sub]):
                    hits = True
        need(not hits or trial_prime(N), f"self-test: accepted the composite {N}")
        good += hits
    need(good > 400, "self-test: too few primes were accepted")


def least_factor_table(limit):
    """t[n] = least prime factor of n, for 2 <= n <= limit."""
    t = list(range(limit+1))
    for p in range(2, isqrt(limit)+1):
        if t[p] == p:
            for m in range(p*p, limit+1, p):
                if t[m] == m:
                    t[m] = p
    return t


def exp_below_power_of_two(e, bits):
    """True only if 2^bits > exp(e): uses log 2 > 2(1/3 + 1/(3*27) + 1/(5*243) + 1/(7*2187)), a partial sum of 2 artanh(1/3)."""
    low = 2*sum(Fraction(1, (2*j+1)*3**(2*j+1)) for j in range(4))
    return bits*low > e
