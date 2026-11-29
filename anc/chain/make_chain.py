"""Search for a chain of twin primes p_0 < p_1 < ... with 100 p_{i+1} <= 101 p_i. This file only searches; check_chain.py does the proof.

Above 2^64 every entry satisfies p = 1 (mod 2^b) and p = -1 (mod 3^a), with 2^b and 2*3^a above the cube root of p+2
(as in the chain published with doi:10.5281/zenodo.24653112). Below 2^64 the prime factors of p-1 and p+1 are found by factoring.
The range is cut into pieces that are searched separately: piece j starts at first_at(B_j), so the pieces fit together.
Usage: make_chain.py WORKER WORKERS   (needs python-flint, numpy and numba; writes piece_XXX.txt)
"""
import os
import sys
import time
from math import gcd

import numpy as np
from flint import fmpz
from numba import njit

START, TOP_BITS = 1_000_000, 1130
BOUNDS = [START]+[1 << b for b in (64, 200, 300, 380, 450, 510, 560, 600, 640, 680, 710, 740, 770, 800, 825, 850, 875, 900, 920,
                                   940, 960, 980, 1000, 1015, 1030, 1045, 1060, 1075, 1090, 1105, 1118, TOP_BITS)]


def primes_upto(n):
    s = np.ones(n+1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n**.5)+1):
        if s[i]:
            s[i*i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


ALL = primes_upto(1_500_000)
ALL = ALL[ALL > 3]


@njit(cache=True)
def residues(limbs, q):
    out = np.empty(len(q), np.int64)
    for i in range(len(q)):
        r, m = np.uint64(0), np.uint64(q[i])
        for x in limbs:
            r = ((r << np.uint64(32)) | np.uint64(x)) % m
        out[i] = np.int64(r)
    return out


@njit(cache=True)
def inverses(v, q):
    out = np.empty(len(q), np.int64)
    for i in range(len(q)):
        a, b, x, y = v[i], q[i], 1, 0
        while b:
            t = a//b
            a, b = b, a-t*b
            x, y = y, x-t*y
        out[i] = x % q[i]
    return out


@njit(cache=True)
def sieve(t, inv, q, size, start):
    """Flags for j = start..start+size-1: no q divides top-jM or top-jM+2."""
    ok = np.ones(size, np.uint8)
    for i in range(len(q)):
        m = q[i]
        for s in (t[i], (t[i]+2) % m):
            j = (s*inv[i]-start) % m
            while j < size:
                ok[j] = 0
                j += m
    return ok


def limbs(n):
    out = []
    while n:
        out.append(n & 0xffffffff)
        n >>= 32
    return np.array(out[::-1], dtype=np.uint64)


TWO = fmpz(2)


def fermat(n):
    n = fmpz(n)
    return pow(TWO, n-1, n) == 1


def witness(n, q):
    N = fmpz(n)
    for w in range(2, 5000):
        if pow(fmpz(w), N-1, N) != 1:
            return None
        if gcd(int(pow(fmpz(w), (N-1)//q, N))-1, n) == 1:
            return w
    return None


CACHE = {}


def modulus(bits):
    b = bits//3+2
    if b not in CACHE:
        a = 1
        while 2*3**a < 1 << b:
            a += 1
        M = (1 << b)*3**a
        r = (1+(1 << b)*((-2)*pow(1 << b, -1, 3**a) % 3**a)) % M
        B = 20000 if bits < 200 else 100000 if bits < 400 else 400000 if bits < 700 else 1500000
        q = ALL[ALL < B]
        CACHE.clear()
        CACHE[b] = M, r, q, inverses(residues(limbs(M), q), q)
    return CACHE[b]


def big_at_most(top, low):
    """Largest structured twin p with low < p <= top, and its witnesses."""
    M, r, q, inv = modulus((top+2).bit_length())
    p0 = top-((top-r) % M)
    t = residues(limbs(p0), q)
    start, size = 0, 1 << 14 if top.bit_length() < 500 else 1 << 16
    while p0-start*M > low:
        for j in np.nonzero(sieve(t, inv, q, size, start))[0]:
            p = p0-(start+int(j))*M
            if p <= low:
                break
            if fermat(p) and fermat(p+2):
                w, v2, v3 = witness(p, 2), witness(p+2, 2), witness(p+2, 3)
                if w and v2 and v3:
                    return p, f"{p:x} {w} {v2} {v3}"
        start += size
    raise SystemExit(f"no entry in ({low}, {top}]")


def small_cert(n):
    """Witnesses {q: w} for prime factors q < 10^6 of n-1 whose full powers multiply to at least the cube root of n."""
    F, out = 1, []
    for q, e in sorted(((int(q), int(e)) for q, e in fmpz(n-1).factor()), reverse=True):
        if q < 1_000_000:
            w = witness(n, q)
            if w is None:
                return None
            F *= q**e
            out.append(f"{q}:{w}")
            if F**3 >= n:
                return ",".join(out)
    return None


def small_at_most(top, low):
    p = top-((top-5) % 6)
    while p > low:
        if all(p % q and (p+2) % q for q in (5, 7, 11, 13, 17, 19, 23)) and fmpz(p).is_prime() and fmpz(p+2).is_prime():
            c1 = small_cert(p)
            c2 = c1 and small_cert(p+2)
            if c2:
                return p, f"{p:x} {c1} {c2}"
        p -= 6
    raise SystemExit(f"no small entry in ({low}, {top}]")


def at_most(top, low):
    return (big_at_most if low >= 1 << 64 else small_at_most)(top, low)


def first_at(B):
    return at_most(B*101//100, B)


def piece(i):
    name = f"piece_{i:03d}.txt"
    if os.path.exists(name):
        return
    t0 = time.time()
    target = first_at(BOUNDS[i+1])[0] if i+2 < len(BOUNDS) else None
    p, line = first_at(BOUNDS[i])
    out = [line]
    while (101*p < 100*target) if target else (p < BOUNDS[-1]):
        p, line = at_most(101*p//100, p)
        out.append(line)
    with open(name+".tmp", "w") as f:
        f.write("\n".join(out)+"\n")
    os.rename(name+".tmp", name)
    print(f"piece {i} from 2^{BOUNDS[i].bit_length()-1}: {len(out)} entries, {time.time()-t0:.0f} s", flush=True)


def main():
    me, of = int(sys.argv[1]), int(sys.argv[2])
    todo = list(range(len(BOUNDS)-1))
    for n, i in enumerate(todo):
        if n % of == me:
            piece(i)


if __name__ == "__main__":
    main()
