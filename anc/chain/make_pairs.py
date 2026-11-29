"""Search, for each even g <= GMAX, for a doubling chain of prime pairs (p, p+g): p_{i+1} <= 2 p_i, from about 2^20 to above 2^1126.

It only searches; check_pairs.py does the proof. Above 2^64, p = 1 (mod 2^b) and p+g = 1 (mod Q^a), where Q is the least odd prime
with g != 1 (mod Q), and 2^b and 2 Q^a are above the cube root of p+g. Usage: make_pairs.py GMAX (several copies may run at once)
"""
import os
import sys
import time

import numpy as np

import make_chain as mc
from flint import fmpz

TOP = 1 << 1126
ODD = mc.primes_upto(1_500_000)
ODD = ODD[ODD > 2]
cache = {}


def modulus(bits, g):
    key = (bits//3+3, g)
    if key not in cache:
        b = key[0]
        Q = next(q for q in (3, 5, 7, 11) if (g-1) % q)
        a = 1
        while 2*Q**a < 1 << b:
            a += 1
        T = Q**a
        M = (1 << b)*T
        r = (1+(1 << b)*((-g)*pow(1 << b, -1, T) % T)) % M
        B = 20000 if bits < 200 else 100000 if bits < 400 else 400000 if bits < 700 else 1500000
        q = ODD[(ODD < B) & (ODD != Q)]
        cache.clear()
        cache[key] = M, r, Q, q, mc.inverses(mc.residues(mc.limbs(M), q), q)
    return cache[key]


@mc.njit(cache=True)
def sieve(t, inv, q, g, size, start):
    ok = np.ones(size, np.uint8)
    for i in range(len(q)):
        m = q[i]
        for s in (t[i], (t[i]+g) % m):
            j = (s*inv[i]-start) % m
            while j < size:
                ok[j] = 0
                j += m
    return ok


def big(top, low, g):
    M, r, Q, q, inv = modulus((top+g).bit_length(), g)
    p0 = top-((top-r) % M)
    t = mc.residues(mc.limbs(p0), q)
    start, size = 0, 1 << 14 if top.bit_length() < 500 else 1 << 16
    while p0-start*M > low:
        for j in np.nonzero(sieve(t, inv, q, g, size, start))[0]:
            p = p0-(start+int(j))*M
            if p <= low:
                break
            if mc.fermat(p) and mc.fermat(p+g):
                w, v2, v3 = mc.witness(p, 2), mc.witness(p+g, 2), mc.witness(p+g, Q)
                if w and v2 and v3:
                    return p, f"{p:x} 2:{w} 2:{v2},{Q}:{v3}"
        start += size
    raise SystemExit(f"no entry for g={g} above {low}")


def small(top, low, g):
    p = top-1+top % 2
    while p > low:
        if fmpz(p).is_prime() and fmpz(p+g).is_prime():
            c1 = mc.small_cert(p)
            c2 = c1 and mc.small_cert(p+g)
            if c2:
                return p, f"{p:x} {c1} {c2}"
        p -= 2
    raise SystemExit(f"no small entry for g={g} above {low}")


def run(g):
    name = f"pairs/g_{g:03d}.txt"
    try:                                    # each g is claimed by one worker
        os.close(os.open(name+".lock", os.O_CREAT | os.O_EXCL))
    except FileExistsError:
        return
    t0 = time.time()
    p, line = small(1 << 20, 1 << 19, g)
    out = [line]
    while p < TOP:
        p, line = (small if p < 1 << 64 else big)(2*p, p, g)
        out.append(line)
    with open(name+".tmp", "w") as f:
        f.write("\n".join(out)+"\n")
    os.rename(name+".tmp", name)
    print(f"g={g}: {len(out)} entries, {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    for g in range(2, int(sys.argv[1])+1, 2):
        run(g)
