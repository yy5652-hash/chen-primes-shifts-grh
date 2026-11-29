"""Checker for Theorem 3 and Corollary 4 (finite part). Standard library and proving.py only, exact integers only.

1. It finds all primes p <= LIMIT with p+2 (or p-2) a prime or a product of two primes, and those for which, in addition, every
   prime factor of p+2 (or p-2) is > p^(1/10). From these lists it finds every failing n below the start of the chain.
2. It checks chain.txt.gz: proved twin primes (p_i, p_i+2) with 100 p_{i+1} <= 101 p_i, p_0+2 < LIMIT/2, and last entry >= 2^1130 > e^780.
3. It checks (with need()) the last failing n and the number of failing n for each ratio, the lists for the first four ratios, that the condition on large prime factors changes no list, and the
   statements about 69 primes.
It writes all lists to out/exceptions_A.json (relative to the parent folder).
So for p+2 every n with p_0 <= n < p_last has some p_i in (n, 1.01n], and for p-2 the same holds for the numbers p_i+2:
100(p_{i+1}+2) <= 101(p_i+2).
"""
import json
import sys
from pathlib import Path
from bisect import bisect_right
from fractions import Fraction

from proving import exp_below_power_of_two, least_factor_table, need, read_pairs, self_test

LIMIT = 2_050_000
HERE = Path(__file__).resolve().parent
# the values stated in the paper: last failing n for each ratio (0 if there is none), and the last n with fewer than 69 primes
LAST = {2: [0, 7, 24, 115, 360, 2481, 5583], -2: [2, 7, 44, 119, 463, 1893, 5583]}
FEWER = {2: 953, -2: 891}
# the number of failing n for each ratio, and all of them for the ratios 2, 3/2, 6/5 and 11/10
COUNT = {2: [0, 3, 13, 42, 108, 394, 969], -2: [2, 4, 16, 42, 113, 435, 1167]}
LISTS = {
    2: ["", "1 3 7", "1-5 7-9 13 14 19 23 24",
        "1-9 11 13-15 17 19 20 23-26 31-33 37 41 42 47 48 53 59 60 71-75 89-91 113-115"],
    -2: ["1 2", "1-3 7", "1-5 7-9 13 14 19 23-25 43 44",
         "1-9 11 13-15 17 19 20 23-28 31-33 37 43-48 53 79 80 113-119"]}
RATIOS = [Fraction(2), Fraction(3, 2), Fraction(6, 5), Fraction(11, 10), Fraction(21, 20), Fraction(51, 50), Fraction(101, 100)]


def expand(text):
    """'1-3 7' -> [1, 2, 3, 7]"""
    out = []
    for item in text.split():
        ends = [int(v) for v in item.split("-")]
        out += range(ends[0], ends[-1]+1)
    return out


def main():
    self_test()
    record = {}
    t = least_factor_table(LIMIT+2)

    def factors(n):
        out = []
        while n > 1:
            out.append(t[n])
            n //= t[n]
        return out
    primes = [p for p in range(2, LIMIT+1) if t[p] == p]
    chain = read_pairs(HERE/"chain.txt.gz", 2, 101, 100)
    first, last = chain[0], chain[-1]
    need(first+2 < LIMIT//2, "the chain starts too late")
    need(last >= 1 << 1130 and exp_below_power_of_two(780, 1130), "the chain ends too early")
    print(f"chain: {len(chain)} proved twin prime pairs, the first is ({first}, {first+2}), "
          f"the last p has {last.bit_length()} bits (>= 2^1130 > e^780); every ratio is <= 1.01")
    for sh in (2, -2):
        plain, rough = [], []
        for p in primes:
            f = factors(p+sh) if p+sh > 1 else []
            if len(f) in (1, 2):
                plain.append(p)
                if all(q**10 > p for q in f):
                    rough.append(p)
        start = first if sh == 2 else first+2          # the chain handles every n >= start
        print(f"primes p with p{sh:+d} a prime or a product of two primes: {plain[:12]} ...")
        for tag, S in (("", plain), (f" and every prime factor of p{sh:+d} greater than p^(1/10)", rough)):
            for c in RATIOS:
                fails = []
                for n in range(1, start):
                    nxt = S[bisect_right(S, n)]        # the next element; it exists because start < LIMIT/2 and fails are small
                    if nxt*c.denominator > c.numerator*n:
                        fails.append(n)
                need(not fails or fails[-1] < start-1, "failures up to the start of the chain")
                record[f"p{sh:+d}; ratio {c}; {'large prime factors' if tag else 'P2'}"] = fails
                show = fails if len(fails) <= 60 else f"{len(fails)} values, the last is {fails[-1]}"
                print(f"  (n, {c}n] contains no such p{tag}: n in {show}")
        lists = [[record[f"p{sh:+d}; ratio {c}; {kind}"] for c in RATIOS] for kind in ("P2", "large prime factors")]
        need([v[-1] if v else 0 for v in lists[0]] == LAST[sh], f"last failing n for p{sh:+d}")
        need([len(v) for v in lists[0]] == COUNT[sh], f"number of failing n for p{sh:+d}")
        need(lists[0][:4] == [expand(v) for v in LISTS[sh]], f"lists of failing n for p{sh:+d}")
        need(lists[0] == lists[1], "the condition on large prime factors changes a list")
        # number of such primes in (n, 2n]
        bad = [n for n in range(1, start) if bisect_right(plain, 2*n)-bisect_right(plain, n) < 69]
        need(Fraction(101, 100)**69 < 2, "1.01^69 < 2")
        need(bad[-1] == FEWER[sh] and bisect_right(plain, 2*bad[-1])-bisect_right(plain, bad[-1]) == 68, "69 primes in (n, 2n]")
        print(f"  (n, 2n] contains at least 69 such p for every n >= {bad[-1]+1}, and only "
              f"{bisect_right(plain, 2*bad[-1])-bisect_right(plain, bad[-1])} for n = {bad[-1]}")
    with open(HERE.parent/"out"/"exceptions_A.json", "w") as f:          # every failing n, for every case
        json.dump(record, f)
    print("ACCEPTED")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        raise SystemExit("no arguments")
    main()
