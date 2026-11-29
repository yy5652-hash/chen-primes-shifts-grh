"""Checker for Theorems 5 and 6 (finite part): every even h with 0 < |h| <= 100. Standard library and proving.py only, exact integers only.

For each even g <= 100, pairs/g_XXX.txt.gz must hold proved prime pairs (p_i, p_i+g) with p_{i+1} <= 2 p_i, p_0 < 2^20 and last entry
>= 2^1126 > e^780. For h = g use the primes p_i (p_i + h is prime). For h = -g use the primes p_i+g (and p_i+g-g is prime);
p_{i+1}+g <= 2(p_i+g). So every n from p_0 (or p_0+g) up to the last entry is covered. Below that, the script lists every n for
which (n, 2n] contains no prime p with p+h a prime or a product of two primes.

It also finds, for each h, every positive integer that is not a sum of one or more distinct such primes (Theorem 6): see sums().
"""
import json
import sys
from pathlib import Path
from bisect import bisect_right

from proving import exp_below_power_of_two, least_factor_table, need, read_pairs, self_test

LIMIT = (1 << 21)+1000
GMAX = 100
HERE = Path(__file__).resolve().parent
# the values stated in the paper
NO_FAILURES = [2, 4, 8, 12, 32, 36, 44, 80, 84]
NOT_SUMS = {2: [1, 4, 6], -2: [1, 2, 3, 4, 6, 8, 9, 10, 14, 15, 21, 27]}


def sums(S, doubling_from):
    """Richert's criterion. S = s_1 < s_2 < ... (the part up to LIMIT), and s_{i+1} <= 2 s_i for every s_i >= doubling_from.
    Returns the positive integers that are not sums of one or more distinct s_i, with a proof by the lemma in the section on sums:
    if every integer in (A, A+s_{k+1}] is a sum of distinct elements of {s_1..s_k}, and s_{i+1} <= 2 s_i for i >= k+1, then
    every integer > A is a sum of distinct elements."""
    reach, total = 1, 0                          # bit n of reach: n is a sum of distinct elements of {s_1..s_k}
    for k, s in enumerate(S):
        if k and s >= doubling_from:
            # s = s_{k+1} (S is 0-indexed): look for A with (A, A+s] inside the reachable set
            run, A = 0, None
            for n in range(1, min(total, 20*s+2000)+1):
                if reach >> n & 1:
                    run += 1
                    if run >= s:
                        A = n-s
                        break
                else:
                    run = 0
            if A is not None:
                full = 1                         # exact set of sums that are at most A: only elements <= A matter
                for q in S:
                    if q > A:
                        break
                    full |= full << q
                return [n for n in range(1, A+1) if not full >> n & 1], k, A
        reach |= reach << s
        total += s
    need(False, "Richert's criterion was not reached")


def main():
    self_test()
    need(exp_below_power_of_two(780, 1126), "2^1126 > e^780")
    t = least_factor_table(LIMIT+200)
    primes = [p for p in range(2, LIMIT+1) if t[p] == p]

    def good(m):
        return m > 1 and (t[m] == m or t[m//t[m]] == m//t[m])
    entries, extra, summary = 0, [], []
    for g in range(2, GMAX+1, 2):
        chain = read_pairs(HERE/"pairs"/f"g_{g:03d}.txt.gz", g, 2, 1)
        need(chain[0] < 1 << 20 and chain[-1] >= 1 << 1126, f"g={g}: range of the chain")
        entries += len(chain)
        for h in (g, -g):
            S = [p for p in primes if good(p+h)]
            start = chain[0] if h > 0 else chain[0]+g
            fails = [n for n in range(1, start) if S[bisect_right(S, n)] > 2*n]
            extra += [(h, n) for n in fails if n >= abs(h)]
            dbl = fails[-1]+1 if fails else 1
            exc, k, A = sums(S[:2000], dbl)
            summary.append((h, fails, exc))
            tail = exc if len(exc) <= 14 else f"{len(exc)} integers, the largest is {exc[-1]}"
            lf = fails if len(fails) <= 8 or h > 0 else f"1..{fails[-1]}" if len(fails) == fails[-1] else fails
            print(f"h={h:+d}: first primes {S[:5]}; (n,2n] fails exactly for n in {lf}; not sums of distinct p (k={k}, A={A}): {tail}", flush=True)
    need(extra == [(-2, 2)], f"unexpected failures with n >= |h|: {extra}")
    need([h for h, fails, _ in summary if not fails] == NO_FAILURES, "shifts without failures")
    for h, _, exc in summary:
        need(h not in NOT_SUMS or exc == NOT_SUMS[h], f"integers that are not sums, h = {h}")
    print("the only pair (h, n) with n >= |h| for which (n, 2n] fails:", extra)
    print("h for which every n >= 1 works:", [h for h, f, _ in summary if not f])
    with open(HERE.parent/"out"/"exceptions_C.json", "w") as out:
        json.dump({f"{h:+d}": dict(doubling_fails=f, not_sums=e) for h, f, e in summary}, out)
    print(f"ACCEPTED: {GMAX//2} chains, {entries} proved prime pairs; every even h with 0 < |h| <= {GMAX}")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        raise SystemExit("no arguments")
    main()
