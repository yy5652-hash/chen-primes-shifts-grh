"""Checker for the part of Theorem 6 on few summands. Exact integers, standard library and proving.py only.

For both shifts (+2: p+2 is a prime or a product of two primes; -2: the same for p-2), it finds the integers n <= TOP that are
not sums of at most j distinct such primes, for j = 1, ..., 4. The two results that the paper uses are checked with need().
"""
from proving import least_factor_table, need

TOP = 280_000
t = least_factor_table(TOP+2)
good = lambda m: m > 1 and (t[m] == m or t[m//t[m]] == m//t[m])
mask = (1 << (TOP+1))-1
for sh in (2, -2):
    S = [p for p in range(2, TOP+1) if t[p] == p and good(p+sh)]
    J = 4
    ex = [1]+[0]*J                           # ex[j]: bit n set if n is a sum of exactly j distinct elements
    for p in S:
        for j in range(J, 0, -1):
            ex[j] |= (ex[j-1] << p) & mask
    have = 0
    for j in range(1, J+1):
        have |= ex[j]
        missing = [n for n in range(1, TOP+1) if not have >> n & 1]
        if (sh, j) == (2, 3):
            need(missing == [1, 4, 6], "shift +2, at most 3 summands")
        if (sh, j) == (-2, 4):
            need(missing == [1, 2, 3, 4, 6, 8, 9, 10, 14, 15, 21, 27], "shift -2, at most 4 summands")
        print(f"shift {sh:+d}: n <= {TOP} that are not sums of at most {j} distinct primes: {len(missing)} values",
              missing if len(missing) < 30 else f"(last {missing[-1]})")
print("ACCEPTED")
