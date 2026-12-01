# Ancillary files for "Chen primes in short intervals and for every even shift, under GRH"

All theorems of the paper are conditional on GRH for Dirichlet L-functions, including RH for zeta. No proof of GRH is used here.

| File | Purpose | Kind |
|---|---|---|
| `check.py`, `parameters.json` | all five version 2 profiles, analytic tails, contiguous closed slabs and manuscript margins | certified: Arb balls (160 bits), exact integers and rationals |
| `adaptive.py`, `lee.py` | ordinary Buchstab sweep and switched bound on the slabs | certified |
| `slab.c` | optional exact-integer acceleration with overflow detection | certified with Python fallback on overflow |
| `out/v2_certificate.log` | recomputed tail and slab enclosures, including the published lower bounds | recorded checker output |
| `finite.py`, `search.py` | lower-threshold diagnostics and exploratory level selection | auxiliary calculations |
| `ext_certificate.py` | version 1 constants, heads and final signs from log X = 780 | certified: Arb balls (160 bits) and exact fractions |
| `ext_independent_check.py` | second calculation of the same formulas | numerical, not outward-rounded |
| `ext_tests.py` | tests of the lemmas on examples | numerical; not used in the proof |
| `chain/chain.txt.gz` | 77,386 twin prime pairs with ratio at most 1.01 | data |
| `chain/pairs/g_XXX.txt.gz` | for each even g <= 100, 1,108 prime pairs (p, p+g) with ratio at most 2 | data |
| `chain/proving.py` | primality test and small sieve for the three checkers below | certified: exact integers and fractions |
| `chain/check_chain.py` | main chain; finite parts of Theorem 3 and Corollary 4 | certified: exact integers and fractions |
| `chain/check_pairs.py` | the other 50 chains; finite parts of Theorems 5 and 6(i), (iv) | certified: exact integers and fractions |
| `chain/check_sums.py` | finite parts of Theorem 6(ii), (iii) | certified: exact integers |
| `chain/make_chain.py`, `make_pairs.py`, `merge.py` | the searches that made the chains | search only; the proof does not use them |
| `out/*.out` | recorded outputs | |
| `out/exceptions_A.json` | every exceptional n for every case of Theorem 3 | output of `check_chain.py` |
| `out/exceptions_C.json` | for each even h with 0 < abs(h) <= 100: every n >= 1 for which (n, 2n] fails (`doubling_fails`), and every positive integer that is not a sum of distinct primes of this kind (`not_sums`) | output of `check_pairs.py` |

Each line of a chain file has the form `p cert(p) cert(p+g)`, with p in hexadecimal (g = 2 for the main chain). A certificate is a list
`q:w,q:w,...` of prime factors q of n-1 and witnesses w for the cube-root form of the Brillhart-Lehmer-Selfridge N-1 test.

Run both versions offline from the directory containing `main.tex`.

```sh
PYTHON=/path/to/python3.12 sh anc/run_all.sh
```

Use `--v2-only` to replay the revised thresholds and `--v1-only` to replay the inherited checks. The runner checks the source and chain SHA-256 digests and requires assertions and python-flint 0.9.0. It regenerates the selected outputs in `out/` and exits nonzero if a check fails. The version 2 log must end in `ALL REQUESTED CHECKS PASSED`. Each version 2 profile shows the tail coefficient, the bounds and charges for every closed slab, and the minimum finite count coefficient.

If a compatible C compiler is available, the runner builds `slab.c` in a temporary directory and removes the binary on exit. The checker uses exact Python integers when the native code is unavailable or reports overflow. The version 1 numerical cross-checks additionally use mpmath, numpy and scipy. The chain checkers use exact integers and rationals from the standard library. The chain generators and parameter search are outside the replay.

Versions used: Python 3.12.15, python-flint 0.9.0, mpmath 1.3.0, numpy 2.5.5, scipy 1.18.1 (and numba 0.68.1 for the searches).
`proving.py` and the three checkers need only the standard library.

Parts of the programs are adapted from those published with: Y. Yu, "A Bertrand postulate for Chen primes under GRH", Zenodo,
version 1.0 (2026), doi:10.5281/zenodo.24653112. Through them, the head recursion, the prime enumeration, the table of smooth
numbers, the delay integrals and the triple integral in `ext_certificate.py` come from the scripts published with: Y. Yu, "Chen's
theorem for every even N >= 4 via a deterministic recursion on integer moduli", Zenodo, version 1.1 (2026),
doi:10.5281/zenodo.24650028. The paper lists all sources.
The programs and data in this directory are covered by the [MIT license](LICENSE),
which includes Yi Yu's copyright notice.
