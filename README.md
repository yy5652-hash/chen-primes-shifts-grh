# Under GRH, Every Interval (X/1.01, X) with log X ≥ 399 Contains at Least 3X/(40000 log² X) Chen Primes

**Yi Yu**, New York University

Zenodo: [doi:10.5281/zenodo.24727767](https://doi.org/10.5281/zenodo.24727767) (version 2.0; all versions: [doi:10.5281/zenodo.24655335](https://doi.org/10.5281/zenodo.24655335))

**Theorem (assuming GRH).** For every real X with log X ≥ 399, the interval (X/1.01, X) contains at least (3/40000) X/(log X)² primes p such that p + 2 is a prime or a product of two distinct primes, all of whose prime factors exceed both p^(1/10) and (p + 2)^(1/10); in particular, at least that many Chen primes.

📄 **PDF:** [main.pdf](main.pdf) in this repository, and the file `Yu_2026_Chen_primes_shifts_GRH.pdf` in the Zenodo record (see the DOI line below).

Paper title: *Chen primes in short intervals and for every even shift, under GRH* (Version 2).

Previous version (version 1.1, with threshold log X ≥ 780): [doi:10.5281/zenodo.24658304](https://doi.org/10.5281/zenodo.24658304). All versions: [doi:10.5281/zenodo.24655335](https://doi.org/10.5281/zenodo.24655335).

## Results

Let P2 be the set of primes and products of two primes, which may be equal. A *Chen prime* is a prime p with p + 2 in P2. **All theorems assume GRH for Dirichlet L-functions**, including RH for zeta. The paper proves nothing about GRH and uses no proof of it. Let S(h) ≥ 1 be the product of (p - 1)/(p - 2) over the odd primes p that divide h.

1. **Main theorem (Theorem 1 of the paper).** Let h be a nonzero even integer with -X/2 ≤ h ≤ X. For log X ≥ 399, at least (3/40000) S(h) X/(log X)² primes p with X/1.01 < p < X have p + h prime or a product of two distinct primes, with every prime factor of p + h larger than both p^(1/10) and (p + h)^(1/10). The same coefficient holds on (X/1.001, X) for log X ≥ 615. Smaller positive coefficients apply from log X = 388 and 491 in the two fixed windows. On (X - X/log X, X) the coefficient is 1/2000 in units of S(h) X/(log X)³ for log X ≥ 457. Version 1 had the threshold log X ≥ 780 for (X/1.01, X).
2. For every even integer h there is a prime p ≤ max(e^780, h, -2h) with p + h in P2.
3. With a chain of 77,386 twin prime pairs (both primes of every pair proved prime), for every integer n ≥ 5584 the interval (n, 1.01n] contains a prime p with p + 2 in P2 and a prime p with p - 2 in P2. For both shifts, n = 5583 fails.
4. For every even h with 0 < |h| ≤ 100, the interval (n, 2n] contains a prime p with p + h in P2 for every integer n ≥ |h|, except for h = -2, n = 2.
5. Results on sums of distinct primes of these kinds.

**Proof.** The proof extends that of *A Bertrand postulate for Chen primes under GRH* ([doi:10.5281/zenodo.24653112](https://doi.org/10.5281/zenodo.24653112), [repository](https://github.com/yy5652-hash/chen-primes-grh)), and the paper gives it in full. The constants and the conditions of the sieve are certified with outward-rounded ball arithmetic and exact rational arithmetic. The finite parts are checked in exact integer and rational arithmetic.

**Earlier work.** Fixed even shifts are classical, beginning with Chen. For large n, short intervals for p + 2 are known without GRH (Cai and Lu; Wu), and so are results with large prime factors (Green and Tao, quoting Iwaniec's notes). Section 1 of the paper says which sources were read, by whom, and how much of them, and lists the credits. Several steps follow work by Li and Shen ([repository](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture); see also their Zenodo record, [doi:10.5281/zenodo.24603388](https://doi.org/10.5281/zenodo.24603388)).

## Files
- `main.pdf` and `main.tex`
- `anc/`: programs, the chains of prime pairs, recorded outputs, the lists of exceptions and checksums (`anc/SHA256SUMS`, 82 entries). To run all the checks: `cd anc && PYTHON=python3 sh run_all.sh`. `anc/README.md` lists the software versions.

## Review
AI-assisted reviews by Claude (Anthropic) and GPT-6 Pro (OpenAI) checked the paper and the programs. Section 13 of the paper (subsection Reviews) describes them in detail. There has been no human peer review, and no part of the proof has been formalized in Lean.

## AI use
This work used Anthropic Claude Code (Claude Opus 5.5), OpenAI Codex (GPT-6.2 Sol / Astra), and OpenAI ChatGPT (GPT-6 Pro). Claude assisted with developing and drafting proofs, writing the programs and manuscript, and reviewing the version 1 material. Codex assisted with developing and checking the version 2 certificate and preparing the revised proofs and manuscript. ChatGPT assisted with the version 1 review, including the literature checks described in Section 1 of the paper. The ancillary files provide the numerical certificates. The earlier papers (doi:10.5281/zenodo.24653112 and doi:10.5281/zenodo.24650028) have their own AI statements.

## License
The paper and the README files: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The programs and data in `anc/`: MIT (see `LICENSE`).
