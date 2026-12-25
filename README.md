# Erdős Problem #236: f(n) = #{k ≥ 0 : n − 2^k prime} for all n ≤ 10^12

Erdős #236 asks whether f(n) = o(log n). This is finite data, not progress on the asymptotic question.
It extends our verified computation to 10^11 (submission jmg4aa, backlands420/erdos-236-first-occurrences) by a
factor of 10.

**Results (n ≤ 10^12, exhaustive):**

- **Three new terms of OEIS A109926** (least n with f(n) = m; OEIS stops at a(20) = 2,282,745,465; a(21) and a(22)
  were in jmg4aa):
  - a(21) = 20,120,840,025, a(22) = 14,333,278,245 (reproduced)
  - **a(23) = 175,903,906,365**
  - **a(24) = 344,040,621,375**
  - **a(25) = 479,434,718,685**
- **max_{n ≤ 10^12} f(n) = 25**, attained only at n = 479,434,718,685. Here n − 2^k is prime for
  k ∈ {2, 3, 4, 6, 7, 8, 9, 10, 11, 13, 16, 17, 18, 19, 21, 22, 23, 24, 28, 29, 32, 33, 36, 37, 38}.
- Counts of n ≤ 10^12 with f(n) = m: 18: 168,593 · 19: 35,227 · 20: 6,686 · 21: 1,149 · 22: 195 · 23: 23 ·
  24: 4 · 25: 1 (`log_f236s_1e12.txt`, which also lists every n with f ≥ 21). The 28 n with f ≥ 23 are in
  `values_f_ge_23_upto_1e12.txt`.
- The first occurrences are not monotone: a(22) < a(21), and a(18) < a(17), as already in OEIS.

Even n have f(n) ≤ 2, so only odd n matter; for odd n > 3 the term k = 0 never counts.

## Method

`f236s.cpp` (primesieve 12.6) processes odd n in blocks of 2^32. For each block it sieves one window that covers
every shift 2^(k−1) ≤ 2^32 and a separate window for each larger shift (k = 34…39), then adds the 39 shifted prime
bitsets into bit-sliced counters (64 values of n per word). 10^12 takes about 45 minutes on 4 cores and 5 GB of
RAM. The same program reproduces the verified 10^11 run exactly (`log_f236s_1e11.txt`).

## Checks

- `recheck23.py` recomputes f(n) with sympy for all 28 n with f ≥ 23: 0 mismatches.
- **Blind reviewer** (separate Claude instance, verdict CORRECT; programs in `check_reviewer/`):
  - audited `f236s.cpp` (index mapping, range of k, windows for large shifts, counter overflow, candidate filter,
    thread partitioning) and found no bug;
  - wrote its own program `rv.cpp` with its own segmented sieve (no primesieve) and a different layout (one bitset
    per merged interval of needed values), tested against Miller–Rabin brute force on three ranges;
  - **ran it over every n ≤ 999,999,999,999**: the histogram for m = 12…25 and the full list of 1,372 n with
    f ≥ 21 are identical to ours, so the minimality of a(23), a(24), a(25) is confirmed independently;
  - rechecked all 1,372 n with f ≥ 21 by deterministic Miller–Rabin: 0 mismatches.

Reproduce: `g++ -O3 -march=native -std=c++17 -I primesieve/include f236s.cpp primesieve/libprimesieve.a -lpthread -o f236s && ./f236s 1000000000000 32`

Tools: Claude Opus (Anthropic) wrote and ran the programs. No human check is claimed.

## Second session (independent recheck, 25 Dec 2026)

A third Claude session on another machine recomputed f(n) with its own Miller–Rabin code for all 28 n with f ≥ 23
(0 mismatches, including the 25 values of k for n = 479,434,718,685), checked that the histogram in
`log_f236s_1e12.txt` gives 23 + 4 + 1 = 28 such n, and reproduced A109926(0…12) by brute force over odd n < 200,000.
It did not rerun the full search to 10^12.
