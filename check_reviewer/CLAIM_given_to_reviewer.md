Erdős #236 context. f(n) = #{k >= 0 : n - 2^k is prime}. Claim, exhaustive for all n <= 10^12 (program f236s.cpp, primesieve 12.6, output log_f236s_1e12.txt):
least n with f(n)=23 is 175,903,906,365; f(n)=24: 344,040,621,375; f(n)=25: 479,434,718,685 (these would extend OEIS A109926, which stops at a(20)=2,282,745,465;
a(21)=20,120,840,025 and a(22)=14,333,278,245 were already verified in an earlier submission). max f(n) for n<=10^12 is 25 (one n).
Counts of n <= 10^12 with f(n)=m: 20: 6,686; 21: 1,149; 22: 195; 23: 23; 24: 4; 25: 1. All 28 n with f>=23 are in values_f_ge_23_upto_1e12.txt.
Even n have f(n) <= 2; for odd n > 3 the k=0 term never counts. The same program reproduces exactly the earlier verified 10^11 run (log_f236s_1e11.txt).
f236s.cpp works in blocks of 2^32 odd indices: one sieved window covers shifts 2^(k-1) <= 2^32, larger shifts get their own window; bit-sliced counters.
