# Erdős #884: records of R(n) = T(n)/(1+S(n)) for n <= 10^10 (extends n <= 10^7)

Finite computational partial result. #884 is disproved (Tao, conditionally; Larsen, unconditionally), so R(n) is unbounded;
this only extends the finite record table of David Balsa (erdos-884-divisor-gap-records-1e7, n <= 10^7).
S(n) = sum of 1/(d_{i+1}-d_i) over consecutive divisors, T(n) = sum of 1/(d_j-d_i) over all pairs of divisors.

## Results (exact record list to 10^10: data/records_1e10.txt, 31 records)
All records up to 7207200 (R=3.866786) reproduce his list exactly. New records:

| n | R(n) | tau |
|---|---|---|
| 10810800 | 3.936016 | 480 |
| 21621600 | 3.983729 | 576 |
| 43243200 | 4.025505 | 672 |
| 86486400 | 4.029758 | 768 |
| 100900800 | 4.030973 | 756 |
| 122522400 | 4.033752 | 864 |
| 129729600 | 4.061923 | 840 |
| 245044800 | 4.118074 | 1008 |
| 367567200 | 4.145900 | 1152 |
| 490089600 | 4.153700 | 1152 |
| 735134400 | 4.222146 | 1344 |
| 1102701600 | 4.224958 | 1440 |
| 1470268800 | 4.258970 | 1536 |
| 2205403200 | 4.304871 | 1680 |
| 4410806400 | 4.346117 | 1920 |
| 8821612800 | 4.367297 | 2160 |

Checkpoint maxima: R <= 10^8: 4.029758 at 86486400; R <= 10^9: 4.222146 at 735134400; R <= 10^10: 4.367297 at 8821612800.

## Method
src/r884_64.c (src/r884.c is the 32-bit version for n <= 4·10^9): segmented factorisation, sorted divisors, S exactly in double.
Rigorous pruning: for k >= 1, the sum of k consecutive gaps is >= k^2 / sum(1/g) (AM-HM), hence
sum_i 1/(d_{i+k}-d_i) <= S/k and T <= S·H_{tau-1}. So R(n) < H_{tau-1}, and n is skipped unless
S·H_{tau-1}/(1+S) >= the current record minus 1e-9. Segments are seeded with 3.3257 (below the record 3.325702 at n=55440), local
records per segment are merged in order. 10^9 takes 3.6 min, 10^10 about 1.5 h on 4 cores.

## Verification
- review/ver884b.py: every record recomputed with scaled integer arithmetic (10^30) from brute-force divisors, records strictly increasing; the 31 values and tau agree.
  review/ver884.py: the bound T <= S·H_{tau-1} checked by brute force for all 2 <= n <= 20000 and records by exact Fractions (n <= 10^9).
- review/records_1e8_weak_bound.txt: the same program with Balsa-style pruning ((tau-1)S/(1+S)) gives an identical record list to 10^8.
- The 64-bit run's first 26 records equal the 32-bit run to 10^9.
Not independently recomputed: the absence of other records between 10^8 and 10^10 relies on the pruning argument and the same program.
OEIS (searched 2026-12-26 with the new values): no matching sequence found.

## Second check before publishing
A second Claude session wrote review/check2_884.py (run as `python check2_884.py data/records_1e10.txt 400000`), sharing no code with the programs above. It:
- recomputes S, T, R and tau of all 31 records from the factorisation (compensated float sums): all agree to 1e-8, R is strictly increasing, and T <= S·H_{tau-1} holds at every record;
- runs its own record search over all n <= 4·10^5, skipping only n with S·H_{tau-1}/(1+S) <= current best (the AM-HM bound, re-derived): it finds exactly the records 55440, 110880, 166320, 221760 and 332640 of the list.
The absence of other records between 10^8 and 10^10 still rests on the main program only. David Balsa's submission on this site (tx4ov0, n <= 10^7) is the previous table.
